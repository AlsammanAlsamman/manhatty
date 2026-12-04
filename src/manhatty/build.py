"""Build a self-contained interactive Manhattan page from GWAS summary statistics (and, optionally, loci and genes).

Every variant with P < keep_p is kept; within `window` bp of a locus every variant with P < locus_p is kept; of the rest one in
`thin` is kept (fixed seed). That keeps the genome view fast while zoomed-in loci stay complete for everything that matters.
"""
from __future__ import annotations

import json
from datetime import date
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

SUMSTATS_COLS = {"chr": ["chr", "chrom", "chromosome", "CHR", "#CHROM", "Chromosome"],
                 "pos": ["pos", "bp", "position", "base_pair_location", "BP", "POS", "Position"],
                 "p": ["p", "pval", "pvalue", "p_value", "P", "P-value", "PVALUE"],
                 "id": ["id", "snp", "rsid", "variant_id", "MARKER", "MarkerName", "SNP", "ID"]}
EFFECT_COLS = {"beta": ["beta", "BETA", "Beta", "Effect", "effect", "b"], "or": ["or", "OR", "odds_ratio", "OddsRatio"],
               "ea": ["ea", "EA", "effect_allele", "Allele1", "A1", "ALT", "alt"], "dir": ["direction", "Direction", "DIRECTION"]}
LOCI_COLS = {"chr": ["chr", "chrom", "CHR"], "start": ["start", "s"], "end": ["end", "e"], "pos": ["lead_pos", "pos", "position"],
             "lead": ["lead_snp", "lead", "snp"], "p": ["p", "P", "lead_p"], "gene": ["gene", "nearest_gene", "locus"],
             "status": ["status"], "flag": ["flag", "change", "note"]}
GENE_COLS = {"chr": ["chr", "chrom", "seqname"], "start": ["start"], "end": ["end"], "strand": ["strand"], "name": ["name", "gene", "gene_name"]}
DEFAULTS = dict(keep_p=5e-3, locus_p=0.1, window=500_000, thin=100, seed=1, gws=5e-8, suggestive=1e-5)


def _pick(columns, wanted: dict, given: dict | None, required=("chr", "pos", "p")) -> dict:
    """Map standard names to the file's columns: explicit mapping first, then the usual spellings."""
    given = given or {}
    out = {}
    for k, alts in wanted.items():
        if given.get(k):
            if given[k] not in columns:
                raise ValueError(f"column {given[k]!r} (for {k}) is not in the file; columns: {', '.join(columns)}")
            out[k] = given[k]
            continue
        hit = next((c for c in alts if c in columns), None)
        if hit:
            out[k] = hit
        elif k in required:
            raise ValueError(f"no column for {k!r}: give it in the config (columns: {', '.join(columns)})")
    return out


def _chr(s: pd.Series) -> pd.Series:
    return s.astype(str).str.replace(r"^chr", "", regex=True, case=False).str.upper().replace({"23": "X", "24": "Y", "M": "MT"})


def read_sumstats(path, columns=None, sep=None, effects=False) -> pd.DataFrame:
    """chr, pos, p[, id]; with effects=True also beta / or / ea (effect allele) when the file has them."""
    sep = sep or head_sep(path)
    head = pd.read_csv(path, sep=sep, nrows=5)
    m = _pick(list(head.columns), SUMSTATS_COLS, columns, required=("p",))
    if effects:
        m.update(_pick(list(head.columns), EFFECT_COLS, columns, required=()))
    from_id = "chr" not in m or "pos" not in m   # marker IDs like chr:pos[:a1:a2] (METAL MarkerName) carry the position
    if from_id and not ("id" in m and head[m["id"]].astype(str).str.match(r"^(chr)?[0-9XYMT]+[:_]\d+").all()):
        raise ValueError(f"no chromosome / position columns and no chr:pos marker IDs: set them in the config (columns: {', '.join(head.columns)})")
    use = list(dict.fromkeys(m.values()))
    parts = list(pd.read_csv(path, sep=sep, usecols=use, chunksize=2_000_000, dtype={m.get("chr", m.get("id")): str}))
    d = pd.concat(parts, ignore_index=True).rename(columns={v: k for k, v in m.items()})
    if from_id:
        pp = d["id"].astype(str).str.split(r"[:_]", n=2, expand=True, regex=True)
        d["chr"], d["pos"] = pp[0], pd.to_numeric(pp[1], errors="coerce")
        d["id"] = pp[2].fillna("") if pp.shape[1] > 2 else ""
    d["chr"] = _chr(d["chr"])
    if "id" in d:   # empty IDs: "" (pandas >= 3 keeps NaN through astype(str))
        d["id"] = d["id"].fillna("").astype(str)
    d["p"] = pd.to_numeric(d["p"], errors="coerce")
    d = d[d.p.notna() & (d.p > 0) & (d.p <= 1) & d.pos.notna()]
    d["pos"] = d.pos.astype(np.int64)
    return d


def head_sep(path) -> str:
    import gzip
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        line = f.readline()
    return "\t" if "\t" in line else ("," if "," in line else r"\s+")


def read_loci(path, columns=None, info=None, where=None, labels=None, need_p: bool = True) -> list[dict]:
    """Loci table: chr, start, end, lead position, lead id, P, gene, status (known / novel), optional flag.
    info: extra columns to show; where: {column: value or [values]} keeps matching rows; labels: {column: display name}."""
    t = pd.read_csv(path, sep=head_sep(path), dtype=str)
    for c, v in (where or {}).items():
        if c not in t.columns:
            raise ValueError(f"loci filter: no column {c!r} in {path}")
        t = t[t[c].isin([str(x) for x in (v if isinstance(v, list) else [v])])]
    labels = labels or {}
    m = _pick(list(t.columns), LOCI_COLS, columns, required=("chr", "start", "end", "p") if need_p else ("chr", "start", "end"))
    out = []
    for _, r in t.iterrows():
        def g(k, r=r):
            return r[m[k]] if k in m and pd.notna(r[m[k]]) else None

        s, e = int(float(g("start"))), int(float(g("end")))
        pos = int(float(g("pos"))) if g("pos") else (s + e) // 2
        inf = {}
        for c in info or []:
            v = r.get(c)
            if v is None or pd.isna(v):
                continue
            try:
                f = float(v)
                inf[labels.get(c, c)] = int(f) if f.is_integer() and abs(f) < 1e9 else f   # counts show as 3, not 3.0
            except ValueError:
                inf[labels.get(c, c)] = str(v)
        out.append(dict(chr=_chr(pd.Series([g("chr")])).iloc[0], s=s, e=e, pos=pos, lead=g("lead") or f"{g('chr')}:{pos}", p=float(g("p")) if g("p") else 1.0,
                        gene=g("gene") or f"chr{g('chr')}:{pos}", status=(g("status") or "").lower(), info=inf, change=g("flag") or ""))
    return out


def read_genes(path, columns=None) -> dict:
    t = pd.read_csv(path, sep=head_sep(path), dtype={0: str})
    m = _pick(list(t.columns), GENE_COLS, columns, required=("chr", "start", "end", "name"))
    t = t.rename(columns={v: k for k, v in m.items()})
    t["chr"] = _chr(t["chr"])
    if "strand" not in t:
        t["strand"] = "."
    return {c: [[int(r.start), int(r.end), str(r.strand), str(r.name)] for r in g.itertuples()] for c, g in t.groupby("chr")}


def smooth_keep(p: np.ndarray, keep_p: float, thin: int, rng) -> np.ndarray:
    """Which variants to draw in the genome view. The chance of keeping a variant rises smoothly with -log10 P: 1/thin at P = 1, every
    variant at P <= keep_p (probability = (1/thin) * P^-a with a = ln(thin) / ln(1/keep_p)). A hard cut (all below keep_p, 1/thin above)
    makes the point density jump at keep_p, which looks like two separate clouds."""
    if not thin or thin <= 1:
        return np.ones(len(p), bool)
    a = np.log(thin) / np.log(1 / keep_p)
    prob = np.minimum(1.0, np.power(np.clip(p, 1e-300, 1), -a) / thin)
    return rng.random(len(p)) < prob


def points(d: pd.DataFrame, loci: list[dict], keep_p, locus_p, window, thin, seed) -> dict:
    rng = np.random.default_rng(seed)
    keep = smooth_keep(d.p.values, keep_p, thin, rng)
    near = np.zeros(len(d), bool)
    cv, pv = d.chr.values, d.pos.values
    for l in loci:
        near |= (cv == l["chr"]) & (pv >= l["s"] - window) & (pv <= l["e"] + window)
    keep |= near & (d.p.values < locus_p)   # one-file mode has no zoomed-in files: keep loci complete
    x = d[keep].sort_values(["chr", "pos"])
    mlp = np.round(-np.log10(np.clip(x.p.values, 1e-320, 1)) * 100).astype(int)
    out = {}
    for c, g in x.assign(m=mlp).groupby("chr"):
        rec = {"pos": g.pos.tolist(), "m": g.m.tolist()}
        if "id" in g:
            rec["id"] = g["id"].astype(str).tolist()
        out[str(c)] = rec
    return out


def build(cfg: dict, out: str | Path) -> Path:
    """cfg: title, subtitle, build, genes{file, columns}, gws, suggestive, keep_p, locus_p, window, thin, datasets[...] (see README)."""
    o = {**DEFAULTS, **{k: v for k, v in cfg.items() if k in DEFAULTS}}
    if not cfg.get("datasets"):
        raise ValueError("config needs at least one dataset")
    DS = []
    for i, d in enumerate(cfg["datasets"]):
        if "sumstats" not in d:
            raise ValueError(f"dataset {i + 1}: 'sumstats' (file path) is required")
        loci = read_loci(d["loci"], d.get("loci_columns"), d.get("info_columns")) if d.get("loci") else []
        ss = read_sumstats(d["sumstats"], d.get("columns"), d.get("sep"))
        stats = list(d.get("stats", []))
        if not stats:
            stats = [[f"{len(ss) / 1e6:.1f} M" if len(ss) >= 1e5 else len(ss), "variants"]]
        DS.append({"key": d.get("key", f"d{i + 1}"), "label": d.get("label", Path(d["sumstats"]).name), "stats": stats, "loci": loci,
                   "table_cols": d.get("table_columns", []), "flag_label": d.get("flag_label", "Flagged"),
                   "pts": points(ss, loci, o["keep_p"], o["locus_p"], o["window"], o["thin"], o["seed"])})
    genes = read_genes(cfg["genes"]["file"], cfg["genes"].get("columns")) if cfg.get("genes") else {}
    data = {"title": cfg.get("title", "Interactive Manhattan plot"), "subtitle": cfg.get("subtitle", ""), "build": cfg.get("build", ""),
            "date": date.today().isoformat(), "gws": o["gws"], "suggestive": o["suggestive"],
            "genes_label": (cfg.get("genes") or {}).get("label", "Genes"), "datasets": DS, "genes": genes}
    tpl = resources.files("manhatty").joinpath("template.html").read_text(encoding="utf-8")
    out = Path(out)
    out.write_text(tpl.replace("/*DATA*/null", json.dumps(data, separators=(",", ":"))), encoding="utf-8")
    return out
