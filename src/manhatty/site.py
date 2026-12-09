"""manhatty site: a folder of interactive Manhattan plots.

  <site>/index.html, catalog.js          the main page: every dataset (cards with a mini Manhattan, search, links)
  <site>/shared/genes_<build>.js         gene track, one per genome build
  <site>/datasets/<id>/manhattan.html     the viewer; reads only ./data/ (script tags, so it works from a double-click)
  <site>/datasets/<id>/data/meta.js       title, build, numbers, loci (known / novel), populations with LD
  <site>/datasets/<id>/data/meta.json     the same, for `manhatty index` (rebuilds catalog.js from the folders)
  <site>/datasets/<id>/data/genome.js     thinned genome-wide points
  <site>/datasets/<id>/data/chr<N>.js     every variant of a chromosome (loaded when zoomed in)
  <site>/datasets/<id>/data/ld/<n>.js     r2 to the lead of locus n, per population
  <site>/locitables/<id>/locitable.html   reference loci tables across metas and cohorts (config `locitables:`; manhatty.locitable)
Data files call manhatty.put(key, value); the viewer waits for the key.
"""
from __future__ import annotations

import json
import re
import shutil
from datetime import date
from importlib import resources
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd

from manhatty import refdata
from manhatty.build import DEFAULTS, _chr, head_sep, read_genes, read_loci, read_sumstats, smooth_keep

PROFILE_BIN = 2_000_000


def lambda_gc(p: np.ndarray) -> float:
    """Genomic inflation from the median P (chi2 1 df quantile / 0.4549)."""
    from statistics import NormalDist
    med = float(np.median(p)) if len(p) else 1.0
    return NormalDist().inv_cdf(1 - med / 2) ** 2 / 0.4549364 if 0 < med < 1 else float("nan")


def load_loci(ds: dict, opts: dict | None = None) -> list[dict]:
    """The dataset's loci with filters, display names and known / novel from a catalogue (dataset `known`, else the site's)."""
    o = opts or {}
    if not ds.get("loci"):
        return []
    loci = read_loci(ds["loci"], ds.get("loci_columns"), ds.get("info_columns"), ds.get("loci_where"),
                     {**(o.get("column_labels") or {}), **(ds.get("column_labels") or {})})
    known = ds["known"] if "known" in ds else o.get("known")   # `known: none` keeps the loci file's own status
    if known and str(known).lower() not in ("none", "false", "no"):
        assign_status(loci, known, int(ds.get("known_window") or o.get("known_window") or 500_000))
    return loci


def read_rsids(path, wanted: pd.DataFrame) -> pd.Series:
    """rsIDs for the variants in `wanted` (chr, pos[, id = "A1:A2"]) from a PLINK .bim or a table with chr, pos, rsid[, a1, a2].
    Matched by chromosome, position and (when both sides have them) the allele pair; returns a Series aligned with `wanted`."""
    path = str(path)
    if path.endswith(".bim"):
        reader = pd.read_csv(path, sep=r"\s+", header=None, usecols=[0, 1, 3, 4, 5], names=["chr", "rsid", "pos", "a1", "a2"],
                             dtype=str, chunksize=2_000_000)
    else:
        reader = pd.read_csv(path, sep=head_sep(path), dtype=str, chunksize=2_000_000)
    pos_key = wanted.chr.astype(str) + ":" + wanted.pos.astype(str)
    has_al = "id" in wanted and wanted["id"].astype(str).str.fullmatch(r"[ACGT]+:[ACGT]+").mean() > 0.5
    al = wanted["id"].astype(str).str.split(":") if has_al else None
    want_key = pos_key + (":" + al.map(lambda x: ":".join(sorted(x))) if has_al else "")
    need = set(pos_key)
    hits = {}
    for ch in reader:
        cols = {c.lower(): c for c in ch.columns}
        c_chr = cols.get("chr") or cols.get("chrom") or cols.get("chromosome")
        c_pos = cols.get("pos") or cols.get("bp") or cols.get("position") or cols.get("base_pair_location")
        c_id = cols.get("rsid") or cols.get("snp") or cols.get("id") or cols.get("variant_id")
        k = _chr(ch[c_chr]) + ":" + ch[c_pos].astype(str)
        m = k.isin(need)
        if not m.any():
            continue
        x = ch[m]
        k = k[m]
        if has_al and "a1" in cols and "a2" in cols:
            a1, a2 = x[cols["a1"]].str.upper(), x[cols["a2"]].str.upper()
            k = k + ":" + np.where(a1 < a2, a1 + ":" + a2, a2 + ":" + a1)
        for kk, rid in zip(k, x[c_id].astype(str)):
            if rid.startswith("rs") and kk not in hits:
                hits[kk] = rid
    return pd.Series([hits.get(k, "") for k in want_key], index=wanted.index)


def _overlaps(l: dict, others: list[dict], window: int) -> bool:
    return any(o["chr"] == l["chr"] and o["s"] - window <= l["e"] and o["e"] + window >= l["s"] for o in others)


def _flag(l: dict, text: str) -> None:
    l["change"] = f"{l['change']}; {text}" if l.get("change") else text


def compare_loci(loci: dict, specs: dict) -> None:
    """specs: {dataset id: {with: other id, window: 250000, new: label, missing: label}}. Loci of the dataset with no locus of the other within
    `window` get `new`; loci of the other with no locus of the dataset get `missing`."""
    for did, c in specs.items():
        other = c["with"]
        if other not in loci:
            raise ValueError(f"compare: dataset {other!r} (compared with {did!r}) is not in the config")
        w = int(c.get("window", 250_000))
        for l in loci[did]:
            if not _overlaps(l, loci[other], w):
                _flag(l, c.get("new", f"new vs {other}"))
        for l in loci[other]:
            if not _overlaps(l, loci[did], w):
                _flag(l, c.get("missing", f"not in {did}"))


def loci_track(loci: list[dict], name: str, color: str = "") -> dict:
    items = {}
    for l in loci:
        items.setdefault(l["chr"], []).append([l["s"], l["e"], l["gene"], ""])
    return {"name": name, "color": color, "items": items}


def _js(path: Path, key: str, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"manhatty.put({json.dumps(key)},{json.dumps(value, separators=(',', ':'))});\n", encoding="utf-8")


def _safe_id(s: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("._")
    if not s:
        raise ValueError("dataset id is empty")
    return s


def assign_status(loci: list[dict], known_file, window: int) -> None:
    """Known = within `window` bp of a region in the catalogue (chr, start, end[, source]); novel otherwise. Overrides any status column."""
    k = pd.read_csv(known_file, sep=head_sep(known_file), dtype=str)
    cols = {c.lower(): c for c in k.columns}
    ch = k[cols.get("chr") or cols.get("chrom") or cols.get("chromosome")]
    st = pd.to_numeric(k[cols.get("start") or cols.get("pos") or cols.get("position")])
    en = pd.to_numeric(k[cols["end"]]) if "end" in cols else st
    src = k[cols["source"]] if "source" in cols else pd.Series([""] * len(k))
    kk = pd.DataFrame({"chr": _chr(ch).values, "s": st.values, "e": en.values, "src": src.fillna("").values})
    for l in loci:
        m = kk[(kk.chr == l["chr"]) & (kk.e >= l["s"] - window) & (kk.s <= l["e"] + window)]
        l["status"] = "known" if len(m) else "novel"
        if len(m) and m.src.str.len().sum():
            l.setdefault("info", {})["Known in"] = "; ".join(sorted({x for x in m.src if x}))[:200]


def read_ld(path) -> pd.DataFrame:
    """LD table: lead (as in the loci table, or chr:pos of the lead), pop, chr, pos, r2."""
    t = pd.read_csv(path, sep=head_sep(path), dtype={"lead": str, "chr": str, "pop": str})
    need = {"lead", "pop", "pos", "r2"}
    if need - set(t.columns):
        raise ValueError(f"LD file needs columns {sorted(need)} (has {list(t.columns)})")
    return t


def _lead_keys(l: dict) -> set[str]:
    return {str(l["lead"]), f"{l['chr']}:{l['pos']}", f"chr{l['chr']}:{l['pos']}"}


def add_dataset(site: str | Path, ds: dict, opts: dict | None = None, genes: dict | None = None, loci: list | None = None,
                extra_tracks: list | None = None) -> Path:
    """Write <site>/datasets/<id>/ from one dataset spec (see README) and refresh the site index."""
    site = Path(site)
    o = {**DEFAULTS, **(opts or {})}
    did = _safe_id(ds.get("id") or ds.get("key") or Path(ds["sumstats"]).name.split(".")[0])
    out = site / "datasets" / did
    if (out / "data").exists():
        shutil.rmtree(out / "data")
    data = out / "data"
    build = ds.get("build", o.get("build", ""))
    if loci is None:
        loci = load_loci(ds, o)
    for i, l in enumerate(loci):
        l["n"] = i
    ss = read_sumstats(ds["sumstats"], ds.get("columns"), ds.get("sep"))
    out_of_range = 0
    if refdata.key(build):   # positions beyond the end of a chromosome of the build (e.g. liftover errors) would stretch the layout
        lens = refdata.chrom_lengths(build)
        lim = ss.chr.map(lens)
        bad = lim.notna() & (ss.pos > lim)
        out_of_range = int(bad.sum())
        if out_of_range:
            ex = ss[bad].head(3)
            print(f"{out_of_range:,} variants lie beyond their chromosome's end in {refdata.LABELS[refdata.key(build)]} and are left out "
                  f"(e.g. {', '.join(f'{c}:{q:,}' for c, q in zip(ex.chr, ex.pos))})", flush=True)
            ss = ss[~bad]

    # genome view: every variant below keep_p, P < locus_p near loci, 1 in `thin` of the rest
    # genome view: smooth thinning (zoomed-in views read the full chr<N>.js files, so loci need no extra points here)
    keep = smooth_keep(ss.p.values, o["keep_p"], o["thin"], np.random.default_rng(o["seed"]))
    # `lambda:` in the dataset overrides the computed value (a file holding only significant variants, e.g. P < 0.05, gives a wrong λ)
    lam = float(ds["lambda"]) if ds.get("lambda") is not None else lambda_gc(ss.p.values)
    rs_file = ds.get("rsids") or o.get("rsids")
    if rs_file and "rs" not in ss:   # rsIDs for the variants written (genome view + zoomed-in files)
        keep_any = keep | (ss.p.values <= float(ds.get("detail_p", o.get("detail_p", 1.0))))
        ss["rs"] = ""
        ss.loc[keep_any, "rs"] = read_rsids(rs_file, ss.loc[keep_any, [c for c in ("chr", "pos", "id") if c in ss]])
        print(f"rsIDs: {int((ss.rs != '').sum()):,} of {int(keep_any.sum()):,} written variants", flush=True)
    mlp_all = np.round(-np.log10(np.clip(ss.p.values, 1e-320, 1)) * 100).astype(np.int32)
    ss = ss.assign(m=mlp_all, k=keep)
    # rsID of every lead: the lead ID itself if it is one, else the variant at the lead position (rsids lookup or an rsID id column)
    if loci:
        lead_pos = {(l["chr"], l["pos"]) for l in loci}
        sub = ss[[(c, q) in lead_pos for c, q in zip(ss.chr.values, ss.pos.values)]]
        found = {}
        for col in ("rs", "id"):
            if col in sub:
                for c, q, v in zip(sub.chr, sub.pos, sub[col].astype(str)):
                    if v.startswith("rs") and (c, q) not in found:
                        found[(c, q)] = v.split(":")[0]
        for l in loci:
            l["rsid"] = l["lead"] if str(l["lead"]).startswith("rs") else found.get((l["chr"], l["pos"]), "")
    genome, chrlen, profile, shown = {}, {}, {}, {}
    detail_p = float(ds.get("detail_p", o.get("detail_p", 1.0)))
    for c, g in ss.sort_values(["chr", "pos"]).groupby("chr", sort=False):
        c = str(c)
        gk = g[g.k]
        rec = {"pos": gk.pos.tolist(), "m": gk.m.tolist()}
        if "id" in gk:
            rec["id"] = gk["id"].astype(str).tolist()
        if "rs" in gk:
            rec["rs"] = gk["rs"].tolist()
        genome[c] = rec
        gd = g[g.p <= detail_p]
        det = {"pos": gd.pos.tolist(), "m": gd.m.tolist()}
        if "id" in gd:
            det["id"] = gd["id"].astype(str).tolist()
        if "rs" in gd:
            det["rs"] = gd["rs"].tolist()
        shown[c] = set(gd.pos.tolist()) | set(gk.pos.tolist())
        _js(data / f"chr{c}.js", f"chr{c}", det)
        chrlen[c] = int(g.pos.max())
        b = (g.pos // PROFILE_BIN).astype(int)
        profile[c] = g.groupby(b).m.max().reindex(range(int(b.max()) + 1), fill_value=0).astype(int).tolist()
    _js(data / "genome.js", "genome", genome)

    # LD per locus
    pops = []
    if ds.get("ld"):
        ld = read_ld(ds["ld"])
        ld["chr"] = _chr(ld["chr"]) if "chr" in ld else None
        pops = sorted(ld["pop"].unique().tolist())
        for l in loci:
            x = ld[ld.lead.astype(str).isin(_lead_keys(l))]
            if not len(x):
                continue
            x = x[x.pos.astype(int).isin(shown.get(l["chr"], set()))]   # only variants that are drawn
            rec = {}
            for pop_, g in x.groupby("pop"):
                rec[pop_] = {"pos": g.pos.astype(int).tolist(), "r2": np.round(g.r2.astype(float), 3).tolist()}
                if "snp" in g:
                    rec[pop_]["rs"] = [s_ if str(s_).startswith("rs") else "" for s_ in g.snp.astype(str)]
            _js(data / "ld" / f"{l['n']}.js", f"ld{l['n']}", rec)
            l["ld"] = sorted(rec)

    # reference tracks of the build (karyotype, genes) and the user's region tracks
    bkey = refdata.key(build)
    gfile, cfile, glabel = None, None, o.get("genes_label")
    if not genes and bkey:
        genes, glabel = refdata.genes(build), glabel or f"Protein-coding genes (GENCODE, {refdata.LABELS[bkey]})"
    if genes:
        gfile = f"genes_{_safe_id(bkey or build or 'genes')}.js"
        _js(site / "shared" / gfile, "genes", genes)
    if bkey:
        cb = refdata.cytobands(build)
        cfile = f"cyto_{bkey}.js"
        _js(site / "shared" / cfile, "cyto", cb)
        for c, L in refdata.chrom_lengths(build).items():
            if c in chrlen:
                chrlen[c] = L   # the build's length, never the data's largest position
    tracks = list(extra_tracks or []) + [refdata.read_track(t) for t in list(o.get("tracks") or []) + list(ds.get("tracks") or [])]
    if tracks:
        _js(data / "tracks.js", "tracks", tracks)
    n = len(loci)
    meta = {"id": did, "title": ds.get("label") or ds.get("title") or did, "description": ds.get("description", ""), "build": build,
            "populations": ds.get("populations", pops), "ld_pops": pops, "stats": ds.get("stats") or (
                ([[int(ds["cases"]), "cases"]] if ds.get("cases") else []) + ([[int(ds["controls"]), "controls"]] if ds.get("controls") else [])
                + [[f"{len(ss) / 1e6:.1f} M", "variants"], [f"{lam:.3f}", "λ"]]), "lambda": round(lam, 4),
            "n_variants": len(ss), "out_of_range": out_of_range, "n_loci": n, "n_known": sum(l.get("status") == "known" for l in loci),
            "n_novel": sum(l.get("status") == "novel" for l in loci), "gws": o["gws"], "suggestive": o["suggestive"],
            "table_cols": ds.get("table_columns", []), "flag_label": ds.get("flag_label", "Flagged"), "chrlen": chrlen,
            "genes_file": gfile, "genes_label": glabel or "Genes", "cyto_file": cfile, "build_label": refdata.LABELS.get(bkey, build),
            "tracks": [t["name"] for t in tracks], "date": date.today().isoformat(),
            "max_mlp": int(ss.m.max()) / 100 if len(ss) else 0, "tags": ds.get("tags", []), "ann": _ann_values(ds.get("annotations")),
            "loci": loci}
    _js(data / "meta.js", "meta", meta)
    (data / "meta.json").write_text(json.dumps({k: v for k, v in meta.items() if k != "loci"} | {"profile": profile}), encoding="utf-8")
    tpl = resources.files("manhatty").joinpath("viewer.html").read_text(encoding="utf-8")
    (out / "manhattan.html").write_text(tpl, encoding="utf-8")
    write_index(site, o.get("site_title"))
    return out / "manhattan.html"


def _ann_values(a) -> dict:
    """A dataset's `annotations:` -> {key: value or [values]} as strings (empty values dropped)."""
    out = {}
    for k, v in (a or {}).items():
        vs = [str(x) for x in (v if isinstance(v, (list, tuple)) else [v]) if x is not None and str(x) != ""]
        if vs:
            out[str(k)] = vs[0] if len(vs) == 1 else vs
    return out


def _ann_defs(defs, items) -> list:
    """Config `annotations:` ({key: label} or {key: {label, order, colors}}) -> [{key, label, values, colors}], plus every key used by a dataset
    but not defined. `values`: the configured order, then the other values in use, alphabetically; `colors`: only those given."""
    out, seen = [], set()
    for k, d in (defs or {}).items():
        d = {"label": d} if isinstance(d, str) else dict(d or {})
        out.append({"key": str(k), "label": d.get("label") or str(k).replace("_", " ").capitalize(),
                    "values": [str(x) for x in d.get("order") or []], "colors": {str(a): b for a, b in (d.get("colors") or {}).items()}})
        seen.add(str(k))
    for it in items:
        for k in it.get("ann") or {}:
            if k not in seen:
                out.append({"key": k, "label": k.replace("_", " ").capitalize(), "values": [], "colors": {}})
                seen.add(k)
    for a in out:
        used = set()
        for it in items:
            x = (it.get("ann") or {}).get(a["key"])
            used.update([x] if isinstance(x, str) else x or [])
        a["values"] += sorted(used - set(a["values"]), key=str.lower)
    return out


def write_index(site: str | Path, title: str | None = None, mirror: list | None = None, annotations: dict | None = None,
                values: dict | None = None) -> Path:
    """catalog.js from every datasets/*/data/meta.json and venns/*/data/venn.json, plus index.html. annotations: the config's `annotations:`
    (kept in catalog.json for later `manhatty index` runs); values: {dataset id: its `annotations:`}, written into those plots' meta.json so
    a change of categories needs no rebuild of the plots."""
    site = Path(site)
    cat_old = site / "catalog.json"
    old = json.loads(cat_old.read_text(encoding="utf-8")) if cat_old.exists() else {}
    old_title = old.get("title")
    mirror = mirror if mirror is not None else old.get("mirror", [])
    annotations = annotations if annotations is not None else old.get("annotations", {})
    items = []
    for m in sorted((site / "datasets").glob("*/data/meta.json")):
        it = json.loads(m.read_text(encoding="utf-8"))
        if values is not None and it.get("id") in values and _ann_values(values[it["id"]]) != it.get("ann", {}):
            it["ann"] = _ann_values(values[it["id"]])
            m.write_text(json.dumps(it), encoding="utf-8")
        items.append(it)
    venns = [json.loads(m.read_text(encoding="utf-8")) for m in sorted((site / "venns").glob("*/data/venn.json"))]
    tables = [json.loads(m.read_text(encoding="utf-8")) for m in sorted((site / "locitables").glob("*/data/locitable.json"))]
    cat = {"title": title or old_title or "Manhattan plots", "date": date.today().isoformat(), "datasets": items, "venns": venns, "tables": tables,
           "annotations": _ann_defs(annotations, items)}
    cat_old.write_text(json.dumps({"title": cat["title"], "mirror": mirror, "annotations": annotations}), encoding="utf-8")
    _js(site / "catalog.js", "catalog", cat)
    (site / "index.html").write_text(resources.files("manhatty").joinpath("index.html").read_text(encoding="utf-8"), encoding="utf-8")
    from manhatty.notes import install_page_code, read_users
    if read_users(site):   # notes code only for sites with users (`manhatty user add`); pages work without it
        install_page_code(site)
    return site / "index.html"


SNP_SHARD = 1_000_000   # rs numbers per shard of shared/snps/


def write_snp_index(site: str | Path) -> Path:
    """shared/snps/: rsID -> chromosome for every variant of every plot's zoomed-in files (chr<N>.js), so the main page can look up an
    rsID and read its P in each plot (it then loads that chromosome's file of each plot). Shard k holds rs numbers k*SNP_SHARD ...;
    within a shard the rs numbers are sorted and delta-coded, the chromosomes are one character each (index into `chrs`)."""
    site = Path(site)
    out = site / "shared" / "snps"
    if out.exists():
        shutil.rmtree(out)
    chrs = [str(c) for c in range(1, 23)] + ["X", "Y", "MT"]
    code = {c: i for i, c in enumerate(chrs)}
    seen: dict[int, int] = {}
    max_p = {}
    for d in sorted((site / "datasets").glob("*/data")):
        lo = None
        for f in d.glob("chr*.js"):
            c = f.stem[3:]
            if c not in code:
                continue
            v = _read_js(f)
            n = len(v.get("pos", []))
            if n:
                lo = min(lo if lo is not None else 10**9, min(v["m"]))
            for col in ("rs", "id"):
                for s in v.get(col) or []:
                    s = str(s)
                    if s.startswith("rs"):
                        num = s[2:].split(":")[0]
                        if num.isdigit():
                            seen.setdefault(int(num), code[c])
        max_p[d.parent.name] = float(f"{10 ** (-lo / 100):.2g}") if lo is not None else None
    if not seen:   # no rsIDs in any plot: no index (the main page then looks up genes and positions only)
        print("SNP index: no rsIDs in the plots' files, none written", flush=True)
        return out
    shards: dict[int, list] = {}
    for num in sorted(seen):
        shards.setdefault(num // SNP_SHARD, []).append(num)
    for k, nums in shards.items():
        deltas = [nums[0]] + [b - a for a, b in pairwise(nums)]
        _js(out / f"s{k}.js", f"snps{k}", {"r": deltas, "c": "".join(chr(65 + seen[x]) for x in nums)})
    _js(out / "index.js", "snpindex", {"shard": SNP_SHARD, "shards": sorted(shards), "chrs": chrs, "n": len(seen), "max_p": max_p})
    print(f"SNP index: {len(seen):,} rsIDs in {len(shards)} files (shared/snps/)", flush=True)
    return out


def _lead_variant(l: dict) -> dict:
    """gnomAD query for a lead: chr-pos with alleles from a chr:pos:A1:A2 ID, else its rsID."""
    lead = str(l.get("lead", ""))
    parts = lead.split(":")
    if len(parts) >= 4:
        return {"key": f"{l['chr']}:{int(l['pos'])}:{parts[2]}:{parts[3]}", "chr": l["chr"], "pos": int(l["pos"]), "a1": parts[2], "a2": parts[3]}
    rs = lead if lead.startswith("rs") else str(l.get("rsid") or "")
    return {"key": rs, "chr": l["chr"], "pos": int(l["pos"]), "rsid": rs} if rs.startswith("rs") else {}


def cross_loci(site: Path, D: list, ids: list, loci: dict, labels: dict, rsids=None, build: str = "", gnomad=None,
               merge_window: int = 250_000) -> None:
    """For every locus of every dataset: the strongest variant inside the locus region in every dataset of the site (P, OR, effect allele,
    variant), significant or not; written to datasets/<id>/data/cross.js and shown in the plot's "Across datasets" panel. Results per
    (dataset, region) are cached in <site>/_cache/ and recomputed when the summary file changes."""
    regions = sorted({(l["chr"], int(l["s"]), int(l["e"])) for i in ids for l in loci.get(i) or []})
    cache_dir = site / "_cache"
    cache_dir.mkdir(exist_ok=True)
    res, leadinfo = {}, {}
    for X, d in zip(ids, D):
        f = Path(d["sumstats"])
        if not f.exists():
            continue
        st = f.stat()
        sig = f"{st.st_size}:{int(st.st_mtime)}"
        cf = cache_dir / f"cross_{X}.json"
        c = json.loads(cf.read_text(encoding="utf-8")) if cf.exists() else {}
        r = c.get("r", {}) if c.get("sig") == sig else {}
        L = c.get("L", {}) if c.get("sig") == sig else {}
        todo = [g for g in regions if f"{g[0]}:{g[1]}:{g[2]}" not in r]
        ltodo = [l for l in loci.get(X) or [] if f"{l['chr']}:{int(l['pos'])}" not in L]
        if todo or ltodo:
            print(f"across datasets: reading {X} for {len(todo)} regions, {len(ltodo)} leads", flush=True)
            ss = read_sumstats(d["sumstats"], d.get("columns"), d.get("sep"), effects=True)
            by = {ch: g.sort_values("pos") for ch, g in ss.groupby("chr")}
            for l in ltodo:   # the plot's own leads: OR, effect allele, direction of effects (meta-analyses)
                g = by.get(l["chr"])
                rec = None
                if g is not None:
                    pos = g.pos.values
                    a, b = np.searchsorted(pos, int(l["pos"]), "left"), np.searchsorted(pos, int(l["pos"]), "right")
                    if b > a:
                        w = g.iloc[a:b]
                        lead = str(l.get("lead", ""))
                        al = sorted(lead.split(":")[2:4]) if lead.count(":") >= 3 else None
                        pick = [k for k in range(len(w)) if "id" in w and (str(w["id"].iloc[k]) == lead or
                                (al and sorted(str(w["id"].iloc[k]).split(":")) == al))]
                        row = w.iloc[pick[0] if pick else int(w.p.values.argmin())]
                        o = float(row["or"]) if "or" in w and pd.notna(row["or"]) else (
                            float(np.exp(row["beta"])) if "beta" in w and pd.notna(row["beta"]) else None)
                        rec = {"p": float(row.p), "or": None if o is None else round(o, 4),
                               "ea": str(row["ea"]) if "ea" in w and pd.notna(row["ea"]) else "",
                               "dir": str(row["dir"]) if "dir" in w and pd.notna(row["dir"]) else ""}
                L[f"{l['chr']}:{int(l['pos'])}"] = rec
            for ch, s0, e0 in todo:
                g = by.get(ch)
                rec = None
                if g is not None:
                    pos = g.pos.values
                    a, b = np.searchsorted(pos, s0, "left"), np.searchsorted(pos, e0, "right")
                    if b > a:
                        w = g.iloc[a:b]
                        j = w.p.values.argmin()
                        row = w.iloc[j]
                        o = float(row["or"]) if "or" in w and pd.notna(row["or"]) else (
                            float(np.exp(row["beta"])) if "beta" in w and pd.notna(row["beta"]) else None)
                        rec = {"p": float(row.p), "or": None if o is None else round(o, 4), "pos": int(row.pos), "n": int(b - a),
                               "id": str(row["id"]) if "id" in w else "", "ea": str(row["ea"]) if "ea" in w and pd.notna(row["ea"]) else ""}
                r[f"{ch}:{s0}:{e0}"] = rec
            del ss, by
            cf.write_text(json.dumps({"sig": sig, "r": r, "L": L}), encoding="utf-8")
        res[X] = r
        leadinfo[X] = L
    # rsIDs of the chosen variants, one pass over the rsID file
    rs = {}
    if rsids:
        w = {(k.split(":")[0], v["pos"], v["id"]) for r in res.values() for k, v in r.items() if v and not v["id"].startswith("rs")}
        if w:
            wd = pd.DataFrame(sorted(w), columns=["chr", "pos", "id"])
            wd["id"] = wd["id"].where(wd["id"].str.fullmatch(r"[ACGT]+:[ACGT]+"), "")
            for (c_, p_, i_), v in zip(sorted(w), read_rsids(rsids, wd)):
                rs[(c_, p_, i_)] = v
    write_all_loci(site, ids, loci, res, rs, labels, merge_window)
    pending = []
    for Y in ids:
        out = site / "datasets" / Y / "data"
        if not out.exists() or Y not in loci:
            continue
        cross = {}
        for n, l in enumerate(loci[Y]):
            k = f"{l['chr']}:{int(l['s'])}:{int(l['e'])}"
            rows = []
            for X in ids:
                v = (res.get(X) or {}).get(k) if X in res else None
                if X not in res:
                    continue
                if not v:
                    rows.append({"d": X, "label": labels.get(X, X), "p": None})
                    continue
                snp = v["id"] if v["id"].startswith("rs") else (rs.get((l["chr"], v["pos"], v["id"])) or "")
                rows.append({"d": X, "label": labels.get(X, X), "p": v["p"], "or": v["or"], "ea": v["ea"], "pos": v["pos"], "rs": snp,
                             "snp": f"{l['chr']}:{v['pos']}" + (f":{v['id']}" if v["id"] and not v["id"].startswith("rs") else ""), "nv": v["n"]})
            rows.sort(key=lambda x: (x["p"] is None, x["p"] if x["p"] is not None else 1))
            cross[n] = rows
        bld = str(D[ids.index(Y)].get("build") or build or "")
        lead = {}
        for n, l in enumerate(loci[Y]):
            v = dict((leadinfo.get(Y) or {}).get(f"{l['chr']}:{int(l['pos'])}") or {})
            fn = refdata.variant_function(bld, l["chr"], int(l["pos"])) if refdata.key(bld) else None
            if fn:
                v["func"], v["func_genes"] = fn["func"], fn["genes"]
            lead[n] = v
        pending.append((Y, out, cross, lead, bld))
    # gnomAD allele frequencies of the leads (opt-in: `gnomad:` in the config; only the lead IDs are sent)
    gds = {}
    if gnomad:
        from manhatty import gnomad as gn
        for Y, out, cross, lead, bld in pending:
            ds_ = (gnomad.get("dataset") if isinstance(gnomad, dict) else None) or gn.DATASETS.get(refdata.key(bld) or "")
            if not ds_:
                continue
            gds[Y] = ds_
            q = {n: _lead_variant(l) for n, l in enumerate(loci[Y])}
            want = [v for v in q.values() if v]
            print(f"gnomAD ({ds_}): {Y}, {len(want)} leads", flush=True)
            got = gn.lookup(want, site / "_cache" / f"gnomad_{ds_}.json", ds_)
            for n, v in q.items():
                r_ = got.get(v["key"]) if v else None
                if not r_ or not r_.get("af"):
                    lead[n]["gn"] = {"found": False, "link": gn.page(ds_, chrom=loci[Y][n]["chr"], pos=int(loci[Y][n]["pos"]))}
                    continue
                ea = lead[n].get("ea", "").upper()
                flip = bool(ea) and ea == str(r_["ref"]).upper()   # frequency of the effect allele when it is the reference allele
                lead[n]["gn"] = {"id": r_["id"], "allele": r_["ref"] if flip else r_["alt"], "link": gn.page(ds_, r_["id"]),
                                 "af": {k: (None if x is None else round(1 - x if flip else x, 4)) for k, x in r_["af"].items()},
                                 "an": r_["an"]}
    for Y, out, cross, lead, bld in pending:
        _js(out / "cross.js", "cross", {"rows": cross, "lead": lead, "gnomad_dataset": gds.get(Y, "")})
    print(f"across datasets: written for {sum((site / 'datasets' / Y / 'data').exists() for Y in ids)} plots", flush=True)


def _across(cfg, site, D, ids, spec, loci, opts) -> None:
    labels = {i: (d.get("label") or d.get("title") or i) for i, d in zip(ids, D)}
    for i in ids:   # every plot's loci are needed, also with --only
        if i not in loci and spec[i].get("loci") and Path(spec[i]["loci"]).exists():
            loci[i] = load_loci(spec[i], opts)
    cross_loci(Path(site), D, ids, loci, labels, cfg.get("rsids"), cfg.get("build", ""), cfg.get("gnomad"),
               int(cfg.get("loci_merge_window", 250_000)))


def write_all_loci(site: Path, ids: list, loci: dict, res: dict, rs: dict, labels: dict, window: int = 250_000) -> Path:
    """shared/loci.js for the main page's Loci tab: the loci of every plot merged into shared regions (regions that overlap or lie within
    `window` bp of each other are one locus; config `loci_merge_window`, default 250 kb, so that loci given as their lead only still join),
    each with the strongest variant of the region in every dataset (P, OR, effect allele, variant), significant or not, from cross_loci's
    per-region results. Per dataset: [p, or, ea, variant, pos, has] (has: the dataset has a locus of its own in the region)."""
    regs = sorted(((l["chr"], int(l["s"]), int(l["e"]), i, l) for i in ids for l in loci.get(i) or []),
                  key=lambda x: (_chr_order(x[0]), x[1], x[2]))
    groups = []
    for r in regs:
        if groups and groups[-1]["chr"] == r[0] and r[1] <= groups[-1]["e"] + window:
            g = groups[-1]
            g["e"] = max(g["e"], r[2])
        else:
            g = {"chr": r[0], "s": r[1], "e": r[2], "m": []}
            groups.append(g)
        g["m"].append(r)
    dsi = [X for X in ids if X in res]
    f = site / "shared" / "loci.js"
    if not groups:   # no loci in any plot: no Loci tab data
        f.unlink(missing_ok=True)
        return f
    out = []
    for g in groups:
        keys = {f"{c}:{s0}:{e0}" for c, s0, e0, _, _ in g["m"]}
        own = {i for *_, i, _ in g["m"]}
        vals = []
        for X in dsi:
            best = None
            for k in keys:
                v = (res.get(X) or {}).get(k)
                if v and (best is None or v["p"] < best["p"]):
                    best = v
            if best is None:
                vals.append([None, None, "", "", None, int(X in own)])
                continue
            cp = f"{g['chr']}:{best['pos']}"
            snp = best["id"] if best["id"].startswith("rs") else (
                rs.get((g["chr"], best["pos"], best["id"])) or
                (best["id"] if best["id"].removeprefix("chr").startswith(cp + ":") else cp + (f":{best['id']}" if best["id"] else "")))
            vals.append([float(f"{best['p']:.3g}"), best["or"], best["ea"], snp, best["pos"], int(X in own)])
        top = min((x[4] for x in g["m"]), key=lambda l: l.get("p", 1) if l.get("p") is not None else 1)
        st = {x[4].get("status") for x in g["m"]}
        out.append({"chr": g["chr"], "s": g["s"], "e": g["e"], "gene": top.get("gene") or "",
                    "status": "known" if "known" in st else "novel" if "novel" in st else "", "v": vals})
    _js(site / "shared" / "loci.js", "allloci", {"datasets": dsi, "labels": [labels.get(X, X) for X in dsi], "window": window, "loci": out})
    print(f"loci tab: {len(regs)} loci of {len(dsi)} plots merged into {len(out)} shared regions (within {window:,} bp)", flush=True)
    return site / "shared" / "loci.js"


def _chr_order(c) -> int:
    c = str(c)
    return int(c) if c.isdigit() else {"X": 23, "Y": 24, "MT": 25, "M": 25}.get(c, 99)


def build_site(cfg: dict, site: str | Path | None = None, only: list | None = None, venns_only: bool = False,
               across_only: bool = False, index_only: bool = False, tables_only: bool = False) -> Path:
    """Build every dataset of the config, or only the ids in `only` (the other dataset folders are left as they are); `venns:` of the config
    are recomputed every time (venns_only: nothing else is rebuilt). index_only: only the main page (title, annotations of the plots)."""
    site = Path(site or cfg.get("site") or "manhatty_site")
    if index_only:
        out = _index(site, cfg)
        mirror_site(site)
        return out
    if tables_only:
        _tables(cfg, site)
        out = _index(site, cfg)
        mirror_site(site)
        return out
    genes = read_genes(cfg["genes"]["file"], cfg["genes"].get("columns")) if cfg.get("genes") else None
    opts = {k: v for k, v in cfg.items() if k in DEFAULTS or k in ("build", "detail_p", "tracks", "known", "known_window", "column_labels", "rsids")}
    opts["genes_label"] = (cfg.get("genes") or {}).get("label")
    opts["site_title"] = cfg.get("title")
    D = cfg.get("datasets", [])
    ids = [_safe_id(d.get("id") or d.get("key") or Path(d["sumstats"]).name.split(".")[0]) for d in D]
    if only:
        missing = set(only) - set(ids)
        if missing:
            raise ValueError(f"--only: no dataset {', '.join(sorted(missing))} in the config (ids: {', '.join(ids)})")
    # loci: with --only, read only what the selected plots need (themselves, compared plots, loci tracks); a loci file that does not exist
    # yet is reported, not fatal, for plots that are not being built
    spec = dict(zip(ids, D))
    need = set(ids) if not only else set(only)
    if only:
        for i in list(need):
            if spec[i].get("compare"):
                need.add(spec[i]["compare"]["with"])
            need |= {t["dataset"] for t in spec[i].get("loci_tracks") or []}
        need |= {i for i in ids if spec[i].get("compare", {}).get("with") in only}
    loci, unavailable = {}, []
    for i in ids:
        if i not in need and not cfg.get("venns"):
            continue
        f = spec[i].get("loci")
        if f and not Path(f).exists() and (not only or i not in only):
            unavailable.append(i)
            continue
        loci[i] = load_loci(spec[i], opts)
    if unavailable:
        print("loci not available yet (skipped): " + ", ".join(unavailable), flush=True)
    compare_loci(loci, {i: d["compare"] for i, d in zip(ids, D) if d.get("compare") and i in loci and d["compare"]["with"] in loci})
    for i, d in zip(ids, D):   # a compared dataset gets a filter name for its flags if it has none
        if d.get("compare") and not d.get("flag_label"):
            d["flag_label"] = d["compare"].get("new", "New")
        for j, e in zip(ids, D):
            if e.get("compare", {}).get("with") == i and not d.get("flag_label"):
                d["flag_label"] = e["compare"].get("missing", "Missing")
    site_tracks = []
    if cfg.get("known_track") and cfg.get("known"):
        site_tracks.append(refdata.read_track({"name": cfg["known_track"], "file": cfg["known"], "color": cfg.get("known_track_color", "")}))
    if cfg.get("venns"):
        labels = {i: (d.get("label") or d.get("title") or i) for i, d in zip(ids, D)}
        for i in ids:   # lead rsIDs of plots already built (venns-only runs and --only builds)
            mf = site / "datasets" / i / "data" / "meta.js"
            if mf.exists():
                rs = {(l["chr"], l["pos"]): l.get("rsid", "") for l in _read_js(mf).get("loci", [])}
                for l in loci.get(i, []):
                    l.setdefault("rsid", rs.get((l["chr"], l["pos"]), ""))
        venns, specs = [], []
        for vs in cfg["venns"]:
            sets_missing = {st["dataset"] if isinstance(st, dict) else st for st in vs.get("sets") or [] if vs.get("sets") != "all"} & set(unavailable)
            if sets_missing:   # a set itself is missing: keep the Venn folder as it is
                print(f"venn {vs.get('id')}: kept as it is until the loci of {', '.join(sorted(sets_missing))} exist", flush=True)
                continue
            regs = {**(vs.get("links") or {}), **(vs.get("regions") or {})}
            late = {k: d for k, d in regs.items() if d in unavailable}
            use = {**vs, "links": {}, "regions": {k: d for k, d in regs.items() if d not in unavailable}}
            if vs.get("mode") == "matrix":
                v = compute_matrix_venn(vs, loci, labels, cfg.get("annotations") or {}, [i for i in ids if i not in unavailable])
                venns.append(v)
                specs.append(vs)
                continue
            if vs.get("mode") == "overlap":
                v = compute_overlap_venn(vs, loci, labels)
                venns.append(v)
                specs.append(vs)
                continue
            v = compute_venn(use, loci, labels)
            v["pending"] = {"&".join(sorted(k.split("&"), key=lambda x: [st.get("label") or st["dataset"] for st in vs["sets"]].index(x))): labels.get(d, d)
                            for k, d in late.items()}
            if late:
                print(f"venn {vs.get('id')}: regions waiting for their loci: " + ", ".join(f"{k} ({d})" for k, d in late.items()), flush=True)
            venns.append(v)
            specs.append(vs)
        for v, vspec in zip(venns, specs):
            write_venn(site, v, vspec)
        stale = site / "venns.js"   # older manhatty versions kept every Venn in one file; removed only once a folder replaces it
        if stale.exists() and venns:
            stale.unlink()
        for v in venns:
            if v.get("mode") == "matrix":
                print(f"venn {v['id']} (all vs all matrix): {len(v['sets'])} analyses, {len(v['items'])} loci, window {v['window']:,} bp", flush=True)
                continue
            if v.get("mode") == "overlap":
                print(f"venn {v['id']} (shared loci): {v['n_unique']} loci; " + ", ".join(f"{k} {n}" for k, n in v["counts"].items()) +
                      "".join(f"; {c['label']}: {c['shared']} of the shared loci" for c in v.get("categories") or []) +
                      (f"; only in categories {v['only_categories']}" if v.get("categories") else ""), flush=True)
                continue
            print(f"venn {v['id']}: All {v['n_unique']} loci ({v['all_source']}); " + ", ".join(
                f"{k} {n} ({v['new'].get(k, 0)} new, {v['unique'].get(k) if v['unique'].get(k) is not None else '-'} unique)" for k, n in v["counts"].items()), flush=True)
            sp = v["spacing"]
            print(f"venn {v['id']}: closest neighbouring loci in All are {sp['min_gap']:,} bp apart; " +
                  (f"{len(sp['closer_than_window'])} pairs within {v['window']:,} bp" if sp["closer_than_window"] else f"none within {v['window']:,} bp"),
                  flush=True)
    if venns_only or across_only:
        if across_only:
            _across(cfg, site, D, ids, spec, loci, opts)
        out = _index(site, cfg)
        mirror_site(site)
        return out
    for i, d in zip(ids, D):
        if only and i not in only:
            continue
        extra = list(site_tracks)
        for t in d.get("loci_tracks") or []:
            if t["dataset"] not in loci:
                raise ValueError(f"loci_tracks: dataset {t['dataset']!r} is not in the config")
            extra.append(loci_track(loci[t["dataset"]], t.get("name") or f"{t['dataset']} loci", t.get("color", "")))
        p = add_dataset(site, d, opts, genes, loci=loci[i], extra_tracks=extra)
        print("dataset", p.parent.name, "->", p, flush=True)
    if cfg.get("across", True):
        _across(cfg, site, D, ids, spec, loci, opts)
    _tables(cfg, site)
    write_snp_index(site)
    out = _index(site, cfg)
    mirror_site(site)
    return out


def _tables(cfg: dict, site: Path) -> None:
    """Every `locitables:` entry of the config -> <site>/locitables/<id>/ (manhatty.locitable)."""
    from manhatty.locitable import build_locitable
    opts = {k: cfg.get(k) for k in ("known", "known_window")}
    for t in cfg.get("locitables") or []:
        build_locitable(t, site, opts, rsids=cfg.get("rsids"))


def _index(site: Path, cfg: dict) -> Path:
    """The main page from the config: title, mirrors, annotation categories and every dataset's annotation values."""
    vals = {_safe_id(d.get("id") or d.get("key") or Path(d["sumstats"]).name.split(".")[0]): dict(_ann_values(d.get("annotations")))
            for d in cfg.get("datasets", [])}
    defs = cfg.get("annotations") or {}
    for k, d in defs.items():   # `assign: {value: [dataset ids]}` under an annotation: values set in one place instead of per dataset
        for v, members in ((d or {}).get("assign") or {} if isinstance(d, dict) else {}).items():
            for i in [members] if isinstance(members, str) else members:
                if i not in vals:
                    raise ValueError(f"annotations: {k}: {v}: no dataset {i!r} in the config")
                old = vals[i].get(k)
                vals[i][k] = str(v) if old is None else (old if isinstance(old, list) else [old]) + [str(v)]
    return write_index(site, cfg.get("title"), cfg.get("mirror"), {k: {x: y for x, y in d.items() if x != "assign"} if isinstance(d, dict) else d
                                                                   for k, d in defs.items()}, vals)


def compute_ld(loci_files, panels: dict, out, window_kb: int = 500, plink: str = "plink", loci_columns=None, where=None,
               memory_mb: int = 16000) -> Path:
    """r2 of every panel variant within window_kb of each lead, per population. panels: {pop: PLINK bfile prefix}.
    Leads are taken from one or more loci tables (deduplicated by chromosome:position) and found in each panel by chromosome:position.
    One PLINK 1.9 run per chromosome and panel (--r2 --ld-snp-list). Output: lead (chr:pos), pop, chr, pos, snp (panel ID, e.g. rsID), r2."""
    import subprocess
    import tempfile
    files = [loci_files] if isinstance(loci_files, (str, Path)) else list(loci_files)
    leads = {}
    for f in files:
        for l in read_loci(f, loci_columns, where=where):
            leads[f"{l['chr']}:{l['pos']}"] = l
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for pop, bfile in panels.items():
            bim = pd.read_csv(bfile + ".bim", sep=r"\s+", header=None, usecols=[0, 1, 3], names=["chr", "id", "pos"], dtype={0: str, 1: str})
            bim["chr"] = _chr(bim.chr)
            bim = bim[~bim.id.duplicated(keep=False)]
            key = dict(zip(bim.chr + ":" + bim.pos.astype(str), bim.id))
            found = {k: key[k] for k in leads if k in key}
            print(f"LD {pop}: {len(found)} of {len(leads)} leads in the panel", flush=True)
            for c in sorted({k.split(":")[0] for k in found}, key=lambda x: (len(x), x)):
                ids = [v for k, v in found.items() if k.split(":")[0] == c]
                lst = Path(tmp) / f"{pop}_{c}.txt"
                lst.write_text("\n".join(ids) + "\n")
                pre = str(Path(tmp) / f"{pop}_{c}")
                r = subprocess.run([plink, "--bfile", bfile, "--chr", c, "--r2", "--ld-snp-list", str(lst), "--ld-window-kb", str(window_kb),
                                    "--ld-window", "999999", "--ld-window-r2", "0", "--memory", str(memory_mb), "--out", pre],
                                   capture_output=True, text=True, check=False)
                f = Path(pre + ".ld")
                if r.returncode or not f.exists():
                    print(f"  chr{c}: PLINK failed: {(r.stdout + r.stderr)[-300:]}", flush=True)
                    continue
                t = pd.read_csv(f, sep=r"\s+", dtype={"CHR_A": str, "CHR_B": str, "SNP_A": str, "SNP_B": str})
                ch = _chr(t.CHR_A)
                x = pd.DataFrame({"lead": ch + ":" + t.BP_A.astype(str), "pop": pop, "chr": _chr(t.CHR_B).values, "pos": t.BP_B.values,
                                  "snp": t.SNP_B.values, "r2": t.R2.round(4).values})
                self_ = pd.DataFrame({"lead": [f"{c}:{k.split(':')[1]}" for k, v in found.items() if k.split(":")[0] == c], "pop": pop, "chr": c,
                                      "pos": [int(k.split(":")[1]) for k, v in found.items() if k.split(":")[0] == c], "snp": ids, "r2": 1.0})
                rows.append(pd.concat([self_, x]).drop_duplicates(["lead", "pos"]))
                print(f"  chr{c}: {len(ids)} leads, {len(x):,} pairs", flush=True)
    res = pd.concat(rows) if rows else pd.DataFrame(columns=["lead", "pop", "chr", "pos", "snp", "r2"])
    res.to_csv(out, sep="\t", index=False)
    return Path(out)


def _read_js(path: Path):
    s = path.read_text(encoding="utf-8")
    return json.loads(s[s.index(",") + 1: s.rindex(");")])


def refresh_site(site: str | Path) -> Path:
    """Bring an existing site to this manhatty version without rebuilding its data: new page code in every plot folder, lead rsIDs filled in
    from each plot's own data files (chr<N>.js), and the index rebuilt."""
    site = Path(site)
    tpl = resources.files("manhatty").joinpath("viewer.html").read_text(encoding="utf-8")
    for d in sorted((site / "datasets").glob("*/data/meta.js")):
        data = d.parent
        meta = _read_js(d)
        cache = {}
        n = 0
        for l in meta.get("loci", []):
            if l.get("rsid"):
                continue
            if str(l.get("lead", "")).startswith("rs"):
                l["rsid"] = l["lead"]
                n += 1
                continue
            c = l["chr"]
            if c not in cache:
                f = data / f"chr{c}.js"
                cache[c] = _read_js(f) if f.exists() else {}
            p = cache[c]
            hits = [i for i, q in enumerate(p.get("pos", [])) if q == l["pos"]]
            ids = [v for i in hits for v in (p.get("rs", [""] * len(p["pos"]))[i], (p.get("id") or [""] * len(p["pos"]))[i]) if str(v).startswith("rs")]
            l["rsid"] = ids[0].split(":")[0] if ids else ""
            n += bool(ids)
        _js(d, "meta", meta)
        (data.parent / "manhattan.html").write_text(tpl, encoding="utf-8")
        print(f"{data.parent.name}: page code updated; lead rsIDs filled for {n} loci", flush=True)
    vt = resources.files("manhatty").joinpath("venn.html").read_text(encoding="utf-8")
    for d in sorted((site / "venns").glob("*/data/venn.js")):
        (d.parent.parent / "venn.html").write_text(vt, encoding="utf-8")
        print(f"venn {d.parent.parent.name}: page code updated", flush=True)
    write_snp_index(site)
    out = write_index(site)
    mirror_site(site)
    return out


# ------------------------------------------------------------------------------------------------ Venns
def compute_venn(spec: dict, loci: dict, labels: dict) -> dict:
    """A Venn of analyses: spec = {id, title, sets: [{dataset, label}], regions: {"EAS&EUR": dataset id, ...}, window, also}.
    Each region is one analysis: a single set's region shows that set's own loci; a combined region shows the loci of the meta-analysis of
    those sets (`regions`, formerly `links`; a combination without a meta is shown as empty). Every locus records which single sets have
    a locus within `window` (250 kb); a locus of a combined region found in none of its member sets is `new` (gained by combining)."""
    sets = spec.get("sets") or []
    if not 2 <= len(sets) <= 3:
        raise ValueError(f"venn {spec.get('id')}: 2 or 3 sets are supported (got {len(sets)})")
    w = int(spec.get("window", 250_000))
    order = [st.get("label") or st["dataset"] for st in sets]
    regions = {st.get("label") or st["dataset"]: st["dataset"] for st in sets}
    for k, v in {**(spec.get("links") or {}), **(spec.get("regions") or {})}.items():
        key = "&".join(sorted(k.split("&"), key=lambda x: order.index(x) if x in order else 99))
        if any(x not in order for x in key.split("&")):
            raise ValueError(f"venn {spec.get('id')}: region {k!r} names a set that is not in `sets`")
        if v:
            regions[key] = v
    for k, v in regions.items():
        if v not in loci:
            raise ValueError(f"venn {spec.get('id')}: region {k!r} -> {v!r} is not a dataset of the config")
    set_loci = {lab: loci[did] for lab, did in zip(order, [st["dataset"] for st in sets])}
    items, counts, new = [], {}, {}
    for key, did in regions.items():
        members = key.split("&")
        for l in loci[did]:
            ins = [lab for lab in order if _overlaps(l, set_loci[lab], w)]
            it = {"key": key, "dataset": did, "chr": l["chr"], "s": l["s"], "e": l["e"], "pos": l["pos"], "gene": l["gene"], "lead": l["lead"],
                  "rsid": l.get("rsid", ""), "p": l["p"], "status": l.get("status", ""), "in_sets": ins,
                  "new": len(members) > 1 and not any(m in ins for m in members)}
            items.append(it)
        counts[key] = len(loci[did])
        new[key] = sum(1 for it in items if it["key"] == key and it["new"])

    def ck(c):
        return (0, int(c)) if str(c).isdigit() else (1, str(c))
    items.sort(key=lambda it: (ck(it["chr"]), it["s"]))
    # unique to its analysis: an analysis's locus with no locus of any meta above it (a region whose sets include all of its sets)
    up = {k: [u for u in regions if set(k.split("&")) < set(u.split("&"))] for k in regions}
    unique = {}
    for it in items:
        ups = up[it["key"]]
        it["unique"] = bool(ups) and not any(_overlaps(it, loci[regions[u]], w) for u in ups)
    for k in regions:
        unique[k] = sum(1 for it in items if it["key"] == k and it["unique"]) if up[k] else None
    # All: the user's list of loci (`all_loci`), or computed: entries of different analyses within `window` (transitively) are one locus
    groups, source = [], "computed (entries within the window are one locus)"
    if spec.get("all_loci"):
        source = f"user list: {Path(spec['all_loci']).name}"
        for l in read_loci(spec["all_loci"], spec.get("all_loci_columns"), need_p=False):
            groups.append({"chr": l["chr"], "s": l["s"], "e": l["e"], "label": l["gene"], "members": [], "user": True})
        aw = int(spec.get("all_loci_window", 0))
        for n, it in enumerate(items):
            g = next((g for g in groups if g.get("user") and g["chr"] == it["chr"] and g["s"] - aw <= it["e"] and g["e"] + aw >= it["s"]), None)
            if g is None:   # not in the user's list: one extra locus per run of nearby entries
                g = next((g for g in groups if not g.get("user") and g["chr"] == it["chr"] and it["s"] - w <= g["e"] and g["e"] + w >= it["s"]), None)
                if g is None:
                    g = {"chr": it["chr"], "s": it["s"], "e": it["e"], "members": [], "user": False}
                    groups.append(g)
                g["e"] = max(g["e"], it["e"])
            g["members"].append(n)
        groups = [g for g in groups if g["members"]]
        groups.sort(key=lambda g: (ck(g["chr"]), g["s"]))
    else:
        cur = None
        for n, it in enumerate(items):
            if cur and cur["chr"] == it["chr"] and it["s"] - w <= cur["e"]:
                cur["e"] = max(cur["e"], it["e"])
                cur["members"].append(n)
            else:
                cur = {"chr": it["chr"], "s": it["s"], "e": it["e"], "members": [n]}
                groups.append(cur)
    keys_order = list(regions)
    for gi, g in enumerate(groups):
        ms = [items[n] for n in g["members"]]
        best = min(ms, key=lambda m: m["p"])
        g.update(gene=g.get("label") or best["gene"], p=best["p"], rsid=best["rsid"], lead=best["lead"],
                 keys=sorted({m["key"] for m in ms}, key=keys_order.index),
                 status="novel" if all(m["status"] == "novel" for m in ms) else ("known" if any(m["status"] == "known" for m in ms) else ""),
                 new=any(m["new"] for m in ms), unique=any(m["unique"] for m in ms))
        for n in g["members"]:
            items[n]["group"] = gi
    # spacing check: gaps between consecutive unique loci on a chromosome
    gaps = [(b["s"] - a["e"], a["gene"], b["gene"], a["chr"]) for a, b in pairwise(groups) if a["chr"] == b["chr"]]
    close = sorted(g for g in gaps if g[0] <= w)
    spacing = {"min_gap": min((g[0] for g in gaps), default=None), "closer_than_window": [{"gap": g[0], "chr": g[3], "loci": [g[1], g[2]]} for g in close]}
    return {"id": _safe_id(spec.get("id") or "venn"), "n_unique": len(groups), "groups": groups, "all_source": source, "spacing": spacing,
            "unique": unique, "title": spec.get("title") or spec.get("id") or "Venn", "description": spec.get("description", ""),
            "window": w, "sets": [{"label": lab, "dataset": st["dataset"], "title": labels.get(st["dataset"], st["dataset"])} for lab, st in zip(order, sets)],
            "regions": regions, "also": [a for a in spec.get("also") or [] if a in labels], "labels": labels, "counts": counts, "new": new,
            "items": items}


def compute_overlap_venn(spec: dict, loci: dict, labels: dict) -> dict:
    """A Venn of shared loci (`mode: overlap`): no meta-analyses, only the sets' own loci. Loci of different sets whose regions intersect
    (or lie within `window`, default 0 = must intersect) are one shared locus, transitively; each shared locus falls in the region of
    exactly the sets that have it (EUR only, EUR & EAS only, all three, ...)."""
    sets = spec.get("sets") or []
    if not 2 <= len(sets) <= 4:
        raise ValueError(f"venn {spec.get('id')}: 2 to 4 sets are supported (got {len(sets)})")
    w = int(spec.get("window", 0))
    order = [st.get("label") or st["dataset"] for st in sets]
    for st in sets:
        if st["dataset"] not in loci:
            raise ValueError(f"venn {spec.get('id')}: set {st['dataset']!r} is not a dataset of the config")

    def ck(c):
        return (0, int(c)) if str(c).isdigit() else (1, str(c))
    items = []
    for lab, st in zip(order, sets):
        for l in loci[st["dataset"]]:
            items.append({"key": lab, "set": lab, "dataset": st["dataset"], "chr": l["chr"], "s": l["s"], "e": l["e"], "pos": l["pos"],
                          "gene": l["gene"], "lead": l["lead"], "rsid": l.get("rsid", ""), "p": l["p"], "status": l.get("status", "")})
    items.sort(key=lambda it: (ck(it["chr"]), it["s"], it["e"]))
    # sweep per chromosome: an entry joins the current group if it starts within `window` of the group's end (intervals sorted by start)
    groups, cur = [], None
    for n, it in enumerate(items):
        if cur and cur["chr"] == it["chr"] and it["s"] - w <= cur["e"]:
            cur["e"] = max(cur["e"], it["e"])
            cur["members"].append(n)
        else:
            cur = {"chr": it["chr"], "s": it["s"], "e": it["e"], "members": [n]}
            groups.append(cur)
    counts = {"&".join(order[i] for i in range(len(order)) if m & (1 << i)): 0 for m in range(1, 1 << len(order))}
    for gi, g in enumerate(groups):
        ms = [items[n] for n in g["members"]]
        key = "&".join(lab for lab in order if any(m["set"] == lab for m in ms))
        best = min(ms, key=lambda m: m["p"])
        g.update(key=key, keys=key.split("&"), gene=best["gene"], p=best["p"], rsid=best["rsid"], lead=best["lead"],
                 status="novel" if all(m["status"] == "novel" for m in ms) else ("known" if any(m["status"] == "known" for m in ms) else ""),
                 entries=[{"set": m["set"], "dataset": m["dataset"], "gene": m["gene"], "lead": m["lead"], "rsid": m["rsid"], "p": m["p"],
                           "s": m["s"], "e": m["e"], "status": m["status"]} for m in ms], new=False, unique=False)
        counts[key] += 1
        for m in ms:
            m["group"], m["key"] = gi, key
            m["in_sets"] = g["keys"]
            m["new"] = m["unique"] = False
    # categories (e.g. the metas): every shared locus lists the categories with a locus intersecting it; category loci that touch no
    # shared locus become extra loci outside the circles ("only in categories"), grouped the same way
    cats = [c if isinstance(c, dict) else {"dataset": c} for c in spec.get("categories") or []]
    for c in cats:
        if c["dataset"] not in loci:
            raise ValueError(f"venn {spec.get('id')}: category {c['dataset']!r} is not a dataset of the config (or its loci are missing)")
        c["label"] = c.get("label") or labels.get(c["dataset"], c["dataset"])
    for g in groups:
        g["cats"] = [c["label"] for c in cats if _overlaps(g, loci[c["dataset"]], w)]
    extra, cat_counts = [], {}
    for c in cats:
        cat_counts[c["label"]] = sum(1 for g in groups if c["label"] in g["cats"])
        for l in loci[c["dataset"]]:
            if not _overlaps(l, groups, w):
                extra.append({"set": c["label"], "dataset": c["dataset"], "chr": l["chr"], "s": l["s"], "e": l["e"], "pos": l["pos"],
                              "gene": l["gene"], "lead": l["lead"], "rsid": l.get("rsid", ""), "p": l["p"], "status": l.get("status", ""),
                              "category": True})
    extra.sort(key=lambda it: (ck(it["chr"]), it["s"], it["e"]))
    cur = None
    for it in extra:
        if cur and cur["chr"] == it["chr"] and it["s"] - w <= cur["e"]:
            cur["e"] = max(cur["e"], it["e"])
            cur["ms"].append(it)
        else:
            cur = {"chr": it["chr"], "s": it["s"], "e": it["e"], "ms": [it]}
            groups.append(cur)
    for g in groups:
        if "ms" in g:
            ms = g.pop("ms")
            best = min(ms, key=lambda m: m["p"])
            g.update(key="", keys=[], cats=list(dict.fromkeys(m["set"] for m in ms)), gene=best["gene"], p=best["p"], rsid=best["rsid"],
                     lead=best["lead"], members=[], new=True, unique=False,
                     status="novel" if all(m["status"] == "novel" for m in ms) else ("known" if any(m["status"] == "known" for m in ms) else ""),
                     entries=[{k: m[k] for k in ("set", "dataset", "gene", "lead", "rsid", "p", "s", "e", "status", "category")} for m in ms])
    groups.sort(key=lambda g: (ck(g["chr"]), g["s"]))
    for gi, g in enumerate(groups):
        for n in g["members"]:
            items[n]["group"] = gi
        g["id"] = gi + 1
    only_cats = sum(1 for g in groups if not g["keys"])
    for it in extra:
        it.update(key="", in_sets=[], new=True, unique=False,
                  group=next(i for i, g in enumerate(groups) if not g["keys"] and g["chr"] == it["chr"] and g["s"] <= it["s"] <= g["e"]))
    items += extra
    sl = [g for g in groups if g["keys"]]
    gaps = [(b["s"] - a["e"], a["gene"], b["gene"], a["chr"]) for a, b in pairwise(sl) if a["chr"] == b["chr"]]
    spacing = {"min_gap": min((g[0] for g in gaps), default=None), "closer_than_window": []}
    totals = {lab: len(loci[st["dataset"]]) for lab, st in zip(order, sets)}
    # more than max_venn (5) analyses (sets + categories): a matrix of shared loci instead of a Venn
    matrix = None
    if len(sets) + len(cats) > int(spec.get("max_venn", 5)):
        names = order + [c["label"] for c in cats]
        mem = [set(g["keys"]) | set(g["cats"]) for g in groups]
        for g, m in zip(groups, mem):
            g["mk"] = "&".join(a for a in names if a in m)
        matrix = {"labels": names, "datasets": [st["dataset"] for st in sets] + [c["dataset"] for c in cats],
                  "n": [[sum(1 for m in mem if x in m and y in m) for y in names] for x in names]}
    alt = {}   # (removed: the fourth-circle views; more than max_venn analyses get the matrix instead)
    return {"id": _safe_id(spec.get("id") or "venn"), "mode": "overlap", "n_unique": len(groups) - only_cats, "groups": groups, "alt": alt,
            "matrix": matrix,
            "categories": [{"label": c["label"], "dataset": c["dataset"], "n": len(loci[c["dataset"]]), "shared": cat_counts[c["label"]]}
                           for c in cats], "only_categories": only_cats,
            "all_source": "shared loci: regions that intersect" + (f" or lie within {w:,} bp" if w else ""), "spacing": spacing,
            "unique": {}, "title": spec.get("title") or spec.get("id") or "Venn", "description": spec.get("description", ""), "window": w,
            "sets": [{"label": lab, "dataset": st["dataset"], "title": labels.get(st["dataset"], st["dataset"]), "n": totals[lab]}
                     for lab, st in zip(order, sets)],
            "regions": {k: k for k in counts}, "also": [], "labels": labels, "counts": counts, "new": {}, "totals": totals, "items": items}


def _ann_of(defs: dict) -> dict:
    """Config `annotations:` with `assign: {value: [dataset ids]}` -> {key: {dataset id: [values]}}, plus each key's label and value order."""
    out = {}
    for k, d in (defs or {}).items():
        d = d if isinstance(d, dict) else {"label": d}
        m = {}
        for val, members in (d.get("assign") or {}).items():
            for i in members or []:
                m.setdefault(str(i), []).append(str(val))
        out[str(k)] = {"label": d.get("label") or str(k), "order": [str(x) for x in d.get("order") or []], "of": m,
                       "colors": {str(a): b for a, b in (d.get("colors") or {}).items()}}
    return out


def _pair_counts(a: list[dict], b: list[dict], w: int) -> tuple[int, int, int]:
    """Loci of two analyses merged into shared loci (regions that intersect, or lie within `w`; chained within the pair only): the number
    found by both, by `a` only and by `b` only. The page (matrix.html) lists the same groups with the same sweep."""
    def ck(c):
        return (0, int(c)) if str(c).isdigit() else (1, str(c))
    its = sorted([(l["chr"], l["s"], l["e"], 0) for l in a] + [(l["chr"], l["s"], l["e"], 1) for l in b], key=lambda t: (ck(t[0]), t[1], t[2]))
    both = only_a = only_b = 0
    cur = None
    for c, s0, e0, side in its + [(None, 0, 0, -1)]:
        if cur and c == cur[0] and s0 - w <= cur[1]:
            cur[1] = max(cur[1], e0)
            cur[2].add(side)
            continue
        if cur:
            if cur[2] == {0, 1}:
                both += 1
            elif cur[2] == {0}:
                only_a += 1
            else:
                only_b += 1
        cur = [c, e0, {side}] if side >= 0 else None
    return both, only_a, only_b


def compute_matrix_venn(spec: dict, loci: dict, labels: dict, annotations: dict, ids: list) -> dict:
    """All analyses against all (`mode: matrix`): for every pair, the loci of the two are merged (regions that intersect, or within `window`,
    default 0) and counted as shared, row only and column only. `sets: all` (default) = every plot with loci, else a list of dataset ids or
    {dataset, label}. `color_by` (default `analysis`) colours the labels by that annotation; `tag_by` (default `panel`) adds its values as
    tags; `order_by` (default [color_by, tag_by]) orders the rows by those annotations' value order, then config order."""
    w = int(spec.get("window", 0))
    S = spec.get("sets") or "all"
    if S == "all":
        sets = [{"dataset": i} for i in ids if loci.get(i)]
    else:
        sets = [st if isinstance(st, dict) else {"dataset": st} for st in S]
        for st in sets:
            if st["dataset"] not in loci:
                raise ValueError(f"venn {spec.get('id')}: set {st['dataset']!r} is not a dataset of the config (or its loci are missing)")
    A = _ann_of(annotations)
    cb, tb = spec.get("color_by", "analysis"), spec.get("tag_by", "panel")
    ob = spec.get("order_by") or [x for x in (cb, tb) if x]

    def vals(key, d):
        return (A.get(key) or {}).get("of", {}).get(d, [])

    def rank(key, d):
        o = (A.get(key) or {}).get("order", [])
        v = vals(key, d)
        return min((o.index(x) if x in o else len(o) for x in v), default=len(o) + 1)
    pos = {i: n for n, i in enumerate(ids)}
    sets.sort(key=lambda st: tuple(rank(k, st["dataset"]) for k in ob) + (pos.get(st["dataset"], 1e9),))
    for st in sets:
        st["label"] = st.get("label") or labels.get(st["dataset"], st["dataset"])
        st["n"] = len(loci[st["dataset"]])
        st["color"] = (vals(cb, st["dataset"]) or [""])[0]
        st["tags"] = vals(tb, st["dataset"])
    k = len(sets)
    shared = [[0] * k for _ in range(k)]
    uniq = [[0] * k for _ in range(k)]
    for i in range(k):
        shared[i][i] = sets[i]["n"]
        for j in range(i + 1, k):
            b, oa, ob_ = _pair_counts(loci[sets[i]["dataset"]], loci[sets[j]["dataset"]], w)
            shared[i][j] = shared[j][i] = b
            uniq[i][j], uniq[j][i] = oa, ob_
    items = [{"set": n, "dataset": st["dataset"], "chr": l["chr"], "s": l["s"], "e": l["e"], "pos": l["pos"], "gene": l["gene"],
              "lead": l["lead"], "rsid": l.get("rsid", ""), "p": l["p"], "status": l.get("status", "")}
             for n, st in enumerate(sets) for l in loci[st["dataset"]]]
    pal = ["#2a78d6", "#d9690a", "#1baf7a", "#b04fb5", "#e34948", "#6250d6", "#008300", "#e87ba4"]
    cdef = A.get(cb) or {}
    cv = list(dict.fromkeys(cdef.get("order", []) + [st["color"] for st in sets if st["color"]]))
    colors = {x: cdef.get("colors", {}).get(x) or pal[n % len(pal)] for n, x in enumerate(cv)}
    return {"id": _safe_id(spec.get("id") or "matrix"), "mode": "matrix", "title": spec.get("title") or spec.get("id") or "All vs all",
            "description": spec.get("description", ""), "window": w, "sets": sets, "shared": shared, "uniq": uniq, "items": items,
            "labels": labels, "color_by": {"key": cb, "label": cdef.get("label", cb), "colors": colors},
            "tag_by": {"key": tb, "label": (A.get(tb) or {}).get("label", tb), "order": (A.get(tb) or {}).get("order", [])},
            "regions": {}, "counts": {}, "n_unique": len(items),
            "all_source": "pairwise: loci of the two analyses whose regions intersect" + (f" or lie within {w:,} bp" if w else "")}


def write_venn(site: Path, v: dict, spec: dict | None = None) -> Path:
    """<site>/venns/<id>/: venn.html (the page), data/venn.js (everything the page needs), data/venn.json (summary + the definition, read by
    the main page), data/loci.tsv (every locus of every region)."""
    out = Path(site) / "venns" / v["id"]
    data = out / "data"
    data.mkdir(parents=True, exist_ok=True)
    v = {**v, "date": date.today().isoformat()}
    _js(data / "venn.js", f"venn:{v['id']}", v)
    summary = {k: v.get(k) for k in ("id", "mode", "title", "description", "window", "sets", "regions", "counts", "new", "unique", "date",
                                     "pending", "all_source", "spacing", "totals", "categories", "only_categories")}
    summary["n_loci"] = v.get("n_unique", len(v["items"]))   # unique loci (one locus found by several analyses counts once)
    summary["n_entries"] = len(v["items"])
    summary["definition"] = {k: val for k, val in (spec or {}).items()}
    (data / "venn.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
    if v.get("mode") == "matrix":
        L = v["sets"]
        rows = []
        for i, a in enumerate(L):
            for j, b in enumerate(L):
                if i != j:
                    rows.append({"row": a["label"], "column": b["label"], "row_dataset": a["dataset"], "column_dataset": b["dataset"],
                                 "shared": v["shared"][i][j], "row_unique": v["uniq"][i][j], "column_unique": v["uniq"][j][i],
                                 "row_loci": a["n"], "column_loci": b["n"]})
        pd.DataFrame(rows).to_csv(data / "matrix.tsv", sep="\t", index=False)
        pd.DataFrame([{"analysis": v["labels"].get(it["dataset"], it["dataset"]), "dataset": it["dataset"], "gene": it["gene"], "chr": it["chr"],
                       "start": it["s"], "end": it["e"], "lead": it["lead"], "rsid": it["rsid"], "p": it["p"], "status": it["status"]}
                      for it in v["items"]]).to_csv(data / "loci.tsv", sep="\t", index=False)
        (out / "venn.html").write_text(resources.files("manhatty").joinpath("matrix.html").read_text(encoding="utf-8"), encoding="utf-8")
        return out / "venn.html"
    if v.get("mode") == "overlap":
        cl = {i: g.get("cats", []) for i, g in enumerate(v["groups"])}
        pd.DataFrame([{"shared_locus": it["group"] + 1, "region": it["key"].replace("&", " & ") or "only in categories", "set": it["set"],
                       "categories_with_this_locus": ", ".join(cl.get(it["group"], [])),
                       "analysis": v["labels"].get(it["dataset"], it["dataset"]), "dataset": it["dataset"], "gene": it["gene"], "chr": it["chr"],
                       "start": it["s"], "end": it["e"], "lead": it["lead"], "rsid": it["rsid"], "p": it["p"], "status": it["status"]}
                      for it in v["items"]]).to_csv(data / "loci.tsv", sep="\t", index=False)
        (out / "venn.html").write_text(resources.files("manhatty").joinpath("venn.html").read_text(encoding="utf-8"), encoding="utf-8")
        return out / "venn.html"
    pd.DataFrame([{"region": it["key"].replace("&", " & "), "analysis": v["labels"].get(it["dataset"], it["dataset"]), "dataset": it["dataset"],
                   "gene": it["gene"], "chr": it["chr"], "start": it["s"], "end": it["e"], "lead": it["lead"], "rsid": it["rsid"], "p": it["p"],
                   "status": it["status"], "also_a_locus_in": ", ".join(it["in_sets"]), "new_by_combining": it["new"],
                   "unique_to_its_analysis": it.get("unique", False), "all_locus": it.get("group", -1) + 1} for it in v["items"]]
                 ).to_csv(data / "loci.tsv", sep="	", index=False)
    (out / "venn.html").write_text(resources.files("manhatty").joinpath("venn.html").read_text(encoding="utf-8"), encoding="utf-8")
    return out / "venn.html"


def mirror_targets(site: str | Path) -> list:
    f = Path(site) / "catalog.json"
    return json.loads(f.read_text(encoding="utf-8")).get("mirror", []) if f.exists() else []


def mirror_site(site: str | Path, dests: list | None = None) -> None:
    """Copy the site to each mirror folder (e.g. a shared Dropbox folder): new or changed files only (size or time). Files that exist only
    in the mirror are left alone. Never copied: caches (`_cache` folders) and the notes (shared/notes/), which live in the copy people use
    with `manhatty serve` and must not be overwritten by a build."""
    import shutil
    site = Path(site)
    for d in dests if dests is not None else mirror_targets(site):
        dest = Path(d)
        n = 0
        for f in site.rglob("*"):
            rel = f.relative_to(site).parts
            if not f.is_file() or "_cache" in rel or rel[:2] == ("shared", "notes"):
                continue
            t = dest / f.relative_to(site)
            st = f.stat()
            if t.exists() and t.stat().st_size == st.st_size and t.stat().st_mtime >= st.st_mtime - 1:
                continue
            t.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, t)
            n += 1
        print(f"mirror {dest}: {n} files updated", flush=True)

