"""Built-in reference data per genome build (bundled in manhatty/resources/<build>/; see SOURCES.txt there).

hg19 (= GRCh37, b37): cytobands (karyotype ideogram, chromosome lengths) and GENCODE protein-coding genes.
"""
from __future__ import annotations

from importlib import resources

import pandas as pd

ALIASES = {"hg19": "hg19", "grch37": "hg19", "b37": "hg19", "hs37d5": "hg19", "37": "hg19"}
LABELS = {"hg19": "hg19 / GRCh37"}


def key(build: str | None) -> str | None:
    """Canonical name of a build with bundled data (None if there is none)."""
    return ALIASES.get(str(build or "").strip().lower())


def _file(build: str, name: str):
    k = key(build)
    if not k:
        return None
    f = resources.files("manhatty").joinpath("resources", k, name)
    return f if f.is_file() else None


def cytobands(build: str) -> dict | None:
    """{chr: [[start, end, band, stain], ...]} or None."""
    f = _file(build, "cytoband.tsv")
    if f is None:
        return None
    with f.open("r", encoding="utf-8") as fh:
        t = pd.read_csv(fh, sep="\t", dtype={"chr": str})
    return {c: g[["start", "end", "band", "stain"]].values.tolist() for c, g in t.groupby("chr", sort=False)}


def chrom_lengths(build: str) -> dict:
    cb = cytobands(build) or {}
    return {c: int(max(b[1] for b in v)) for c, v in cb.items()}


def genes(build: str) -> dict | None:
    """{chr: [[start, end, strand, name], ...]} or None."""
    f = _file(build, "genes.tsv.gz")
    if f is None:
        return None
    with f.open("rb") as fh:
        t = pd.read_csv(fh, sep="\t", compression="gzip", dtype={"chr": str})
    return {c: [[int(r.start), int(r.end), str(r.strand), str(r.name)] for r in g.itertuples()] for c, g in t.groupby("chr")}


def read_track(spec: dict) -> dict:
    """A region track: {name, file[, color, columns]} with chr, start, end[, label, color] -> {name, color, items: {chr: [[s, e, label, color]]}}."""
    from manhatty.build import _chr, head_sep
    t = pd.read_csv(spec["file"], sep=head_sep(spec["file"]), dtype=str, comment=None)
    low = {c.lower().lstrip("#"): c for c in t.columns}
    m = spec.get("columns") or {}
    col = lambda k, alts: m.get(k) or next((low[a] for a in alts if a in low), None)
    c_chr, c_s, c_e = col("chr", ["chr", "chrom", "chromosome"]), col("start", ["start", "chromstart", "pos"]), col("end", ["end", "chromend"])
    c_l, c_c = col("label", ["label", "name", "gene", "id"]), col("color", ["color", "colour", "itemrgb"])
    if not (c_chr and c_s):
        raise ValueError(f"track {spec.get('name')}: needs chr and start columns (has {list(t.columns)})")
    t["_c"] = _chr(t[c_chr])
    t["_s"] = pd.to_numeric(t[c_s], errors="coerce")
    t["_e"] = pd.to_numeric(t[c_e], errors="coerce") if c_e else t["_s"]
    t = t.dropna(subset=["_s", "_e"])
    items = {}
    for c, g in t.groupby("_c"):
        items[c] = [[int(r["_s"]), int(r["_e"]), str(r[c_l]) if c_l and pd.notna(r[c_l]) else "", str(r[c_c]) if c_c and pd.notna(r[c_c]) else ""]
                    for _, r in g.iterrows()]
    return {"name": spec.get("name") or str(spec["file"]).rsplit("/", 1)[-1], "color": spec.get("color", ""), "items": items}


_TX: dict = {}
FUNC_ORDER = ["splicing", "exonic (coding)", "5'UTR", "3'UTR", "ncRNA exonic", "intronic", "ncRNA intronic", "upstream", "downstream",
              "intergenic"]


def _transcripts(build: str):
    b = key(build)
    if b not in _TX:
        f = _file(build, "refgene.tsv.gz")
        if f is None:
            _TX[b] = None
        else:
            with resources.as_file(f) as p:
                d = pd.read_csv(p, sep="\t", dtype={"chr": str})
            _TX[b] = {c: g.sort_values("start").reset_index(drop=True) for c, g in d.groupby("chr")}
    return _TX[b]


def variant_function(build: str, chrom: str, pos: int, flank: int = 1000, splice: int = 2) -> dict | None:
    """Function of a variant (1-based position) from RefSeq transcripts (UCSC refGene), in the ANNOVAR style: the most severe class over
    all transcripts, in the order splicing (within `splice` bp of an exon-intron junction) > exonic (coding) > 5'/3' UTR > ncRNA exonic >
    intronic > ncRNA intronic > upstream / downstream (within `flank` bp) > intergenic (with the nearest genes on each side).
    Coding consequences (missense, synonymous) are not called: that needs the reference sequence."""
    tx = _transcripts(build)
    if tx is None:
        return None
    g = tx.get(str(chrom))
    if g is None:
        return {"func": "intergenic", "genes": []}
    z = pos - 1   # UCSC coordinates are 0-based, half-open
    near = g[(g.start - flank <= z) & (g.end + flank > z)]
    hits = {}
    for r in near.itertuples(index=False):
        es = [int(x) for x in str(r.exon_s).split(",")]
        ee = [int(x) for x in str(r.exon_e).split(",")]
        coding = int(r.cds_s) < int(r.cds_e)
        if r.start <= z < r.end:
            inex = next((i for i, (a, b) in enumerate(zip(es, ee)) if a <= z < b), None)
            junction = any(abs(z - b) < splice or abs(z - (a - 1)) < splice for a, b in zip(es[1:], ee[:-1]))   # intron sides of a junction
            if junction and inex is None:
                f = "splicing"
            elif inex is not None:
                if not coding:
                    f = "ncRNA exonic"
                elif int(r.cds_s) <= z < int(r.cds_e):
                    f = "exonic (coding)"
                else:
                    f = "5'UTR" if (z < int(r.cds_s)) == (r.strand == "+") else "3'UTR"
            else:
                f = "intronic" if coding else "ncRNA intronic"
        else:
            f = "upstream" if (z < r.start) == (r.strand == "+") else "downstream"
        hits.setdefault(f, set()).add(r.name)
    if hits:
        best = min(hits, key=FUNC_ORDER.index)
        return {"func": best, "genes": sorted(hits[best])}
    left = g[g.end <= z]
    right = g[g.start > z]
    ln = left.loc[left.end.idxmax()] if len(left) else None
    rn = right.loc[right.start.idxmin()] if len(right) else None
    gs = [x for x in (None if ln is None else f"{ln['name']} ({(z - int(ln.end)) / 1e3:.0f} kb)",
                      None if rn is None else f"{rn['name']} ({(int(rn.start) - z) / 1e3:.0f} kb)") if x]
    return {"func": "intergenic", "genes": gs}
