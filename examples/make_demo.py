"""Synthetic demo: two datasets, five loci (known / novel / flagged), a small gene table.
  python examples/make_demo.py && manhatty build examples/demo_config.yaml -o examples/demo.html
"""
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent
rng = np.random.default_rng(7)
LOCI = [("2", 60_100_000, "GENEA", "known", 40), ("6", 32_500_000, "GENEB", "known", 60), ("7", 128_600_000, "GENEC", "known", 25),
        ("11", 60_230_000, "GENED", "novel", 10), ("17", 72_700_000, "GENEE", "novel", 8.5)]
SIZES = {str(c): int(2.5e8 - c * 9e6) for c in range(1, 23)}
for key, scale in (("meta", 1.0), ("part", 0.45)):
    rows = []
    for c, n in SIZES.items():
        pos = np.sort(rng.choice(n, 60_000, replace=False))
        p = rng.uniform(size=pos.size)
        for lc, lp, _, _, mlp in LOCI:
            if lc == c:
                d = np.abs(pos - lp)
                m = d < 150_000
                p[m] = np.minimum(p[m], 10 ** -(mlp * scale * np.exp(-d[m] / 40_000) * rng.uniform(0.6, 1, m.sum())))
        rows.append(pd.DataFrame({"CHR": c, "BP": pos, "P": p}))
    pd.concat(rows).to_csv(D / f"demo_{key}.tsv.gz", sep="\t", index=False)
pd.DataFrame([{"chr": c, "start": p - 120_000, "end": p + 120_000, "lead_pos": p, "lead_snp": f"{c}:{p}", "p": 10 ** -m, "gene": g, "status": s,
               "OR": round(1 + m / 100, 2), "flag": "new in this study" if s == "novel" else ""} for c, p, g, s, m in LOCI]).to_csv(
    D / "demo_loci.tsv", sep="\t", index=False)
pd.DataFrame([{"chr": c, "start": p - 30_000, "end": p + 20_000, "strand": "+", "name": g} for c, p, g, _, _ in LOCI] +
             [{"chr": c, "start": p + 60_000, "end": p + 110_000, "strand": "-", "name": g + "2"} for c, p, g, _, _ in LOCI]).to_csv(
    D / "demo_genes.tsv", sep="\t", index=False)
(D / "demo_config.yaml").write_text("""title: "manhatty demo (synthetic data)"
build: GRCh37
genes: {file: demo_genes.tsv, label: "Demo genes"}
datasets:
  - {key: meta, label: "Meta-analysis", sumstats: demo_meta.tsv.gz, loci: demo_loci.tsv, info_columns: [OR], table_columns: [OR],
     flag_label: "New", stats: [[25000, cases], [400000, controls]]}
  - {key: part, label: "One ancestry", sumstats: demo_part.tsv.gz}
""", encoding="utf-8")
print("demo files written in", D)

# site demo: known-loci catalogue (GENEA-C published), LD of each lead in two populations, two datasets
pd.DataFrame([{"chr": c, "start": p - 50_000, "end": p + 50_000, "source": "Demo catalogue"} for c, p, _, s, _ in LOCI if s == "known"]).to_csv(
    D / "demo_known.tsv", sep="\t", index=False)
meta = pd.read_csv(D / "demo_meta.tsv.gz", sep="\t", dtype={"CHR": str})
ld = []
for c, p, _, _, _ in LOCI:
    near = meta[(meta.CHR == c) & ((meta.BP - p).abs() < 300_000)]
    for pop, scale in (("EUR", 60_000), ("EAS", 25_000)):
        r2 = np.clip(np.exp(-(near.BP - p).abs() / scale) * rng.uniform(0.6, 1.0, len(near)), 0, 1)
        ld.append(pd.DataFrame({"lead": f"{c}:{p}", "pop": pop, "chr": c, "pos": near.BP.values, "r2": np.round(r2, 3)}))
pd.concat(ld).to_csv(D / "demo_ld.tsv", sep="\t", index=False)
pd.DataFrame([{"chr": c, "start": p + d, "end": p + d + 4_000, "name": f"cs_{g}_{i}"} for c, p, g, _, _ in LOCI for i, d in enumerate((-40_000, -5_000, 12_000))]
             ).to_csv(D / "demo_credible.tsv", sep="	", index=False)
pd.DataFrame([{"chr": c, "start": p + d, "end": p + d + 1_500, "name": "ATAC peak"} for c, p, _, _, _ in LOCI for d in range(-200_000, 200_000, 37_000)]
             ).to_csv(D / "demo_atac.tsv", sep="	", index=False)
(D / "demo_site.yaml").write_text("""site: demo_site
title: "manhatty demo site (synthetic data)"
build: hg19
tracks:
  - {name: "ATAC peaks", file: demo_atac.tsv, color: "#7b8693"}
datasets:
  - {id: meta, label: "Meta-analysis (synthetic)", description: "two populations, five loci", sumstats: demo_meta.tsv.gz, loci: demo_loci.tsv,
     known: demo_known.tsv, ld: demo_ld.tsv, info_columns: [OR], table_columns: [OR], flag_label: "New",
     stats: [[25000, cases], [400000, controls]], tags: [demo],
     tracks: [{name: "Credible set", file: demo_credible.tsv, color: "#7b4fb3"}]}
  - {id: part, label: "One ancestry (synthetic)", sumstats: demo_part.tsv.gz, tags: [demo]}
""", encoding="utf-8")
print("site demo files written")
