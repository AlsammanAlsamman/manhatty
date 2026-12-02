"""Synthetic GWAS: build a page, check thinning keeps every significant and every near-locus variant, column detection and the CLI."""
import gzip
import json
import re

import numpy as np
import pandas as pd
import pytest

from manhatty import build
from manhatty.build import read_sumstats
from manhatty.cli import main


@pytest.fixture
def gwas(tmp_path):
    rng = np.random.default_rng(0)
    rows = []
    for c in ("1", "2", "X"):
        pos = np.sort(rng.integers(1, 50_000_000, 20_000))
        p = rng.uniform(size=pos.size)
        if c == "1":
            hit = (pos > 10_000_000) & (pos < 10_200_000)
            p[hit] = 10 ** -rng.uniform(5, 30, hit.sum())
        rows.append(pd.DataFrame({"CHR": "chr" + c, "BP": pos, "P": p, "SNP": [f"rs{c}{i}" for i in range(pos.size)]}))
    f = tmp_path / "g.tsv.gz"
    with gzip.open(f, "wt") as fh:
        pd.concat(rows).to_csv(fh, sep="\t", index=False)
    loci = tmp_path / "loci.tsv"
    pd.DataFrame([{"chr": 1, "start": 10_000_000, "end": 10_200_000, "lead_pos": 10_100_000, "lead_snp": "rs1x", "p": 1e-30, "gene": "GENE1",
                   "status": "novel", "OR": 1.3}]).to_csv(loci, sep="\t", index=False)
    genes = tmp_path / "genes.tsv"
    pd.DataFrame([{"chr": "1", "start": 10_050_000, "end": 10_090_000, "strand": "+", "name": "GENE1"}]).to_csv(genes, sep="\t", index=False)
    return f, loci, genes


def data_of(html):
    s = html.read_text(encoding="utf-8")
    return json.loads(re.search(r"const D=(\{.*?\});\n", s, re.DOTALL).group(1))


def test_build_keeps_signal(gwas, tmp_path):
    f, loci, genes = gwas
    out = build({"title": "T", "datasets": [{"sumstats": str(f), "loci": str(loci), "info_columns": ["OR"], "table_columns": ["OR"]}],
                 "genes": {"file": str(genes)}}, tmp_path / "m.html")
    D = data_of(out)
    assert D["title"] == "T" and set(D["datasets"][0]["pts"]) == {"1", "2", "X"}
    d = read_sumstats(f)
    must = d[(d.p < 5e-3) | ((d.chr == "1") & d.pos.between(9_500_000, 10_700_000) & (d.p < 0.1))]
    kept = sum(len(v["pos"]) for v in D["datasets"][0]["pts"].values())
    assert kept >= len(must) and kept < len(d) / 5
    L = D["datasets"][0]["loci"][0]
    assert L["gene"] == "GENE1" and L["status"] == "novel" and L["info"]["OR"] == 1.3 and D["genes"]["1"][0][3] == "GENE1"


def test_cli_and_bad_column(gwas, tmp_path, capsys):
    f, loci, _ = gwas
    assert main(["single", "--sumstats", str(f), "--loci", str(loci), "-o", str(tmp_path / "c.html")]) == 0
    assert "written" in capsys.readouterr().out
    with pytest.raises(ValueError):
        build({"datasets": [{"sumstats": str(f), "columns": {"p": "nope"}}]}, tmp_path / "x.html")


def test_marker_ids(tmp_path):
    f = tmp_path / "metal.tsv"
    pd.DataFrame({"MARKER": ["1:100:A:G", "chr2:200:C:T", "X:300:A:C"], "P": [1e-9, 0.5, 0.01]}).to_csv(f, sep="\t", index=False)
    d = read_sumstats(f)
    assert d.chr.tolist() == ["1", "2", "X"] and d.pos.tolist() == [100, 200, 300] and d["id"].tolist() == ["A:G", "C:T", "A:C"]
    g = tmp_path / "bad.tsv"
    pd.DataFrame({"rsid": ["rs1"], "P": [0.1]}).to_csv(g, sep="\t", index=False)
    with pytest.raises(ValueError):
        read_sumstats(g)


def test_smooth_thinning_has_no_density_jump():
    from manhatty.build import smooth_keep
    rng = np.random.default_rng(5)
    p = rng.uniform(size=2_000_000)
    k = smooth_keep(p, 5e-3, 100, rng)
    m = -np.log10(p[k])
    below = ((m > 2.0) & (m <= 2.3)).sum() / 0.3      # kept per unit of -log10 P just below the threshold
    above = ((m > 2.3) & (m <= 2.6)).sum() / 0.3      # ... and just above
    assert 0.6 < above / below < 1.2                  # a hard cut gives about 100x here
    assert k[p < 5e-3].all() and 0.005 < k.mean() < 0.05
