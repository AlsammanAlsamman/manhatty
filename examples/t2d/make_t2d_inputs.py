"""Inputs for the type 2 diabetes showcase (the screenshots in the README) from public T2D GWAS.

Four public GWAS of type 2 diabetes, all GRCh37 (European ancestry):
  xue2018      Xue et al. 2018, Nat Commun (GWAS Catalog GCST006867)
  diamante2022 DIAMANTE, Mahajan et al. 2022, Nat Genet (European meta-analysis)
  finngen_r12  FinnGen release 12, T2D endpoint (lifted to GRCh37)
  scott2017    Scott et al. 2017, Diabetes (DIAGRAM; GCST004773)

The original summary statistics belong to their consortia and are not redistributed. This script rebuilds the inputs from
two processed sources of the LYNXgwas article:
  --zcache  folder with <project>.npz: z = beta / SE of every HapMap3 SNP (key = chr * 1e9 + pos), from the original files
  --zip     lynxgwas-example-data-v4.zip: per locus, every GWAS SNP (P, rsID) and r2 with the lead in 1000 Genomes EUR
P outside the loci comes from z (two-sided normal); inside the loci the original P and rsIDs are used.

  python examples/t2d/make_t2d_inputs.py --zcache <.../overlap_cache> --zip <.../lynxgwas-example-data-v4.zip> -o <out dir>
then: manhatty build <out dir>/t2d.yaml
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import math
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

DATASETS = {  # manhatty id: (LYNXgwas project, label, cases, controls, description)
    "xue2018": ("t2d-demo", "Xue 2018", 62892, 596424, "Xue et al. 2018, Nat Commun · GWAS Catalog GCST006867 · European"),
    "diamante2022": ("t2d-src-diamante2022", "DIAMANTE 2022", 80154, 853816, "Mahajan et al. 2022, Nat Genet · DIAMANTE European meta-analysis"),
    "finngen_r12": ("t2d-src-finngen-r12", "FinnGen R12", 82878, 403489, "FinnGen release 12, T2D endpoint · lifted to GRCh37"),
    "scott2017": ("t2d-src-scott2017", "Scott 2017", 26676, 132532, "Scott et al. 2017, Diabetes · DIAGRAM · GWAS Catalog GCST004773"),
}


def p_from_z(z: np.ndarray) -> np.ndarray:
    """Two-sided P of a standard normal z (erfc keeps precision far into the tail)."""
    erfc = np.frompyfunc(math.erfc, 1, 1)
    return erfc(np.abs(z) / math.sqrt(2)).astype(float)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--zcache", required=True)
    ap.add_argument("--zip", required=True)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    zf = zipfile.ZipFile(a.zip)
    names = set(zf.namelist())
    for did, (proj, label, *_rest) in DATASETS.items():
        z = np.load(Path(a.zcache) / f"{proj}.npz")
        bg = pd.DataFrame({"chr": (z["key"] // 1_000_000_000).astype(str), "pos": z["key"] % 1_000_000_000, "p": p_from_z(z["z"]), "id": ""})
        det = pd.read_csv(io.BytesIO(zf.read(f"projects/{proj}/loci_detail.tsv")), sep="\t")
        loci, ld, snps = [], [], []
        for r in det.itertuples():
            f = f"projects/{proj}/data/locus_{r.genomic_locus}.json"
            if f not in names:
                continue
            L = json.loads(zf.read(f))
            top = L["top_snp"]
            genes = [g for g in L.get("nearest_genes") or [] if g]
            loci.append({"chr": str(r.meta_chr), "start": int(r.meta_start), "end": int(r.meta_end), "lead_pos": int(top["pos"]),
                         "lead_snp": top["id"], "p": float(top["pvalue"]), "gene": genes[0] if genes else f"chr{r.meta_chr}:{top['pos']}",
                         "nearest_genes": ", ".join(genes[:3]), "n_snps": int(r.n_snps)})
            for s in L["gwas_snps"]:
                snps.append((str(s["chr"]), int(s["pos"]), float(s["pvalue"]), s["id"] if str(s["id"]).startswith("rs") else ""))
                if s.get("r2_with_index") is not None:
                    ld.append((f"{r.meta_chr}:{top['pos']}", "EUR", str(s["chr"]), int(s["pos"]), s["id"], round(float(s["r2_with_index"]), 4)))
        lc = pd.DataFrame(snps, columns=["chr", "pos", "p", "id"]).drop_duplicates(["chr", "pos"])
        lc = lc[(lc.p > 0) & (lc.p <= 1)]
        bg = bg[~(bg.chr + ":" + bg.pos.astype(str)).isin(set(lc.chr + ":" + lc.pos.astype(str)))]
        ss = pd.concat([bg, lc], ignore_index=True)
        ss["p"] = ss.p.clip(lower=1e-300)
        ss["chr_n"] = pd.to_numeric(ss.chr.replace({"X": "23", "Y": "24", "MT": "25"}), errors="coerce")
        ss = ss.sort_values(["chr_n", "pos"]).drop(columns="chr_n")
        with gzip.open(out / f"{did}.tsv.gz", "wt", newline="") as fh:
            ss.to_csv(fh, sep="\t", index=False, float_format="%.4g")
        lt = pd.DataFrame(loci)
        if did == "scott2017":
            lt["status"] = "known"
        lt.to_csv(out / f"{did}_loci.tsv", sep="\t", index=False)
        pd.DataFrame(ld, columns=["lead", "pop", "chr", "pos", "snp", "r2"]).to_csv(out / f"{did}_ld.tsv", sep="\t", index=False)
        print(f"{did}: {len(ss):,} variants ({len(lc):,} from the loci), {len(lt)} loci, {len(ld):,} LD pairs", flush=True)
    # catalogue of earlier loci (known / novel): the loci of Scott 2017 (DIAGRAM)
    pd.read_csv(out / "scott2017_loci.tsv", sep="\t")[["chr", "start", "end", "gene"]].assign(source="Scott 2017").to_csv(
        out / "known_scott2017.tsv", sep="\t", index=False)
    (out / "t2d.yaml").write_text(CONFIG, encoding="utf-8")
    print("written", out / "t2d.yaml")


CONFIG = """# manhatty showcase: four public GWAS of type 2 diabetes (GRCh37, European ancestry)
site: site
title: "Type 2 diabetes GWAS"
build: hg19
known: known_scott2017.tsv          # known = within 500 kb of a Scott 2017 (DIAGRAM) locus; novel otherwise
known_window: 500000
known_track: "Scott 2017 loci"
across: true
datasets:
  - id: diamante2022
    label: "DIAMANTE 2022"
    description: "Mahajan et al. 2022, Nat Genet · DIAMANTE European meta-analysis"
    sumstats: diamante2022.tsv.gz
    loci: diamante2022_loci.tsv
    ld: diamante2022_ld.tsv
    info_columns: [nearest_genes, n_snps]
    cases: 80154
    controls: 853816
    tags: [T2D, meta-analysis]
  - id: xue2018
    label: "Xue 2018"
    description: "Xue et al. 2018, Nat Commun · GWAS Catalog GCST006867"
    sumstats: xue2018.tsv.gz
    loci: xue2018_loci.tsv
    ld: xue2018_ld.tsv
    info_columns: [nearest_genes, n_snps]
    cases: 62892
    controls: 596424
    tags: [T2D]
  - id: finngen_r12
    label: "FinnGen R12"
    description: "FinnGen release 12, T2D endpoint · lifted to GRCh37"
    sumstats: finngen_r12.tsv.gz
    loci: finngen_r12_loci.tsv
    ld: finngen_r12_ld.tsv
    info_columns: [nearest_genes, n_snps]
    cases: 82878
    controls: 403489
    tags: [T2D, biobank]
  - id: scott2017
    label: "Scott 2017 (DIAGRAM)"
    description: "Scott et al. 2017, Diabetes · GWAS Catalog GCST004773"
    sumstats: scott2017.tsv.gz
    loci: scott2017_loci.tsv
    ld: scott2017_ld.tsv
    known: none
    info_columns: [nearest_genes, n_snps]
    cases: 26676
    controls: 132532
    tags: [T2D]
venns:
  - id: t2d_shared
    mode: overlap
    title: "Shared T2D loci"
    description: "Loci of three T2D GWAS; loci whose regions intersect are one shared locus. Scott 2017 is shown as a category."
    sets: [{dataset: diamante2022, label: DIAMANTE}, {dataset: xue2018, label: Xue}, {dataset: finngen_r12, label: FinnGen}]
    categories: [{dataset: scott2017, label: "Scott 2017"}]
"""

if __name__ == "__main__":
    main()
