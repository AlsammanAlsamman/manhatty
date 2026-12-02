"""Make src/manhatty/resources/hg19/refgene.tsv.gz from UCSC refGene (hg19) for the variant-function annotation.
Usage: python tools/make_refgene.py refGene.hg19.txt.gz   (UCSC hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz)"""
import sys
from pathlib import Path
import pandas as pd

cols = ["bin", "acc", "chr", "strand", "start", "end", "cds_s", "cds_e", "n_ex", "exon_s", "exon_e", "score", "name", "cs", "ce", "frames"]
d = pd.read_csv(sys.argv[1], sep="\t", header=None, names=cols, dtype=str)
d["chr"] = d.chr.str.replace("^chr", "", regex=True)
d = d[d.chr.isin([str(i) for i in range(1, 23)] + ["X", "Y"])]
d["exon_s"] = d.exon_s.str.rstrip(",")
d["exon_e"] = d.exon_e.str.rstrip(",")
d = d[["chr", "start", "end", "strand", "cds_s", "cds_e", "exon_s", "exon_e", "name", "acc"]].drop_duplicates(
    ["chr", "start", "end", "strand", "cds_s", "cds_e", "exon_s", "exon_e", "name"])
out = Path(__file__).resolve().parents[1] / "src/manhatty/resources/hg19/refgene.tsv.gz"
d.to_csv(out, sep="\t", index=False, compression="gzip")
print(out, len(d), "transcripts")
