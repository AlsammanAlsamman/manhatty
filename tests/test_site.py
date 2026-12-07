"""Site mode: dataset folders, known / novel from a catalogue, LD files per locus, index over several datasets, CLI, PLINK LD (if installed)."""
import gzip
import json
import shutil

import numpy as np
import pandas as pd
import pytest

from manhatty.cli import main
from manhatty.site import add_dataset, build_site, compute_ld, write_index


def js_value(path):
    s = path.read_text(encoding="utf-8")
    return json.loads(s[s.index(",") + 1: s.rindex(");")])


@pytest.fixture
def files(tmp_path):
    rng = np.random.default_rng(1)
    rows = []
    for c in ("1", "2"):
        pos = np.sort(rng.choice(40_000_000, 30_000, replace=False))
        p = rng.uniform(size=pos.size)
        for lp in (10_000_000, 20_000_000) if c == "1" else ():
            m = np.abs(pos - lp) < 100_000
            p[m] = 10 ** -rng.uniform(6, 20, m.sum())
        rows.append(pd.DataFrame({"chromosome": c, "base_pair_location": pos, "p_value": p}))
    ss = tmp_path / "ss.tsv.gz"
    with gzip.open(ss, "wt") as f:
        pd.concat(rows).to_csv(f, sep="\t", index=False)
    loci = tmp_path / "loci.tsv"
    pd.DataFrame([{"chr": 1, "start": 9_900_000, "end": 10_100_000, "lead_pos": 10_000_000, "lead_snp": "1:10000000", "p": 1e-20, "gene": "AAA", "OR": 1.2},
                  {"chr": 1, "start": 19_900_000, "end": 20_100_000, "lead_pos": 20_000_000, "lead_snp": "1:20000000", "p": 1e-9, "gene": "BBB", "OR": 0.9}]
                 ).to_csv(loci, sep="\t", index=False)
    known = tmp_path / "known.tsv"
    pd.DataFrame([{"chr": "chr1", "start": 10_200_000, "end": 10_300_000, "source": "Paper 2020"}]).to_csv(known, sep="\t", index=False)
    ld = tmp_path / "ld.tsv"
    near = [int(x) for x in rows[0].base_pair_location if abs(int(x) - 10_000_000) < 90_000]
    pd.DataFrame([{"lead": "1:10000000", "pop": pop, "chr": 1, "pos": x, "snp": f"rs{x}", "r2": max(0, 1 - abs(x - 10_000_000) / s)}
                  for pop, s in (("EUR", 60_000), ("EAS", 30_000)) for x in near]).to_csv(ld, sep="\t", index=False)
    genes = tmp_path / "genes.tsv"
    pd.DataFrame([{"chr": 1, "start": 9_990_000, "end": 10_020_000, "strand": "-", "name": "AAA"}]).to_csv(genes, sep="\t", index=False)
    return ss, loci, known, ld, genes


def test_site(files, tmp_path):
    ss, loci, known, ld, genes = files
    site = tmp_path / "site"
    idx = build_site({"title": "My plots", "build": "GRCh37", "genes": {"file": str(genes)},
                      "datasets": [{"id": "meta one", "sumstats": str(ss), "loci": str(loci), "known": str(known), "ld": str(ld),
                                    "info_columns": ["OR"], "table_columns": ["OR"], "tags": ["T2D"]}]}, site)
    d = site / "datasets/meta_one"
    assert idx.exists() and (d / "manhattan.html").exists() and (site / "shared/genes_hg19.js").exists()
    for f in ("meta.js", "meta.json", "genome.js", "chr1.js", "chr2.js", "ld/0.js"):
        assert (d / "data" / f).exists(), f
    assert not (d / "data/ld/1.js").exists()                          # no LD rows for the second lead
    meta = js_value(d / "data/meta.js")
    st = {l["gene"]: l["status"] for l in meta["loci"]}
    assert st == {"AAA": "known", "BBB": "novel"} and meta["n_known"] == 1 and meta["ld_pops"] == ["EAS", "EUR"]
    assert meta["loci"][0]["info"]["Known in"] == "Paper 2020" and meta["loci"][0]["ld"] == ["EAS", "EUR"]
    ldv = js_value(d / "data/ld/0.js")
    assert set(ldv) == {"EAS", "EUR"} and max(ldv["EUR"]["r2"]) > 0.9 and ldv["EUR"]["rs"][0].startswith("rs")
    full, thin = js_value(d / "data/chr1.js"), js_value(d / "data/genome.js")["1"]
    assert len(full["pos"]) == 30_000 and len(thin["pos"]) < 5_000      # zoomed-in file has every variant
    # a second dataset: the index lists both, `index` rebuilds from the folders, title is kept
    add_dataset(site, {"id": "second", "sumstats": str(ss), "label": "Second"}, {"build": "GRCh37"})
    cat = js_value(site / "catalog.js")
    assert [x["id"] for x in cat["datasets"]] == ["meta_one", "second"] and cat["title"] == "My plots"
    shutil.rmtree(site / "datasets/second")
    write_index(site)
    assert [x["id"] for x in js_value(site / "catalog.js")["datasets"]] == ["meta_one"]


def test_cli_add_index(files, tmp_path, capsys):
    ss, loci, known, ld, _ = files
    site = tmp_path / "s2"
    assert main(["add", str(site), "--id", "x", "--sumstats", str(ss), "--loci", str(loci), "--known", str(known), "--ld", str(ld),
                 "--build", "GRCh38", "--title", "X plot"]) == 0
    assert main(["index", str(site), "--title", "T"]) == 0
    cat = js_value(site / "catalog.js")
    assert cat["title"] == "T" and cat["datasets"][0]["build"] == "GRCh38" and cat["datasets"][0]["title"] == "X plot"
    assert "written" in capsys.readouterr().out


@pytest.mark.skipif(shutil.which("plink") is None, reason="PLINK 1.9 not installed")
def test_compute_ld_plink(tmp_path):  # pragma: no cover - needs plink
    rng = np.random.default_rng(3)
    n, m = 60, 30
    g = rng.integers(0, 3, (n, m))
    ped = tmp_path / "p.ped"
    with open(ped, "w") as f:
        for i in range(n):
            al = " ".join("A A" if x == 0 else "A G" if x == 1 else "G G" for x in g[i])
            f.write(f"F{i} I{i} 0 0 1 -9 {al}\n")
    (tmp_path / "p.map").write_text("".join(f"1 rs{j} 0 {1000 + j * 100}\n" for j in range(m)))
    import subprocess
    subprocess.run(["plink", "--file", str(tmp_path / "p"), "--make-bed", "--out", str(tmp_path / "p")], check=True, capture_output=True)
    loci = tmp_path / "l.tsv"
    pd.DataFrame([{"chr": 1, "start": 1000, "end": 3000, "lead_pos": 2000, "lead_snp": "lead", "p": 1e-9}]).to_csv(loci, sep="\t", index=False)
    out = compute_ld(loci, {"EUR": str(tmp_path / "p")}, tmp_path / "ld.tsv")
    t = pd.read_csv(out, sep="\t")
    assert len(t) > 5 and (t.r2.between(0, 1)).all()


def test_hg19_builtin_and_tracks(files, tmp_path):
    ss, loci, _, _, _ = files
    trk = tmp_path / "enh.bed"
    trk.write_text("#chrom\tchromStart\tchromEnd\tname\nchr1\t9990000\t10010000\tENH1\nchr2\t100\t200\tENH2\n", encoding="utf-8")
    site = tmp_path / "s3"
    build_site({"build": "GRCh37", "tracks": [{"name": "Enhancers", "file": str(trk), "color": "#888888"}],
                "datasets": [{"id": "a", "sumstats": str(ss), "loci": str(loci)}]}, site)
    assert (site / "shared/cyto_hg19.js").exists() and (site / "shared/genes_hg19.js").exists()
    meta = js_value(site / "datasets/a/data/meta.js")
    assert meta["chrlen"]["1"] == 249_250_621 and meta["cyto_file"] == "cyto_hg19.js" and meta["build_label"] == "hg19 / GRCh37"
    assert meta["tracks"] == ["Enhancers"] and "GENCODE" in meta["genes_label"]
    t = js_value(site / "datasets/a/data/tracks.js")[0]
    assert t["items"]["1"][0] == [9_990_000, 10_010_000, "ENH1", ""] and t["color"] == "#888888"
    cyto = js_value(site / "shared/cyto_hg19.js")
    assert cyto["1"][0][2] == "p36.33" and any(b[3] == "acen" for b in cyto["1"])
    # a build without bundled data: no karyotype, no default genes
    build_site({"build": "GRCh38", "datasets": [{"id": "b", "sumstats": str(ss)}]}, tmp_path / "s4")
    assert not (tmp_path / "s4/shared").exists()


def test_compare_tracks_filters_labels(files, tmp_path):
    ss, _, known, _, _ = files
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    pd.DataFrame([{"stage": "X", "chr": 1, "start": 9_900_000, "end": 10_100_000, "p": 1e-20, "gene": "AAA", "het_P": 0.5},
                  {"stage": "X", "chr": 1, "start": 19_900_000, "end": 20_100_000, "p": 1e-9, "gene": "BBB", "het_P": 0.2},
                  {"stage": "Y", "chr": 2, "start": 100, "end": 200, "p": 1e-9, "gene": "IGNORED", "het_P": 0.9}]).to_csv(a, sep="\t", index=False)
    pd.DataFrame([{"chr": 1, "start": 10_000_000, "end": 10_050_000, "p": 1e-12, "gene": "AAA"},
                  {"chr": 1, "start": 30_000_000, "end": 30_100_000, "p": 1e-8, "gene": "CCC"}]).to_csv(b, sep="\t", index=False)
    site = tmp_path / "cmp"
    build_site({"build": "hg19", "known": str(known), "known_track": "Published loci", "column_labels": {"het_P": "Heterogeneity P"},
                "datasets": [{"id": "big", "sumstats": str(ss), "loci": str(a), "loci_where": {"stage": "X"}, "info_columns": ["het_P"],
                              "cases": 1000, "controls": 2000, "compare": {"with": "small", "new": "new vs small", "missing": "lost in big"},
                              "loci_tracks": [{"dataset": "small", "name": "Small loci"}]},
                             {"id": "small", "sumstats": str(ss), "loci": str(b)}]}, site)
    big, small = js_value(site / "datasets/big/data/meta.js"), js_value(site / "datasets/small/data/meta.js")
    assert [l["gene"] for l in big["loci"]] == ["AAA", "BBB"]                              # loci_where
    assert {l["gene"]: l["change"] for l in big["loci"]} == {"AAA": "", "BBB": "new vs small"}
    assert {l["gene"]: l["change"] for l in small["loci"]} == {"AAA": "", "CCC": "lost in big"}
    assert big["flag_label"] == "new vs small" and small["flag_label"] == "lost in big"
    assert big["loci"][0]["info"]["Heterogeneity P"] == 0.5 and big["loci"][0]["status"] == "known"   # labels + site-level known
    assert big["tracks"] == ["Published loci", "Small loci"] and small["tracks"] == ["Published loci"]
    st = {b_: a_ for a_, b_ in big["stats"]}
    assert st["cases"] == 1000 and st["controls"] == 2000 and "λ" in st and 0.8 < big["lambda"] < 1.2


def test_rsids_from_bim(files, tmp_path):
    ss, _, _, _, _ = files
    d = pd.read_csv(ss, sep="\t").head(50)
    bim = tmp_path / "ref.bim"
    bim.write_text("".join(f"{r.chromosome}\trs{i}\t0\t{r.base_pair_location}\tA\tG\n" for i, r in enumerate(d.itertuples())))
    site = tmp_path / "rs"
    add_dataset(site, {"id": "r", "sumstats": str(ss), "rsids": str(bim)}, {"thin": 1, "build": "x"})
    full = js_value(site / "datasets/r/data/chr1.js")
    rs = dict(zip(full["pos"], full["rs"]))
    assert rs[int(d.base_pair_location.iloc[0])] == "rs0" and sum(1 for v in full["rs"] if v) == (d.chromosome.astype(str) == "1").sum()
    lp = int(d.base_pair_location.iloc[1])
    loci = tmp_path / "rl.tsv"
    pd.DataFrame([{"chr": 1, "start": lp - 10, "end": lp + 10, "lead_pos": lp, "lead_snp": f"1:{lp}", "p": 1e-9, "gene": "G"}]).to_csv(loci, sep="\t", index=False)
    add_dataset(site, {"id": "r", "sumstats": str(ss), "rsids": str(bim), "loci": str(loci)}, {"thin": 1, "build": "x"})
    assert js_value(site / "datasets/r/data/meta.js")["loci"][0]["rsid"] == "rs1"


def test_only_and_known_none(files, tmp_path):
    ss, loci, known, _, _ = files
    site = tmp_path / "only"
    cfg = {"build": "x", "known": str(known), "datasets": [{"id": "a", "sumstats": str(ss), "loci": str(loci)},
                                                           {"id": "b", "sumstats": str(ss), "loci": str(loci), "known": "none"}]}
    build_site(cfg, site)
    stamp = (site / "datasets/a/data/meta.js").stat().st_mtime_ns
    build_site(cfg, site, only=["b"])
    assert (site / "datasets/a/data/meta.js").stat().st_mtime_ns == stamp          # untouched
    b = js_value(site / "datasets/b/data/meta.js")
    assert all(l["status"] == "" for l in b["loci"])                                # own (empty) status kept
    assert {x["id"] for x in js_value(site / "catalog.js")["datasets"]} == {"a", "b"}
    with pytest.raises(ValueError):
        build_site(cfg, site, only=["zzz"])


def test_refresh(files, tmp_path):
    from manhatty.site import refresh_site
    ss, loci, _, _, _ = files
    site = tmp_path / "rf"
    add_dataset(site, {"id": "a", "sumstats": str(ss), "loci": str(loci)}, {"build": "x"})
    (site / "datasets/a/manhattan.html").write_text("old", encoding="utf-8")
    refresh_site(site)
    assert "need('data/meta.js'" in (site / "datasets/a/manhattan.html").read_text(encoding="utf-8")
    assert all("rsid" in l for l in js_value(site / "datasets/a/data/meta.js")["loci"])


def test_venn(tmp_path):
    from manhatty.site import compute_venn

    def L(c, s, e, g, p=1e-9):
        return {"chr": c, "s": s, "e": e, "pos": (s + e) // 2, "lead": f"{c}:{s}", "p": p, "gene": g, "status": "known"}
    loci = {"eur": [L("1", 100_000, 200_000, "A"), L("2", 5_000_000, 5_100_000, "B")],
            "eas": [L("1", 150_000, 250_000, "A2", 1e-12), L("3", 1, 1000, "C")],
            "his": [L("1", 600_000, 650_000, "A3")],
            "eur_eas": [L("1", 120_000, 220_000, "A", 1e-20), L("4", 10, 20, "NEW")]}
    labels = {"eur": "EUR", "eas": "EAS", "his": "HIS", "eur_eas": "EUR+EAS"}
    v = compute_venn({"id": "x y", "sets": [{"dataset": "eur", "label": "EUR"}, {"dataset": "eas", "label": "EAS"}, {"dataset": "his", "label": "HIS"}],
                      "regions": {"EAS&EUR": "eur_eas", "EUR&HIS": None}}, loci, labels)
    assert v["id"] == "x_y" and v["regions"] == {"EUR": "eur", "EAS": "eas", "HIS": "his", "EUR&EAS": "eur_eas"}   # key ordered by sets
    assert v["counts"] == {"EUR": 2, "EAS": 2, "HIS": 1, "EUR&EAS": 2} and v["new"]["EUR&EAS"] == 1
    a = next(i for i in v["items"] if i["key"] == "EUR&EAS" and i["gene"] == "A")
    assert a["in_sets"] == ["EUR", "EAS"] and not a["new"] and next(i for i in v["items"] if i["gene"] == "NEW")["new"]
    assert next(i for i in v["items"] if i["key"] == "HIS")["in_sets"] == ["HIS"]
    with pytest.raises(ValueError):
        compute_venn({"sets": [{"dataset": "eur"}]}, loci, labels)
    with pytest.raises(ValueError):
        compute_venn({"sets": [{"dataset": "eur"}, {"dataset": "eas"}], "regions": {"eur&eas": "nope"}}, loci, labels)


def test_venns_in_site(files, tmp_path):
    ss, loci, _, _, _ = files
    site = tmp_path / "vs"
    cfg = {"build": "x", "datasets": [{"id": "a", "sumstats": str(ss), "loci": str(loci)}, {"id": "b", "sumstats": str(ss), "loci": str(loci)}],
           "venns": [{"id": "ab", "title": "A vs B", "sets": [{"dataset": "a", "label": "A"}, {"dataset": "b", "label": "B"}]}]}
    build_site(cfg, site)
    vd = site / "venns/ab"
    for f in ("venn.html", "data/venn.js", "data/venn.json", "data/loci.tsv"):
        assert (vd / f).exists(), f
    v = js_value(vd / "data/venn.js")
    assert v["counts"] == {"A": 2, "B": 2} and "Venns" in (site / "index.html").read_text(encoding="utf-8")
    summary = json.loads((vd / "data/venn.json").read_text(encoding="utf-8"))
    assert summary["definition"]["title"] == "A vs B" and summary["n_entries"] == 4 and len(pd.read_csv(vd / "data/loci.tsv", sep="	")) == 4
    assert summary["n_loci"] == 2 and [g["keys"] for g in v["groups"]] == [["A", "B"], ["A", "B"]]   # same locus in A and B counts once
    assert [x["id"] for x in js_value(site / "catalog.js")["venns"]] == ["ab"]
    cfg["venns"][0]["title"] = "renamed"
    stamp = (site / "datasets/a/data/meta.js").stat().st_mtime_ns
    build_site(cfg, site, venns_only=True)
    assert js_value(vd / "data/venn.js")["title"] == "renamed" and (site / "datasets/a/data/meta.js").stat().st_mtime_ns == stamp
    assert js_value(site / "catalog.js")["venns"][0]["title"] == "renamed"


def test_venn_kept_and_pending(files, tmp_path):
    ss, loci, _, _, _ = files
    site = tmp_path / "vp"
    later = tmp_path / "not_yet.tsv"
    cfg = {"build": "x", "datasets": [{"id": "a", "sumstats": str(ss), "loci": str(loci)}, {"id": "b", "sumstats": str(ss), "loci": str(loci)},
                                      {"id": "ab", "sumstats": str(ss), "loci": str(later)}],
           "venns": [{"id": "v", "sets": [{"dataset": "a", "label": "A"}, {"dataset": "b", "label": "B"}], "regions": {"A&B": "ab"}}]}
    build_site(cfg, site, venns_only=True)
    v = js_value(site / "venns/v/data/venn.js")
    assert "A&B" not in v["regions"] and v["pending"] == {"A&B": "ab"} and v["counts"] == {"A": 2, "B": 2}
    cfg["venns"][0]["sets"][1]["dataset"] = "ab"           # a set itself is missing: the folder is left as it was
    build_site(cfg, site, venns_only=True)
    assert js_value(site / "venns/v/data/venn.js")["pending"] == {"A&B": "ab"}


def test_out_of_range_positions(tmp_path):
    f = tmp_path / "s.tsv"
    pd.DataFrame({"CHR": ["16", "16", "20"], "BP": [1_000_000, 242_211_069, 50_000_000], "P": [0.5, 0.1, 0.01]}).to_csv(f, sep="\t", index=False)
    site = tmp_path / "oor"
    add_dataset(site, {"id": "x", "sumstats": str(f), "build": "hg19"}, {"thin": 1})
    meta = js_value(site / "datasets/x/data/meta.js")
    assert meta["out_of_range"] == 1 and meta["n_variants"] == 2 and meta["chrlen"]["16"] == 90_354_753


def test_venn_unique_all_list_spacing_mirror(tmp_path):
    from manhatty.site import compute_venn, mirror_site

    def L(c, s, e, g, p=1e-9):
        return {"chr": c, "s": s, "e": e, "pos": (s + e) // 2, "lead": f"{c}:{s}", "p": p, "gene": g, "status": "known"}
    loci = {"eur": [L("1", 100_000, 200_000, "A"), L("2", 5_000_000, 5_100_000, "ONLY_EUR")],
            "eas": [L("1", 150_000, 250_000, "A2"), L("3", 1, 1000, "ONLY_EAS")],
            "meta": [L("1", 120_000, 220_000, "A"), L("1", 600_000, 700_000, "B")]}
    labels = {k: k.upper() for k in loci}
    spec = {"sets": [{"dataset": "eur", "label": "EUR"}, {"dataset": "eas", "label": "EAS"}], "regions": {"EUR&EAS": "meta"}}
    v = compute_venn(spec, loci, labels)
    assert v["unique"] == {"EUR": 1, "EAS": 1, "EUR&EAS": None}                       # B is not "unique": nothing above the top meta
    assert {it["gene"] for it in v["items"] if it["unique"]} == {"ONLY_EUR", "ONLY_EAS"}
    assert v["spacing"]["min_gap"] > 250_000 and v["spacing"]["closer_than_window"] == [] and v["all_source"].startswith("computed")
    al = tmp_path / "all.tsv"
    pd.DataFrame([{"chr": 1, "start": 100_000, "end": 260_000, "gene": "LOCUS_A"}, {"chr": 1, "start": 590_000, "end": 710_000, "gene": "LOCUS_B"}]
                 ).to_csv(al, sep="\t", index=False)
    u = compute_venn({**spec, "all_loci": str(al)}, loci, labels)
    assert u["all_source"] == "user list: all.tsv" and [g["gene"] for g in u["groups"]] == ["LOCUS_A", "LOCUS_B", "ONLY_EUR", "ONLY_EAS"]
    assert sorted(u["groups"][0]["keys"]) == ["EAS", "EUR", "EUR&EAS"]
    site, dest = tmp_path / "site", tmp_path / "dropbox"
    (site / "a").mkdir(parents=True)
    (site / "a/x.txt").write_text("1", encoding="utf-8")
    mirror_site(site, [dest])
    assert (dest / "a/x.txt").read_text(encoding="utf-8") == "1"


def test_overlap_venn_counts_shared_loci_once():
    from manhatty.site import compute_overlap_venn

    def L(c, s, e, g, p=1e-9):
        return {"chr": c, "s": s, "e": e, "pos": (s + e) // 2, "gene": g, "lead": f"{c}:{s}", "p": p, "status": "known"}
    loci = {"a": [L("1", 100, 200, "X"), L("2", 10, 20, "Y")],
            "b": [L("1", 150, 300, "X2"), L("3", 5, 6, "Z")],
            "c": [L("1", 290, 400, "X3"), L("2", 25, 30, "Y2")]}
    v = compute_overlap_venn({"id": "t", "mode": "overlap", "sets": [{"dataset": d, "label": d.upper()} for d in "abc"]}, loci, {})
    assert v["counts"] == {"A": 1, "B": 1, "A&B": 0, "C": 1, "A&C": 0, "B&C": 0, "A&B&C": 1}   # chr1 chain; chr2 do not intersect
    assert v["n_unique"] == 4
    v = compute_overlap_venn({"id": "t", "window": 10, "sets": [{"dataset": d, "label": d.upper()} for d in "abc"]}, loci, {})
    assert v["counts"]["A&C"] == 1   # within 10 bp


def test_overlap_venn_categories():
    from manhatty.site import compute_overlap_venn

    def L(c, s, e, g, p=1e-9):
        return {"chr": c, "s": s, "e": e, "pos": (s + e) // 2, "gene": g, "lead": f"{c}:{s}", "p": p, "status": "novel"}
    loci = {"a": [L("1", 100, 200, "X")], "b": [L("1", 150, 300, "X2")], "m": [L("1", 120, 130, "M"), L("5", 1, 9, "N"), L("5", 5, 20, "N2")]}
    v = compute_overlap_venn({"id": "t", "sets": [{"dataset": "a", "label": "A"}, {"dataset": "b", "label": "B"}],
                              "categories": [{"dataset": "m", "label": "AB"}]}, loci, {})
    assert v["n_unique"] == 1 and v["only_categories"] == 1
    assert v["groups"][0]["cats"] == ["AB"] and v["categories"][0]["shared"] == 1
    assert [g["key"] for g in v["groups"]] == ["A&B", ""]


def test_cross_loci_lists_every_dataset_sorted(tmp_path):
    import json

    import pandas as pd

    from manhatty.site import cross_loci
    a = tmp_path / "a.tsv"
    b = tmp_path / "b.tsv"
    pd.DataFrame({"chr": [1, 1, 1], "pos": [100, 150, 900], "p": [1e-9, 1e-3, 1e-12], "BETA": [0.2, 0.1, 0.3], "EA": ["A", "C", "G"]}).to_csv(a, sep="\t", index=False)
    pd.DataFrame({"chr": [1, 1], "pos": [120, 160], "p": [0.2, 0.04], "OR": [1.1, 0.9]}).to_csv(b, sep="\t", index=False)
    D = [{"id": "a", "sumstats": str(a)}, {"id": "b", "sumstats": str(b)}]
    for i in ("a", "b"):
        (tmp_path / "site" / "datasets" / i / "data").mkdir(parents=True)
    loci = {"a": [{"chr": "1", "s": 90, "e": 200, "pos": 100}], "b": []}
    cross_loci(tmp_path / "site", D, ["a", "b"], loci, {"a": "A", "b": "B"})
    txt = (tmp_path / "site/datasets/a/data/cross.js").read_text()
    x = json.loads(txt[txt.index("{"):txt.rindex(")")])
    rows = x["rows"]["0"]
    assert x["lead"]["0"]["ea"] == "A" and abs(x["lead"]["0"]["or"] - 1.2214) < 1e-3   # the plot's own lead (no build: no function)
    assert [r["d"] for r in rows] == ["a", "b"]                     # most significant first
    assert rows[0]["p"] == 1e-9 and abs(rows[0]["or"] - 1.2214) < 1e-3 and rows[0]["ea"] == "A"
    assert rows[1]["p"] == 0.04 and rows[1]["or"] == 0.9            # non-significant still listed


def test_variant_function_hg19():
    from manhatty.refdata import variant_function as vf
    assert vf("hg19", "1", 114377568)["func"] == "exonic (coding)"      # PTPN22 R620W (rs2476601)
    assert vf("hg19", "1", 1179030) == {"func": "intronic", "genes": ["C1QTNF12"]}
    assert vf("hg19", "10", 8467037)["func"] == "intergenic"


def test_gnomad_record_and_lead_query():
    from manhatty.gnomad import _rec, page
    from manhatty.site import _lead_variant
    v = {"variant_id": "1-114377568-A-G", "ref": "A", "alt": "G", "rsids": ["rs2476601"],
         "genome": {"populations": [{"id": "nfe", "ac": 90, "an": 100}, {"id": "afr", "ac": 1, "an": 10}]},
         "exome": {"populations": [{"id": "nfe", "ac": 10, "an": 100}]}}
    r = _rec(v)
    assert r["af"]["EUR"] == 0.5 and r["af"]["AFR"] == 0.1 and r["af"]["EAS"] is None   # genome + exome combined
    assert page("gnomad_r2_1", "1-5-A-G").endswith("/variant/1-5-A-G?dataset=gnomad_r2_1")
    assert _lead_variant({"chr": "1", "pos": 5, "lead": "1:5:A:G"})["a2"] == "G"
    assert _lead_variant({"chr": "1", "pos": 5, "lead": "rs123"})["rsid"] == "rs123"


def test_overlap_venn_matrix_when_more_than_five_analyses():
    from manhatty.site import compute_overlap_venn

    def L(c, s, e, g):
        return {"chr": c, "s": s, "e": e, "pos": s, "gene": g, "lead": f"{c}:{s}", "p": 1e-9, "status": "known"}
    loci = {k: [L("1", 100, 200, "X"), L(str(2 + i), 1, 9, "Y")] for i, k in enumerate("abcdef")}
    sets = [{"dataset": d, "label": d.upper()} for d in "abc"]
    cats = [{"dataset": d, "label": d.upper()} for d in "def"]
    v = compute_overlap_venn({"id": "t", "sets": sets, "categories": cats}, loci, {})
    m = v["matrix"]
    assert m["labels"] == list("ABCDEF") and m["n"][0][0] == 2 and m["n"][0][1] == 1 and m["n"][1][0] == 1   # diagonal = own loci
    assert compute_overlap_venn({"id": "t", "sets": sets, "categories": cats[:2]}, loci, {})["matrix"] is None   # 5 analyses: Venn


def test_snp_index(tmp_path):
    """shared/snps/: rsID -> chromosome over every plot's zoomed-in files (rs column or rsID ids); decoded as the main page does."""
    a = tmp_path / "a.tsv"
    b = tmp_path / "b.tsv"
    a.write_text("chr\tpos\tp\tid\n1\t100\t0.01\trs5\n2\t300\t1e-9\trs2000007:A:G\n2\t400\t0.5\trs9\n", encoding="utf-8")
    b.write_text("chr\tpos\tp\tid\nX\t500\t0.02\trs3000001\n1\t100\t0.03\trs5\n", encoding="utf-8")
    site = tmp_path / "s"
    build_site({"detail_p": 0.1, "datasets": [{"id": "a", "sumstats": str(a)}, {"id": "b", "sumstats": str(b)}]}, site)
    ix = js_value(site / "shared/snps/index.js")
    assert ix["n"] == 3 and ix["shards"] == [0, 2, 3]   # rs9 has P 0.5 > detail_p: not in the zoomed-in files
    assert ix["max_p"] == {"a": 0.01, "b": 0.03}

    def chrom(rs):
        num = int(rs[2:])
        sh = js_value(site / f"shared/snps/s{num // ix['shard']}.js")
        v = 0
        for d, c in zip(sh["r"], sh["c"]):
            v += d
            if v == num:
                return ix["chrs"][ord(c) - 65]

    assert chrom("rs5") == "1" and chrom("rs2000007") == "2" and chrom("rs3000001") == "X"
    assert "shared/snps/index.js" in (site / "index.html").read_text(encoding="utf-8")


def test_annotations(tmp_path):
    """annotations: categories of the plots on the main page, per dataset or by `assign:`; order, colours, undefined keys; --index-only."""
    a = tmp_path / "a.tsv"
    a.write_text("chr\tpos\tp\n1\t100\t0.01\n2\t300\t1e-9\n", encoding="utf-8")
    site = tmp_path / "s"
    cfg = {"annotations": {"panel": {"label": "Reference panel", "order": ["EUR", "EAS", "AMR"], "colors": {"AMR": "#123456"},
                                     "assign": {"EAS": ["b", "m"], "EUR": "m"}},
                           "analysis": "Analysis"},
           "datasets": [{"id": "a", "sumstats": str(a), "annotations": {"panel": "AMR", "analysis": "single", "access": "public"}},
                        {"id": "b", "sumstats": str(a), "annotations": {"analysis": "single"}},
                        {"id": "m", "sumstats": str(a), "annotations": {"analysis": "meta"}}]}
    build_site(cfg, site)
    cat = js_value(site / "catalog.js")
    ann = {d["id"]: d["ann"] for d in cat["datasets"]}
    assert ann == {"a": {"panel": "AMR", "analysis": "single", "access": "public"}, "b": {"analysis": "single", "panel": "EAS"},
                   "m": {"analysis": "meta", "panel": ["EAS", "EUR"]}}
    defs = {d["key"]: d for d in cat["annotations"]}
    assert list(defs) == ["panel", "analysis", "access"]
    assert defs["panel"]["values"] == ["EUR", "EAS", "AMR"] and defs["panel"]["colors"] == {"AMR": "#123456"}
    assert defs["analysis"]["label"] == "Analysis" and defs["analysis"]["values"] == ["meta", "single"]
    assert defs["access"]["label"] == "Access"
    # a change of categories: main page only, no plot rebuilt; kept by a later `manhatty index`
    cfg["datasets"][0]["annotations"] = {"panel": "EUR"}
    stamp = (site / "datasets/a/data/meta.js").stat().st_mtime_ns
    main(["build", "--index-only", "--site", str(site), str(_cfg_file(tmp_path, cfg))])
    assert (site / "datasets/a/data/meta.js").stat().st_mtime_ns == stamp
    main(["index", str(site)])
    cat = js_value(site / "catalog.js")
    assert next(d for d in cat["datasets"] if d["id"] == "a")["ann"] == {"panel": "EUR"}
    assert [d["key"] for d in cat["annotations"]] == ["panel", "analysis"]
    with pytest.raises(ValueError, match="no dataset 'zz'"):
        build_site({**cfg, "annotations": {"panel": {"assign": {"EUR": ["zz"]}}}}, site, index_only=True)


def _cfg_file(tmp_path, cfg):
    import yaml
    f = tmp_path / "cfg.yaml"
    f.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
    return f


def test_all_loci(tmp_path):
    """shared/loci.js: the loci of every plot merged into shared regions (overlap), with every plot's strongest variant there, significant
    or not; a new dataset in the config is added to it."""
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    a.write_text("chr\tpos\tp\tbeta\tid\n1\t1000\t1e-10\t0.2\trs1\n1\t1500\t0.01\t0.1\trs2\n2\t5000\t0.3\t0.0\trs3\n", encoding="utf-8")
    b.write_text("chr\tpos\tp\tbeta\tid\n1\t1000\t0.04\t0.05\trs1\n1\t1500\t1e-9\t-0.3\trs2\n2\t5000\t2e-8\t0.4\trs3\n", encoding="utf-8")
    la, lb = tmp_path / "la.tsv", tmp_path / "lb.tsv"
    la.write_text("chr\tstart\tend\tlead_pos\tp\tgene\n1\t900\t1200\t1000\t1e-10\tGA\n", encoding="utf-8")
    lb.write_text("chr\tstart\tend\tlead_pos\tp\tgene\n1\t1100\t1600\t1500\t1e-9\tGB\n2\t4900\t5100\t5000\t2e-8\tGC\n", encoding="utf-8")
    site = tmp_path / "s"
    cfg = {"datasets": [{"id": "a", "sumstats": str(a), "loci": str(la)}, {"id": "b", "sumstats": str(b), "loci": str(lb)}]}
    build_site(cfg, site)
    L = js_value(site / "shared/loci.js")
    assert L["datasets"] == ["a", "b"] and len(L["loci"]) == 2
    l1, l2 = L["loci"]
    assert (l1["chr"], l1["s"], l1["e"], l1["gene"]) == ("1", 900, 1600, "GA")   # overlapping regions of a and b: one locus
    assert l1["v"][0][:2] == [1e-10, round(np.exp(0.2), 4)] and l1["v"][0][3] == "rs1" and l1["v"][0][5] == 1
    assert l1["v"][1][0] == 1e-9 and l1["v"][1][3] == "rs2" and l1["v"][1][5] == 1
    assert l2["v"][0][0] == 0.3 and l2["v"][0][5] == 0 and l2["v"][1][0] == 2e-8   # not significant in a: still there
    c = tmp_path / "c.tsv"
    c.write_text("chr\tpos\tp\tbeta\tid\n2\t5000\t0.5\t0.01\trs3\n", encoding="utf-8")
    cfg["datasets"].append({"id": "c", "sumstats": str(c)})
    build_site(cfg, site, only=["c"])
    L = js_value(site / "shared/loci.js")
    assert L["datasets"] == ["a", "b", "c"] and L["loci"][1]["v"][2][0] == 0.5 and L["loci"][0]["v"][2][0] is None
    assert "shared/loci.js" in (site / "index.html").read_text(encoding="utf-8")
    # a locus given as its lead only, 300 bp after the merged region: joined by the default window, kept apart with a window of 0
    lb.write_text("chr\tstart\tend\tlead_pos\tp\tgene\n1\t1100\t1600\t1500\t1e-9\tGB\n1\t1900\t1900\t1900\t1e-8\tGD\n"
                  "2\t4900\t5100\t5000\t2e-8\tGC\n", encoding="utf-8")
    build_site(cfg, site, across_only=True)
    L = js_value(site / "shared/loci.js")
    assert [(x["chr"], x["s"], x["e"]) for x in L["loci"]] == [("1", 900, 1900), ("2", 4900, 5100)] and L["window"] == 250_000
    build_site({**cfg, "loci_merge_window": 0}, site, across_only=True)
    assert [(x["chr"], x["s"], x["e"]) for x in js_value(site / "shared/loci.js")["loci"]] == [("1", 900, 1600), ("1", 1900, 1900), ("2", 4900, 5100)]
