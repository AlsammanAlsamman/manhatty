"""manhatty command line.

  manhatty build config.yaml [--site DIR]                  every dataset of the config -> DIR/datasets/<id>/ + DIR/index.html
  manhatty add DIR --id xue2018 --sumstats gwas.tsv.gz --loci loci.tsv [--known known.tsv] [--ld ld.tsv] [--build GRCh37] [--genes genes.tsv]
  manhatty build config.yaml --tables-only                 only the loci tables (`locitables:`): DIR/locitables/<id>/locitable.html
  manhatty index DIR [--title "..."]                       rebuild DIR/index.html + catalog.js from the dataset folders
  manhatty refresh DIR                                     new page code for every plot, missing lead rsIDs filled (no data rebuild)
  manhatty ld --loci loci.tsv --panel EUR=g1000_eur --panel EAS=g1000_eas -o ld.tsv     (PLINK 1.9; large panels: run on a cluster)
  manhatty serve DIR [--port 8000]                         local web server; with it, users can add notes and highlights (double-click = read-only)
  manhatty user add DIR "Name" --image pic.png             a person who can add notes (also: user ls DIR, user rm DIR "Name")
  manhatty single --sumstats gwas.tsv.gz [--loci ...] -o one.html    one self-contained file (no folder)
  manhatty example-config > config.yaml
"""
from __future__ import annotations

import argparse
import sys
from importlib import resources
from pathlib import Path

from manhatty import __version__


def _load_cfg(path):
    import yaml
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    base = Path(path).resolve().parent

    def fix(p):
        if not p or str(p).lower() in ("none", "false", "no") or Path(p).is_absolute():
            return p
        return str(base / p)
    for d in cfg.get("datasets", []):
        for k in ("sumstats", "loci", "known", "ld", "rsids"):
            if d.get(k):
                d[k] = fix(d[k])
        for t in d.get("tracks") or []:
            t["file"] = fix(t["file"])
    for t in cfg.get("tracks") or []:
        t["file"] = fix(t["file"])
    if cfg.get("genes", {}).get("file"):
        cfg["genes"]["file"] = fix(cfg["genes"]["file"])
    if cfg.get("site"):
        cfg["site"] = fix(cfg["site"])
    for v in cfg.get("venns") or []:
        if v.get("all_loci"):
            v["all_loci"] = fix(v["all_loci"])
    if cfg.get("mirror"):
        cfg["mirror"] = [fix(m) for m in (cfg["mirror"] if isinstance(cfg["mirror"], list) else [cfg["mirror"]])]
    for k in ("known", "rsids"):
        if cfg.get(k):
            cfg[k] = fix(cfg[k])
    for t in cfg.get("locitables") or []:
        if t.get("known"):
            t["known"] = fix(t["known"])
        for g in t.get("groups") or []:
            for m in g.get("members") or []:
                for k in ("sumstats", "loci"):
                    if m.get(k):
                        m[k] = fix(m[k])
    return cfg


def _ann_args(pairs) -> dict:
    out: dict = {}
    for s in pairs:
        k, _, v = s.partition("=")
        out.setdefault(k.strip(), []).append(v.strip())
    return {k: v[0] if len(v) == 1 else v for k, v in out.items()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="manhatty", description="Interactive Manhattan plots (zoom, loci, LD, genes) from GWAS summary statistics.")
    ap.add_argument("--version", action="version", version=f"manhatty {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="build a site from a YAML config")
    b.add_argument("config")
    b.add_argument("--site", help="output folder (default: `site:` in the config, else manhatty_site)")
    b.add_argument("--only", action="append", metavar="ID", help="rebuild only this dataset (repeat); the others are left as they are")
    b.add_argument("--venns-only", action="store_true", help="recompute the Venns and the main page only (no plot is rebuilt)")
    b.add_argument("--tables-only", action="store_true", help="recompute only the loci tables (`locitables:`) and the main page")
    b.add_argument("--index-only", action="store_true", help="rewrite the main page only: title and the plots' annotations "
                   "(`annotations:`), no plot is rebuilt")
    b.add_argument("--across-only", action="store_true", help="recompute only the 'Across datasets' panel of every plot (P, OR, lead "
                   "variant of each locus region in every dataset; cached in <site>/_cache)")
    a = sub.add_parser("add", help="add or replace one dataset in a site")
    a.add_argument("site")
    for k in ("id", "sumstats", "loci", "known", "ld", "build", "genes", "title", "description"):
        a.add_argument(f"--{k}")
    a.add_argument("--known-window", type=int, default=500_000)
    a.add_argument("--tag", action="append", default=[])
    a.add_argument("--ann", action="append", default=[], metavar="KEY=VALUE", help="annotation of the plot on the main page, e.g. "
                   "panel=EAS, analysis=meta, access=private (repeat; a key given twice gets both values)")
    a.add_argument("--track", action="append", default=[], metavar="NAME=FILE", help="region track (chr, start, end[, label, color]); repeat")
    a.add_argument("--chr-col"), a.add_argument("--pos-col"), a.add_argument("--p-col"), a.add_argument("--id-col")
    a.add_argument("--thin", type=int), a.add_argument("--keep-p", type=float)
    sy = sub.add_parser("sync", help="copy the site to its mirror folders (config `mirror:`) or to --to DEST")
    sy.add_argument("site")
    sy.add_argument("--to", action="append", help="mirror folder (repeat); default: the site's `mirror:` folders")
    rf = sub.add_parser("refresh", help="update a site's page code to this manhatty version and fill missing lead rsIDs (data unchanged)")
    rf.add_argument("site")
    i = sub.add_parser("index", help="rebuild index.html + catalog.js")
    i.add_argument("site")
    i.add_argument("--title")
    ld = sub.add_parser("ld", help="LD (r2) of each lead with nearby variants, per population, with PLINK")
    ld.add_argument("--loci", required=True, action="append", help="loci table (repeat; leads are deduplicated by chr:pos)")
    ld.add_argument("--where", action="append", default=[], metavar="COL=VALUE", help="keep loci rows with this value (repeat)")
    ld.add_argument("--memory", type=int, default=16000, help="PLINK --memory in MB")
    ld.add_argument("--panel", action="append", required=True, metavar="POP=BFILE", help="PLINK reference panel prefix (repeat per population)")
    ld.add_argument("--window-kb", type=int, default=500)
    ld.add_argument("--plink", default="plink")
    ld.add_argument("-o", "--out", default="ld.tsv")
    us = sub.add_parser("user", help="people who can add notes and highlights: add / ls / rm")
    us.add_argument("action", choices=["add", "ls", "rm"])
    us.add_argument("site")
    us.add_argument("name", nargs="?")
    us.add_argument("--image", help="picture shown next to the user's notes (png, jpg, gif, webp, svg)")
    us.add_argument("--role", default="")
    s = sub.add_parser("serve", help="serve a site on http://127.0.0.1:PORT (with the notes API: users can add notes and highlights)")
    s.add_argument("site")
    s.add_argument("--port", type=int, default=8000)
    s.add_argument("--open", action="store_true", help="open the main page in the browser (used by the launcher)")
    one = sub.add_parser("single", help="one self-contained HTML file (no folder)")
    one.add_argument("config", nargs="?")
    one.add_argument("--sumstats"), one.add_argument("--loci"), one.add_argument("--genes"), one.add_argument("--title")
    one.add_argument("-o", "--out", default="manhattan.html")
    sub.add_parser("example-config", help="print a commented example config")
    x = ap.parse_args(argv)

    if x.cmd == "example-config":
        sys.stdout.write(resources.files("manhatty").joinpath("example_config.yaml").read_text(encoding="utf-8"))
    elif x.cmd == "build":
        from manhatty.site import build_site
        cfg = _load_cfg(x.config)
        print("written", build_site(cfg, x.site, x.only, x.venns_only, x.across_only, x.index_only, x.tables_only))
    elif x.cmd == "add":
        from manhatty.build import DEFAULTS, read_genes
        from manhatty.site import add_dataset, write_snp_index
        if not x.sumstats:
            ap.error("add needs --sumstats")
        cols = {k: v for k, v in dict(chr=x.chr_col, pos=x.pos_col, p=x.p_col, id=x.id_col).items() if v}
        ds = {"id": x.id, "sumstats": x.sumstats, "loci": x.loci, "known": x.known, "known_window": x.known_window, "ld": x.ld, "build": x.build,
              "label": x.title, "description": x.description or "", "tags": x.tag, "columns": cols, "annotations": _ann_args(x.ann),
              "tracks": [{"name": t.split("=", 1)[0], "file": t.split("=", 1)[1]} for t in x.track]}
        opts = {k: v for k, v in dict(thin=x.thin, keep_p=x.keep_p, build=x.build).items() if v}
        print("written", add_dataset(x.site, ds, {**DEFAULTS, **opts}, read_genes(x.genes) if x.genes else None))
        write_snp_index(x.site)
    elif x.cmd == "sync":
        from manhatty.site import mirror_site
        mirror_site(x.site, x.to)
    elif x.cmd == "refresh":
        from manhatty.site import refresh_site
        print("written", refresh_site(x.site))
    elif x.cmd == "index":
        from manhatty.site import write_index, write_snp_index
        write_snp_index(x.site)
        print("written", write_index(x.site, x.title))
    elif x.cmd == "ld":
        from manhatty.site import compute_ld
        panels = dict(p.split("=", 1) for p in x.panel)
        where = dict(w.split("=", 1) for w in x.where)
        print("written", compute_ld(x.loci, panels, x.out, x.window_kb, x.plink, where=where or None, memory_mb=x.memory))
    elif x.cmd == "user":
        from manhatty import notes
        if x.action == "ls":
            for u in notes.read_users(x.site):
                print(f"{u['id']:<16} {u['name']:<24} {u.get('image', '')}")
        elif not x.name:
            ap.error(f"user {x.action} needs a name")
        elif x.action == "add":
            u = notes.add_user(x.site, x.name, x.image, x.role)
            print(f"user {u['id']} ({u['name']}){' with picture ' + u['image'] if u.get('image') else ''} -> {notes.users_dir(x.site)}")
        else:
            notes.remove_user(x.site, x.name)
            print(f"user {x.name} removed (their notes stay)")
    elif x.cmd == "serve":
        from manhatty.notes import serve
        serve(x.site, x.port, open_browser=x.open)
    elif x.cmd == "single":
        from manhatty.build import build
        if x.config:
            cfg = _load_cfg(x.config)
        elif x.sumstats:
            cfg = {"datasets": [{"sumstats": x.sumstats, "loci": x.loci, "label": Path(x.sumstats).name}]}
            if x.genes:
                cfg["genes"] = {"file": x.genes}
        else:
            ap.error("give a config or --sumstats")
        if x.title:
            cfg["title"] = x.title
        out = build(cfg, x.out)
        print(f"written {out} ({out.stat().st_size / 1e6:.1f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
