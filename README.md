<div align="center">

<img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/logo.png" alt="manhatty logo" width="148">

# manhatty

**Interactive Manhattan plots from GWAS summary statistics: one folder you can open, zip and share. It needs no server and no internet.**

[![Python](https://img.shields.io/badge/python-3.10%2B-2a78d6?logo=python&logoColor=white)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-2a78d6)](https://github.com/AlsammanAlsamman/manhatty/blob/main/LICENSE)
[![Offline](https://img.shields.io/badge/runs-offline-d9690a)](#how-it-works-a-site-of-plots)
[![No server](https://img.shields.io/badge/server-none-d9690a)](#how-it-works-a-site-of-plots)
[![Builds](https://img.shields.io/badge/GRCh37%20%7C%20GRCh38-any%20build-56606e)](#inputs)

[Features](#features) · [Quick start](#quick-start) · [Showcase: type 2 diabetes](#showcase-type-2-diabetes) · [Inputs](#inputs) · [How it works](#how-it-works-a-site-of-plots)

<img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/hero.png" alt="TCF7L2 locus in DIAMANTE 2022, light and dark mode" width="100%">

<sub>TCF7L2 in the DIAMANTE 2022 type 2 diabetes GWAS: LD with the lead in LocusZoom colours, gene track, karyotype and a known-loci track, in light and dark mode.</sub>

</div>

---

## Why manhatty

A static Manhattan plot hides most of a GWAS. An interactive one usually needs a server, a notebook or an upload.
manhatty turns summary statistics into a **plain folder of HTML and small data files**:

- double-click `index.html` and every analysis is there, as cards
- zoom from the genome to a single locus, see LD, genes and known loci
- copy the folder to a USB stick, a Dropbox or a supplementary-data zip; it still works

## Features

<table>
<tr>
<td width="50%" valign="top">

### 🗂 A site of plots
One main page lists every analysis as a card: a mini Manhattan plot, cases and controls, variant count, λ, known / novel
loci, build, LD populations and tags. You can search and sort the cards.

Annotate the plots with your own categories (reference panel, project, meta or single, public or private, ...).
The cards can then be coloured, grouped, sorted and filtered by any of them. Tick plots to select them; the look-up
then covers only the selection. The view is remembered in the browser.

The **Loci** tab merges the loci of every plot into shared regions (regions that overlap or lie within
`loci_merge_window`, 250 kb by default, are one locus). It shows
them in one genome-wide plot at their best P, with every locus's gene name under it (stacked so that none overlap; each
opens the plot with the best P at the lead variant), and in a table with the P and OR of the strongest variant of the region
in every plot, significant or not. The columns follow the plots shown in the Plots tab, and the table downloads as TSV.
A dataset added to the config is added at the next `manhatty build` (or `--across-only`).

</td>
<td width="50%"><img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/index.png" alt="Main page with one card per GWAS"></td>
</tr>
<tr>
<td width="50%"><img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/genome.png" alt="Genome-wide view"></td>
<td width="50%" valign="top">

### 🧭 Zoom anywhere
You can scroll, drag, Shift-drag a region, click a chromosome or double-click for the whole genome. **Known (●)** and
**novel (◆)** loci use colour-blind-safe blue and orange, and the novel loci are labelled. The genome view is
thinned so it opens quickly; zooming in loads every variant of the chromosome.

</td>
</tr>
<tr>
<td width="50%" valign="top">

### 🔬 Down to the locus
Zoom into a locus and its **LD with the lead** loads by itself (LocusZoom colours, with a switch between populations).
The page also shows a **gene track**, cytobands and your own region tracks (credible sets, ATAC peaks, published loci
…). Hovering a variant shows its rsID, position, alleles, P and r², with a crosshair through every track.

</td>
<td width="50%"><img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/locus.png" alt="Locus view with LD, genes and tooltip"></td>
</tr>
<tr>
<td width="50%"><img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/region.png" alt="Region view on chromosome 10"></td>
<td width="50%" valign="top">

### 🔎 Search by anything
You can search by gene, rsID, `chr:pos` or `chr:start-end`; gene names are suggested as you type (with a "did you mean"
for typos). Every view is a link: `manhattan.html#TCF7L2` or `#chr10:95000000-125000000` opens straight there. On the
main page, **Look up** gives an rsID's P in every plot, or the strongest variant of a gene or region in every plot
(`index.html#q=rs7903146`).

</td>
</tr>
<tr>
<td width="50%" valign="top">

### 📋 Loci table, locus panel, across datasets
The loci table has filters (known / novel / flagged), search and sort. The locus panel shows the lead, P, function
and any extra columns you choose. **Across datasets** lists the strongest variant of the region in every other GWAS
of the site, significant or not.

</td>
<td width="50%"><img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/panels.png" alt="Across datasets, loci table and locus panel"></td>
</tr>
<tr>
<td width="50%"><img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/venn.png" alt="Venn of shared loci"></td>
<td width="50%" valign="top">

### ⭕ Venns of analyses
This compares 2 to 4 analyses. Each overlap is either **the meta-analysis of those sets**, with loci *new by
combining* flagged, or simply **the loci the sets share**. Click a region to list its loci; each one opens its
plot zoomed to that locus. With more than 5 analyses, a matrix of shared loci replaces the circles.

</td>
</tr>
</table>

<details>
<summary><b>🌙 Dark mode</b> (click to expand)</summary>
<br>
<img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/index-dark.png" alt="Main page, dark mode">
<img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/genome-dark.png" alt="Genome view, dark mode">
<img src="https://raw.githubusercontent.com/AlsammanAlsamman/manhatty/main/docs/images/locus-dark.png" alt="Locus view, dark mode">
</details>

## Quick start

```bash
pip install manhatty     # or: pip install git+https://github.com/AlsammanAlsamman/manhatty
manhatty example-config > config.yaml       # edit: datasets, loci, known catalogue, LD, genes, options
manhatty build config.yaml                  # -> site/index.html + site/datasets/<id>/manhattan.html
```

Open `site/index.html`. That's it.

Try the demo, which uses synthetic data:

```bash
python examples/make_demo.py && manhatty build examples/demo_site.yaml
# open examples/demo_site/index.html
```

## Showcase: type 2 diabetes

The screenshots above come from four **public type 2 diabetes GWAS** (GRCh37, European ancestry):

| Plot | Study | Cases / controls | Loci |
|---|---|---|---|
| DIAMANTE 2022 | Mahajan et al. 2022, *Nat Genet*: DIAMANTE European meta-analysis | 80,154 / 853,816 | 207 |
| Xue 2018 | Xue et al. 2018, *Nat Commun* ([GCST006867](https://www.ebi.ac.uk/gwas/studies/GCST006867)) | 62,892 / 596,424 | 135 |
| FinnGen R12 | FinnGen release 12, T2D endpoint (lifted to GRCh37) | 82,878 / 403,489 | 306 |
| Scott 2017 (DIAGRAM) | Scott et al. 2017, *Diabetes* ([GCST004773](https://www.ebi.ac.uk/gwas/studies/GCST004773)) | 26,676 / 132,532 | 40 |

- **Loci and LD:** the loci, the lead variants and the LD with each lead (1000 Genomes EUR) come from the processed
  example data of [LYNXgwas](https://github.com/AlsammanAlsamman/LYNXgwas).
- **Known / novel:** for this showcase, a locus is "known" when it lies within 500 kb of a Scott 2017 locus. You
  can use any catalogue instead, such as the GWAS Catalog.
- **Script:** [`examples/t2d/make_t2d_inputs.py`](https://github.com/AlsammanAlsamman/manhatty/blob/main/examples/t2d/make_t2d_inputs.py) writes the manhatty inputs and
  config. The original summary statistics belong to their consortia and are not redistributed here.

```bash
python examples/t2d/make_t2d_inputs.py --zcache <overlap_cache> --zip lynxgwas-example-data-v4.zip -o t2d
cd t2d && manhatty build t2d.yaml
```

## All commands

```bash
manhatty build config.yaml                          # every plot of the config, the Venns and the main page
manhatty build config.yaml --only xue2018           # rebuild one plot; the others are left as they are
manhatty build config.yaml --venns-only             # recompute the Venns only
manhatty build config.yaml --across-only            # recompute only the "Across datasets" panels
manhatty build config.yaml --index-only             # main page only (title, annotations); no plot is rebuilt
manhatty build config.yaml --tables-only            # loci tables only (`locitables:`)
manhatty add site --id xue2018 --sumstats gwas.tsv.gz --loci loci.tsv --known known.tsv --ld ld.tsv --build GRCh37 --title "My GWAS"
manhatty add site --id finngen_r12 --sumstats finngen.tsv.gz --ann design=biobank --ann access=public   # with annotations
manhatty index site --title "My plots"              # rebuild the main page from the dataset folders
manhatty refresh site                               # new manhatty version: page code + lead rsIDs updated, data not rebuilt
manhatty sync site --to /path/to/shared/folder      # copy new or changed files to a mirror (e.g. Dropbox)
manhatty ld --loci loci.tsv --panel EUR=g1000_eur --panel EAS=g1000_eas -o ld.tsv   # LD with PLINK 1.9
manhatty single --sumstats gwas.tsv.gz --loci loci.tsv -o one.html                 # one file, no folder
manhatty serve site                                 # local web server; with it, users can add notes and highlights
manhatty user add site "Name" --image photo.png     # a person who can add notes (also: user ls site, user rm site "Name")
```

## Loci tables, notes and users

A `locitables:` entry in the config builds `locitables/<id>/locitable.html`: one reference table of the loci of several metas and their
cohorts, each analysis at its own lead (P, OR, 95% CI, direction, heterogeneity, EAF), the main lead (with a flag when it is the lead of
the preferred analysis, `main_lead:`), a Summary tab, and a formatted Excel download (two sheets, typed columns, progress bar). Every
P links to that analysis's Manhattan plot at the variant; Back returns to the table as it was. See the docstring of `manhatty/locitable.py`.
With the showcase data:

```yaml
locitables:
  - id: t2d_reference
    title: "T2D reference loci"
    window: 250000                   # loci of the members with `loci:` within this distance are one locus
    main_lead: [diamante2022]        # the row's lead comes from DIAMANTE when it has a locus there
    groups:
      - label: "Meta-analyses"
        members:
          - {id: diamante2022, label: "DIAMANTE 2022", kind: meta, sumstats: diamante2022.tsv.gz, loci: diamante2022_loci.tsv,
             plot: diamante2022, cases: 80154, controls: 853816}
          - {id: xue2018, label: "Xue 2018", kind: meta, sumstats: xue2018.tsv.gz, loci: xue2018_loci.tsv, plot: xue2018}
      - label: "Biobank"
        members:
          - {id: finngen_r12, label: "FinnGen R12", kind: cohort, sumstats: finngen_r12.tsv.gz, plot: finngen_r12}
```

**Notes and highlights.** The site's owner adds the people (`manhatty user add`, with a picture). Opening the site asks *who is opening?*;
the chosen person can then highlight loci and write notes, which everyone sees with the author's name, picture and time. Notes are a
small file database in `shared/notes/`: **one file per user**, so two people writing at once never touch the same file and a synced
folder (Dropbox, a network drive) never gets a conflicted copy. No server is needed: in Chrome or Edge, a page opened with a
double-click saves notes itself once the person clicks **Enable saving** and picks the site folder (asked once per browser).
`manhatty serve` also works. Browsers without folder access (Firefox, Safari) show the notes read-only. Builds and `sync` never copy or overwrite `shared/notes/`,
so serve the shared copy that people use. The Excel download adds the highlight and the notes of each locus.

## Inputs

- **Summary statistics:** columns are detected from the usual names (`chr/CHR/chromosome`, `pos/BP/base_pair_location`,
  `p/P/p_value`, optional `id/SNP/rsid/MARKER`), or set with `columns:` / `--chr-col` etc. Any build; chr 1-22, X, Y,
  MT. METAL-style `chr:pos[:a1:a2]` marker IDs work without position columns.
- **Loci:** `chr, start, end, p` are required; `lead_pos, lead_snp, gene, status (known | novel), flag` are optional.
  Any other column can be shown with `info_columns` / `table_columns`, filtered with `loci_where:` and renamed with
  `column_labels:`.
- **Known / novel:** a `status` column, or `known:` a catalogue (`chr, start[, end, source]`). A locus is known when
  it lies within `known_window` (500 kb) of an entry. `known_track:` also shows the catalogue as a track.
- **LD:** `lead, pop, chr, pos, r2`. `manhatty ld` writes this file from PLINK panels; for genome-wide panels, run it
  on a cluster.
- **rsIDs:** `rsids:` takes a PLINK `.bim` or a table (`chr, pos, rsid[, a1, a2]`), matched by position and alleles.
- **Genes and karyotype:** built in for hg19 / GRCh37 (GENCODE protein-coding genes, UCSC cytobands). For other
  builds, give `genes:` (`chr, start, end, strand, name`).
- **Tracks:** any number of region files (`chr, start, end[, label, color]`; BED with a header works), for the whole
  site (`tracks:`) or per dataset.
- **Comparing plots:** `compare: {with: <id>, window: 250000}` flags this plot's loci that have no locus of the
  other plot nearby, and the other plot's loci missing here. `loci_tracks:` shows another plot's loci as a track.
- **Numbers:** give `cases` and `controls`; manhatty adds the variant count and λ. `lambda:` overrides λ when the
  file holds only a subset of variants.
- **Annotations:** `annotations:` in the config defines the categories of the main page, each with a `label`, an
  `order` and optional `colors` (otherwise a colour-blind-checked palette of 8 colours, in order). Set the values per
  dataset (`annotations: {design: meta-analysis, access: public}`) or for many plots at once
  (`assign: {biobank: [finngen_r12, ukb]}`). A plot can have several values, e.g. a meta-analysis of several ancestries. After changing them, run
  `manhatty build config.yaml --index-only`.
- **Venns:** `venns:` in the config. In meta mode, each overlap is a meta-analysis (`regions: {"A&B": meta_ab}`).
  `mode: overlap` shows the sets' shared loci, with optional `categories:`. `mode: matrix` compares every plot with every
  other (shared / row only / column only), e.g. `{id: all_vs_all, mode: matrix, sets: all, color_by: design}` for the
  four T2D GWAS.
- **gnomAD (opt-in):** `gnomad:` adds the allele frequencies of the lead variants. Only the lead IDs are sent, and
  the answers are cached.

`manhatty example-config` prints a fully commented config.

## How it works: a site of plots

```
site/
  index.html                  main page: every plot as a card, plus a Venns tab
  catalog.js                  list of plots, rebuilt from the dataset folders (`manhatty index site`)
  shared/genes_<build>.js     gene track and karyotype, one per genome build
  shared/snps/                rsID -> chromosome index for the main page's look-up (written by build / refresh)
  shared/loci.js              every plot's loci merged into shared regions, P and OR in every plot (the Loci tab)
  datasets/<id>/
    manhattan.html            the viewer; reads only its own data/ folder
    data/meta.js|json         title, build, numbers, loci (known / novel), LD populations
    data/genome.js            thinned genome-wide points (fast first view)
    data/chr<N>.js            every variant of the chromosome, loaded when you zoom in below 25 Mb
    data/ld/<n>.js            r² of nearby variants with the lead of locus n, per population
    data/cross.js             the "Across datasets" panel
  venns/<id>/
    venn.html                 the interactive Venn
    data/venn.js|json         regions, loci, links
    data/loci.tsv             every locus of every region
```

The data files are small scripts (`manhatty.put(key, value)`), so the pages open with a double-click: browsers block
`fetch()` of local files but not script tags. The genome view keeps every variant with P < 5×10⁻³ and a smoothly
thinned share of the rest (all configurable). Once you zoom in, every variant is shown.

## Development

```bash
python -m venv .venv && .venv/Scripts/python -m pip install -e ".[dev]"
.venv/Scripts/python -m pytest -q && .venv/Scripts/ruff check src tests
```

The rule is that every feature a project needs is added here, in manhatty, and a project keeps only its data and its
config.

## License

[MIT](https://github.com/AlsammanAlsamman/manhatty/blob/main/LICENSE). The bundled hg19 reference data (UCSC cytobands, GENCODE genes) keep their own terms; see
[`src/manhatty/resources/hg19/SOURCES.txt`](src/manhatty/resources/hg19/SOURCES.txt).
