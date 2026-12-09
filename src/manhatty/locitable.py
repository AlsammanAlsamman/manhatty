"""LociTable: one reference table of loci across metas and their cohorts (config `locitables:`).

  <site>/locitables/<id>/locitable.html     two tabs: Summary and Loci; downloads a formatted Excel file (two sheets) or a TSV
  <site>/locitables/<id>/xlsx.js            the offline Excel writer the page uses (no server, no internet)
  <site>/locitables/<id>/data/locitable.js  everything the page shows
  <site>/locitables/<id>/data/locitable.json  summary for the main page (Tables tab)
  <site>/locitables/<id>/data/loci.tsv      the Loci table, flat
  <site>/locitables/<id>/cache/             the rows read from each summary statistics file (reused while the file is unchanged)

The loci are the loci of every member that has `loci:` (usually the metas), merged into regions: regions that overlap or lie within
`window` (default 250 kb) are one locus. Every member is reported at its OWN lead in the locus: its locus lead when it has a locus there,
otherwise its variant with the smallest P within the locus +- `lead_window` (default window / 2), with P, OR, CI ... of the risk allele of
that lead (`orient: risk`, default) or of the file's effect allele (`orient: file`). The row's main lead is the lead of the first
`main_lead` member that has a locus there (column `main_lead_label`, TRUE), else the best lead of the other loci sets (FALSE).

Config, one entry per table:

  locitables:
    - id: t2d_reference
      title: "T2D reference loci"
      description: "..."
      window: 250000
      orient: risk
      known: known_scott2017.tsv       # default: the site's `known:`; known = within known_window (default: the site's) of a published locus
      groups:
        - label: "Meta-analyses"
          members:
            - {id: diamante, label: "DIAMANTE 2022", kind: meta, sumstats: diamante2022.tsv.gz, loci: diamante2022_loci.tsv,
               cases: 80154, controls: 853816, direction_order: [cohort1, cohort2, cohort3]}
            - {id: finngen, label: "FinnGen R12", kind: cohort, sumstats: finngen_r12.tsv.gz, cases: 82878, controls: 403489}

kind: meta (P, OR, 95% CI, direction, I2, heterogeneity P, cohorts), mrmega (P, ancestry and residual heterogeneity P, lnBF, cohorts) or
cohort (P, OR, 95% CI, effect allele frequency, N). `plot: <dataset id>` links the member's P values to that Manhattan plot of the
site, zoomed to the variant. Columns are found by their usual names; `columns: {p: PVAL, ...}` overrides them and
`extra: [{column: INFO, label: "Imputation INFO", type: num3}]` adds any other column.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

from manhatty.build import _chr, head_sep, read_loci

STD = {"id": ["MARKER", "MarkerName", "SNP", "ID", "variant_id", "rsid", "SNPID"],
       "chr": ["CHR", "chrom", "chromosome", "#CHROM", "Chr"],
       "pos": ["POS", "BP", "position", "base_pair_location", "pos", "Position"],
       "ea": ["EA", "effect_allele", "Allele1", "A1", "EffectAllele", "ALT"],
       "nea": ["NEA", "other_allele", "Allele2", "A2", "OtherAllele", "non_effect_allele", "REF"],
       "beta": ["BETA", "Effect", "LOG_OR", "logOR", "b", "beta_0"],
       "se": ["SE", "StdErr", "standard_error", "se_0"],
       "or": ["OR", "odds_ratio"],
       "l95": ["L95", "OR_L95", "ci_lower", "lower_95", "OR_95L"],
       "u95": ["U95", "OR_U95", "ci_upper", "upper_95", "OR_95U"],
       "p": ["P", "p_value", "pvalue", "P-value", "PVAL", "P_VALUE", "P-value_association", "Pvalue"],
       "eaf": ["EAF", "effect_allele_frequency", "Freq1", "FRQ", "A1_FREQ", "EAF_pooled"],
       "n": ["N", "Nsample", "n_total", "N_total", "OBS_CT"],
       "direction": ["DIRECTION", "Direction"],
       "het_i2": ["HET_I2", "HetISq", "I2"],
       "het_p": ["HET_P", "HetPVal"],
       "n_cohorts": ["N_COHORTS", "Ncohort", "Ncohorts"],
       "p_anc_het": ["P-value_ancestry_het"],
       "p_res_het": ["P-value_residual_het"],
       "lnbf": ["lnBF"]}
# columns of each kind: (standard key, label, type); a column is shown only when the file has it (OR / CI also from BETA and SE)
KIND_COLS = {"meta": [("p", "P", "p"), ("or", "OR", "or"), ("ci", "95% CI", "ci"),
                      ("direction", "Direction", "dir"), ("het_i2", "I2 (%)", "num1"), ("het_p", "Het P", "p"), ("n_cohorts", "Cohorts", "int")],
             "mrmega": [("p", "P", "p"), ("p_anc_het", "Ancestry het P", "p"), ("p_res_het", "Residual het P", "p"), ("lnbf", "lnBF", "num2"),
                        ("n_cohorts", "Cohorts", "int"), ("n", "N", "int")],
             "cohort": [("p", "P", "p"), ("or", "OR", "or"), ("ci", "95% CI", "ci"), ("eaf", "EAF", "num3")]}
Z95 = 1.959963984540054


def _cols(header: list, given: dict | None) -> dict:
    """Standard key -> the file's column (case-insensitive; explicit `columns:` first)."""
    low = {c.lower(): c for c in header}
    out = {}
    for k, alts in STD.items():
        g = (given or {}).get(k)
        if g:
            if g not in header:
                raise ValueError(f"column {g!r} ({k}) is not in the file (columns: {', '.join(header)})")
            out[k] = g
            continue
        for a in alts:
            if a.lower() in low:
                out[k] = low[a.lower()]
                break
    return out


def _header(path) -> list:
    sep = head_sep(path)
    return list(pd.read_csv(path, sep=sep, nrows=0).columns), sep


def _sig(path) -> str:
    st = Path(path).stat()
    return f"{Path(path).resolve()}|{st.st_size}|{int(st.st_mtime)}"


def _intervals(R: list, pad: int) -> dict:
    """{chr: (starts, ends)} of the loci padded by `pad` bp, merged, as sorted arrays."""
    iv = {}
    for r in R:
        iv.setdefault(str(r["chr"]), []).append((max(0, r["s"] - pad), r["e"] + pad))
    out = {}
    for c, L in iv.items():
        L.sort()
        m = [list(L[0])]
        for s0, e0 in L[1:]:
            if s0 <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e0)
            else:
                m.append([s0, e0])
        out[c] = (np.array([x[0] for x in m]), np.array([x[1] for x in m]))
    return out


def extract(member: dict, iv: dict, cache: Path) -> tuple[pd.DataFrame, int, float]:
    """Every row of the member's file inside the loci (`iv` from _intervals), with standard column names plus `key` (chr:pos), `_chr` and
    `_pos`; plus the number of variants in the file and its genomic inflation λ (median P, every variant). Reused from `cache` while the file and the intervals are unchanged."""
    f = member["sumstats"]
    cf, jf = cache / f"{member['id']}.tsv", cache / f"{member['id']}.json"
    sig = _sig(f)
    ikey = hashlib.md5(json.dumps({c: [v[0].tolist(), v[1].tolist()] for c, v in sorted(iv.items())}).encode()).hexdigest()
    extra = [e["column"] for e in member.get("extra") or []]
    if cf.exists() and jf.exists():
        meta = json.loads(jf.read_text(encoding="utf-8"))
        if meta.get("sig") == sig and meta.get("intervals") == ikey and meta.get("columns") == member.get("columns") and meta.get("extra") == extra and "lambda" in meta:
            t = pd.read_csv(cf, sep="	", dtype=str, keep_default_na=False)
            t["_pos"] = t["_pos"].astype(int)
            return t, meta["n_variants"], meta["lambda"]
    header, sep = _header(f)
    m = _cols(header, member.get("columns"))
    if "p" not in m:
        raise ValueError(f"locitable member {member['id']}: no P column in {f}")
    if not ("chr" in m and "pos" in m) and "id" not in m:
        raise ValueError(f"locitable member {member['id']}: needs chr + pos columns or a chr:pos:... variant id ({f})")
    use = sorted(set(m.values()) | set(extra))
    inv = {v: k for k, v in m.items()}
    from manhatty.site import lambda_gc
    rows, n, P = [], 0, []
    for ch in pd.read_csv(f, sep=sep, dtype=str, usecols=use, chunksize=1_000_000, keep_default_na=False):
        n += len(ch)
        P.append(pd.to_numeric(ch[m["p"]], errors="coerce").to_numpy(np.float64))
        if "chr" in m and "pos" in m:
            cc, pp = _chr(ch[m["chr"]]), ch[m["pos"]]
        else:
            sp = ch[m["id"]].str.split(":", n=2, expand=True)
            cc, pp = _chr(sp[0].fillna("")), (sp[1] if sp.shape[1] > 1 else pd.Series("", index=ch.index))
        pos = pd.to_numeric(pp, errors="coerce").fillna(-1).astype(np.int64).to_numpy()
        cc = cc.to_numpy()
        hit = np.zeros(len(ch), bool)
        for c, (S, E) in iv.items():
            w = np.flatnonzero(cc == c)
            if not len(w):
                continue
            j = np.searchsorted(S, pos[w], "right") - 1
            ok = (j >= 0) & (pos[w] <= E[np.clip(j, 0, None)])
            hit[w[ok]] = True
        if hit.any():
            x = ch[hit].rename(columns={c: inv[c] for c in ch.columns if c in inv and c not in extra})
            x.insert(0, "_pos", pos[hit])
            x.insert(0, "_chr", cc[hit])
            x.insert(0, "key", x["_chr"] + ":" + x["_pos"].astype(str))
            rows.append(x)
    t = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["key", "_chr", "_pos"])
    P = np.concatenate(P) if P else np.array([])
    lam = round(lambda_gc(P[np.isfinite(P) & (P > 0) & (P <= 1)]), 4)
    del P
    cache.mkdir(parents=True, exist_ok=True)
    t.to_csv(cf, sep="	", index=False)
    jf.write_text(json.dumps({"sig": sig, "intervals": ikey, "n_variants": n, "columns": member.get("columns"), "extra": extra, "lambda": lam}),
                  encoding="utf-8")
    t["_pos"] = t["_pos"].astype(int)
    return t, n, lam


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _alleles(lead: str) -> set:
    a = str(lead).split(":")
    return {a[2].upper(), a[3].upper()} if len(a) >= 4 and a[2] and a[3] else set()


def _pick_row(t: pd.DataFrame, key: str, al: set):
    """The member's row at chr:pos `key`: the one with the lead's alleles, else the only one at that position."""
    x = t[t.key == key] if len(t) else t
    if not len(x):
        return None
    if al and "ea" in x and "nea" in x:
        y = x[[{str(a).upper(), str(b).upper()} == al for a, b in zip(x.ea, x.nea)]]
        if len(y):
            return y.iloc[0]
        return None
    return x.iloc[0] if len(x) == 1 else None


def _effect(r) -> tuple:
    """(beta, se) on the log-OR scale from BETA / SE, or OR with its CI, or OR with P."""
    b, se = _f(r.get("beta")), _f(r.get("se"))
    if b is None and _f(r.get("or")):
        b = math.log(_f(r.get("or")))
        lo, hi = _f(r.get("l95")), _f(r.get("u95"))
        if lo and hi and lo > 0:
            se = (math.log(hi) - math.log(lo)) / (2 * Z95)
    return b, se


def _flip_dir(d: str) -> str:
    return str(d).translate(str.maketrans("+-", "-+"))


def _regions(sets: dict, window: int) -> list[dict]:
    """Loci of every locus-defining member merged: overlapping or within `window` bp = one region."""
    def ck(c):
        return (0, int(c)) if str(c).isdigit() else (1, str(c))
    its = sorted([(l["chr"], l["s"], l["e"], mid, l) for mid, L in sets.items() for l in L], key=lambda t: (ck(t[0]), t[1], t[2]))
    out, cur = [], None
    for c, s, e, mid, l in its:
        if cur and c == cur["chr"] and s - window <= cur["e"]:
            cur["e"] = max(cur["e"], e)
            cur["hits"].append((mid, l))
            continue
        cur = {"chr": c, "s": s, "e": e, "hits": [(mid, l)]}
        out.append(cur)
    return out


def _stats(row, member: dict, orient: str, ea_to: str | None = None) -> dict:
    """One row -> P, OR, CI, EAF, direction ... For orient 'risk' the effect is turned to the allele with OR >= 1, unless `ea_to` names the
    allele to report (then turned to that one)."""
    b, se = _effect(row)
    ea, nea = str(row.get("ea") or "").upper(), str(row.get("nea") or "").upper()
    flip = False
    if ea_to:
        flip = bool(ea and ea != ea_to.upper())
    elif orient == "risk" and b is not None and b < 0:
        flip = True
    if flip:
        ea, nea = nea, ea
        b = -b if b is not None else b
    v = {"p": _f(row.get("p")), "ea": ea, "nea": nea}
    if b is not None:
        v["or"] = math.exp(b)
        if se:
            v["l95"], v["u95"] = math.exp(b - Z95 * se), math.exp(b + Z95 * se)
    f = _f(row.get("eaf"))
    if f is not None:
        v["eaf"] = 1 - f if flip else f
    if row.get("direction"):
        v["direction"] = _flip_dir(row["direction"]) if flip else str(row["direction"])
    for k in ("het_i2", "het_p", "n_cohorts", "n", "p_anc_het", "p_res_het", "lnbf"):
        if k in row and _f(row.get(k)) is not None:
            v[k] = _f(row[k])
    if v.get("het_i2") is not None:
        v["het_i2"] = max(0.0, v["het_i2"])   # METAL writes (Q - df) / Q unclamped; I2 is max(0, ...)
    for e in member.get("extra") or []:
        x = row.get(e["column"])
        v["x:" + e["column"]] = _f(x) if e.get("type", "text") != "text" and _f(x) is not None else x
    return v


def _vid(row) -> str:
    """Variant id of a row: the file's chr:pos:A:B id when it has one, else chr:pos:effect:other."""
    i = str(row.get("id") or "")
    if re.fullmatch(r"[0-9XYMT]+:\d+:[A-Za-z]+:[A-Za-z]+", i):
        return i
    return f"{row['_chr']}:{row['_pos']}:{str(row.get('ea') or '').upper()}:{str(row.get('nea') or '').upper()}".rstrip(":")


# columns of each analysis's band, after its own lead: (key, label, type)
LEAD_COLS = [("lead", "Lead SNP", "text"), ("pos", "Position", "pos"), ("ea", "Risk allele", "allele")]


PUB_STD = {"chr": "chr", "pos": "pos37", "rsid": "rsid", "gene": "gene", "p": "p", "or": "or", "allele": "allele", "new": "new_in_article"}


def _pub_cols(w: int, r2: float) -> list:
    kb = f"{w / 1000:g}"
    return [("rsid", "rsID", "text"), ("pos", "Position", "pos"), ("gene", "Gene", "text"), ("match", "Matched by", "text"), ("same", "Same lead SNP as ours", "bool"),
            ("best_rsid", "Our best SNP near it", "text"), ("best_pos", "Our best SNP position", "pos"), ("best_p", "Our best SNP P", "p"),
            ("best_or", "Our best SNP OR", "or"), ("best_from", "Our best SNP from", "text"),
            ("dist_locus_kb", "Distance to our locus (kb)", "num1"), ("dist_kb", "Distance to main lead (kb)", "num1"),
            ("r2", "r² with main lead", "num3"), ("r2_pop", "r² panel", "text"), ("p", "P (article)", "p"), ("or", "OR (article)", "or"),
            ("allele", "Effect allele", "allele"), ("new", "New in article", "bool"), ("n_mapped", f"Article loci within {kb} kb", "int"),
            ("n_ld", f"Article loci with r² ≥ {r2:g}", "int"), ("others", "Other article loci here", "text")]


NOVELTY_WINDOWS = list(range(100_000, 1_000_001, 50_000))
NOVELTY_R2 = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]


def _pub_ld(path, R: list, arts: list, reach: int, cache: Path) -> dict:
    """r² of each main lead with every article lead within `reach` bp: {(locus key, chr:pos): (max r², panel)} from a manhatty LD table
    (lead, pop, chr, pos, snp, r2; every SNP within 500 kb of each lead). Pairs not in the table have no r² (too far or not in the panel)."""
    want = {}
    for r in R:
        for A in arts:
            for a in A:
                if a["chr"] == str(r["chr"]).upper() and abs(a["pos"] - r["pos"]) <= reach:
                    want.setdefault(r["key"], set()).add((a["pos"], a["rsid"]))
    if not want:
        return {}
    k = hashlib.md5((_sig(path) + "|" + "|".join(f"{l}:{sorted(v)}" for l, v in sorted(want.items()))).encode()).hexdigest()
    f = cache / "published_ld.json"
    if f.exists():
        c = json.loads(f.read_text(encoding="utf-8"))
        if c.get("k") == k:
            return {tuple(x[0]): tuple(x[1]) for x in c["ld"]}
    out = {}
    for ch in pd.read_csv(path, sep="\t", chunksize=2_000_000, dtype={"lead": str, "pop": str, "chr": str, "snp": str}):
        ch = ch[ch["lead"].isin(want)]
        for lead, g in ch.groupby("lead"):
            pos = {p for p, _ in want[lead]}
            rsd = {s: p for p, s in want[lead] if s}
            for row in g[g["pos"].isin(pos) | g["snp"].isin(rsd)].itertuples():
                ap = row.pos if row.pos in pos else rsd[row.snp]
                kk = (lead, f"{row.chr}:{ap}")
                if kk not in out or row.r2 > out[kk][0]:
                    out[kk] = (float(row.r2), row.pop)
    cache.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps({"k": k, "ld": [[list(a), list(b)] for a, b in out.items()]}), encoding="utf-8")
    return out


def _ldist(r: dict, pos: int) -> int:
    """Distance (bp) from a position to a locus: 0 inside it, else to its nearer edge."""
    return 0 if r["s"] <= pos <= r["e"] else min(abs(pos - r["s"]), abs(pos - r["e"]))


def _match(r: dict, A: list, w: int, LD: dict, r2min: float, reach: int) -> tuple[dict | None, list, set]:
    """Article leads A against one locus of the table: an article lead belongs to the locus when it lies inside it or within `w` of it
    (the locus spans our significant SNPs), or has r² >= r2min with our main lead. Returns (the band's cells or None,
    [(distance to the locus, r²)] of every article lead within `reach`, indices of the matched article leads)."""
    here = []
    for i, a in enumerate(A):
        if a["chr"] != str(r["chr"]).upper() or _ldist(r, a["pos"]) > reach:
            continue
        q = LD.get((r["key"], f"{a['chr']}:{a['pos']}"))
        here.append((i, a, _ldist(r, a["pos"]), q))
    near = [(d, q[0] if q else None) for _, _, d, q in here]
    inw = sorted([h for h in here if h[2] <= w], key=lambda h: (h[2], abs(h[1]["pos"] - r["pos"])))
    inld = sorted([h for h in here if h[3] and h[3][0] >= r2min], key=lambda h: -h[3][0])
    if not inw and not inld:
        return None, near, set()
    show = (inw or inld)[0]
    a, q = show[1], show[3]
    rest = sorted({h[0]: h for h in inw + inld if h[0] != show[0]}.values(), key=lambda h: abs(h[1]["pos"] - r["pos"]))
    how = ("inside our locus" if show[2] == 0 else f"{show[2] / 1000:.0f} kb from our locus") if inw else f"r² {q[0]:.2f} with our main lead"
    hit = {**a, "match": how, "same": a["pos"] == r["pos"],
           "dist_kb": round((a["pos"] - r["pos"]) / 1000, 1), "dist_locus_kb": round(show[2] / 1000, 1), "r2": round(q[0], 4) if q else None,
           "r2_pop": q[1] if q else "", "in_window": bool(inw), "in_ld": bool(inld), "n_mapped": len(inw), "n_ld": len(inld),
           "others": ", ".join(f"{b['rsid'] or b['chr'] + ':' + str(b['pos'])} ({b['gene']}, {(b['pos'] - r['pos']) / 1000:+.0f} kb"
                               + (f", r² {qq[0]:.2f}" if qq else "") + ")" for _, b, _, qq in rest)}
    return hit, near, {h[0] for h in inw + inld}


def _article_only(pubs: list, window: int) -> list[dict]:
    """The article loci that match no locus of the table, merged across articles (leads within `window` of each other = one row)."""
    its = sorted([(a["chr"], a["pos"], x["id"], a) for x in pubs for i, a in enumerate(x["_A"]) if i not in x["_used"]],
                 key=lambda t: ((0, int(t[0])) if t[0].isdigit() else (1, t[0]), t[1]))
    out, cur = [], None
    for c, pos, pid, a in its:
        if cur and c == cur["chr"] and pos - cur["e"] <= window:
            cur["e"] = max(cur["e"], pos)
            cur["arts"].append((pid, a))
            continue
        cur = {"chr": c, "s": pos, "e": pos, "arts": [(pid, a)], "article_only": True}
        out.append(cur)
    for r in out:
        r["genes_a"] = list(dict.fromkeys(g.strip() for _, a in r["arts"] for g in re.split(r"[,/;]", a["gene"] or "") if g.strip()))
    return out


SIG = [(5e-8, "genome-wide"), (1e-5, "suggestive"), (2, "not significant")]


def _sig_class(p) -> str:
    if p is None or math.isnan(p):
        return "no data"
    return next(lab for t, lab in SIG if p < t)


def _published(spec: dict, R: list, cache: Path) -> tuple[list, dict, dict]:
    """`published:` loci tables of articles (known_loci columns by default), matched lead to lead: an article lead maps to a locus of the
    table when it lies within `window` (default `published_window`, 250 kb) of the locus's main lead, or (with `published_ld:`) when its r²
    with the main lead is >= `published_r2` (default 0.1; the highest r² of the LD table's panels). Per locus the band shows the article lead
    nearest the main lead within the window (else the one with the highest r²), with its distance, r² and the P / OR the article reported.
    Also returns, for the novelty plot, every article lead near each main lead: {(locus key, article id): [(distance bp, r² or None)]}."""
    from manhatty.site import _safe_id
    W = int(spec.get("published_window", 250_000))
    r2min = float(spec.get("published_r2", 0.1))
    reach = max([W, max(NOVELTY_WINDOWS)] + [int(x.get("window", W)) for x in spec.get("published") or []])
    arts = []
    for x in spec.get("published") or []:
        cm = {**PUB_STD, **(x.get("columns") or {})}
        t = pd.read_csv(x["loci"], sep=None, engine="python", dtype=str).fillna("")
        A = []
        for _, a in t.iterrows():
            try:
                A.append({"chr": str(a[cm["chr"]]).lower().removeprefix("chr").upper(), "pos": int(float(a[cm["pos"]])), "rsid": a.get(cm["rsid"], ""),
                          "gene": a.get(cm["gene"], ""), "p": _f(a.get(cm["p"])), "or": _f(a.get(cm["or"])), "allele": a.get(cm["allele"], ""),
                          "new": str(a.get(cm["new"], "")).strip().lower() in ("yes", "true", "1", "new")})
            except (ValueError, KeyError):
                continue
        arts.append(A)
    ldp = spec.get("published_ld")
    LD = _pub_ld(ldp, R, arts, reach, cache) if ldp else {}
    sets, hits, near = [], {}, {}
    for x, A in zip(spec.get("published") or [], arts):
        pid = _safe_id(x.get("id") or x.get("label"))
        w = int(x.get("window", W))
        used = set()
        for r in R:
            hit, near[(r["key"], pid)], u = _match(r, A, w, LD, r2min, reach)
            if hit:
                used |= u
                hits[(r["key"], pid)] = hit
        sets.append({"id": pid, "label": x.get("label") or pid, "short": x.get("short") or x.get("label") or pid, "window": w, "r2": r2min,
                     "_A": A, "_used": used, "_reach": reach,
                     "ld": bool(LD), "n": len(A), "mapped": len(used), "n_new": sum(a["new"] for a in A), "note": x.get("note", ""),
                     "unmapped": [f"{a['rsid'] or a['chr'] + ':' + str(a['pos'])} ({a['gene']}, chr{a['chr']}, P {a['p']:.1e})" if a["p"] else
                                  f"{a['rsid']} ({a['gene']}, chr{a['chr']})" for i, a in enumerate(A) if i not in used]})
    return sets, hits, near


def _novelty(R: list, pubs: list, near: dict) -> dict:
    """How many of the table's novel loci have no article lead near them: by lead-to-lead distance (NOVELTY_WINDOWS) and by r² with the main
    lead (NOVELTY_R2), per article and for any article."""
    nov = [r for r in R if r.get("status") == "novel"]
    ids = [x["id"] for x in pubs]
    series = [(x["short"], [x["id"]]) for x in pubs] + ([("Any article", ids)] if len(ids) > 1 else [])

    def still(r, members, ok):
        return not any(ok(d, q) for m in members for d, q in near.get((r["key"], m), []))
    W = pubs[0]["window"] if pubs else 250_000
    t = pubs[0]["r2"] if pubs else 0.1
    return {"n_novel": len(nov), "windows": NOVELTY_WINDOWS, "r2": NOVELTY_R2, "window": W, "r2_min": t, "ld": any(x["ld"] for x in pubs),
            "series": [{"label": lab, "ids": mm,
                        "by_window": [sum(still(r, mm, lambda d, q, w=w: d <= w) for r in nov) for w in NOVELTY_WINDOWS],
                        "by_r2": [sum(still(r, mm, lambda d, q, v=v: q is not None and q >= v) for r in nov) for v in NOVELTY_R2],
                        "by_both": [sum(still(r, mm, lambda d, q, w=w: d <= w or (q is not None and q >= t)) for r in nov) for w in NOVELTY_WINDOWS],
                        "at_window": sum(still(r, mm, lambda d, q: d <= W) for r in nov),
                        "at_r2": sum(still(r, mm, lambda d, q: q is not None and q >= t) for r in nov),
                        "at_either": sum(still(r, mm, lambda d, q: d <= W or (q is not None and q >= t)) for r in nov),
                        "lost": [r["gene"] for r in nov if not still(r, mm, lambda d, q: d <= W)]} for lab, mm in series]}


def build_locitable(spec: dict, site: Path, opts: dict, rsids=None, threads: int = 4) -> Path:
    """Compute one table and write <site>/locitables/<id>/. Each analysis is reported at its own lead in the locus (its locus lead when it
    has a locus there, else its smallest P within the locus +- `lead_window`); the row's main lead is the lead of the first `main_lead`
    analysis that has a locus there (flag "Higher lead" TRUE), else the best lead of the loci sets (FALSE)."""
    from manhatty.site import _js, _safe_id, assign_status, read_rsids
    tid = _safe_id(spec.get("id") or "locitable")
    out = Path(site) / "locitables" / tid
    window = int(spec.get("window", 250_000))
    pad = int(spec.get("lead_window", window // 2))
    orient = spec.get("orient", "risk")
    groups = spec.get("groups") or []
    # groups with `last: true` come after the published loci (other analyses shown for reference, e.g. cohorts not in the metas)
    groups = [g for g in groups if not g.get("last")] + [g for g in groups if g.get("last")]
    npre = sum(not g.get("last") for g in groups)
    shift = 1 if spec.get("published") else 0
    members = []
    for gi, g in enumerate(groups):
        for m in g.get("members") or []:
            m = dict(m)
            m["id"] = _safe_id(m.get("id") or m.get("label"))
            m["label"] = m.get("label") or m["id"]
            m["short"] = m.get("short") or m["label"]
            if m.get("plot") and not (Path(site) / "datasets" / str(m["plot"]) / "manhattan.html").exists():
                print(f"locitable {tid}: member {m['id']}: no plot datasets/{m['plot']}/ in the site; its P values will not link", flush=True)
                m["plot"] = None
            m["kind"] = m.get("kind", "cohort")
            if m["kind"] not in KIND_COLS:
                raise ValueError(f"locitable {tid}: member {m['id']}: kind must be meta, mrmega or cohort")
            m["group"] = gi + (shift if gi >= npre else 0)
            m["last"] = gi >= npre
            members.append(m)
    ids = [m["id"] for m in members]
    if len(set(ids)) != len(ids):
        raise ValueError(f"locitable {tid}: member ids must be unique")
    main = spec.get("main_lead") or []
    main = [main] if isinstance(main, str) else list(main)
    for x in main:
        if x not in ids:
            raise ValueError(f"locitable {tid}: main_lead {x!r} is not a member id")
    # loci and regions
    sets = {}
    for m in members:
        if m.get("loci"):
            sets[m["id"]] = read_loci(m["loci"], m.get("loci_columns"), None, m.get("loci_where"))
            for l in sets[m["id"]]:
                l["al"] = _alleles(l["lead"])
    if not sets:
        raise ValueError(f"locitable {tid}: no member has `loci:`")
    labels = {m["id"]: m["short"] for m in members}
    R = _regions(sets, window)
    for r in R:
        r["own"] = {}
        for mid, l in r["hits"]:
            if mid not in r["own"] or l["p"] < r["own"][mid]["p"]:
                r["own"][mid] = l
        pref = next((x for x in main if x in r["own"]), None)
        r["higher"] = pref is not None if main else None
        r["ref"] = pref or min(r["own"], key=lambda x: r["own"][x]["p"])
        best = r["own"][r["ref"]]
        r.update(lead=best["lead"], pos=best["pos"], al=best["al"], gene=best["gene"], p=best["p"], key=f"{r['chr']}:{best['pos']}")
        r["genes"] = sorted({l["gene"] for _, l in r["hits"]} - {r["gene"]})
    known = spec.get("known", opts.get("known"))
    if known and str(known).lower() not in ("none", "false", "no"):
        assign_status(R, known, int(spec.get("known_window") or opts.get("known_window") or 500_000))
    cache = out / "_cache"   # not mirrored
    pubs, pub, near = _published(spec, R, cache)
    # the article loci that match none of ours: one row each, every analysis at its best P within `published_window` of the article lead
    # (else its SNP nearest the article lead within `published_far`)
    PW, far = int(spec.get("published_window", 250_000)), int(spec.get("published_far", 500_000))
    PR = _article_only(pubs, PW) if pubs and spec.get("published_rows", True) else []
    for r in PR:
        r["pos"] = r["arts"][0][1]["pos"]
    if PR and known and str(known).lower() not in ("none", "false", "no"):
        assign_status(PR, known, int(spec.get("known_window") or opts.get("known_window") or 500_000))
    iv = _intervals(R + [{"chr": r["chr"], "s": r["s"] - max(0, far - pad), "e": r["e"] + max(0, far - pad)} for r in PR], pad)
    print(f"locitable {tid}: {len(R)} loci from {', '.join(sets)}; reading {len(members)} files in the loci (+- {pad:,} bp)", flush=True)
    with ThreadPoolExecutor(max(1, threads)) as ex:
        res = dict(zip(ids, ex.map(lambda m: extract(m, iv, cache), members)))
    by = {}
    for m in members:
        t, m["n_variants"], lam = res[m["id"]]
        m["lambda"] = float(m["lambda"]) if m.get("lambda") is not None else lam   # `lambda:` in the spec overrides
        nc, nk = m.get("cases"), m.get("controls")
        m["lambda1000"] = round(1 + (m["lambda"] - 1) * 500 * (1 / nc + 1 / nk), 4) if nc and nk and m["lambda"] == m["lambda"] else None
        t = t.assign(_p=pd.to_numeric(t["p"], errors="coerce") if "p" in t else np.nan)
        by[m["id"]] = {c: g.sort_values("_pos") for c, g in t.groupby("_chr")}
        print(f"  {m['id']}: {len(t):,} variants in the loci, {m['n_variants']:,} in the file", flush=True)
    # each analysis's own lead in each locus, and every analysis at the main lead (for the summary)
    own, at_main = {}, {}
    for r in R:
        lo, hi = r["s"] - pad, r["e"] + pad
        for m in members:
            g = by[m["id"]].get(str(r["chr"]))
            if g is None or not len(g):
                continue
            x = g[(g._pos >= lo) & (g._pos <= hi)]
            if not len(x):
                continue
            row = None
            if m["id"] in r["own"]:
                l = r["own"][m["id"]]
                row = _pick_row(x, f"{r['chr']}:{l['pos']}", l["al"])
            if row is None:
                y = x[x._p.notna()]
                row = y.loc[y._p.idxmin()] if len(y) else None
            if row is not None:
                v = _stats(row, m, orient)
                v.update(lead=_vid(row), pos=int(row["_pos"]), chr=str(r["chr"]), locus=m["id"] in r["own"])
                own[(r["key"], m["id"])] = v
            mr = _pick_row(x, r["key"], r["al"])
            if mr is not None:
                at_main[(r["key"], m["id"])] = mr
    # the main lead's alleles (risk allele in the analysis it comes from)
    for r in R:
        v = own.get((r["key"], r["ref"]))
        r["ea"], r["nea"] = (v["ea"], v["nea"]) if v and v["pos"] == r["pos"] else ("", "")
    keys = {r["key"] for r in R}
    for r in PR:
        leads = np.array([a["pos"] for _, a in r["arts"]])
        cand = {}
        for m in members:
            g = by[m["id"]].get(str(r["chr"]))
            if g is None or not len(g):
                continue
            y = g[(g._pos >= r["s"] - PW) & (g._pos <= r["e"] + PW) & g._p.notna()]
            for q in R:   # never borrow the signal of one of our loci: SNPs inside our loci are left out
                if str(q["chr"]) == str(r["chr"]):
                    y = y[(y._pos < q["s"]) | (y._pos > q["e"])]
            if len(y):
                row, nearest = y.loc[y._p.idxmin()], False
            else:
                z = g[(g._pos >= r["s"] - far) & (g._pos <= r["e"] + far)]
                if not len(z):
                    continue
                d = np.abs(z._pos.to_numpy()[:, None] - leads[None, :]).min(axis=1)
                row, nearest = z.iloc[int(np.argmin(d))], True
            v = _stats(row, m, orient)
            v.update(lead=_vid(row), pos=int(row["_pos"]), chr=str(r["chr"]), locus=False, nearest=nearest)
            cand[m["id"]] = v
        pref = next((x for x in main if x in cand and not cand[x]["nearest"]), None) or next((x for x in main if x in cand), None)
        if pref is None:
            pool = [x for x in sets if x in cand] or list(cand)
            pref = min(pool, key=lambda x: cand[x]["p"] if cand[x]["p"] is not None else 2) if pool else None
        r["own"], r["hits"], r["higher"], r["ref"] = {}, [], (pref in main) if main else None, pref
        if pref:
            b = cand[pref]
            r.update(lead=b["lead"], pos=b["pos"], al=_alleles(b["lead"]), p=b["p"], ea=b["ea"], nea=b["nea"])
        else:
            r.update(lead="", al=set(), p=None, ea="", nea="")
        r["gene"] = ", ".join(r["genes_a"][:2])
        r["genes"] = r["genes_a"][2:]
        key = f"{r['chr']}:{r['pos']}"
        while key in keys:   # never two rows with one key (notes are kept by key)
            key += "+"
        keys.add(key)
        r["key"] = key
        r["nearest"] = [labels[mid] for mid, v in cand.items() if v["nearest"]]
        for mid, v in cand.items():
            own[(key, mid)] = v
            g = by[mid].get(str(r["chr"]))
            mr = _pick_row(g[g._pos == r["pos"]], f"{r['chr']}:{r['pos']}", r["al"]) if g is not None else None
            if mr is not None:
                at_main[(key, mid)] = mr
        for x in pubs:
            hit, _, _ = _match(r, x["_A"], x["window"], {}, x["r2"], x["_reach"])
            if hit:
                pub[(key, x["id"])] = hit
    ALL = R + PR
    # per matched article lead: our best SNP near it (smallest P within `published_window`, in the analysis of our main lead)
    mby, rby = {m["id"]: m for m in members}, {r["key"]: r for r in ALL}
    for (key, pid), h in pub.items():
        r = rby.get(key)
        mid = r and r.get("ref")
        g = by.get(mid, {}).get(str(r["chr"])) if mid else None
        if g is None or not len(g):
            continue
        y = g[((g._pos - h["pos"]).abs() <= PW) & g._p.notna()]
        if not len(y):
            continue
        b = y.loc[y._p.idxmin()]
        v = _stats(b, mby[mid], orient)
        h.update(best_lead=_vid(b), best_pos=int(b["_pos"]), best_p=v["p"], best_or=round(v["or"], 6) if v.get("or") is not None else None,
                 best_from=labels[mid])
    # rsIDs of every lead shown
    rs = {}
    if rsids:
        want = {}
        for r in ALL:
            want[f"{r['chr']}:{r['pos']}"] = (r["chr"], r["pos"], ":".join(sorted(r["al"])) if len(r["al"]) == 2 else "")
        for v in own.values():
            a = v["lead"].split(":")
            want.setdefault(f"{v['chr']}:{v['pos']}", (v["chr"], v["pos"], ":".join(sorted(a[2:4])) if len(a) >= 4 else ""))
        for (key, _), h in pub.items():
            if h.get("best_pos"):
                a = h["best_lead"].split(":")
                want.setdefault(f"{a[0]}:{h['best_pos']}", (a[0], h["best_pos"], ":".join(sorted(a[2:4])) if len(a) >= 4 else ""))
        keys = sorted(want)
        w = pd.DataFrame([want[k] for k in keys], columns=["chr", "pos", "id"])
        rcache = cache / "rsids.json"
        rk = hashlib.md5((_sig(rsids) + "|" + "|".join(f"{k}:{want[k][2]}" for k in keys)).encode()).hexdigest()
        if rcache.exists() and json.loads(rcache.read_text(encoding="utf-8")).get("k") == rk:
            rs = json.loads(rcache.read_text(encoding="utf-8"))["rs"]
        else:
            rs = dict(zip(keys, read_rsids(rsids, w)))
            cache.mkdir(parents=True, exist_ok=True)
            rcache.write_text(json.dumps({"k": rk, "rs": rs}), encoding="utf-8")
    for h in pub.values():
        if h.get("best_pos"):
            h["best_rsid"] = rs.get(f"{h['best_lead'].split(':')[0]}:{h['best_pos']}") or h["best_lead"]
    # columns: locus block, then one band per analysis (its own lead first)
    flag_label = spec.get("main_lead_label") or (f"Higher lead ({'/'.join(labels[x] for x in main)})" if main else "")
    cols = [("n", "#", "int"), ("gene", "Gene", "gene"), ("status", "Known / novel", "status")] + (
        [("source", "Locus from", "text")] if PR else []) + [("chr", "Chr", "chr"), ("start", "Start", "pos"),
            ("end", "End", "pos"), ("size_kb", "Size (kb)", "num1"), ("lead", "Main lead", "text"), ("rsid", "Main lead rsID", "text"),
            ("mpos", "Main lead position", "pos"), ("ea", "Risk allele", "allele"), ("nea", "Other allele", "allele"), ("lead_from", "Main lead from", "text"),
            ("higher", flag_label, "bool"), ("main_p", "Main lead P", "p"),
            ("our_sig", "In our data (main lead P)", "text")] + ([("search", f"Nearest SNP used (none within {PW / 1000:g} kb)", "text")] if PR else []) + [
            ("locus_in", "Locus in", "text")] + [
            c for x in pubs for c in [(f"pub:{x['id']}", f"{x['short']} within {x['window'] / 1000:g} kb", "bool")] +
            ([(f"publd:{x['id']}", f"{x['short']} r² ≥ {x['r2']:g}", "bool")] if x["ld"] else []) +
            [(f"pubs:{x['id']}", f"{x['short']}: same lead SNP", "bool")]] + [("other_genes", "Other gene names", "text")]
    if not rs:
        cols = [c for c in cols if c[0] != "rsid"]
    if not main:
        cols = [c for c in cols if c[0] != "higher"]
    C = [{"key": k, "label": lab, "type": t, "band": -1} for k, lab, t in cols]
    bands = []

    def member_band(m):
        have = set().union(*[set(v) for (key, mid), v in own.items() if mid == m["id"]] or [set()])
        if "l95" in have:
            have.add("ci")
        lc = [c for c in LEAD_COLS if m["kind"] != "mrmega" or c[0] != "ea"]
        if rs:
            lc.insert(1, ("rsid", "rsID", "text"))
        mc = lc + [(k, lab, t) for k, lab, t in KIND_COLS[m["kind"]] if k in have]
        mc += [("x:" + e["column"], e.get("label", e["column"]), e.get("type", "text")) for e in m.get("extra") or []]
        mc += [("is_main", "Is main lead", "bool")]
        if m["id"] in sets:
            mc += [("locus", "Locus here", "bool")]
        bands.append({"member": m["id"], "label": m["label"], "group": m["group"], "kind": m["kind"], "n": len(mc), "plot": m.get("plot"),
                      "cases": m.get("cases"), "controls": m.get("controls"), "order": m.get("direction_order") or []})
        C.extend({"key": f"{m['id']}|{k}", "label": lab, "type": t, "band": len(bands) - 1} for k, lab, t in mc)
    for m in members:
        if not m["last"]:
            member_band(m)
    if pubs:   # the articles' loci: one group after the analyses (before any `last` group), one band per article
        groups = groups[:npre] + [{"label": spec.get("published_label", "Published loci"), "note": ""}] + groups[npre:]
        for x in pubs:
            pc = [c for c in _pub_cols(x["window"], x["r2"]) if x["ld"] or c[0] not in ("r2", "r2_pop", "n_ld")]
            bands.append({"member": x["id"], "label": x["label"], "group": npre, "kind": "published", "n": len(pc), "plot": None})
            C += [{"key": f"{x['id']}|{k}", "label": lab, "type": t, "band": len(bands) - 1} for k, lab, t in pc]
    for m in members:
        if m["last"]:
            member_band(m)
    pshort = {x["id"]: x["short"] for x in pubs}
    rows = []
    for n, r in enumerate(ALL, 1):
        po = r.get("article_only")
        base = {"n": n, "gene": r["gene"], "status": r.get("status", ""), "source": ("Article only: " + ", ".join(dict.fromkeys(pshort[pid] for pid, _ in r["arts"]))) if po else "Our loci", "chr": r["chr"],
                "start": r["s"], "end": r["e"], "size_kb": round((r["e"] - r["s"]) / 1000, 1), "lead": r["lead"],
                "rsid": rs.get(f"{r['chr']}:{r['pos']}", ""), "mpos": r["pos"], "ea": r["ea"],
                "nea": r["nea"], "lead_from": labels.get(r["ref"], ""), "higher": r["higher"], "main_p": r["p"], "our_sig": _sig_class(r["p"]),
                "search": ", ".join(r.get("nearest") or []) if po else None,
                "locus_in": ", ".join(labels[x] for x in sets if x in r["own"]), "other_genes": ", ".join(r["genes"])}
        for x in pubs:
            h = pub.get((r["key"], x["id"])) or {}
            base[f"pub:{x['id']}"] = bool(h.get("in_window"))
            base[f"publd:{x['id']}"] = bool(h.get("in_ld"))
            base[f"pubs:{x['id']}"] = bool(h.get("same"))
        row = []
        for c in C:
            if c["band"] < 0:
                row.append(base.get(c["key"]))
                continue
            mid, k = c["key"].split("|", 1)
            if bands[c["band"]]["kind"] == "published":
                row.append((pub.get((r["key"], mid)) or {}).get(k))
                continue
            v = own.get((r["key"], mid))
            if v is None:
                row.append(None)
            elif k == "rsid":
                row.append(rs.get(f"{v['chr']}:{v['pos']}", ""))
            elif k == "ci":
                row.append(f"{v['l95']:.2f}–{v['u95']:.2f}" if v.get("l95") is not None else None)   # one cell: "low–high"
            elif k == "is_main":
                row.append(v["pos"] == r["pos"] and _alleles(v["lead"]) in (r["al"], set()))
            else:
                x = v.get(k)
                row.append(round(x, 6) if isinstance(x, float) and c["type"] in ("or", "num1", "num2", "num3") else x)
        rows.append(row)
    # summary: every cohort against the meta-analysis of its group, both at the main lead (same allele)
    def gmeta(gi):
        return next((m for m in members if m["group"] == gi and m["kind"] in ("meta", "mrmega")), None)
    dirs = []
    for m in members:
        ref = gmeta(m["group"])
        if m["kind"] != "cohort" or not ref:
            continue
        n = same = nom = gws = 0
        for r in R:
            a, b = at_main.get((r["key"], m["id"])), at_main.get((r["key"], ref["id"]))
            if a is None or b is None or not r["ea"]:
                continue
            sa, sb = _stats(a, m, orient, r["ea"]), _stats(b, ref, orient, r["ea"])
            if sa.get("or") is None or sb.get("or") is None:
                continue
            n += 1
            s = (sa["or"] > 1) == (sb["or"] > 1)
            same += s
            nom += s and (sa.get("p") or 1) < 0.05
            gws += (sa.get("p") or 1) < 5e-8
        dirs.append({"member": m["label"], "meta": ref["label"], "group": groups[m["group"]].get("label", ""), "n": n, "same": same,
                     "same_pct": round(100 * same / n, 1) if n else None, "nominal_same": nom, "gws": gws})
    combos = {}
    for r in R:
        k = " + ".join(labels[x] for x in sets if x in r["own"])
        combos[k] = combos.get(k, 0) + 1
    summ = {"id": tid, "title": spec.get("title") or tid, "description": spec.get("description", ""), "date": date.today().isoformat(),
            "window": window, "lead_window": pad, "orient": orient, "n_loci": len(R), "known": sum(r.get("status") == "known" for r in R),
            "novel": sum(r.get("status") == "novel" for r in R), "has_status": any(r.get("status") for r in R),
            "main_lead": [labels[x] for x in main], "main_label": flag_label, "n_higher": sum(bool(r["higher"]) for r in R),
            "groups": [{"label": g.get("label", f"Group {i + 1}"), "note": g.get("note", "")} for i, g in enumerate(groups)],
            "members": [{"id": m["id"], "label": m["label"], "group": m["group"], "kind": m["kind"], "plot": m.get("plot"), "cases": m.get("cases"),
                         "controls": m.get("controls"), "n_variants": m["n_variants"],
                         "lambda": m["lambda"], "lambda1000": m["lambda1000"], "loci": len(sets.get(m["id"], [])) if m["id"] in sets else None,
                         "direction_order": m.get("direction_order") or [], "file": Path(m["sumstats"]).name, "note": m.get("note", "")}
                        for m in members],
            "loci_sets": [labels[x] for x in sets], "combos": sorted(combos.items(), key=lambda kv: -kv[1]), "direction": dirs,
            "notes": spec.get("notes") or [],
            "published": [{**{k: x[k] for k in ("label", "short", "window", "r2", "ld", "n", "mapped", "n_new", "unmapped", "note")},
                           **{f"{k}{sfx}": sum(bool((pub.get((r["key"], x["id"])) or {}).get(f)) and (k == "loci" or r.get("status") == k) for r in R)
                              for k in ("loci", "known", "novel") for sfx, f in (("", "in_window"), ("_ld", "in_ld"), ("_same", "same"))},
                           "only": {lab: sum(_sig_class(r["p"]) == lab and any(pid == x["id"] for pid, _ in r["arts"]) for r in PR)
                                    for lab in ("genome-wide", "suggestive", "not significant", "no data")},
                           "n_only": sum(any(pid == x["id"] for pid, _ in r["arts"]) for r in PR)} for x in pubs],
            "article_only": {"n": len(PR), "window": PW, "far": far,
                             "by": {lab: sum(_sig_class(r["p"]) == lab for r in PR) for lab in ("genome-wide", "suggestive", "not significant", "no data")},
                             "nearest": sum(bool(r.get("nearest")) for r in PR)} if PR else None,
            "novelty": _novelty(R, pubs, near) if pubs and any(r.get("status") for r in R) else None}
    data = {**summ, "columns": C, "bands": bands, "rows": rows}
    (out / "data").mkdir(parents=True, exist_ok=True)
    _js(out / "data" / "locitable.js", "locitable", data)
    (out / "data" / "locitable.json").write_text(json.dumps(summ, indent=1, ensure_ascii=False), encoding="utf-8")
    flat = [("" if c["band"] < 0 else re.sub(r"\W+", "_", bands[c["band"]]["label"]).strip("_") + "_") + (re.sub(r"\W+", "_", c["label"]).strip("_") or "Locus_no")
            for c in C]
    pd.DataFrame(rows, columns=flat).to_csv(out / "data" / "loci.tsv", sep="\t", index=False)
    for name in ("locitable.html", "xlsx.js"):
        (out / name).write_text(resources.files("manhatty").joinpath(name).read_text(encoding="utf-8"), encoding="utf-8")
    print(f"locitable {tid}: {len(R)} loci + {len(PR)} article-only loci ({summ['n_higher']} with the {flag_label or 'best'} lead), {len(C)} columns -> {out / 'locitable.html'}",
          flush=True)
    return out / "locitable.html"
