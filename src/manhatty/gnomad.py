"""Allele frequencies of lead variants from the gnomAD GraphQL API (https://gnomad.broadinstitute.org/api).

Only the lead variants' IDs (chr-pos-ref-alt or an rsID) are sent; answers are cached in <site>/_cache/gnomad_<dataset>.json so every
variant is asked once. Populations: AFR (afr), EUR (nfe, non-Finnish European), EAS (eas), AMR (amr); frequencies combine the genome and
exome data of the release ((AC genome + AC exome) / (AN genome + AN exome)).
"""
from __future__ import annotations

import json
import time
import urllib.error
import urllib.request
from pathlib import Path

API = "https://gnomad.broadinstitute.org/api"
POPS = {"AFR": "afr", "EUR": "nfe", "EAS": "eas", "AMR": "amr"}
DATASETS = {"hg19": "gnomad_r2_1", "hg38": "gnomad_r4"}
_F = "variant_id ref alt rsids genome { populations { id ac an } } exome { populations { id ac an } }"


def page(dataset: str, variant_id: str = "", chrom: str = "", pos: int = 0) -> str:
    """Link to the gnomAD browser: the variant page when its ID is known, else a 1-bp region page (works for any variant)."""
    if variant_id:
        return f"https://gnomad.broadinstitute.org/variant/{variant_id}?dataset={dataset}"
    return f"https://gnomad.broadinstitute.org/region/{chrom}-{pos}-{pos}?dataset={dataset}"


class RateLimited(Exception):
    pass


def _post(query: str, tries: int = 5, wait: int = 120) -> dict:
    """POST a query; gnomAD answers its rate limit with HTTP 400 "Query rate limit exceeded": wait `wait` s and retry (up to 10 times)."""
    req = urllib.request.Request(API, data=json.dumps({"query": query}).encode(),
                                 headers={"Content-Type": "application/json", "User-Agent": "manhatty"})
    limited = 0
    k = 0
    while k < tries:
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace")
            if "rate limit" in body.lower() or e.code == 429:
                limited += 1
                if limited > 10:
                    raise RateLimited(body[:200]) from e
                print(f"gnomAD rate limit: waiting {wait} s ({limited}/10)", flush=True)
                time.sleep(wait)
                continue
            e.body = body
            k += 1
            if e.code in (502, 503, 504) and k < tries:
                time.sleep(10 * (k + 1))
                continue
            raise
        except urllib.error.URLError:
            k += 1
            if k < tries:
                time.sleep(10 * (k + 1))
                continue
            raise
    return {}


def _rec(v: dict) -> dict:
    af, an = {}, {}
    for name, pid in POPS.items():
        ac_ = an_ = 0
        for part in ("genome", "exome"):
            for p in ((v.get(part) or {}).get("populations") or []):
                if p["id"] == pid:
                    ac_ += p["ac"] or 0
                    an_ += p["an"] or 0
        af[name] = round(ac_ / an_, 5) if an_ else None
        an[name] = an_
    return {"id": v["variant_id"], "ref": v.get("ref"), "alt": v.get("alt"), "rsids": v.get("rsids") or [], "af": af, "an": an}


def lookup(variants: list[dict], cache_file: Path, dataset: str = "gnomad_r2_1", batch: int = 10, pause: float = 8.0) -> dict:
    """variants: dicts with chr, pos and either a1 + a2 (either order) or rsid; key = "chr:pos:a1:a2" or the rsID.
    Returns {key: record or {"found": False}} with af = frequency of the alt allele per population."""
    cache_file = Path(cache_file)
    cache = json.loads(cache_file.read_text(encoding="utf-8")) if cache_file.exists() else {}
    cache = {k: v for k, v in cache.items() if "rate limit" not in str(v.get("error", "")).lower()}   # ask again
    todo = [v for v in variants if v["key"] not in cache]

    def query(part):
        q = []
        for j, v in enumerate(part):
            if v.get("a1") and v.get("a2"):
                q.append(f'v{j}a: variant(variantId: "{v["chr"]}-{v["pos"]}-{v["a1"]}-{v["a2"]}", dataset: {dataset}) {{ {_F} }}')
                q.append(f'v{j}b: variant(variantId: "{v["chr"]}-{v["pos"]}-{v["a2"]}-{v["a1"]}", dataset: {dataset}) {{ {_F} }}')
            elif v.get("rsid"):
                q.append(f'v{j}a: variant(rsid: "{v["rsid"]}", dataset: {dataset}) {{ {_F} }}')
        return (_post("query {" + " ".join(q) + "}") or {}).get("data") or {}

    for i in range(0, len(todo), batch):
        part = todo[i:i + batch]
        try:
            d = query(part)
            res = [d.get(f"v{j}a") or d.get(f"v{j}b") for j in range(len(part))]
        except urllib.error.HTTPError as e:
            if e.code != 400:
                raise
            res = []   # a malformed ID makes the whole request fail: ask one by one
            for v in part:
                try:
                    d = query([v])
                    res.append(d.get("v0a") or d.get("v0b"))
                except urllib.error.HTTPError as e1:
                    if e1.code != 400:
                        raise
                    res.append({"_error": getattr(e1, "body", "")[:300]})
        for v, hit in zip(part, res):
            if hit and "_error" in hit:
                cache[v["key"]] = {"found": False, "error": hit["_error"]}
            else:
                cache[v["key"]] = _rec(hit) if hit else {"found": False}
        cache_file.write_text(json.dumps(cache), encoding="utf-8")
        if i + batch < len(todo):
            time.sleep(pause)
    return {v["key"]: cache.get(v["key"]) for v in variants}
