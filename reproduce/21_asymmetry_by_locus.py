#!/usr/bin/env python3
"""21_asymmetry_by_locus.py — loci behind the largest call asymmetries
(main-text Discussion: L. monocytogenes cgMLST-00081022, C. jejuni wgMLST-00018877).

For each organism/dataset (shared CDS, rep1), counts the cells callable only in
chewBBACA v3.5.4 and only in chewcall, and the transitions, and lists the loci
that carry most of them.

Usage: python 21_asymmetry_by_locus.py [lm cj ...]   (default: lm cj)
Env:   OUT_ROOT (default results), OUT_CHEWCALL, OUT_C354
"""
import csv, os, sys
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(os.environ.get("OUT_ROOT", "results"))
DIR_CC = Path(os.environ.get("OUT_CHEWCALL", str(BASE / "cc_fixed2")))
DIR_C354 = Path(os.environ.get("OUT_C354", str(BASE / "c354")))


def cls(v):
    if not v or v == "LNF": return "LNF"
    if v.startswith("INF-") or v.startswith("*"): return "INF"
    if v.isdigit(): return "EXC"
    if v.startswith("NIPHEM"): return "NIPHEM"
    if v.startswith("NIPH"): return "NIPH"
    return v


def load(p):
    rows = list(csv.reader(open(p), delimiter="\t"))
    return {r[0].split(".")[0]: dict(zip(rows[0][1:], r[1:])) for r in rows[1:]}


for org in sys.argv[1:] or ["lm", "cj"]:
    for ds in ("cons", "pub"):
        cc = load(DIR_CC / f"shcds_{ds}_{org}_rep1/results_alleles.tsv")
        cb = load(DIR_C354 / f"shcds_{ds}_{org}_rep1/results_alleles.tsv")
        trans, loc = Counter(), defaultdict(Counter)
        for g in sorted(set(cc) & set(cb)):
            for l, v in cb[g].items():
                if l not in cc[g]: continue
                a, b = cls(v), cls(cc[g][l])
                if a == b: continue
                trans[(a, b)] += 1
                ca, cc_ = a in ("EXC", "INF"), b in ("EXC", "INF")
                if ca != cc_:
                    loc["callable only in chewBBACA" if ca else "callable only in chewcall"][l] += 1
        print(f"=== {org} {ds}")
        for (a, b), n in trans.most_common(6):
            print(f"  chewBBACA {a:7s} -> chewcall {b:7s} {n}")
        for k, c in loc.items():
            tot = sum(c.values())
            print(f"  {k}: {tot} cells in {len(c)} loci; top: " + ", ".join(f"{l} {n}" for l, n in c.most_common(3)))
