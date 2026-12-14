#!/usr/bin/env python3
"""20_dataset_composition.py — Supplementary Table S8 (composition of the datasets).

Reads the per-isolate metadata deposited with the BeONE assemblies on Zenodo
(BeONE_<Org>_metadata.xlsx = consortium, <Org>_metadata.xlsx = public) and
reports isolates, 7-gene STs, clonal complexes (mapped from the ST with the
PubMLST profile tables shipped with Torsten Seemann's `mlst`), L. monocytogenes
lineages, predicted serovars / subspecies (S. enterica), predicted O:H types
(E. coli), sources, countries and sampling years.

Usage: python 20_dataset_composition.py <metadata_dir> <pubmlst_db_dir>
       e.g. pubmlst_db_dir = $CONDA_PREFIX/db/pubmlst  (from `conda install -c bioconda mlst`)
Needs: openpyxl
"""
import collections, os, re, sys
import openpyxl

META, DB = sys.argv[1], sys.argv[2]
BAD = {"-", "NA", "None", "~", "?", ""}


def profiles(scheme, *cols):
    lines = open(f"{DB}/{scheme}/{scheme}.txt").read().splitlines()
    h = lines[0].split("\t")
    idx = [h.index(c) for c in cols if c in h]
    return {l.split("\t")[0]: tuple(l.split("\t")[i] for i in idx) for l in lines[1:]}


CC = {"listeria_2": profiles("listeria_2", "CC"),
      "campylobacter": profiles("campylobacter", "clonal_complex"),
      "senterica_achtman_2": profiles("senterica_achtman_2", "clonal_complex"),
      "ecoli_achtman_4": profiles("ecoli_achtman_4", "clonal_complex")}
LINEAGE = profiles("listeria_2", "Lineage")


def rows(f):
    ws = openpyxl.load_workbook(os.path.join(META, f), read_only=True).worksheets[0]
    r = list(ws.iter_rows(values_only=True))
    return [dict(zip(r[0], x)) for x in r[1:]]


for org in ["Lm", "Se", "Ec", "Cj"]:
    for lab, f in [("cons", f"BeONE_{org}_metadata.xlsx"), ("pub", f"{org}_metadata.xlsx")]:
        R = rows(f)
        st = [str(x["MLST_ST"]).strip() for x in R]
        sch = [x["MLST_Schema"] for x in R]
        typed = [s for s in st if re.fullmatch(r"\d+", s)]
        cc = collections.Counter(CC.get(sc, {}).get(s, ("",))[0] for s, sc in zip(st, sch) if s in typed)
        for k in ("", "-"):
            cc.pop(k, None)
        out = [f"{org} {lab}: isolates={len(R)}", f"STs={len(set(typed))} (no complete profile: {len(R) - len(typed)})",
               f"CCs={len(cc)} top={[k for k, _ in cc.most_common(4)]}"]
        if org == "Lm":
            out.append(f"lineages={dict(collections.Counter(LINEAGE[s][0] for s in typed if s in LINEAGE))}")
        if "Predicted_serotype" in R[0]:
            sv = collections.Counter(str(x["Predicted_serotype"]) for x in R)
            sub = collections.Counter()
            for s, c in sv.items():
                m = re.match(r"^(II|IIIa|IIIb|IV|VI|VII|bongori)\b", s)
                sub[m.group(1) if m else "I"] += c
            out.append(f"serovars={len(sv)} top={sv.most_common(5)} subspecies={dict(sub)}")
        if "Seq_typing" in R[0]:
            sv = collections.Counter(str(x["Seq_typing"]) for x in R)
            out.append(f"O:H types={len(sv)} O157:H7={sv.get('O157:H7', 0)}")
        if "Source" in R[0]:
            out.append(f"sources={collections.Counter(str(x['Source']) for x in R).most_common()}")
        if "Country" in R[0]:
            out.append(f"countries={len({str(x['Country']) for x in R} - BAD)}")
        yc = [c for c in R[0] if c and c.lower() == "year_sampling"]
        if yc:
            ys = sorted(int(x[yc[0]]) for x in R if str(x[yc[0]]).isdigit())
            out.append(f"years={ys[0]}-{ys[-1]}")
        print("; ".join(out))
