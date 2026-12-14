#!/usr/bin/env python3
"""18_inf_lnf_per_cell.py — Supplementary Table S5.3.

Per-cell analysis of the INF->LNF cells (chewBBACA v3.5.4 infers an allele,
chewcall returns LNF) on the BeONE shared-CDS datasets.

For every such cell the CDS is recovered from the CRC32 hash in chewBBACA's
hashed profile (from the shared pre-computed CDS; for the public datasets the
CDS are re-predicted with pyrodigal and the schema training file, as for the
benchmark input). The translated CDS is scored against the representatives
distributed with the schema (short/*.fasta, i.e. before any run-time addition)
with BLASTp (BSR from chewBBACA's stored self-scores) and with exact
Smith-Waterman (parasail, BLOSUM62, gap 11/1, BSR from the representative
self-score as in chewcall). Each cell is assigned to one group:

  (a) run-time rep.   : BLASTp BSR < 0.6 against every original representative,
                        so chewBBACA called it through a representative it added
                        during the run
  (b) borderline      : BLASTp >= 0.6 > Smith-Waterman
  (c) different locus : both >= 0.6 and chewcall calls the same CDS at another locus
  (d) pre-filter      : remaining cells (both >= 0.6 and not called elsewhere by
                        chewcall), consistent with a pre-filter miss

Usage: python 18_inf_lnf_per_cell.py [dataset ...]     (default: the four datasets
       with INF->LNF cells: cons_se pub_se cons_ec pub_ec)
Env:   OUT_ROOT (default results), OUT_CHEWCALL, OUT_C354, SCHEMA_SE, SCHEMA_EC,
       CDS_SE_CONS, CDS_EC_CONS, GENOMES_SE_PUB, GENOMES_EC_PUB (see config.sh),
       BLAST_BIN (directory with blastp/makeblastdb; default: on PATH),
       THREADS (default 16)
Needs: biopython, parasail (python), pyrodigal, BLAST+ (2.17 in the benchmark)
"""
import glob, os, pickle, shutil, subprocess, sys, tempfile, zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import parasail
import pyrodigal
from Bio import SeqIO
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = Path(os.environ.get("OUT_ROOT", "results"))
DIR_CC = Path(os.environ.get("OUT_CHEWCALL", str(BASE / "cc_fixed2")))
DIR_C354 = Path(os.environ.get("OUT_C354", str(BASE / "c354")))
BENCH = Path(os.environ.get("BENCH_BASE", str(ROOT)))
BLAST = os.environ.get("BLAST_BIN", "")
THREADS = int(os.environ.get("THREADS", "16"))
BSR = 0.6

SCHEMA = {"se": os.environ.get("SCHEMA_SE", str(BENCH / "schemas/se_wgmlst")),
          "ec": os.environ.get("SCHEMA_EC", str(BENCH / "schemas/ec_wgmlst"))}
SOURCE = {  # (directory, files are assemblies?)
    "cons_se": (os.environ.get("CDS_SE_CONS", str(BENCH / "data/se/cds")), False),
    "cons_ec": (os.environ.get("CDS_EC_CONS", str(BENCH / "data/ec/cds")), False),
    "pub_se": (os.environ.get("GENOMES_SE_PUB", str(BENCH / "data/se_public")), True),
    "pub_ec": (os.environ.get("GENOMES_EC_PUB", str(BENCH / "data/ec_public")), True),
}


def tool(name):
    return os.path.join(BLAST, name) if BLAST else name


def load(path):
    with open(path) as f:
        loci = f.readline().rstrip("\n").split("\t")[1:]
        rows = {}
        for line in f:
            r = line.rstrip("\n").split("\t")
            rows[r[0].split(".")[0]] = r[1:]
    return loci, rows


def valid(v):
    return v.isdigit() or v.startswith("*") or v.startswith("INF-")


def tr(s):
    return str(Seq(s).translate(table=11)).rstrip("*")


def sw(a, b):
    return parasail.sw_striped_16(a, b, 11, 1, parasail.blosum62).score


def scan(args):
    """Return {crc32: dna} for the wanted hashes found in one CDS or assembly file."""
    fn, assemblies, trn, need = args
    if assemblies:
        with open(trn, "rb") as fh:
            ti = pyrodigal.TrainingInfo.load(fh)
        gf = pyrodigal.GeneFinder(meta=False, closed=True, mask=True, training_info=ti)
        seqs = (g.sequence() for r in SeqIO.parse(fn, "fasta")
                for g in gf.find_genes(str(r.seq).encode()))
    else:
        seqs = (str(r.seq) for r in SeqIO.parse(fn, "fasta"))
    out = {}
    for s in seqs:
        s = s.upper()
        c = zlib.crc32(s.encode())
        if c in need:
            out[c] = s
    return out


def score(args):
    """Best BSR of one CDS against the original representatives: (BLASTp, SW)."""
    locus, dna, short, selfscores = args
    reps = {r.id: tr(str(r.seq).upper()) for r in SeqIO.parse(f"{short}/{locus}_short.fasta", "fasta")}
    q = tr(dna)
    d = tempfile.mkdtemp()
    try:
        Path(d, "r.faa").write_text("".join(f">{k}\n{v}\n" for k, v in reps.items()))
        Path(d, "q.faa").write_text(f">q\n{q}\n")
        subprocess.run([tool("makeblastdb"), "-in", f"{d}/q.faa", "-dbtype", "prot", "-out", f"{d}/db"],
                       check=True, capture_output=True)
        o = subprocess.run([tool("blastp"), "-query", f"{d}/r.faa", "-db", f"{d}/db",
                            "-outfmt", "6 qseqid sseqid score", "-max_hsps", "1", "-evalue", "0.001"],
                           check=True, capture_output=True, text=True).stdout
    finally:
        shutil.rmtree(d)
    bb = max([int(x.split()[2]) / selfscores[x.split()[0]][1] for x in o.strip().split("\n") if x] or [0])
    pb = max(sw(q, p) / sw(p, p) for p in reps.values())
    return bb, pb


def run(tag):
    org = tag.split("_")[1]
    schema = SCHEMA[org]
    short = f"{schema}/short"
    selfscores = pickle.load(open(f"{short}/self_scores", "rb"))
    trn = glob.glob(f"{schema}/*.trn")[0]
    src, assemblies = SOURCE[tag]

    hb, B = load(DIR_C354 / f"shcds_{tag}_rep1/results_alleles.tsv")
    hh, BH = load(DIR_C354 / f"shcds_{tag}_rep1/results_alleles_hashed.tsv")
    hc, C = load(DIR_CC / f"shcds_{tag}_rep1/results_alleles.tsv")
    hch, CH = load(DIR_CC / f"shcds_{tag}_rep1/results_alleles_hashed.tsv")
    ci = {l: i for i, l in enumerate(hc)}
    hi = {l: i for i, l in enumerate(hh)}
    cells = [(g, l, int(BH[g][hi[l]])) for g in B if g in C
             for i, l in enumerate(hb) if valid(B[g][i]) and C[g][ci[l]] == "LNF"]
    need = {c for _, _, c in cells}
    genomes = {g for g, _, _ in cells}
    files = [f for f in glob.glob(f"{src}/*.fasta") + glob.glob(f"{src}/*.fna")
             if os.path.basename(f).split(".")[0] in genomes]
    seqs = {}
    with ProcessPoolExecutor(THREADS) as ex:
        for o in ex.map(scan, [(f, assemblies, trn, need) for f in files]):
            seqs.update(o)
    pairs = sorted({(l, c) for _, l, c in cells})
    missing = [p for p in pairs if p[1] not in seqs]
    with ProcessPoolExecutor(THREADS) as ex:
        ok = [p for p in pairs if p[1] in seqs]
        res = dict(zip(ok, ex.map(score, [(l, seqs[c], short, selfscores) for l, c in ok])))

    groups = Counter()
    for g, l, c in cells:
        if (l, c) not in res:
            groups["unrecovered"] += 1
            continue
        bb, pb = res[(l, c)]
        if bb < BSR:
            groups["a"] += 1
        elif pb < BSR:
            groups["b"] += 1
        elif any(v == str(c) and hch[i] != l for i, v in enumerate(CH[g])):
            groups["c"] += 1
        else:
            groups["d"] += 1
    return len(cells), groups, len(missing)


def main():
    tags = sys.argv[1:] or ["cons_se", "pub_se", "cons_ec", "pub_ec"]
    print("Table S5.3 — causes of the INF->LNF cells")
    print(f"{'dataset':10s} {'cells':>6s} {'(a)':>6s} {'(b)':>6s} {'(c)':>6s} {'(d)':>6s}")
    tot = Counter()
    for t in tags:
        n, g, miss = run(t)
        tot.update(g)
        tot["cells"] += n
        print(f"{t:10s} {n:6d} {g['a']:6d} {g['b']:6d} {g['c']:6d} {g['d']:6d}"
              + (f"   unrecovered={g['unrecovered']}" if g["unrecovered"] else ""), flush=True)
    print(f"{'total':10s} {tot['cells']:6d} {tot['a']:6d} {tot['b']:6d} {tot['c']:6d} {tot['d']:6d}")


if __name__ == "__main__":
    main()
