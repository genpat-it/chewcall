#!/bin/bash
# Representative-chain experiment (Supplementary S5.3, main-text Analysis of
# differences): S. enterica consortium, shared CDS, chewBBACA v3.5.4.
#
#  1. control: chewBBACA on all 1 540 CDS files (must reproduce the benchmark
#     profile cell for cell);
#  2. no-seed: the same run without the three seed genomes Se_0265, Se_1017 and
#     Se_1020.
# Then reports, for loci wgMLST-00046584 and wgMLST-00045505, how many of the
# INF->LNF cells (chewBBACA INF, chewcall LNF) of the remaining genomes become
# LNF without the seeds. Expected: all 1 036 cells.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/config.sh"
OUT="${OUT_ROOT:-$ROOT/results}/seed_removal"; mkdir -p "$OUT"
SEEDS="Se_0265 Se_1017 Se_1020"

run() {  # name, exclude-seeds(0/1)
  local d="$OUT/$1"
  [ -f "$d/out/results_alleles.tsv" ] && { echo "SKIP $1"; return; }
  rm -rf "$d"; mkdir -p "$d/in"
  for f in "$CDS_SE_CONS"/*; do
    g=$(basename "$f"); g=${g%%.*}
    if [ "$2" = 1 ] && [[ " $SEEDS " == *" $g "* ]]; then continue; fi
    ln -s "$f" "$d/in/"
  done
  cp -r "$SCHEMA_SE" "$d/schema"
  conda run -n "$CONDA_ENV_354" chewie AlleleCall -i "$d/in" -g "$d/schema" -o "$d/out" \
      --cpu "$CPU" --cds --no-inferred --hash-profile crc32 > "$d/run.log" 2>&1
  rm -rf "$d/schema"
}
run control 0
run noseed 1

python3 - "$OUT" "$OUT_C354/shcds_cons_se_rep1" "$OUT_CHEWCALL/shcds_cons_se_rep1" "$SEEDS" <<'PY'
import sys
out, paper, ccdir, seeds = sys.argv[1], sys.argv[2], sys.argv[3], set(sys.argv[4].split())
def load(p):
    with open(p) as f:
        h = f.readline().rstrip('\n').split('\t')[1:]
        return {l.split('\t')[0].split('.')[0]: dict(zip(h, l.rstrip('\n').split('\t')[1:])) for l in f}
ctrl, ref = load(f'{out}/control/out/results_alleles_hashed.tsv'), load(f'{paper}/results_alleles_hashed.tsv')
diff = sum(ctrl[g][l] != ref[g][l] for g in ref for l in ref[g])
print(f'control vs benchmark chewBBACA profile: {diff} differing cells (expected 0)')
c, n = load(f'{out}/control/out/results_alleles.tsv'), load(f'{out}/noseed/out/results_alleles.tsv')
cc = load(f'{ccdir}/results_alleles.tsv')
inf = lambda v: v.startswith('INF-') or v.startswith('*')
called = lambda v: v.isdigit() or inf(v)
tot = 0
for l in ('wgMLST-00046584', 'wgMLST-00045505'):
    others = [g for g in n if g not in seeds]
    m3 = [g for g in others if inf(c[g][l]) and cc[g][l] == 'LNF']
    rest = [g for g in others if called(c[g][l]) and cc[g][l] != 'LNF']
    lost = sum(n[g][l] == 'LNF' for g in m3); tot += len(m3)
    print(f'{l}: {len(m3)} INF->LNF cells (chewBBACA INF, chewcall LNF) outside the seed genomes, '
          f'{lost} LNF without the seeds; {len(rest)} cells called by both tools, '
          f'{sum(n[g][l] == "LNF" for g in rest)} LNF without the seeds')
print(f'total INF->LNF cells of the two loci outside the seed genomes: {tot} (expected 1036, all LNF without the seeds)')
PY
