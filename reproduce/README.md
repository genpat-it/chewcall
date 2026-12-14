# Reproducing the chewcall paper

Every table and figure in the paper is produced by exactly one script in
this directory.  The naming convention is

    NN_{kind}_{paper-artefact-name}.{ext}

so `04_tables_runtime_concordance.py` produces Tables 1--3, while
`05_table_clustering.py` produces Table 6 and so on.

**Version.** The manuscript results were produced with chewcall v0.3.0.
Build chewcall from that tag, and use this `reproduce/` directory from the
default branch: it also contains the scripts added during peer review
(14 and 16--21). For example:

```bash
git clone https://github.com/genpat-it/chewcall && cd chewcall
git worktree add ../chewcall-v0.3.0 v0.3.0
(cd ../chewcall-v0.3.0 && cargo build --release)
export CHEWCALL_BIN=$PWD/../chewcall-v0.3.0/target/release/chewcall
export CHEWCALL_SRC=$PWD/../chewcall-v0.3.0     # used by 17_kappa_audit.sh
cd reproduce && make check-inputs
```

Later versions give the same allele calls but may differ in runtime and memory.

## One-click reproduction (Makefile)

Everything is driven by the `Makefile` in this directory:

```bash
make check-inputs   # report which tools / data / conda envs are present
make all            # core: chewcall + chewBBACA refs + GEN-FS + tables/figures
make extensions     # §2 analyses: remedy + pareto + determinism + gpu + table
make revision       # analyses added during peer review (scripts 14, 17-19, 21)
make verify         # convergence gate: chewcall vs chewBBACA, cell-by-cell CRC32
make repro-all      # TOTAL reproduction (all + extensions + revision + verify)
```

Run `make help` for the full target list. Start with `make check-inputs`: it
tells you exactly which binaries, libraries (parasail, CUDA), conda
environments (`chewbbaca_354`, `chewbbaca_3310`) and per-organism schema /
genome / CDS directories are present, and what to stage if something is
missing.

## Layout

```
reproduce/
├── config.sh                              ← all paths (BASE, schemas, CDS dirs, …)
├── 01_run_chewcall_BeONE.sh               ← chewcall on 8 BeONE datasets (shcds + e2e × 3 reps)
├── 02_run_chewbbaca_BeONE.sh              ← chewBBACA v3.5.4 / v3.3.10 references
├── 03_run_GENFS_outbreak.sh               ← chewcall + chewBBACA on the 4 GEN-FS benchmark outbreak datasets
├── 04_tables_runtime_concordance.py       ← Tables 1, 2 (shcds) and 3 (e2e runtime; e2e concordance folds into Table 2)
├── 05_table_clustering.py                 ← Table 6 (cgMLST clustering)
├── 06_figure2_discordance_anatomy.py      ← Figure 3 (heat-map LaTeX block)
├── 07_supp_S3_classification_transitions.py  ← Supplementary Tables S3 + S4
├── 08_supp_S2_pyrodigal_equivalence.py    ← Supplementary Section S2 paragraph
├── 09_table_cgmlst_split.py               ← Table 5 (cgMLST/wgMLST actionable split)
├── 14_supp_diagnostic_cases.py            ← Supplementary Table S5 (actionable mechanism breakdown + sample)
├── 16_ablation_speedup.sh                 ← Supplementary Table S7 (speedup decomposition: fast/compatible/brute)
├── 17_kappa_audit.sh                      ← Supplementary S4.3 (effect of the top-κ cap; builds examples/kappa_audit.rs)
├── 18_inf_lnf_per_cell.py                 ← Supplementary Table S5.3 (per-cell causes of the INF→LNF cells)
├── 19_seed_removal.sh                     ← Supplementary S5.3 (chewBBACA control vs seed-removal run)
├── 20_dataset_composition.py              ← Supplementary Table S8 (composition of the BeONE datasets)
├── 21_asymmetry_by_locus.py               ← Discussion (loci behind the largest call asymmetries)
└── README.md                              ← this file
```

## Paths and prerequisites

All paths live in **`config.sh`** (sourced by every shell script) or in the
matching environment variables (read by the Python scripts).  Override any
path on the command line:

```bash
export BENCH_BASE=/data/my-benchmarks/01_beone
export OUT_CHEWCALL=$BENCH_BASE/results/cc_my_run
./01_run_chewcall_BeONE.sh shcds_cons
```

Tools required on `PATH`:
- `chewcall` release binary (built with `cargo build --release` in the repo root)
- Conda environments `chewbbaca_354` and `chewbbaca_3310`
- `python3` with `numpy` and `pandas` for the analysis scripts
- `parasail` shared library at `$PARASAIL_LIB`

## Mapping: paper artefact → script

| Artefact (label / caption) | Section | Reproduce with |
|---|---|---|
| **Table 1** (`tab:runtime`) — shared-CDS runtime | Results §Performance | `python 04_tables_runtime_concordance.py --mode shcds` |
| **Table 2** (`tab:concordance`) — CRC32 concordance (shared-CDS & end-to-end) | Results §Performance | `python 04_tables_runtime_concordance.py --mode shcds` (and `--mode e2e`; both give 0 diffs) |
| **Table 3** (`tab:runtime_e2e`) — end-to-end runtime | Results §Performance | `python 04_tables_runtime_concordance.py --mode e2e` |
| **Figure 3** (`fig:discordance_anatomy`) — discordance heat-map | Results §Analysis of differences | `python 06_figure2_discordance_anatomy.py` |
| **Table 5** (`tab:cgmlst_split`) — cgMLST/wgMLST actionable split | Results §Analysis of differences | `python 09_table_cgmlst_split.py` |
| **Suppl Tables S5.1, S5.2** — actionable mechanism breakdown + sample | Supplementary §S5 | `make diagnostic` (`14_supp_diagnostic_cases.py`) |
| **Suppl Table S5.3** — per-cell causes of the INF→LNF cells | Supplementary §S5.3, Results §Analysis of differences | `make inf-lnf` (`18_inf_lnf_per_cell.py`; needs BLAST+, biopython, parasail, pyrodigal) |
| Seed-removal experiment (1 036 cells) | Supplementary §S5.3, Results §Analysis of differences | `make seed-removal` (`19_seed_removal.sh`; two chewBBACA v3.5.4 runs) |
| Effect of the top-κ cap (1 of 6.8 million alleles) | Supplementary §S4.3, Results §Filter safety | `make kappa` (`17_kappa_audit.sh`) |
| **Suppl Table S8** — dataset composition | Supplementary §S8, Implementation | `make composition METADATA_DIR=... PUBMLST_DB=...` (`20_dataset_composition.py`) |
| Loci behind the largest asymmetries (*L. monocytogenes*, *C. jejuni*) | Discussion | `make asymmetry` (`21_asymmetry_by_locus.py`) |
| **Suppl Table S7** — speedup decomposition (runtime ablation) | Supplementary §S7 | `bash 16_ablation_speedup.sh` (needs `BLASTP=path/to/blastp`) |
| **Table 6** (`tab:clustering`) — cgMLST pairwise clustering | Results §Downstream concordance | `python 05_table_clustering.py` |
| **Table 7** (`tab:outbreak`) — GEN-FS benchmark outbreak reconstruction | Results §Downstream concordance | manual; inputs are produced by `03_run_GENFS_outbreak.sh`, downstream MST / single-linkage clustering uses SciPy `minimum_spanning_tree` and `linkage`/`fcluster` (Implementation §iii) |
| **Suppl Section S2** — pyrodigal equivalence | Supplementary | `python 08_supp_S2_pyrodigal_equivalence.py --genome ...` |
| **Suppl Section S2** — concordance with v3.3.10 | Supplementary | derived from `04_tables_runtime_concordance.py` (vs 3.3.10 columns) |
| **Suppl Table S3** (`tab-S3`) — classification transitions | Supplementary | `python 07_supp_S3_classification_transitions.py` (S3 block) |
| **Suppl Table S4** (`tab-S4`) — actionable per-organism | Supplementary | `python 07_supp_S3_classification_transitions.py` (S4 block) |
| **Table** (`tab:filter_safety`) — minimizer pre-filter coverage | Results §Filter safety | `make remedy` then `make ext-table` (scripts 10 + 15) |
| **Suppl Table** (`tab:ablation`) — minimizer ablation | Supplementary | `make supp-ablation` (`benchmark_scripts/ablation_minimizer.sh`) |

## Algorithmic extensions (scripts 10–15)

These reproduce the §"Filter safety, determinism, and hardware portability"
results. Paths come from `config_extensions.sh` (real BeONE layout by default;
override any variable in the environment). Run individually or via the matching
Makefile target.

```
10_schema_filter_safety.sh   make remedy       wcr audit + constructive_remedy, 4 organisms -> filter_safety_summary.tsv
11_pareto_sweep.sh           make pareto       (k,w,tau,kappa) Pareto sweep, 4 organisms -> pareto_<org>.tsv
12_determinism.sh            make determinism  Lm hash vs lexicographic minimizer ordering (cell diff)
13_gpu_vs_cpu.sh             make gpu          Lm GPU vs CPU concordance (cell diff)
15_table_filter_safety.py    make ext-table    renders Table tab:filter_safety from the summary
verify_convergence.py        (used by 12/13)   cell-by-cell CRC32 comparison of two profiles
```

All four extension analyses write under `$EXT_OUT` (default `results/extensions/`); `make extensions`
runs the lot and emits the LaTeX table.

## End-to-end reproduction (full benchmark)

```bash
# 1. Configure paths (override as needed)
source config.sh

# 2. Run chewcall on the 8 BeONE datasets (shcds + e2e × 3 reps each)
./01_run_chewcall_BeONE.sh all

# 3. Run reference chewBBACA versions
./02_run_chewbbaca_BeONE.sh 354  all
./02_run_chewbbaca_BeONE.sh 3310 all

# 4. Run on the GEN-FS benchmark outbreak data
./03_run_GENFS_outbreak.sh

# 5. Generate every paper table/figure
python 04_tables_runtime_concordance.py --mode shcds   > /tmp/tables_1_2.tex
python 04_tables_runtime_concordance.py --mode e2e     > /tmp/tables_3_4.tex
python 06_figure2_discordance_anatomy.py               > /tmp/figure2.tex
python 05_table_clustering.py                          > /tmp/table7.tex
python 07_supp_S3_classification_transitions.py        > /tmp/tables_S3_S4.tex
```

The emitted LaTeX matches the corresponding tables and figure of the
manuscript and Supplementary byte-for-byte modulo whitespace when the
underlying inputs are unchanged.

## Source-of-truth data layout (default paths)

```
$BENCH_BASE = <DATA_ROOT>

  schemas/{lm_cgmlst, se_wgmlst, ec_wgmlst, cj_wgmlst}/
  data/{lm,se,ec,cj}/genomes/   ← consortium genome FASTA
  data/{lm,se,ec,cj}/cds/       ← consortium pre-computed CDS (pyrodigal)
  results/cc_fixed2/
    {shcds,e2e}_{cons,pub}_{lm,se,ec,cj}_rep{1,2,3}/    ← chewcall output
    genfs_{lm,se,ec,cj}/                                ← chewcall on the GEN-FS benchmark datasets
  results/c354/                                         ← chewBBACA v3.5.4 reference
  results/c3_3310_e2e/                                  ← chewBBACA v3.3.10 reference
```

Public assemblies (BeONE) live under
`<DATA_ROOT>/data/{lm,se,ec,cj}_public/`.

Pyrodigal pre-computed CDS for the public datasets live under
`<DATA_ROOT>/{lm,se,ec,cj}_public/cds_precomputed/`.

cgMLST locus name lists live at
`<DATA_ROOT>/{se,ec,cj}_cgmlst_loci.txt`
(Lm schemas are cgMLST-only by construction).
