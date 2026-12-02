# Changelog

All notable changes to chewcall are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/).

## [Unreleased] - 0.4.0

### Performance
All changes below give byte-identical output files (alleles, hashed alleles,
contigsInfo, statistics, loci summary, novel alleles) on the four BeONE
consortium datasets, with shared CDS and end-to-end.
- Exact alignment pruning: a candidate representative is skipped when an upper
  bound on any local-alignment score (sum of per-residue maximum substitution
  scores, derived from parasail's own BLOSUM62 scoring) cannot reach the BSR
  threshold. Pruned pairs could only produce discarded sub-threshold hits.
- Phase 4 and rescue no longer compute start/end positions for hits below the
  phase threshold (they were discarded downstream).
- The rescue phase reuses the Phase 4 alignments (same function, representatives,
  index and parameters) instead of realigning every residual protein.
- Representative determination reuses the Phase 4 minimizer index on its first
  iteration instead of rebuilding it.
- Output matrices, statistics and contigsInfo are formatted in parallel, in
  bounded windows, and written in order; the per-locus summary is computed in one
  row-major pass. contigsInfo rows are formatted straight from the CDS map instead
  of materialising one struct with three cloned strings per row.
- `DEBUG_LOCUS` is read once instead of inside the per-genome classification loop.

Measured on the BeONE consortium datasets with shared CDS, 24 threads
(wall time: median of 3 alternating v0.3/v0.4 runs; peak RSS):

| Dataset | v0.3 | v0.4 | Speed-up | Peak RSS v0.3 → v0.4 |
|---|---|---|---|---|
| *L. monocytogenes* cgMLST | 11.7 s | 7.7 s | 1.5× | 1.82 → 1.45 GB |
| *E. coli* wgMLST | 29.2 s | 17.5 s | 1.7× | 2.24 → 2.07 GB |
| *C. jejuni* wgMLST | 11.0 s | 6.0 s | 1.8× | 0.96 → 0.88 GB |
| *S. enterica* wgMLST | 39.8 s | 23.4 s | 1.7× | 4.74 → 3.67 GB |
| *S. enterica* wgMLST, end-to-end | 157 s | 91 s | 1.7× | 5.67 → 4.40 GB |

The end-to-end row is a single run of each version.

### Added
- `--locus-expansion` (experimental, off by default): when a locus enters the
  candidate set with a promising but sub-threshold BSR (>= 0.4), align all of its
  representatives. Recovers matches the minimizer top-K misses for short proteins
  and ranking ties (e.g. 10 *S. enterica* wgMLST cells where chewBBACA finds the
  same allele). Off by default because concordance with chewBBACA does not
  improve uniformly across datasets.

### Fixed
- `--max-targets` was ignored in fast mode (Phase 4 and rescue used a hardcoded
  30). It now applies; the default (30) is unchanged.

## [0.3.0] - 2026-06-29

### Added
- Docker image (multi-stage build of parasail + chewcall, CPU/SIMD) and a
  GitHub Actions workflow publishing it to `ghcr.io/genpat-it/chewcall` on tags.
- The prodigal FFI is now optional at build time (`cfg(have_prodigal)`, set by
  build.rs only when `libprodigal.a` is present); chewcall builds and runs
  without libprodigal using the default pure-Rust prodigal-rs predictor.
- `constructive_remedy` binary: greedily promotes witness alleles to
  representatives so that every locus attains worst-case minimizer overlap
  `wcr >= tau` by construction (schema-side safety net for the pre-filter).
- `schema_audit_pareto`: extended to a four-parameter `(k, w, tau, kappa)` sweep
  reporting Pareto-optimal operating points (filter recall vs. scoring work).
- `--brute-residual`: optional run-time safety net that bypasses the minimizer
  pre-filter and scores residual CDS against all representatives.
- `--minimizer-order {hash,lexicographic}`: select FNV-1a hash (default) or
  chewBBACA-style lexicographic minimizer ordering (for determinism studies).
- `--max-targets <N>`: configurable top-K candidate cap per query (default 30,
  matching chewBBACA; 0 = unbounded). Previously hardcoded to 30; the default is
  unchanged, so existing results are bit-identical. Pairs with the offline
  `schema_audit_pareto --kappa-values` sweep.

### Changed
- `schema_audit`: corrected terminology — the per-locus statistic is the
  query-normalised **minimizer containment / overlap (MO)**, not "Jaccard"
  (the computed value was already containment; only the label was wrong).

### Performance
- Peak resident memory reduced ~2.7–3.7× (e.g. *L. monocytogenes* consortium
  6.4 → 1.7 GB; *S. enterica* 12.2 → 4.5 GB) by loading genomes in chunks with
  streaming deduplication and retaining DNA only for **distinct** CDS, with the
  contig-info scan driven from the hash→genomes map. Allele calls are
  byte-identical (verified: 0 different-allele cells on all four BeONE
  consortium datasets); runtime is unchanged (parallel per-chunk hashing).

## [0.2.0]

### Added
- `schema_audit` (renamed from `tune_minimizer`): per-locus worst-case
  minimizer-overlap audit of the pre-filter; README reorganised around the
  schema-audit framework.
- `schema_audit_pareto` binary (initial `(k, w, tau)` sweep).

## [0.1.0]

- Initial release: Rust reimplementation of the chewBBACA AlleleCall pipeline
  with SIMD Smith-Waterman (parasail) scoring; the version benchmarked in the
  chewcall manuscript.

[0.3.0]: https://github.com/genpat-it/chewcall/releases/tag/v0.3.0
[0.2.0]: https://github.com/genpat-it/chewcall/releases/tag/v0.2.0
[0.1.0]: https://github.com/genpat-it/chewcall/releases/tag/v0.1.0
