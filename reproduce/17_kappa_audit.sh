#!/bin/bash
# Effect of the top-kappa candidate cap on the schema audit (Supplementary S4.3,
# main-text Results: "1 of 6.8 million alleles").
#
# For every allele of each schema, runs the runtime pre-filter (one minimizer
# index over the representatives of all loci, MO >= tau, top-kappa by shared
# minimizers) and checks whether a representative of the allele's own locus is
# retained without a cap and with kappa = 30. Alleles retained only without the
# cap are displaced by representatives of other loci.
#
# Rows "below_tau" with --exclude-inferred reproduce Table 8 (flagged loci).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/config_extensions.sh"
KAPPA="${KAPPA:-30}"
OUT="$EXT_OUT/kappa_audit"; mkdir -p "$OUT"

# Builds examples/kappa_audit.rs against the chewcall library in $CHEWCALL_SRC
# (default: this repository; set it to a v0.3.0 checkout to use that version).
[ -f "$CHEWCALL_SRC/examples/kappa_audit.rs" ] || cp "$HERE/../examples/kappa_audit.rs" "$CHEWCALL_SRC/examples/"
echo "chewcall source: $CHEWCALL_SRC ($(git -C "$CHEWCALL_SRC" describe --tags 2>/dev/null || echo unknown version); the paper used v0.3.0)" >&2
( cd "$CHEWCALL_SRC" && cargo build --release --example kappa_audit )
BIN="$CHEWCALL_SRC/target/release/examples/kappa_audit"

for org in $ORGANISMS; do
  schema="$(audit_schema_for "$org")"
  [[ -d "$schema/short" ]] || { echo "[$org] SKIP (no schema at $schema)"; continue; }
  for flag in "" "--exclude-inferred"; do
    LD_LIBRARY_PATH="$PARASAIL_LIB" "$BIN" "$schema" "$KAPPA" "$AUDIT_TAU" $flag
  done
done | tee "$OUT/kappa_audit.txt"
