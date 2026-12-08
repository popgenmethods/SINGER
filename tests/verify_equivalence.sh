#!/usr/bin/env bash
set -euo pipefail

# Verify byte-for-bit equivalence and measure speedup of the current SINGER
# source build against the prebuilt 0.1.9-beta release binary.
#
# Usage:
#   ./tests/verify_equivalence.sh [ref_binary] [vcf_prefix]

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

REF_BIN="${1:-$REPO_ROOT/releases/singer-0.1.9-beta-linux-x86_64/singer}"
VCF_PREFIX="${2:-$SCRIPT_DIR/bench}"
N_ITERS="${N_ITERS:-20}"
THIN="${THIN:-10}"
SEED="${SEED:-42}"
END_POS="${END_POS:-500000}"

if [ ! -x "$REF_BIN" ]; then
    echo "Error: reference binary not found or not executable: $REF_BIN" >&2
    exit 1
fi
if [ ! -f "${VCF_PREFIX}.vcf" ]; then
    echo "Error: VCF file not found: ${VCF_PREFIX}.vcf" >&2
    exit 1
fi

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

OPT_BIN="$TMP_DIR/singer_opt"
echo "=== 1. Compiling optimized SINGER binary ==="
(
    cd "$REPO_ROOT/SINGER/SINGER"
    g++ -std=c++17 -O3 -DNDEBUG -march=native -ffp-contract=off -flto=auto *.cpp -o "$OPT_BIN"
)

run_timed() {
    local bin="$1"
    local out_prefix="$2"
    shift 2
    local t0 t1
    t0=$(date +%s.%N)
    "$bin" -Ne 10000 -m 1.5e-8 -r 1.0e-8 \
        -input "$VCF_PREFIX" -output "$out_prefix" \
        -start 0 -end "$END_POS" -n "$N_ITERS" -thin "$THIN" -seed "$SEED" "$@" >/dev/null
    t1=$(date +%s.%N)
    awk -v a="$t0" -v b="$t1" 'BEGIN { printf "%.3f", b - a }'
}

echo "=== 2. Running reference binary ($REF_BIN) ==="
REF_TIME=$(run_timed "$REF_BIN" "$TMP_DIR/ref")
echo "Reference time: ${REF_TIME}s"

echo "=== 3. Running optimized binary (all $N_ITERS samples) ==="
OPT_TIME=$(run_timed "$OPT_BIN" "$TMP_DIR/opt")
echo "Optimized time: ${OPT_TIME}s"

LAST_IDX=$((N_ITERS - 1))
echo "=== 4. Running optimized binary (-skip_burnin $LAST_IDX) ==="
BURNIN_TIME=$(run_timed "$OPT_BIN" "$TMP_DIR/burnin" -skip_burnin "$LAST_IDX")
echo "Optimized (-skip_burnin $LAST_IDX) time: ${BURNIN_TIME}s"

echo "=== 5. Checking byte-for-bit equivalence ==="
MISMATCHES=0
for i in $(seq 0 "$LAST_IDX"); do
    for kind in nodes branches recombs muts; do
        if ! cmp -s "$TMP_DIR/ref_${kind}_${i}.txt" "$TMP_DIR/opt_${kind}_${i}.txt"; then
            echo "MISMATCH (full run): ${kind}_${i}.txt" >&2
            MISMATCHES=$((MISMATCHES + 1))
        fi
    done
done

for kind in nodes branches recombs muts; do
    if ! cmp -s "$TMP_DIR/ref_${kind}_${LAST_IDX}.txt" "$TMP_DIR/burnin_${kind}_${LAST_IDX}.txt"; then
        echo "MISMATCH (-skip_burnin): ${kind}_${LAST_IDX}.txt" >&2
        MISMATCHES=$((MISMATCHES + 1))
    fi
done

if [ "$MISMATCHES" -ne 0 ]; then
    echo "FAIL: $MISMATCHES file(s) differed." >&2
    exit 1
fi

SPEEDUP_ALL=$(awk -v r="$REF_TIME" -v o="$OPT_TIME" 'BEGIN { printf "%.2f", r / o }')
SPEEDUP_BURNIN=$(awk -v r="$REF_TIME" -v b="$BURNIN_TIME" 'BEGIN { printf "%.2f", r / b }')

echo "PASS: All $((N_ITERS * 4)) output files (and -skip_burnin final sample) are BYTE-EXACT!"
echo "Speedup (all samples):       ${SPEEDUP_ALL}x (${REF_TIME}s -> ${OPT_TIME}s)"
echo "Speedup (-skip_burnin $LAST_IDX):  ${SPEEDUP_BURNIN}x (${REF_TIME}s -> ${BURNIN_TIME}s)"
