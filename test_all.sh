#!/usr/bin/env bash
# End-to-end regression: simulate a library from the real vector sequence, run the
# full pipeline, score against ground truth. Run after any change to extraction or
# assignment logic.
set -euo pipefail
cd "$(dirname "$0")"

TMP=${TMPDIR:-/tmp}/scorer_test.$$
mkdir -p "$TMP"
trap 'rm -rf "$TMP"' EXIT
fail=0

run_case () {
    local name=$1 construct=$2 err=$3 amb=$4 umis=$5 r2len=$6 minacc=$7
    local d="$TMP/$name"
    echo "=============================================================="
    echo "$name  ($construct, error=$err ambient=$amb umis/cell=$umis R2=${r2len}nt)"
    echo "=============================================================="
    python3 simulate.py --construct "$construct" --out "$d" --cells 1000 --clones 40 \
        --error-rate "$err" --ambient "$amb" --umis-per-cell "$umis" \
        --r2-len "$r2len" --seed 11 >/dev/null
    python3 -m scorer.cli extract --fastq-dir "$d" --construct "$construct" \
        --cell-whitelist "$d/barcodes.tsv" --out "$d/out" 2>/dev/null \
        | grep -E '"(usable_fraction|distinct_clone_barcodes)'
    python3 -m scorer.cli assign --counts "$d/out.cb_clone_umi.tsv" --out "$d/out" \
        2>/dev/null | sed -n '1,6p'
    if ! python3 validate.py --truth "$d/truth.json" \
            --assignment "$d/out.clone_assignment.tsv" --min-accuracy "$minacc"; then
        fail=1
    fi
    echo
}

run_ont_case () {
    local name=$1 construct=$2 err=$3 revfrac=$4 minacc=$5 mincb=$6
    local d="$TMP/$name"
    echo "=============================================================="
    echo "$name  (ONT, $construct, error=$err rev-frac=$revfrac)"
    echo "=============================================================="
    python3 simulate.py --platform ont --construct "$construct" --out "$d" \
        --cells 250 --clones 20 --umis-per-cell 4 --reads-per-umi 2 \
        --error-rate "$err" --rev-frac "$revfrac" --seed 5 >/dev/null
    python3 -m scorer.cli ont-scan "$d/sim_ont.fastq.gz" --construct "$construct" \
        -n 200000 --json "$d/scan.json" 2>/dev/null \
        | grep -E "clone barcode recovered|\+ cell barcode"
    python3 -m scorer.cli ont-extract "$d/sim_ont.fastq.gz" --construct "$construct" \
        --cell-whitelist "$d/barcodes.tsv" --out "$d/out" 2>/dev/null \
        | grep -E '"(usable_fraction|cells_with_signal)'
    python3 -m scorer.cli assign --counts "$d/out.cb_clone_umi.tsv" --out "$d/out" \
        --min-umi 1 2>/dev/null | sed -n '1,5p'
    if ! python3 validate.py --truth "$d/truth.json" \
            --assignment "$d/out.clone_assignment.tsv" --min-accuracy "$minacc" \
            --scan-json "$d/scan.json" --construct "$construct" \
            --min-cb-recovery "$mincb"; then
        fail=1
    fi
    echo
}

run_case score_clean sCORE     0.002 0.03 12 90  0.99
run_case score_noisy sCORE     0.01  0.15 6  90  0.99
run_case score_harsh sCORE     0.02  0.30 3  90  0.98
run_case flex_short  FlexTrack 0.002 0.03 12 90  0.99
run_case flex_long   FlexTrack 0.002 0.03 12 150 0.99

# ONT arm. The cell-barcode floor is the strand guard: reading the 10x end in the
# clone barcode's orientation takes recovery to 0.000 while accuracy stays high,
# so accuracy alone would not catch it. Forward-only and reverse-only are run
# separately so a regression that hits one orientation cannot hide in the average.
run_ont_case ont_clean    sCORE 0.025 0.5 0.95 0.45
run_ont_case ont_noisy    sCORE 0.045 0.5 0.90 0.30
run_ont_case ont_fwd_only sCORE 0.030 0.0 0.95 0.45
run_ont_case ont_rev_only sCORE 0.030 1.0 0.95 0.45

echo "=============================================================="
echo "SCALE INVARIANTS"
echo "=============================================================="
python3 test_scale.py || fail=1
echo
echo "=============================================================="
echo "AMBIENT-AWARE CALLING"
echo "=============================================================="
python3 test_ambient.py || fail=1
echo

echo "=============================================================="
if [ "$fail" -eq 0 ]; then
    echo "ALL CASES PASSED"
else
    echo "SOME CASES FAILED"
fi
exit "$fail"
