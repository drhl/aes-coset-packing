#!/usr/bin/env bash
# Rerun the artifact checks and compare every result with the archived records.
#
#   code/reproduce_all.sh           all CPU checks (a few minutes on 8 cores)
#   code/reproduce_all.sh --full    also the slow seven-round planted checks
#   code/reproduce_all.sh --gpu     CUDA consistency checks only (needs nvcc and a GPU)
#   code/reproduce_all.sh --paper   rebuild paper/aes-7r-128.pdf into $OUT (pdflatex, bibtex)
#
# Environment: PYTHON (default python3), CC (default gcc; must support -fopenmp),
# OMP_NUM_THREADS (default 16, as in the archived runs), CUDA_ARCH (default sm_120),
# OUT (default ./out). The Dockerfile in the repository root provides a matching
# environment.
set -euo pipefail

cd "$(dirname "$0")/.."
PY=${PYTHON:-python3}
CC=${CC:-gcc}
THREADS=${OMP_NUM_THREADS:-16}
CUDA_ARCH=${CUDA_ARCH:-sm_120}
OUT=${OUT:-$PWD/out}
MODE=${1:-default}
case "$MODE" in
    default|--full|--gpu|--paper) ;;
    *) echo "usage: $0 [--full|--gpu|--paper]" >&2; exit 2 ;;
esac

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
step() { printf '\n==> %s\n' "$*"; }

if [ "$MODE" = "--paper" ]; then
    step "Rebuild the manuscript"
    cp -R paper "$WORK/paper"
    (
        cd "$WORK/paper"
        pdflatex -interaction=nonstopmode -halt-on-error -jobname=aes-7r-128 main.tex >/dev/null
        bibtex aes-7r-128
        pdflatex -interaction=nonstopmode -halt-on-error -jobname=aes-7r-128 main.tex >/dev/null
        pdflatex -interaction=nonstopmode -halt-on-error -jobname=aes-7r-128 main.tex
    )
    mkdir -p "$OUT"
    cp "$WORK/paper/aes-7r-128.pdf" "$OUT/aes-7r-128.pdf"
    echo "Wrote $OUT/aes-7r-128.pdf (timestamps and PDF metadata differ from the archived copy)"
    exit 0
fi

# Timings are the only fields allowed to differ from the archived logs.
normalize() {
    sed -E -e 's/\r$//' \
           -e 's/elapsed_seconds=[0-9.]+/elapsed_seconds=T/' \
           -e 's/COMPLETED IN [0-9.]+ SECONDS/COMPLETED IN T SECONDS/' \
           -e 's/Elapsed[[:space:]]+:[[:space:]]+[0-9.]+ s/Elapsed                : T s/' \
           -e 's/built in [0-9.]+ s:/built in T s:/' "$1"
}

AV=code/attack_verification
seven_round_check() {  # binary name (= log name), source, extra compiler flags
    local name=$1 src=$2
    shift 2
    "$CC" -O3 -Wall -Wextra -Wno-unused-function -fopenmp "$@" "$AV/$src" -o "$WORK/$name" -lm
    (cd "$WORK" && OMP_NUM_THREADS=$THREADS "./$name") > "$WORK/$name.out"
    if diff <(normalize "$WORK/$name.out") <(normalize "$AV/logs/$name.log"); then
        echo "PASS $name: output matches $AV/logs/$name.log"
    else
        echo "FAIL $name: output differs from $AV/logs/$name.log" >&2
        exit 1
    fi
}

if [ "$MODE" = "--gpu" ]; then
    command -v nvcc >/dev/null || { echo "nvcc not found" >&2; exit 1; }
    NV=(nvcc -O3 "-arch=$CUDA_ARCH" -Xcompiler -O3,-fopenmp,-Wall,-Wextra)

    step "Small-AES CPU/GPU consistency (astoria/README.md)"
    "$CC" -O3 -Wall -Wextra -fopenmp code/exp19_cmr_5r_cpu.c -o "$WORK/exp19_cpu" -lm
    "${NV[@]}" astoria/exp19_cmr_5r_gpu.cu -o "$WORK/exp19_gpu" -lm
    "${NV[@]}" astoria/exp20_cmr_6r_gpu.cu -o "$WORK/exp20_gpu" -lm
    "$WORK/exp19_cpu" --dump-vectors > "$WORK/vec5_cpu.txt"
    "$WORK/exp19_gpu" --dump-vectors > "$WORK/vec5_gpu.txt"
    "$WORK/exp20_gpu" --dump-vectors > "$WORK/vec6_gpu.txt"
    diff -u "$WORK/vec5_cpu.txt" "$WORK/vec5_gpu.txt"
    "$PY" -B code/tools/verify_cmr_reference_4x4.py \
        --check-vectors 5 "$WORK/vec5_cpu.txt" --check-vectors 6 "$WORK/vec6_gpu.txt"
    for impl in cpu gpu; do
        OMP_NUM_THREADS=$THREADS "$WORK/exp19_$impl" 96 "$WORK/rand_$impl.csv" 0xC351900000096
        OMP_NUM_THREADS=$THREADS "$WORK/exp19_$impl" --fixed-keys 4 16 "$WORK/fix_$impl.csv" 0xC3521A0000064
    done
    "$PY" -B code/tools/verify_cmr_audits.py --cross-check "$WORK/rand_cpu.csv" "$WORK/rand_gpu.csv"
    "$PY" -B code/tools/verify_cmr_audits.py --cross-check "$WORK/fix_cpu.csv" "$WORK/fix_gpu.csv"
    OMP_NUM_THREADS=$THREADS "$WORK/exp20_gpu" 0

    step "Seven-round full-byte fixed-target GPU search"
    "${NV[@]}" "$AV/gpu_fixedhit_search.cu" -o "$WORK/gpu_fixedhit_search" -lm
    (cd "$WORK" && ./gpu_fixedhit_search)
    if cmp -s "$WORK/found_hit.inc" "$AV/found_hit.inc"; then
        echo "PASS: found_hit.inc is identical to the archived hit"
    else
        echo "NOTE: the GPU search returned a different hit; it was verified on the host above"
    fi
    step "All GPU checks passed"
    exit 0
fi

step "Integrity, statistics and complexity ledger"
"$PY" -B code/verify_all.py
"$PY" -B "$AV/verify_filters.py"
"$PY" -B code/tools/verify_offline_ledger.py
"$PY" -B code/exp6_exact_complexity_ledger.py > "$WORK/complexity.log"
cmp <(tr -d '\r' < "$WORK/complexity.log") data/ledger/complexity.log
echo "PASS: data/ledger/complexity.log regenerates byte for byte"

step "Four-round AES observations from the frozen inputs"
"$PY" -B code/tools/replay_observables.py paired
"$PY" -B code/tools/replay_observables.py cc --threads "$THREADS"
"$PY" -B code/tools/replay_observables.py values

step "Small-AES CPU reference vectors"
"$CC" -O3 -Wall -Wextra -fopenmp code/exp19_cmr_5r_cpu.c -o "$WORK/exp19_cpu" -lm
"$WORK/exp19_cpu" --dump-vectors > "$WORK/vec5_cpu.txt"
"$PY" -B code/tools/verify_cmr_reference_4x4.py --check-vectors 5 "$WORK/vec5_cpu.txt"

step "Seven-round implementation checks against the archived logs"
seven_round_check keyrec_verify keyrec_verify.c
seven_round_check baseline_suite1 baseline_suite1.c
seven_round_check fixed7r_mc4 fixed7r_mc4.c
seven_round_check fixedhit_verify fixedhit_verify.c -DEXTRA4
seven_round_check fixedhit_gpu_replay fixedhit_gpu_replay.c -DEXTRA4
seven_round_check fixedhit_earlyjoin fixedhit_earlyjoin.c -DEXTRA4
seven_round_check verify_alg1_alg2_verbatim verify_alg1_alg2_verbatim.c
if [ "$MODE" = "--full" ]; then
    seven_round_check fixed7r_extra4 fixed7r_extra4.c
    seven_round_check candidate_verify candidate_verify.c
    seven_round_check candidate_extra4 candidate_verify.c -DEXTRA4
fi

step "All checks passed"
