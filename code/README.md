# Core Verification Suite and CPU Sources (`code/`)

This directory contains the master integrity/statistical verifier, complexity-ledger scripts, CPU reference implementations, and seven-round AES-128 implementation checks.

## Contents

- `verify_all.py` — Master verification suite checking `SHA256SUMS`, `provenance_records.sha256`, XOR-layout orbit classification, four-round paired/CC/value-label evidence, CMR Small-AES reference vectors and recovery tables, verbatim Algorithm 1–2 logs, and the seven-round complexity ledger.
- `reproduce_all.sh` — End-to-end shell reproduction script (`default`, `--full`, `--gpu`, `--paper`).
- `exp6_exact_complexity_ledger.py` — Reproduces `data/ledger/complexity.log` byte-for-byte.
- `exp10_bonus_discoveries_and_bench.c` — Auxiliary six-round AES-128 and algebraic checks (archived output in `data/raw/exp10_bonus_and_bench.log`).
- `exp17_single_key_packing_and_nist_erratum.c` — Four- and five-round AES packing measurement suite (archived output in `data/raw/exp17_single_key_and_nist_erratum.log`).
- `exp19_cmr_5r_cpu.c` — Serial/OpenMP CPU reference implementation for five-round four-bit Small-AES (`SR(5,4,4,4)`) using the published Cid–Murphy–Robshaw (CMR) S-box, cyclic AES `RotWord`, and final `MixColumns`. (GPU counterparts live in `astoria/`.)
- `tools/` — Modular Python verification and replay helpers invoked by `verify_all.py` and `reproduce_all.sh`.
- `attack_verification/` — Seven-round AES-128 implementation checks, including `verify_alg1_alg2_verbatim.c`, reduced-domain mini-slice checks, Z3 filter verification (`verify_filters.py`), fixed-target GPU search (`gpu_fixedhit_search.cu`), `PROOF.md`, `REPORT.md`, archived `logs/`, and local `SHA256SUMS`.

## Quick CPU Commands (from repository root)

```sh
# 1. Complete integrity, statistical, and complexity-ledger audit
python -B code/verify_all.py

# 2. Independent Z3 verification of 36-bit pairwise mutual exclusion
python -B code/attack_verification/verify_filters.py

# 3. Independent seven-round offline arithmetic/MA/memory ledger
python -B code/tools/verify_offline_ledger.py

# 4. Regenerate the full numerical ledger
python -B code/exp6_exact_complexity_ledger.py > /tmp/complexity.log
cmp /tmp/complexity.log data/ledger/complexity.log

# 5. Recompile and replay frozen four-round AES cohorts
python -B code/tools/replay_observables.py paired
python -B code/tools/replay_observables.py cc
python -B code/tools/replay_observables.py values
```

For dual-GPU / ASTORIA CUDA Small-AES builds and cross-checks, see [`../astoria/README.md`](../astoria/README.md).
