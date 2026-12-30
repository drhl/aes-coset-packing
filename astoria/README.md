# ASTORIA / Dual-GPU Extended CUDA Experiments (`astoria/`)

This directory contains the large-scale CUDA measurement sources used for the end-to-end four-bit Small-AES (`SR(5,4,4,4)` and `SR(6,4,4,4)`) full-key recovery campaigns reported in Section 5.2 and Appendix A.3 of the preprint (Section V-B and Supplementary Section S-III of the IEEE TIFS submission). All implementations use the published Cid–Murphy–Robshaw (CMR) S-box, cyclic AES `RotWord`, and a final `MixColumns` (64-bit block and key; these are scaled Small-AES experiments, not full 128-bit AES).

The archived per-trial CSVs, run logs, and independent Python audit logs produced by these runs are stored under `../data/cmr-series/`.

---

## Overview of GPU Sources

| Source | Target | Scientific Role | Archived Outputs (`data/` & `code/`) |
| :--- | :--- | :--- | :--- |
| `exp19_cmr_5r_gpu.cu` | 5-round Small-AES `SR(5,4,4,4)` | Dual-GPU full-key recovery for 50,000 distinct keys (`exp19`) and 20 fixed keys × 2,500 disjoint structures (`exp21a`), comparing **Packed** ($D=2^{16}$), **Bao-A1** ($D=2^{16}$), and **Bao-A2** ($D=2^{20}$). | `data/cmr-series/exp19_cmr_5r_50k*`, `data/cmr-series/exp21a_cmr_5r_fixedkey*` |
| `exp20_cmr_6r_gpu.cu` | 6-round Small-AES `SR(6,4,4,4)` | Dual-GPU full-key recovery with outer forward round ($2^{40}$ post-selection candidates/trial) for 16 distinct keys (`exp20`) and 1 fixed key × 16 structures (`exp21b`). | `data/cmr-series/exp20_cmr_6r_16keys*`, `data/cmr-series/exp21b_cmr_6r_fixedkey*` |
| `../code/attack_verification/gpu_fixedhit_search.cu` | 7-round AES-128 (`+MC`) | Auxiliary full-byte 36-bit fixed-target CUDA search on an independent test key (`0x31+7i`, $a = 71$, using $X^2[12]$-indexing), verified by CPU replay in `fixedhit_gpu_replay.c` and `fixedhit_earlyjoin.c`. *(Distinct from the NIST FIPS-197 Appendix B concrete hit at $a = 36$, $\Delta z_5 = \mathtt{e0}$, under exact $Y^2[12]$-indexing, which is independently verified in `../code/attack_verification/verify_alg1_alg2_verbatim.c`.)* | `code/attack_verification/found_hit.inc`, `code/attack_verification/logs/gpu_fixedhit_search.log`, `code/attack_verification/logs/fixedhit_gpu_replay.log`, `code/attack_verification/logs/fixedhit_earlyjoin.log` |

---

## Build and CPU/GPU Consistency Checks

Run from the repository root on a Linux machine with GCC (OpenMP) and CUDA (`nvcc`). The archived runs targeted `sm_120` (RTX 5090 / Blackwell); override `CUDA_ARCH` for other GPU architectures.

```bash
CUDA_ARCH=sm_120
THREADS=16

# 1. Build CPU reference and CUDA executables
gcc -O3 -march=native -Wall -Wextra -Werror -fopenmp code/exp19_cmr_5r_cpu.c -o /tmp/exp19_cmr_5r_cpu -lm
nvcc -O3 -arch=$CUDA_ARCH -Xcompiler -O3,-fopenmp,-Wall,-Wextra astoria/exp19_cmr_5r_gpu.cu -o /tmp/exp19_cmr_5r_gpu -lm
nvcc -O3 -arch=$CUDA_ARCH -Xcompiler -O3,-fopenmp,-Wall,-Wextra astoria/exp20_cmr_6r_gpu.cu -o /tmp/exp20_cmr_6r_gpu -lm

# 2. Verify bit-exact Small-AES forward/key-schedule test vectors against the Python CMR reference
/tmp/exp19_cmr_5r_cpu --dump-vectors > /tmp/vec_5r_cpu.txt
/tmp/exp19_cmr_5r_gpu --dump-vectors > /tmp/vec_5r_gpu.txt
/tmp/exp20_cmr_6r_gpu --dump-vectors > /tmp/vec_6r_gpu.txt
diff -u /tmp/vec_5r_cpu.txt /tmp/vec_5r_gpu.txt
python3 -B code/tools/verify_cmr_reference_4x4.py \
  --check-vectors 5 /tmp/vec_5r_cpu.txt \
  --check-vectors 6 /tmp/vec_6r_gpu.txt

# 3. Limited CPU/GPU cross-check on random and fixed-key cohorts
OMP_NUM_THREADS=$THREADS /tmp/exp19_cmr_5r_cpu 96 /tmp/xchk_5r_rand_cpu.csv 0xC351900000096
OMP_NUM_THREADS=$THREADS /tmp/exp19_cmr_5r_gpu 96 /tmp/xchk_5r_rand_gpu.csv 0xC351900000096
python3 -B code/tools/verify_cmr_audits.py --cross-check /tmp/xchk_5r_rand_cpu.csv /tmp/xchk_5r_rand_gpu.csv

OMP_NUM_THREADS=$THREADS /tmp/exp19_cmr_5r_cpu --fixed-keys 4 16 /tmp/xchk_5r_fix_cpu.csv 0xC3521A0000064
OMP_NUM_THREADS=$THREADS /tmp/exp19_cmr_5r_gpu --fixed-keys 4 16 /tmp/xchk_5r_fix_gpu.csv 0xC3521A0000064
python3 -B code/tools/verify_cmr_audits.py --cross-check /tmp/xchk_5r_fix_cpu.csv /tmp/xchk_5r_fix_gpu.csv

# 4. Six-round GPU self-test
OMP_NUM_THREADS=$THREADS /tmp/exp20_cmr_6r_gpu 0
```

All GPU checks above (plus `gpu_fixedhit_search.cu`) are also automated in a single command via:

```bash
bash code/reproduce_all.sh --gpu
```
