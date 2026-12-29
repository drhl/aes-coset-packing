# Coset Packing for Seven-Round AES-128 — Paper & Artifact Repository

This repository contains the complete LaTeX manuscript, interactive HTML/JS explainer, reproducible verification suite (`code/verify_all.py`), archived measurement cohorts (`data/`), and GPU Small-AES experiment sources (`astoria/`) for:

> **Coset Packing for Seven-Round AES-128: A 256-Fold Data Reduction in the Idealized DS-MitM Model**  
> Michał Glet, Kamil Kaczyński, and Ricardo Pontaza (2026)

The central seven-round AES-128 (`+MC`) result tests all 256 reference-anchored partial $\delta$-sets per full set with Sidon difference targets and a deterministic 36-bit early join ($\mathrm{low4}(\Delta z_5) = 0$). In the stated idealized DS-MitM query model it reduces chosen plaintexts from $2^{44}$ to **$2^{36}$** (256×), with online work below $2^{112.7}\;\mathrm{Enc}$, complete conservative offline arithmetic below $2^{113.9}\;\mathrm{Enc}$ (S-box work $2^{74.1}\;\mathrm{Enc}$), packed expected memory below $2^{116.8}$ states, and **16 expected returned records** per probe, without relying on an independent table-retention coin. Without thinning, the same packing reduces data from $2^{40}$ to **$2^{32}$** chosen plaintexts at $2^{108.7}$ online and $2^{117.9}$ offline $\mathrm{Enc}$.

## Repository Layout

- `paper/` — Complete self-contained LaTeX manuscript (`main.tex`, `experimental_appendix.tex`, `references.bib`), precompiled 19-page PDF (`aes-7r-128.pdf`), and `EPRINT_METADATA.txt`. See [`paper/README.md`](paper/README.md).
- `code/` — Reproducible verification suite, complexity ledger, CPU reference code, and seven-round implementation checks:
  - `verify_all.py` — Master verifier checking `SHA256SUMS`, `provenance_records.sha256`, XOR-layout orbit classification, four-round AES observations, CMR Small-AES recovery tables/bootstraps, verbatim Algorithm 1–2 logs, and the seven-round arithmetic ledger.
  - `reproduce_all.sh` — Full automated reproduction script (`default`, `--full`, `--gpu`, `--paper`).
  - `exp6_exact_complexity_ledger.py`, `exp10_bonus_discoveries_and_bench.c`, `exp17_single_key_packing_and_nist_erratum.c`, `exp19_cmr_5r_cpu.c` — Ledger and CPU measurement sources.
  - `tools/` — Modular Python verification and C-replay helpers.
  - `attack_verification/` — Seven-round AES-128 verbatim Algorithm 1–2 verifier (`verify_alg1_alg2_verbatim.c`), reduced-domain mini-slice checks, Z3 filter prover (`verify_filters.py`), fixed-target GPU search (`gpu_fixedhit_search.cu`), archived `logs/`, `PROOF.md`, `REPORT.md`, and local `SHA256SUMS`.
  - See [`code/README.md`](code/README.md).
- `data/` — All archived experimental outputs, frozen measurement cohorts, SMT-LIB2 proofs, reference KATs, and complexity ledgers:
  - `cmr-series/` — Five- and six-round four-bit Small-AES (`SR(5,4,4,4)`, `SR(6,4,4,4)`) logs, per-trial CSVs, and Python audits.
  - `raw/` — Four- and five-round AES packing logs (`exp3`, `exp10`, `exp12`, `exp14`, `exp17`).
  - `paired_labels_4r/`, `cc_replication/`, `cc_windows_replay/`, `value_labels/`, `cc_replication_protocol.md` — Frozen measurement cohorts, SHA-256 receipts, and cross-platform replay artifacts.
  - `ledger/`, `excerpts/`, `reference/`, `smt2/` — Full numerical complexity ledger (`complexity.log`), indexed views (`SOURCES.tsv`), CMR Small-AES KATs, and 13 Z3 SMT-LIB2 APN–Sidon queries.
- `astoria/` — Large-scale dual-GPU / ASTORIA CUDA Small-AES measurement sources (`exp19_cmr_5r_gpu.cu`, `exp20_cmr_6r_gpu.cu`). See [`astoria/README.md`](astoria/README.md).
- `docs/` — Standalone 100% offline interactive HTML/JS visualizer (`docs/index.html`, PL/EN toggle, Dark/Light theme, ready for GitHub Pages at `https://drhl.github.io/aes-coset-packing/`).
- `CITATION.cff`, `LICENSE`, `Dockerfile`, `requirements.txt`, `SHA256SUMS`, `provenance_records.sha256` — Citation metadata, MIT license, pinned Docker build, and full SHA-256 release manifests.

## Quick Verification

```bash
# 0. Install Python dependencies (Python 3.11+, numpy, z3-solver)
python -m pip install -r requirements.txt

# 1. Master integrity, statistical, Small-AES, and manuscript-consistency audit
python -B code/verify_all.py

# 2. Independent Z3 verification of 36-bit pairwise mutual exclusion (16/16 UNSAT)
python -B code/attack_verification/verify_filters.py

# 3. Independent seven-round offline arithmetic, MA, and memory ledger check
python -B code/tools/verify_offline_ledger.py

# 4. Recompile and replay frozen four-round AES cohorts (requires GCC or MSVC)
python -B code/tools/replay_observables.py paired
python -B code/tools/replay_observables.py cc
python -B code/tools/replay_observables.py values
```

### Docker (Pinned Reproducible Environment)

Build from the committed tree so the container holds the exact byte-for-byte files listed in `SHA256SUMS`:

```bash
git archive --format=tar HEAD | docker build -t aes-coset-packing -
docker run --rm aes-coset-packing           # all CPU checks (verify_all + Z3 + C replays + 7r checks)
docker run --rm aes-coset-packing --full    # adds slow seven-round planted checks
```

Optional Docker targets rebuild `paper/aes-7r-128.pdf` (`--target paper`) or run the CUDA GPU checks (`--target gpu`); see [`Dockerfile`](Dockerfile).

## Paper Section / Theorem / Table → Command → Archived Evidence

| Paper Section / Theorem / Table | Description | Command | Archived Evidence (`data/` & `code/`) |
| :--- | :--- | :--- | :--- |
| Sec. 3; Thms. 1–3; App. A.2 | Coset mutual exclusion (value, Sidon, APN–Sidon up to $m_c=15$), exact finite-model example & single-bit XOR layout orbit classification | `python -B code/tools/verify_packing_example.py` & `python -B code/verify_all.py` | `data/smt2/*.smt2`, `data/paired_labels_4r/*` |
| Sec. 4.1–4.3; Table 1; Alg. 1–2 | 36-bit pairwise mutual exclusion (Z3 16/16 UNSAT) & conservative seven-round offline arithmetic, MA, memory, and dual false-match ledger | `python -B code/attack_verification/verify_filters.py` & `python -B code/tools/verify_offline_ledger.py` & `python -B code/exp6_exact_complexity_ledger.py` | `data/ledger/complexity.log`, `data/excerpts/*`, `code/attack_verification/logs/verify_filters.log` |
| Sec. 4.3; App. A.5 | Targeted 7-round AES-128 (`+MC`) implementation checks: verbatim Alg. 1–2 (78/78 conforming, 0 wrong keys), NIST FIPS-197 concrete hit ($a=36$, $\Delta z_5=\mathtt{e0}$), and 100k/100k key-schedule inversion | `bash code/reproduce_all.sh` (or compile `code/attack_verification/verify_alg1_alg2_verbatim.c`) | `code/attack_verification/logs/verify_alg1_alg2_verbatim.log`, `code/attack_verification/found_hit.inc`, `code/attack_verification/logs/*.log` |
| Sec. 5.1; App. A.1–A.3; Table 3 | Four- & five-round AES-128/192/256 local-hit packing (12 configs), 1,000-key identical vs. distinct value labels, 8,192-key confirmatory CC ($5{,}128/8{,}192$), and 32,768-key paired XOR-layout test ($+15.70$ pp) | `python -B code/tools/verify_value_label_evidence.py .` & `python -B code/tools/replay_observables.py {paired,cc,values}` | `data/raw/exp17_single_key_and_nist_erratum.log`, `data/value_labels/*`, `data/cc_replication/*`, `data/paired_labels_4r/*` |
| Sec. 5.2; Table 2; App. A.4 | End-to-end 5-round (`50,000` distinct + `20 × 2,500` fixed-key) and 6-round (`16` distinct + `1 × 16` fixed-key) CMR Small-AES full-key recovery, TOST equivalence, false-match ratios, and Round-1 hyperplane check | `python -B code/tools/verify_cmr_observations.py data/cmr-series` & `python -B code/tools/replay_cmr_bootstrap.py data/cmr-series` | `data/cmr-series/*`, `data/reference/cmr_forward_kats.csv`, `astoria/exp19_cmr_5r_gpu.cu`, `astoria/exp20_cmr_6r_gpu.cu` |
| Full Artifact Audit | Complete SHA-256 manifest, provenance receipts, statistics, manuscript consistency, and ledger check | `python -B code/verify_all.py` | `SHA256SUMS`, `provenance_records.sha256` |

## Interactive Visualizer

Open [`docs/index.html`](docs/index.html) locally in any browser (100% offline, zero external dependencies, PL/EN toggle, Dark/Light theme) — or enable GitHub Pages from `/docs` — for an interactive walkthrough of the seven-round AES-128 trail, MixColumns $Z^5[15]$ cancellation, coset packing and pairwise mutual exclusion, the 3-branch 36-bit early join, and the empirical results.

## Scope

The four- and five-round AES measurements concern local known-key observables. The seven-round AES-128 construction is an idealized DS-MitM model analysis validated by verbatim reduced-domain Algorithm 1–2 checks (including a concrete NIST FIPS-197 36-bit hit at $a = 36$) and key-schedule inversion controls, not a full-scale black-box execution or an unconditional distribution theorem for every AES key. The Small-AES Round-1 hyperplane analysis is exploratory; its archived log contains rounded predictions.

## Citation

Machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff) (supported directly by GitHub's *"Cite this repository"* button).
