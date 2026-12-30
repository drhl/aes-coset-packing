# Coset Packing for Seven-Round AES-128: Verification & Reproducibility Artifact

This repository contains the complete LaTeX manuscripts (both the 19-page self-contained preprint and the synced IEEE TIFS submission), reproducible verification suite (`code/verify_all.py`), verbatim seven-round implementation checks, frozen experimental cohorts (`data/`), GPU Small-AES measurement sources (`astoria/`), and interactive HTML/JS explainer (`docs/`) accompanying the manuscript:

> **Coset Packing for Seven-Round AES-128: A 256-Fold Data Reduction in the Idealized DS-MitM Model**

**Authors:** Michał Glet (Military University of Technology, Warsaw, Poland), Kamil Kaczyński (Military University of Technology, Warsaw, Poland), Ricardo Pontaza (Technology Innovation Institute (TII), Abu Dhabi, UAE)  
**Repository:** <https://github.com/drhl/aes-coset-packing>  
**Interactive Attack Visualizer (GitHub Pages):** <https://drhl.github.io/aes-coset-packing/>

Full-round versions of the analyzed standards (**AES-128** 10R, **AES-192** 12R, and **AES-256** 14R) remain secure.

The central practical-data ($D \le 2^{48}$) seven-round AES-128 (`+MC`) result tests all 256 reference-anchored partial $\delta$-sets per full set with Sidon difference targets and a deterministic 36-bit early join ($\mathrm{low4}(\Delta z_5) = 0$). In the stated idealized DS-MitM query model it achieves a 256-fold chosen-plaintext reduction at both published operating points of Bao et al. (IACR CiC 2026) while leaving online/offline time and memory unchanged: from $2^{44}$ to **$2^{36}$** chosen plaintexts at below $2^{112.7}\;\mathrm{Enc}$ online, complete conservative offline arithmetic below $2^{113.9}\;\mathrm{Enc}$ (S-box work $2^{74.1}\;\mathrm{Enc}$), packed expected memory below $2^{116.8}$ states, and **16 expected returned records** per probe without relying on an independent table-retention coin; and, without table thinning, from $2^{40}$ to **$2^{32}$** chosen plaintexts at $2^{108.7}$ online and $2^{117.9}$ offline $\mathrm{Enc}$ ($2^{120.8}$ states).

---

## Repository Layout

```text
.
├── SHA256SUMS                            # Sole current-file SHA-256 release manifest (100% pass under sha256sum -c)
├── CITATION.cff                          # Machine-readable citation metadata (with all author ORCIDs)
├── Dockerfile                            # Pinned reproducible CPU / paper / GPU build targets
├── requirements.txt                      # Python dependencies: numpy, z3-solver
├── LICENSE                               # MIT License
├── .github/workflows/pages.yml           # GitHub Pages deployment workflow for docs/
├── paper/                                # Two synced LaTeX builds & precompiled PDFs (see paper/README.md)
│   ├── aes-7r-128.pdf                    # 19-page self-contained archival preprint (main.tex + Appendix A)
│   └── tifs/                             # Synced IEEE TIFS 12-page main + 3-page supplementary submission
├── code/                                 # Master verifier, reproduction runner, ledger, and 7R checks (see code/README.md)
│   ├── verify_all.py                     # One-command integrity, statistics, Small-AES, and manuscript audit
│   ├── reproduce_all.sh                  # Automated end-to-end reproduction script (default / --full / --gpu / --paper)
│   ├── exp3..exp19_*.{c,py}              # Algebraic/SMT, ledger, and reduced-round CPU measurement sources
│   ├── tools/                            # Modular Python verifiers and C cohort replay harnesses
│   └── attack_verification/              # Verbatim 7R AES-128 Alg. 1–2 C verifier, Z3 filter prover, and logs
├── data/                                 # Frozen cohorts, Small-AES CSVs, KATs, SMT2 proofs, and complexity ledger
│   ├── cmr-series/                       # 5R (50k + 20×2.5k) and 6R (16 + 1×16) CMR Small-AES logs, CSVs, and audits
│   ├── raw/                              # 4R & 5R AES packing logs (exp3, exp10, exp12, exp14, exp17; see data/raw/README.md)
│   ├── paired_labels_4r/                 # Frozen 32,768-key paired binary-layout cohort & SHA-256 receipts
│   ├── cc_replication/                   # Preregistered 8,192-key chosen-ciphertext confirmation cohort
│   ├── value_labels/                     # 1,000-key identical vs. distinct value-label raw replay evidence
│   ├── ledger/                           # Exact 7R arithmetic, MA, and memory ledger (complexity.log)
│   ├── excerpts/                         # Indexed ledger excerpts & Bao et al. baseline transcription (SOURCES.tsv)
│   ├── reference/                        # CMR Small-AES forward KATs
│   ├── smt2/                             # 13 Z3 SMT-LIB2 APN–Sidon mutual-exclusion certificates
│   └── historical_pre_redaction_hashes.txt # Archival pre-redaction receipt digests referenced by freeze.json/run_receipt.json
├── astoria/                              # Dual-GPU CUDA sources for 5R/6R CMR Small-AES (see astoria/README.md)
└── docs/                                 # Standalone bilingual (PL/EN) interactive GitHub Pages visualizer (docs/index.html)
```

Detailed per-directory notes live in [`paper/README.md`](paper/README.md), [`code/README.md`](code/README.md), [`data/raw/README.md`](data/raw/README.md), and [`astoria/README.md`](astoria/README.md).

---

## Quick Verification (Any Laptop CPU)

The only Python dependencies are `numpy` and `z3-solver` (plus GCC or MSVC for optional C cohort replays):

```bash
python3 -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python3 -B code/verify_all.py
```

`code/verify_all.py` executes six independent verification checks (exiting with status `0` only if every assertion passes):
1. **Release Manifest & Archival Receipts:** Verifies every file in `SHA256SUMS` (including both synced preprint and IEEE TIFS PDFs) and validates archival pre-redaction receipt links in `data/historical_pre_redaction_hashes.txt`.
2. **Combinatorial & XOR-Layout Theory:** Enumerates all single-bit XOR layout orbits (`n = 8, 16`) and checks the exact finite-model coset-packing example (`verify_packing_example.py`).
3. **Reduced-Round AES Cohorts:** Audits the frozen `32,768`-key paired binary-layout cohort (`+15.70 pp`), the `8,192`-key preregistered chosen-ciphertext confirmation (`5,128/8,192`), and the `1,000`-key identical vs. distinct value-label contrast (`223/1,000` vs. `636/1,000`).
4. **CMR Small-AES KATs & End-to-End Series:** Checks all 16 CMR S-box entries, published single-cell vectors, 50/50 5R & 6R round-trip/key-schedule inversions, all 10 manuscript Table II rows against raw per-trial CSVs, and all four 2,000-resample bootstrap/TOST analyses.
5. **Seven-Round Verbatim Checks & Complexity Ledger:** Verifies `code/attack_verification/SHA256SUMS`, the verbatim Algorithm 1–2 log (`78/78` conforming, `0` wrong keys, NIST FIPS-197 Appendix B concrete hit at `a = 36`), the complete conservative offline arithmetic/MA/memory ledger (`verify_offline_ledger.py`), and dual false-match accountings.
6. **Dual-Manuscript Consistency:** Cross-checks all key exponents, bounds, and citations across both `paper/main.tex` and `paper/tifs/tifs_main.tex`.

### Standalone Verification Scripts & C Replays

```bash
# Independent Z3 proof of 36-bit pairwise mutual exclusion (16/16 UNSAT)
python3 -B code/attack_verification/verify_filters.py

# Independent 7-round offline arithmetic, MA, and memory ledger check
python3 -B code/tools/verify_offline_ledger.py

# Recompile and replay frozen 4-round AES cohorts from C (requires GCC or MSVC)
python3 -B code/tools/replay_observables.py paired
python3 -B code/tools/replay_observables.py cc
python3 -B code/tools/replay_observables.py values

# Full automated CPU reproduction (manifest + Z3 + ledger + C replays + 7R C binaries)
bash code/reproduce_all.sh
```

### Docker (Pinned Reproducible Environment)

Build from the committed tree so the container holds the exact byte-for-byte files listed in `SHA256SUMS`:

```bash
git archive --format=tar HEAD | docker build -t aes-coset-packing -
docker run --rm aes-coset-packing           # all CPU checks (verify_all + Z3 + C replays + 7R checks)
docker run --rm aes-coset-packing --full    # adds slow 7-round planted checks
```

Optional Docker targets rebuild `paper/aes-7r-128.pdf` (`--target paper`) or run the CUDA GPU checks (`--target gpu`); see [`Dockerfile`](Dockerfile).

---

## Paper Section / Theorem / Table → Command → Archived Evidence

| Paper Section / Theorem / Table | Description | Command | Archived Evidence (`data/` & `code/`) |
| :--- | :--- | :--- | :--- |
| Sec. 3; Thms. 1–2; Cor. 1; App. A.1 (TIFS Sec. III; Supp. S-I) | Coset mutual exclusion (value, Sidon, APN–Sidon up to $m_c=15$), exact finite-model example & single-bit XOR layout orbit classification | `python3 -B code/tools/verify_packing_example.py` & `python3 -B code/verify_all.py` | `data/smt2/*.smt2`, `data/paired_labels_4r/*`, `data/raw/exp12_apn_sidon_packing.log` |
| Sec. 4.1–4.4; Table 1; Alg. 1–2 (TIFS Sec. IV; Table I) | 36-bit pairwise mutual exclusion (Z3 16/16 UNSAT) & conservative seven-round offline arithmetic, MA, memory, and dual false-match ledger | `python3 -B code/attack_verification/verify_filters.py` & `python3 -B code/tools/verify_offline_ledger.py` & `python3 -B code/exp6_exact_complexity_ledger.py` | `data/ledger/complexity.log`, `data/excerpts/*`, `code/attack_verification/logs/verify_filters.log` |
| Sec. 4.4 (TIFS Sec. IV-D) | Targeted 7-round AES-128 (`+MC`) implementation checks: verbatim Alg. 1–2 (78/78 conforming, 0 wrong keys), NIST FIPS-197 Appendix B concrete hit ($a=36$, $\Delta z_5=\mathtt{e0}$, $Y^2[12]$-indexing), 100k/100k key-schedule inversion, plus auxiliary CUDA search on independent key `0x31+7i` ($a=71$, $X^2[12]$-indexing) | `bash code/reproduce_all.sh` (or compile `code/attack_verification/verify_alg1_alg2_verbatim.c`) | `code/attack_verification/logs/verify_alg1_alg2_verbatim.log`, `code/attack_verification/logs/keyrec_verify.log`, `code/attack_verification/found_hit.inc` (key `0x31+7i`, $a=71$), `code/attack_verification/logs/fixedhit_*.log` |
| Sec. 5.1; App. A.1–A.2; Table 3 (TIFS Sec. V-A; Supp. S-I–S-II, Table S-I) | Four- & five-round AES-128/192/256 local-hit packing (12 configs), 1,000-key identical vs. distinct value labels, 8,192-key confirmatory CC ($5{,}128/8{,}192$), and 32,768-key paired XOR-layout test ($+15.70$ pp) | `python3 -B code/tools/verify_value_label_evidence.py .` & `python3 -B code/tools/replay_observables.py {paired,cc,values}` | `data/raw/exp17_single_key_and_nist_erratum.log`, `data/value_labels/*`, `data/cc_replication/*`, `data/paired_labels_4r/*` |
| Sec. 5.2; Table 2; App. A.3 (TIFS Sec. V-B; Table II; Supp. S-III) | End-to-end 5-round (`50,000` distinct + `20 × 2,500` fixed-key) and 6-round (`16` distinct + `1 × 16` fixed-key) CMR Small-AES full-key recovery, TOST equivalence, false-match ratios, and Round-1 hyperplane check | `python3 -B code/tools/verify_cmr_observations.py data/cmr-series` & `python3 -B code/tools/replay_cmr_bootstrap.py data/cmr-series` | `data/cmr-series/*`, `data/reference/cmr_forward_kats.csv`, `astoria/exp19_cmr_5r_gpu.cu`, `astoria/exp20_cmr_6r_gpu.cu` |
| Full Artifact Audit | Complete SHA-256 release manifest, archival pre-redaction receipt links, statistics, dual-manuscript consistency, and ledger check | `python3 -B code/verify_all.py` | `SHA256SUMS`, `data/historical_pre_redaction_hashes.txt` |

---

## Interactive Attack Visualizer

Launch the live bilingual (PL/EN, Dark/Light) interactive visualizer directly in your browser via GitHub Pages:

- **Live URL:** <https://drhl.github.io/aes-coset-packing/>
- **Offline local copy:** open [`docs/index.html`](docs/index.html) directly in any browser (100% self-contained, zero external dependencies).

The visualizer provides an interactive walkthrough of the seven-round AES-128 trail, MixColumns $Z^5[15]$ cancellation, coset packing and pairwise mutual exclusion across $\mathbb{F}_2^3$, the three-branch 36-bit early offline join, and the empirical AES / Small-AES results.

---

## Reproducing GPU Small-AES Campaigns (NVIDIA CUDA)

All archived Small-AES CSV datasets (`data/cmr-series/`) are verified on CPU by `code/verify_all.py`, and small-scale CPU end-to-end tests can be compiled from `code/exp19_cmr_5r_cpu.c`. To re-run the full 50,000-key five-round and 16-key six-round CUDA campaigns (`astoria/exp19_cmr_5r_gpu.cu`, `astoria/exp20_cmr_6r_gpu.cu`) or the auxiliary fixed-target CUDA search (`code/attack_verification/gpu_fixedhit_search.cu`), see [`astoria/README.md`](astoria/README.md) or run `bash code/reproduce_all.sh --gpu`.

---

## Scope

The four- and five-round AES measurements concern local known-key observables. The seven-round AES-128 construction is an idealized DS-MitM model analysis validated by verbatim reduced-domain Algorithm 1–2 checks (including a concrete NIST FIPS-197 Appendix B 36-bit hit at $a = 36$ under exact $Y^2[12]$-indexing) and key-schedule inversion controls, not a full-scale black-box execution or an unconditional distribution theorem for every AES key. The Small-AES Round-1 hyperplane analysis is exploratory; its archived log contains rounded predictions.

---

## Citation

Machine-readable citation metadata (including ORCIDs for all authors) is provided in [`CITATION.cff`](CITATION.cff) and supported directly by GitHub's *"Cite this repository"* button.

---

## License

Released under the MIT License (see [`LICENSE`](LICENSE)).
