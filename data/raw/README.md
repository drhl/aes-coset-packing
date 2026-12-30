# Archived Raw Experiment Logs (`data/raw/`)

This directory preserves the original command-line outputs of the exploratory and algebraic AES packing experiments whose sources live in `code/`:

| Archived Log | Generating Source (`code/`) | Summary |
| :--- | :--- | :--- |
| `exp3_256translate_packing.log` | `code/exp3_256translate_packing_stats.c` | Exhaustive pairwise classification over all 32,640 pairs in $\mathbb{F}_2^8$ (value and difference constraints, $m_c = 3\text{--}7$) plus $2^{29}$-translate four- and five-round AES packing statistics. |
| `exp10_bonus_and_bench.log` | `code/exp10_bonus_discoveries_and_bench.c` | Auxiliary six- and seven-round algebraic identity checks and x86-64 microbenchmark comparing 32-byte XOR merges against S-box merges. |
| `exp12_apn_sidon_packing.log` | `code/exp12_apn_sidon_packing.py` | Verification of the 16-element cubic APN--Sidon set over $\mathbb{F}_{16}$, overlap audit for $S = A \times A$ at $m_c = 8$ and $m_c = 3\text{--}15$, and Z3 formal UNSAT proofs exported to `data/smt2/`. |
| `exp14_apn_and_cc_packing.log` | `code/exp14_apn_and_cc_packing_stats.c` | Large-scale ($2^{28}$ translates/test) four-round backward chosen-ciphertext and five-round APN--Sidon AES packing statistics (includes the early CC series aggregate `P(>=1 hit @1/p)=161/256`). |
| `exp17_single_key_and_nist_erratum.log` | `code/exp17_single_key_packing_and_nist_erratum.c` | Fixed-single-key Monte Carlo benchmark across 12 four- and five-round AES-128/192/256 configurations (256--1,000 independent keys each, 95% Wilson CIs, multi-hit coset counts, and dispersion ratios) reported in Appendix A.2 / Table 3 (Supplementary Table S-I). |

## Note on the Historical `th=63.21%` Column in `exp17_single_key_and_nist_erratum.log`

When `exp17_single_key_packing_and_nist_erratum.c` formatted its summary table, it printed the constant mutually-exclusive reference rate `th=63.21%` ($1 - e^{-1}$) in the rightmost column of **every** row, including the symmetric all-zero control rows (`Sym CTRL`). For symmetric controls, base events inside a coset collide rather than remaining mutually exclusive, so `63.21%` is **not** the finite-model prediction for those rows. In particular, for the four-round AES-128 `m_c=4` identical-value-label control (`c_i = 0`, 16-bit, $s = 4$), the exact finite-model probability is $1 - (1 - 2^{-16})^{16384} \approx 22.12\%$ (matching the observed $223/1000 = 22.30\%$), as derived in the paper and audited by `code/tools/verify_value_label_evidence.py` and `data/value_labels/README.md`.
