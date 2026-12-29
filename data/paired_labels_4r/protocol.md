# Prospective paired four-round AES-128 label experiment

Recorded on 8 December 2026 before generating the new input list or evaluating any trial. This experiment measures a local Boolean pattern on known random test keys. The baseline is the least-significant-bit projection of the archived exp3 indexed labels on positions 0 through 6. The projected endpoint and its AES measurements are new.

## Sampling and observable

Use exactly 32,768 independent trial draws. For each ID draw 16 bytes of AES-128 key and 15 independent passive plaintext bytes from the operating system random source, with replacement. Do not use historical starts or filter draws by key, plaintext, duplication, or outcome. Freeze the ordered list and its SHA-256 before evaluation. Each trial has a single full delta-set of 256 plaintexts. Set byte 0 to each x from 0 to 255, and hold bytes 1 through 15 fixed. Apply initial AddRoundKey followed by four full AES rounds including MixColumns in round four, as in the exp17 forward value experiment. Define f(x) as the low bit of state byte 0. Both patterns use this same array under the same key.

For each XOR reference t from 0 to 255, compare f(t XOR i) at all i from 0 to 6 against the binary labels. Position 7 is free. The baseline B has ones at {1,3,5}. The comparator O has ones at {0,1,2}. The remaining specified positions require zero. For each layout store the count of matching references and use its positive-count indicator as the trial outcome. The primary unit is one paired key and delta-set. The target is the difference of marginal probabilities P(O hits) minus P(B hits) under the stated joint sampling of key and passive bytes.

## Prediction and precision

Under uniform independent output bits there are 32 independent cosets of eight positions in a delta-set. Among the 256 words in one coset the coverage counts are 10 for B and 16 for O. The two sets of covered words are disjoint for these particular patterns. The expected raw count is 2 per key for each layout. The predicted any-hit rates are 1−(246/256)^32 and 1−(240/256)^32. The primary prediction is their difference, Δ0 = (246/256)^32 − (240/256)^32 = 0.15262288123310858. The prespecified tolerance is ±0.0200, an absolute margin of two percentage points. This model is a prediction about the observable and imposes no independence requirement across the 32 cosets for the empirical interval.

The sample size was chosen for precision. Under the model P(B=0,O=1) is about 0.24693 and P(B=1,O=0) about 0.09431. At 32,768 trials the planned interval has an approximate half-width of 0.90 percentage points.

## Analysis and decision

Tabulate n00, n01, n10 and n11 in the order (B,O). The estimate is (n01−n10)/32768. For each discordant cell probability use its marginal two-sided 97.5% equal-tailed Clopper–Pearson interval (0.0125 in each tail). Form the interval [L01−U10,U01−L10]. By simultaneous coverage (Bonferroni) this is a conservative, at-least-95% confidence interval for the paired difference. Use unrounded limits throughout.

* Report **within tolerance** if the whole interval is inside [Δ0−0.02,Δ0+0.02], inclusive.
* Report **below** or **above tolerance** if the whole interval is strictly on the corresponding side of the band.
* All remaining cases are **inconclusive** for agreement in magnitude.

Report both raw-count totals and means, both any-hit rates, the four paired counts, measured difference with interval, deviation from the prediction and run time. Raw means and marginal rates are descriptive. Analyse the fixed cohort only after all rows are complete. There is no interim decision, early stopping, adaptive choice of labels or increase of sample size. In case of technical failure retry only the frozen inputs and record the incident. Public fixed vectors and exhaustive checks on abstract eight-bit words may be used for preflight. Repeating a run on the same inputs is a reproducibility check and adds no observations.

## Evidence

Preserve the dated premeasurement digest of the protocol, measurement and analysis files, the separate digest of the input list, the ordered counts, and the measurement-host execution receipt with host, compiler, command and elapsed time. This is a local prospective protocol with filesystem records; it has no external registration number.
