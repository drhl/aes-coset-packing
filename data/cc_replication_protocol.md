# Confirmatory protocol for the four-round AES-128 chosen-ciphertext hit rate

Local analysis plan recorded on 8 December 2026, before collecting the new series. The original observation of 342 hits among 500 keys motivated this replication. The confirmatory endpoint, sample size and decision rules below refer only to the new series. [Exploratory run, exp17](../raw/exp17_single_key_and_nist_erratum.log)

## Population and endpoint

Use the four-round AES-128 chosen-ciphertext configuration from exp17 with five difference conditions and a 20-bit observation. Keep its observable, labels, within-key structure schedule and definition of a hit. For each of 8,192 newly sampled trials, use one key across all 4,096 sets assigned to that key. Record one binary outcome for that trial, equal to one if any of its sets has a hit. The sum of these indicators is $X$.

The estimand $p$ is the population probability of at least one hit over the joint draw of a key and its assigned data according to this protocol. A particular key may have a different conditional hit probability. Independence across trial draws gives marginally independent Bernoulli observations with parameter $p$, allowing dependence among sets within each trial.

## Sampling and stopping

Before evaluating any outcome, draw one independent, uniform 64-bit generator start state per trial, with replacement, from the operating system's random source. Save the indexed list and its SHA-256 digest. Use each state as the input to the existing exp17 within-trial generator for the key and the initial structure. This preserves the within-trial sampling convention and replaces the original deterministic allocation of start states across trials with independent draws. The reference source is identified by SHA-256 <code>d65ce8ade0120a0262052a3ff318faf250424e770b35ddd2764ac75c32a97ea7</code>.

Keep all 8,192 indexed trials, including any coincident draws. If a run is interrupted, resume the same outstanding trial IDs with the same inputs. Analyze once after all outcomes are available. Report the input-list digest, the measurement-program digest, the completed count, the per-trial indicators and any deviations alongside the result. An incomplete series is reported as incomplete.

## Reference probability and decision

The finite model gives $p_0=1-(1-2^{-17})^{131072}\approx0.632121962181717$. Fix the absolute tolerance at 0.02. The comparison band is $[p_0-0.02,p_0+0.02]\approx[0.6121219622,0.6521219622]$. It concerns deviations in the population hit rate at the specified configuration.

Report $X/8192$ and a two-sided equal-tailed 95% Clopper–Pearson interval $[L,U]$. Use the exact expression for $p_0$ and unrounded endpoints for decisions. Round only the displayed results. For $X=0$ set $L=0$, and for $X=8192$ set $U=1$. [Exact binomial interval](https://www.stat.ethz.ch/R-manual/R-devel/library/stats/html/binom.test.html)

| Keys with a hit, inclusive | Decision |
|---|---|
| 0–4,927 | $U<p_0-0.02$. The population hit rate is below the model by more than two percentage points at the stated confidence level. |
| 4,928–5,101 | The interval crosses the lower boundary. The decision relative to the tolerance is inconclusive. |
| 5,102–5,257 | $L\ge p_0-0.02$ and $U\le p_0+0.02$. The entire interval lies within the prespecified tolerance. |
| 5,258–5,427 | The interval crosses the upper boundary. The decision relative to the tolerance is inconclusive. |
| 5,428–8,192 | $L>p_0+0.02$. The population hit rate exceeds the model by more than two percentage points at the stated confidence level. |

## Planning checks and reporting

At $p=p_0$, the exact binomial probability of the within-tolerance decision is 0.92598246. At $p=0.684$, the probability of the above-tolerance decision is 0.99998378. This second probability is specific to that effect size. For example, a hypothetical 5,178 hits gives a 95% interval of [62.1531%, 64.2535%]. At the more sensitive upper boundary, the lower limit for 5,427 hits is 0.652118362, just below $p_0+0.02$.

Show the original 342/500 (68.40%) separately as exploratory context. The primary decision compares the new series with the model. A comparison of the two measured population rates would require a separate two-sample analysis accounting for uncertainty in both series. The independent comparison of identical and distinct value labels in the manuscript uses different conditions and has its own evidence.
