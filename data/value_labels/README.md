# Value-label evidence

The two independent samples contain 1,000 keys each. The identical-label control gives 984 raw hits and 223 keys with at least one hit; the distinct-label design gives 994 raw hits and 636 such keys. The finite-model probabilities are 22.12% and 63.21%, respectively.

The field `th=63.21%` in `raw/exp17_single_key_packing_and_nist_erratum.log` is a display field computed with the mutually exclusive-event formula in both rows. It is not the appropriate model prediction for the identical-label control; that prediction is 22.12%.

To rebuild the measurement and compare every ordered result, run from the repository root:

```sh
python -B tools/replay_observables.py values
```

`raw_counts.log` records the replay totals. The input generation and measurement code are in `replay_value_labels.py` and the shared AES sources used by the replay driver.
