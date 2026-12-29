"""Analyse the fixed paired four-round label experiment. Uses only the Python standard library."""

import argparse
import csv
import hashlib
import io
import json
import math
from fractions import Fraction
from pathlib import Path


TRIALS = 32768
TAIL = 0.0125
MARGIN = 0.02
BASELINE_MISS = Fraction(246, 256) ** 32
OPTIMUM_MISS = Fraction(240, 256) ** 32
PREDICTION = float(BASELINE_MISS - OPTIMUM_MISS)


def binomial_tail(n, k, p, upper):
    """Mode-relative binomial summation as in the repository's verify_cc_replication.py."""
    mode = min(n, math.floor((n + 1) * p))
    weights = [0.0] * (n + 1)
    weights[mode] = 1.0
    for i in range(mode, 0, -1):
        weights[i - 1] = weights[i] * i / (n - i + 1) * ((1 - p) / p)
    for i in range(mode, n):
        weights[i + 1] = weights[i] * (n - i) / (i + 1) * (p / (1 - p))
    tail = weights[k:] if upper else weights[:k + 1]
    return math.fsum(tail) / math.fsum(weights)


def clopper_pearson(n, k):
    """Equal-tailed 97.5% CI (each tail has probability 0.0125)."""
    def endpoint(upper_tail):
        left, right = 0.0, 1.0
        for _ in range(52):
            mid = (left + right) / 2
            tail = binomial_tail(n, k, mid, upper_tail)
            if (upper_tail and tail < TAIL) or (not upper_tail and tail > TAIL):
                left = mid
            else:
                right = mid
        return (left + right) / 2

    return (endpoint(True) if k else 0.0, endpoint(False) if k < n else 1.0)


def decision(low, high):
    if high < PREDICTION - MARGIN:
        return "below tolerance"
    if low > PREDICTION + MARGIN:
        return "above tolerance"
    if low >= PREDICTION - MARGIN and high <= PREDICTION + MARGIN:
        return "within tolerance"
    return "inconclusive"


def analyze(path):
    data = path.read_bytes()
    rows = csv.reader(io.StringIO(data.decode("ascii"), newline=""))
    if next(rows, None) != ["trial_id", "raw_baseline", "raw_optimum"]:
        raise ValueError("Unexpected input columns")
    cells = {"n00": 0, "n01": 0, "n10": 0, "n11": 0}
    raw_baseline = raw_optimum = 0
    for i, row in enumerate(rows, 1):
        if len(row) != 3 or row[0] != str(i) or i > TRIALS:
            raise ValueError(f"Unexpected trial ID or fields at record {i}")
        if not all(v.isdecimal() for v in row[1:]):
            raise ValueError(f"Invalid raw counts at trial {i}")
        baseline, optimum = map(int, row[1:])
        # 32 cosets; at most four and one successful base(s) per coset, respectively.
        if baseline > 128 or optimum > 32:
            raise ValueError(f"Raw count exceeds its per-key bound at trial {i}")
        raw_baseline += baseline
        raw_optimum += optimum
        cells[f"n{int(baseline > 0)}{int(optimum > 0)}"] += 1
    if sum(cells.values()) != TRIALS:
        raise ValueError(f"Expected all {TRIALS} trial IDs")

    ci01 = clopper_pearson(TRIALS, cells["n01"])
    ci10 = clopper_pearson(TRIALS, cells["n10"])
    low, high = ci01[0] - ci10[1], ci01[1] - ci10[0]
    delta = (cells["n01"] - cells["n10"]) / TRIALS
    hits_baseline = cells["n10"] + cells["n11"]
    hits_optimum = cells["n01"] + cells["n11"]
    return {
        "outcomes_sha256": hashlib.sha256(data).hexdigest(),
        "trials": TRIALS,
        "cell_order": ["baseline_hit", "optimum_hit"],
        "paired_cells": cells,
        "baseline": {"keys_with_hit": hits_baseline, "hit_rate": hits_baseline / TRIALS,
                     "raw_hits": raw_baseline, "raw_hits_per_key": raw_baseline / TRIALS},
        "optimum": {"keys_with_hit": hits_optimum, "hit_rate": hits_optimum / TRIALS,
                    "raw_hits": raw_optimum, "raw_hits_per_key": raw_optimum / TRIALS},
        "model": {"baseline_hit_rate": float(1 - BASELINE_MISS),
                  "optimum_hit_rate": float(1 - OPTIMUM_MISS), "delta": PREDICTION},
        "delta_optimum_minus_baseline": delta,
        "delta_minus_prediction": delta - PREDICTION,
        "ci_method": "Bonferroni simultaneous equal-tailed Clopper-Pearson for discordant cells",
        "n01_probability_ci_97_5": ci01,
        "n10_probability_ci_97_5": ci10,
        "delta_ci_at_least_95": [low, high],
        "tolerance_band": [PREDICTION - MARGIN, PREDICTION + MARGIN],
        "decision": decision(low, high),
        "units": "Rates and differences are probabilities on the 0-to-1 scale.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outcomes", type=Path)
    print(json.dumps(analyze(parser.parse_args().outcomes), indent=2, allow_nan=False))
