"""Reanalyse the preregistered CC binary outcomes and the independent exp17 value-label comparison."""
import argparse
import csv
import hashlib
import math
import re
import statistics
from pathlib import Path


N = 8192
P0 = -math.expm1(131072 * math.log1p(-2**-17))
MARGIN = 0.02
INPUT_SHA256 = "11708a0be9d8d306dbaa8ba31f4e8ed7b03f3a4da9e8323d28e01523eda5280d"


def read_trials(path, field):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream)
        if table.fieldnames != ["trial_id", field]:
            raise ValueError(f"Unexpected columns in {path.name}")
        trials = {}
        for row in table:
            index = int(row["trial_id"])
            if index in trials or not 1 <= index <= N:
                raise ValueError(f"Invalid or repeated trial ID {index}")
            trials[index] = row[field]
    if len(trials) != N:
        raise ValueError(f"Incomplete {path.name}: {len(trials)} of {N} trials")
    return trials


def binomial_tail(n, k, p, upper):
    """Sum binomial mass relative to its mode, including the observed k in the tail."""
    mode = math.floor((n + 1) * p)
    weights = [0.0] * (n + 1)
    weights[mode] = 1.0
    for i in range(mode, 0, -1):
        weights[i - 1] = weights[i] * i / (n - i + 1) * ((1 - p) / p)
    for i in range(mode, n):
        weights[i + 1] = weights[i] * (n - i) / (i + 1) * (p / (1 - p))
    tail = weights[k:] if upper else weights[:k + 1]
    return math.fsum(tail) / math.fsum(weights)


def clopper_pearson(n, k):
    def endpoint(upper_tail):
        left, right = 0.0, 1.0
        for _ in range(52):
            mid = (left + right) / 2
            tail = binomial_tail(n, k, mid, upper_tail)
            if (upper_tail and tail < 0.025) or (not upper_tail and tail > 0.025):
                left = mid
            else:
                right = mid
        return (left + right) / 2

    return (endpoint(True) if k else 0.0, endpoint(False) if k < n else 1.0)


def wilson(k, n):
    p = k / n
    z = statistics.NormalDist().inv_cdf(0.975)
    denom = 1 + z*z/n
    mid = (p + z*z/(2*n)) / denom
    half = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / denom
    return mid - half, mid + half


def label_comparison(path):
    log = path.read_text(encoding="utf-8-sig")
    def count(label):
        pattern = r"4r AES-128 Val\s+m_c=4 \(16b, " + re.escape(label) + r"\)\s*\|\s*(\d+)\s*/\s*(\d+)"
        found = re.findall(pattern, log)
        if len(found) != 1:
            raise ValueError(f"Expected one exp17 row for {label}")
        return tuple(map(int, found[0]))

    a, na = count("Asym, s=4")
    b, nb = count("Sym CTRL")
    pa, pb = a/na, b/nb
    al, au = wilson(a, na)
    bl, bu = wilson(b, nb)
    delta = pa - pb
    low = delta - math.hypot(pa-al, bu-pb)
    high = delta + math.hypot(au-pa, pb-bl)
    sym = -math.expm1(16384 * math.log1p(-2**-16))
    asym = -math.expm1(16384 * math.log1p(-2**-14))
    print(f"Value-label comparison, separate samples: identical {b}/{nb}; distinct {a}/{na}")
    print(f"Finite-model probabilities: {sym:.12f}, {asym:.12f}; difference {100*(asym-sym):.6f} pp")
    print(f"Observed difference {100*delta:.6f} pp; pointwise Newcombe 95% CI [{100*low:.6f}, {100*high:.6f}] pp")


def analyse(directory, exp17):
    seeds_path, obs_path = directory/"start_states.csv", directory/"outcomes.csv"
    if hashlib.sha256(seeds_path.read_bytes()).hexdigest() != INPUT_SHA256:
        raise ValueError("Start-state file differs from the premeasurement digest")
    seeds = read_trials(seeds_path, "start_state_hex")
    outcomes = read_trials(obs_path, "hit")
    if not all(re.fullmatch("[0-9a-f]{16}", s) for s in seeds.values()):
        raise ValueError("Invalid 64-bit start state")
    if not all(v in ("0", "1") for v in outcomes.values()):
        raise ValueError("Expected one binary indicator per trial")
    x = sum(int(v) for v in outcomes.values())
    low, high = clopper_pearson(N, x)
    if high < P0 - MARGIN:
        decision = "below tolerance"
    elif low > P0 + MARGIN:
        decision = "above tolerance"
    elif low >= P0 - MARGIN and high <= P0 + MARGIN:
        decision = "within tolerance"
    else:
        decision = "inconclusive"
    for lo, hi, expected in [(0,4927,"below tolerance"), (4928,5101,"inconclusive"),
                             (5102,5257,"within tolerance"), (5258,5427,"inconclusive"),
                             (5428,N,"above tolerance")]:
        if lo <= x <= hi and expected != decision:
            raise ValueError("Interval decision disagrees with the frozen integer rule")
    for file in [seeds_path, obs_path]:
        print(f"SHA256 {file.name}: {hashlib.sha256(file.read_bytes()).hexdigest()}")
    print(f"Confirmed trial IDs: 1..{N}; distinct start states: {len(set(seeds.values()))}")
    print(f"New series: {x}/{N} = {100*x/N:.6f}%")
    print(f"Clopper-Pearson 95% CI: [{100*low:.6f}, {100*high:.6f}]%")
    print(f"Model {100*P0:.9f}%; difference {100*(x/N-P0):+.6f} pp")
    print(f"Prespecified decision: {decision}")
    label_comparison(exp17)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurement_directory", type=Path)
    parser.add_argument("exploratory_exp17_log", type=Path)
    args = parser.parse_args()
    analyse(args.measurement_directory, args.exploratory_exp17_log)
