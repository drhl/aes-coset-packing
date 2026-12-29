"""Recalculate point estimates and paired recovery intervals from four CSVs.

Usage: python -B verify_cmr_observations.py DIRECTORY
DIRECTORY is the cmr-series directory in this artifact.
The published bootstrap intervals are in the archived statistical reports.
"""

import argparse
import csv
import math
import statistics
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


# Table record counts from the [Offline] lines of the raw run logs.
METHODS = {"p": ("Packed", 48, 1048111), "b1": ("Bao-A1", 52, 16765536),
           "b2": ("Bao-A2", 48, 1049708)}
PAIR_ORDER = ((1, 1), (1, 0), (0, 1), (0, 0))


@dataclass(frozen=True)
class Series:
    csv_name: str
    rounds: int
    keys: int
    structures: int
    # Paired outcomes in PAIR_ORDER versus A1 and (where applicable) A2.
    pairs: tuple
    # Full-width false counts POST, PRE, POST/model, POST/PRE for each method.
    matches: tuple


SERIES = (
    Series("exp19_cmr_5r_50k_perkey.csv", 5, 50000, 1,
           ((19938, 11612, 11618, 6832), (19946, 11604, 11549, 6901)),
           ((3082, 224, 0.9867, 0.8599), (3023, 45, 0.9681, 1.0497),
            (3135, 197, 1.0021, 0.9946))),
    Series("exp21a_cmr_5r_fixedkey_perrun.csv", 5, 20, 2500,
           ((20018, 11711, 11537, 6734), (20008, 11721, 11564, 6707)),
           ((3127, 204, 1.0011, 0.9580), (3080, 40, 0.9863, 1.2031),
            (3184, 203, 1.0178, 0.9803))),
    Series("exp20_cmr_6r_16keys_perkey.csv", 6, 16, 1,
           ((10, 2, 3, 1),),
           ((65438, 2029, 0.9989, 1.0079), (64973, 2032, 0.9921, 0.9992))),
    Series("exp21b_cmr_6r_fixedkey_perstruct.csv", 6, 1, 16,
           ((8, 4, 2, 2),),
           ((64872, 2023, 0.9903, 1.0021), (65333, 1980, 0.9976, 1.0312))),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass
class Counts:
    recovered: int = 0
    raw_events: int = 0
    post: int = 0
    pre: int = 0
    post_trials: int = 0
    pre_trials: int = 0

    def observe(self, row, method, rounds):
        def count(suffix):
            value = int(row[method + "_" + suffix])
            require(value >= 0, f"{method}_{suffix} is negative")
            return value

        width = str(METHODS[method][1])
        ok = count("ok")
        require(ok in (0, 1) and count("raw") == count("rec") == ok,
                f"{method} raw/read/recovery flags disagree")
        require(count("wrong") == 0, f"{method} accepted an incorrect key")
        self.recovered += ok
        self.pre += count("pre" + width)
        self.pre_trials += count("npre")
        if rounds == 5:
            self.post += count("fp" + width)
            self.post_trials += count("npost")
        else:
            raw = count("rawcnt")
            wrong_outer, true_outer = count("fpw" + width), count("fpt" + width)
            require((raw > 0) == bool(ok) and count("fm_tot") == raw + wrong_outer + true_outer,
                    f"{method} raw count or full-width match total disagrees")
            require((wrong_outer, true_outer) == (count("fm_wk0"), count("fm_tk0")),
                    f"{method} full-width false-count columns disagree")
            self.raw_events += raw
            self.post += wrong_outer + true_outer
            self.post_trials += count("nwk0") + count("ntk0")
        return ok


def report_pairs(series, names, pairs, per_key):
    n = series.keys * series.structures
    for name, expected in zip(names[1:], series.pairs):
        table = tuple(pairs[name][outcome] for outcome in PAIR_ORDER)
        require(table == expected, f"{name} paired table {table} differs from {expected}")
        _, only_p, only_b, _ = table
        delta = (only_p - only_b) / n
        print(f"  Packed versus {METHODS[name][0]}: {table}; difference {100 * delta:+.3f} pp")
        if series.rounds == 6:
            discordant = only_p + only_b
            tail = sum(math.comb(discordant, i) for i in range(min(only_p, only_b) + 1))
            print(f"    Exact two-sided McNemar p = {min(1, 2 * tail / 2**discordant):.4f}")
            continue
        if series.structures == 1:
            half_width = 1.959963985 * math.sqrt(((only_p + only_b) / n - delta**2) / n)
            unit = "paired key (normal interval)"
        else:
            # Equal-sized groups (2,500 structures each). t(.975, 19) = 2.093024054.
            diffs = [(values["p"] - values[name]) / series.structures for values in per_key.values()]
            half_width = 2.093024054 * statistics.stdev(diffs) / math.sqrt(series.keys)
            unit = "20 paired key means (t interval)"
        low, high = delta - half_width, delta + half_width
        if series.structures == 1:
            expected_ci = {"b1": (-0.609, 0.585), "b2": (-0.486, 0.706)}
        else:
            expected_ci = {"b1": (-0.261, 0.957), "b2": (-0.467, 1.095)}
        require((round(100*low, 3), round(100*high, 3)) == expected_ci[name],
                f"{name} paired interval differs from the published interval")
        require(-0.02 < low and high < 0.02, f"{name} interval exceeds the stated +/-2 pp margin")
        print(f"    95% CI [{100*low:+.3f}, {100*high:+.3f}] pp, unit = {unit}")


def verify(directory, series):
    names = ("p", "b1", "b2") if series.rounds == 5 else ("p", "b1")
    counts = {name: Counts() for name in names}
    pairs = {name: Counter() for name in names[1:]}
    key_hex = {}
    per_key = defaultdict(Counter)
    structures, constants = set(), set()
    print(series.csv_name)
    with (directory / series.csv_name).open(newline="", encoding="utf-8-sig") as source:
        for line, row in enumerate(csv.DictReader(source), 2):
            try:
                key, structure = int(row["key_id"]), int(row["struct_id"])
                require(1 <= key <= series.keys and 1 <= structure <= series.structures,
                        "out-of-range key or structure ID")
                mk = int(row["mk_hex"], 16)
                require(key_hex.setdefault(key, mk) == mk, f"key ID {key} changed value")
                require((key, structure) not in structures, "duplicate key/structure pair")
                structures.add((key, structure))
                if series.rounds == 6:
                    constants.add(int(row["const48_hex"], 16))
                flags = {name: counts[name].observe(row, name, series.rounds) for name in names}
                if series.structures > 1:
                    per_key[key].update(flags)
                for name in names[1:]:
                    pairs[name][flags["p"], flags[name]] += 1
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"{series.csv_name}:{line}: {exc}") from exc

    n = series.keys * series.structures
    require(len(structures) == n and len(set(key_hex.values())) == series.keys,
            "sample size or number of distinct keys disagrees")
    if series.rounds == 6:
        require(len(constants) == n, "expected distinct six-round structure constants")
    print(f"  Distinct keys: {series.keys}; structures per key: {series.structures}; zero wrong accepts")
    for name, expected in zip(names, series.matches):
        label, bits, size = METHODS[name]
        c = counts[name]
        post_model = c.post / (c.post_trials * size / 2**bits)
        post_pre = (c.post / c.post_trials) / (c.pre / c.pre_trials)
        actual = (c.post, c.pre, round(post_model, 4), round(post_pre, 4))
        require(actual == expected, f"{label} full-width counts/rates {actual} differ from {expected}")
        events = f", {c.raw_events} raw events" if series.rounds == 6 else ""
        print(f"  {label}: raw/read/recovery trial flags agree ({c.recovered}/{n}{events}); "
              f"POST {c.post}, PRE {c.pre}, POST/model {post_model:.4f}, POST/PRE {post_pre:.4f}")
    report_pairs(series, names, pairs, per_key)
    if series.keys == 20:
        r = series.structures
        mean = counts["b2"].recovered / n
        chisq = sum((values["b2"] - r*mean)**2 / (r*mean*(1-mean)) for values in per_key.values())
        require(round(chisq, 3) == 43.603, "Bao-A2 constant-rate statistic disagrees")
        print(f"  Bao-A2 between-key dispersion about a common fitted probability: chi2(19) = {chisq:.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory", type=Path, help="directory with the four archived measurement CSVs")
    args = parser.parse_args()
    try:
        for dataset in SERIES:
            verify(args.directory, dataset)
    except (OSError, ValueError, ZeroDivisionError, csv.Error) as error:
        sys.exit(f"Verification failed: {error}")
    print("PASS: all four series verified from archived CSV observations.")
