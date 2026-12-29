"""Check the archived value-label measurement evidence in this artifact."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import runpy


def need(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_archive(log, manuscript):
    rows = {}
    for label, variant in [("Identical", "Sym CTRL"), ("Distinct", "Asym, s=4")]:
        prefix = f"4r AES-128 Val  m_c=4 (16b, {variant})"
        selected = [line.strip() for line in log.splitlines() if line.strip().startswith(prefix)]
        need(len(selected) == 1, f"Expected one exp17 row for {label} labels")
        row = re.search(r"\|\s*(\d+)\s*/\s*(\d+)\s*=.*?coset_multi=\s*(\d+).*?th=([\d.]+)%$", selected[0])
        need(row and row[4] == "63.21", f"Historical th field differs for {label} labels")
        rows[label] = tuple(int(x) for x in row.groups()[:3])
    expected = {
        "identical": r"P_\{\\mathrm\{identical\}\}\s*=\s*1\s*-\s*\(1\s*-\s*2\^\{-16\}\)\^\{16384\}\s*(?:\\approx|=)\s*0\.221201",
        "distinct": r"P_\{\\mathrm\{distinct\}\}\s*=\s*1\s*-\s*\(1\s*-\s*2\^\{-14\}\)\^\{16384\}\s*(?:\\approx|=)\s*0\.632132",
    }
    for label, k in [("identical", 1), ("distinct", 4)]:
        p = -math.expm1(16384 * math.log1p(-k * 2**-16))
        displayed = 0.221201 if label == "identical" else 0.632132
        need(abs(p - displayed) < 5e-7 and re.search(expected[label], manuscript) is not None,
             f"Manuscript {label}-label model probability differs from the finite model")
    return rows


def check_raw(root, data_dir, manuscript, archived):
    evidence = data_dir / "value_labels"
    log = (evidence / "raw_counts.log").read_text(encoding="utf-8")
    note = (evidence / "README.md").read_text(encoding="utf-8")
    source = root / "code" / "exp17_single_key_packing_and_nist_erratum.c"
    need("SHA256 source: " + digest(source) in log.splitlines(), "Raw replay exp17 source digest mismatch")
    derive_source = runpy.run_path(str(evidence / "replay_value_labels.py"))["derive_source"]
    instrumented = derive_source(source.read_text(encoding="utf-8")).encode("utf-8")
    need("SHA256 instrumented source: " + hashlib.sha256(instrumented).hexdigest() in log.splitlines(),
         "Raw replay instrumented-source digest mismatch")
    need("th=63.21%" in note and "22.12%" in note, "Archive annotation for the identical-label control is missing")
    header = "labels keys raw_hits keys_with_hit"
    lines = [line.split() for line in log[log.index(header) + len(header):].splitlines() if line.strip()]
    data = [row for row in lines if row[0] in {"identical", "distinct"}]
    need(len(data) == 2 and {row[0] for row in data} == {"identical", "distinct"},
         "Expected one recorded raw replay per label design")
    for label, keys_text, raw_text, hit_text in data:
        keys, raw, hits = map(int, (keys_text, raw_text, hit_text))
        title = label.capitalize()
        old_hits, old_keys, multi = archived[title]
        need((keys, hits) == (old_keys, old_hits), f"{label}: raw replay disagrees with the exp17 key count")
        need((keys, raw, hits) == ((1000, 984, 223) if label == "identical" else (1000, 994, 636)),
             f"{label}: counts differ from the archived results")
        need((4 * multi == raw) if label == "identical" else (multi == 0),
             f"{label}: unexpected archived multiple-hit coset count")
        mean = re.escape(f"{raw/keys:.3f}")
        plain_ms = manuscript.replace("$", "").replace("{,}", ",")
        detail = rf"{label}\s+labels\s+(?:gave|produced)\s+{raw}\s+raw hits\s*\({mean}(?:\s+per\s+key|/key)\).*?across\s+{hits}\s+keys"
        need(re.search(detail, plain_ms, re.IGNORECASE), f"{label}: manuscript raw or key counts differ")
        print(f"{label}: {raw} raw hits, {hits}/{keys} keys with a hit, {multi} multiple-hit cosets in exp17.")
    print("exp17 printed th=63.21% for both designs; finite-model predictions are 22.12% (identical) and 63.21% (distinct).")


def check_cc(data_dir, manuscript):
    original = data_dir / "cc_replication"
    metadata = json.loads((original / "measurement.json").read_bytes())
    receipt = (data_dir / "cc_windows_replay" / "replay_windows.txt").read_text(encoding="ascii")
    for name, field in (("cc_measurement.c", "measurement_source_sha256"),
                        ("start_states.csv", "input_sha256"), ("outcomes.csv", "outcome_sha256")):
        actual = digest(original / name)
        need(metadata[field] == actual, f"measurement-host digest mismatch for {name}")
        prefixes = [f"SHA-256 frozen {name}"] if name != "outcomes.csv" else [
            "SHA-256 original measurement-host outcomes.csv", "SHA-256 regenerated outcomes.csv (ASCII, header, LF)"]
        for prefix in prefixes:
            need(f"{prefix}: {actual}" in receipt.splitlines(), f"Windows receipt mismatch: {prefix}")

    with (original / "outcomes.csv").open(encoding="ascii", newline="") as file:
        rows = csv.reader(file)
        need(next(rows) == ["trial_id", "hit"], "Unexpected outcomes header")
        outcomes = list(rows)
    with (original / "start_states.csv").open(encoding="ascii", newline="") as file:
        starts = list(csv.DictReader(file))
    count = len(outcomes)
    need(count == len(starts) == metadata["completed"] == 8192, "Incomplete CC cohort")
    for i, (row, start) in enumerate(zip(outcomes, starts), 1):
        need(len(row) == 2 and row[0] == start["trial_id"] == str(i) and row[1] in {"0", "1"},
             f"Invalid CC observation or trial ID at position {i}")
    hits = sum(int(row[1]) for row in outcomes)
    need(hits == 5128 and
         f"Ordered trial IDs 1..{count}: {count}/{count} matching (ID, hit) pairs" in receipt.splitlines() and
         f"Hits: {hits}/{count}. Mismatches: 0." in receipt.splitlines() and receipt.splitlines()[-1] == "PASS",
         "Windows replay counts do not agree with the frozen observations")
    plain_ms = manuscript.replace("$", "").replace("{,}", ",")
    need(re.search(r"5,128/8,192\s+(?:keys\s+hit|hits)", plain_ms) is not None
         and re.search(r"cross-checked\s+against\s+independent\s+reference\s+builds\s+across\s+platforms", plain_ms) is not None,
         "Manuscript does not report the confirmatory CC result and cross-platform check")
    print(f"CC receipt: {count}/{count} ordered indicators, {hits} hits; regenerated and original CSV SHA-256 match.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="repository root directory")
    root = parser.parse_args().root
    if (root / "paper" / "main.tex").is_file():
        manuscript_dir = root / "paper"
        data_dir = root / "data"
        log = data_dir / "raw" / "exp17_single_key_and_nist_erratum.log"
    elif (root / "manuscript" / "main.tex").is_file():
        manuscript_dir = root / "manuscript"
        data_dir = root / "experiments"
        log = root / "raw" / "exp17_single_key_and_nist_erratum.log"
    else:
        manuscript_dir = root / "reports"
        data_dir = root / "experiments"
        log = root / "raw" / "exp17_single_key_and_nist_erratum.log"
    manuscript = "\n".join(path.read_text(encoding="utf-8")
                           for path in sorted(manuscript_dir.glob("*.tex")))
    rows = check_archive(log.read_text(encoding="utf-8"), manuscript)
    check_raw(root, data_dir, manuscript, rows)
    check_cc(data_dir, manuscript)
    print("PASS: evidence and manuscript agree. This audit checks recorded replays without rerunning the C programs.")


if __name__ == "__main__":
    main()
