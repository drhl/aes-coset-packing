"""Verify all distributed evidence and reproduce the model and statistical analyses."""

import csv
from datetime import datetime
from hashlib import sha256
from itertools import combinations
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "code/tools"
DATA = ROOT / "data"
PAIRED = DATA / "paired_labels_4r"
ATTACK_VERIF = ROOT / "code/attack_verification"


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def manifest(directory, filename):
    entries = {}
    for line in (directory / filename).read_text(encoding="ascii").splitlines():
        value, name = line.split("  ", 1)
        need(re.fullmatch("[a-f0-9]{64}", value) and name not in entries, f"Invalid manifest entry for {name}")
        path = directory / name
        need(path.resolve().is_relative_to(directory) and path.is_file(), f"Invalid manifest path: {name}")
        need(digest(path) == value, f"SHA-256 mismatch: {name}")
        entries[name] = value
    return entries


def run(script, *args):
    proc = subprocess.run([sys.executable, "-B", str(script), *map(str, args)], cwd=ROOT,
                          check=True, stdout=subprocess.PIPE, encoding="utf-8",
                          env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    return proc.stdout


def read_json(path):
    return json.loads(path.read_bytes())


def manuscript_text():
    return "\n".join(path.read_text(encoding="utf-8")
                     for path in sorted((ROOT / "paper").glob("*.tex")))


def same_result(left, right):
    """Allow the final binary64 rounding step to differ between supported math libraries."""
    if isinstance(left, float) and isinstance(right, (float, int)):
        return math.isclose(left, right, rel_tol=0.0, abs_tol=2e-13)
    if isinstance(left, list):
        return (isinstance(right, list) and len(left) == len(right)
                and all(same_result(a, b) for a, b in zip(left, right)))
    if isinstance(left, dict):
        return (isinstance(right, dict) and left.keys() == right.keys()
                and all(same_result(left[k], right[k]) for k in left))
    return left == right


def verify_paired():
    freeze = read_json(PAIRED / "freeze.json")
    receipt = read_json(PAIRED / "run_receipt.json")
    replay = read_json(PAIRED / "windows_replay.json")
    pinned = manifest(PAIRED, "input_files.sha256")
    need(set(pinned) == {"protocol.md", "prepare_forward.py", "measure.c", "exp17_forward.h",
                         "analyze.py", "collect_paired.py"}, "Review measurement files")
    historical = {}
    for line in (DATA / "historical_pre_redaction_hashes.txt").read_text("ascii").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        value, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        need(re.fullmatch("[a-f0-9]{64}", value) and name not in historical
             and path.is_relative_to(ROOT) and path.is_file(), f"Redaction index: {name}")
        historical[name] = value
    for name, value in (("protocol.md", freeze["protocol_sha256"]),
                        ("input_files.sha256", freeze["premeasurement_manifest_sha256"]),
                        ("freeze.json", receipt["freeze_receipt_sha256"])):
        need(historical.get("data/paired_labels_4r/" + name) == value, "Historical receipt link: " + name)
    cc = DATA / "cc_replication"
    need(digest(cc / "collect_trials.py") == read_json(cc / "measurement.json")["collection_script_sha256"],
         "CC collector digest")
    need(digest(PAIRED / "inputs.csv") == freeze["inputs_sha256"] == receipt["inputs_sha256"]
         == replay["inputs_sha256"], "Input file differs from freeze or replay")
    need(digest(PAIRED / "outcomes.csv") == receipt["outcomes_sha256"] == replay["output_sha256_lf"], "Outcome digest")
    times = [freeze["preparation_started_utc"], freeze["inputs_frozen_utc"], receipt["start_utc"], receipt["end_utc"]]
    need(all(a < b for a, b in zip(map(datetime.fromisoformat, times), map(datetime.fromisoformat, times[1:]))),
         "Unexpected order of local freeze and measurement timestamps")
    with (PAIRED / "inputs.csv").open(encoding="ascii", newline="") as stream:
        reader = csv.DictReader(stream)
        need(reader.fieldnames == ["trial_id", "key_hex", "passive_hex"], "Input schema")
        count = 0
        for count, row in enumerate(reader, 1):
            need(row["trial_id"] == str(count) and re.fullmatch("[a-f0-9]{32}", row["key_hex"])
                 and re.fullmatch("[a-f0-9]{30}", row["passive_hex"]), f"Invalid input row {count}")
    need(count == freeze["rows"] == receipt["rows_excluding_header"] == replay["matching_ordered_raw_count_pairs"]
         == 32768, "Incomplete paired cohort")
    analysis = json.loads(run(PAIRED / "analyze.py", PAIRED / "outcomes.csv"))
    need(same_result(analysis, read_json(PAIRED / "analysis.json")), "Paired reanalysis disagrees with release")
    need(analysis["paired_cells"] == dict(n00=1014, n01=8262, n10=3116, n11=20376), "Discordant counts")
    low, high = [100 * p for p in analysis["delta_ci_at_least_95"]]
    tex = manuscript_text().replace("{,}", ",")
    manuscript_values = [f"{100 * analysis['model']['delta']:.2f}",
                         f"{100 * analysis['delta_optimum_minus_baseline']:.2f}"]
    manuscript_values += [f"{n:,}" for n in analysis["paired_cells"].values()]
    need(all(value in tex for value in manuscript_values)
         and re.search(rf"\[{low:.2f},\s*{high:.2f}\]", tex) is not None,
         "Paired manuscript values differ from data")
    print(f"Paired four-round test: forecast {100*analysis['model']['delta']:.4f} pp, "
          f"observed {100*analysis['delta_optimum_minus_baseline']:.4f} pp; "
          f"paired interval [{low:.4f}, {high:.4f}] pp; {analysis['decision']}.")


def check_xor():
    # Form both completed words explicitly, then enumerate their full translation orbits.
    for n in (8, 16):
        h = n - 1
        short_orbits = 0
        for a, b, c in combinations(range(h), 3):
            ones = {a, b, c}
            words = {frozenset(x ^ t for x in completed)
                     for completed in (ones, ones | {h}) for t in range(n)}
            exceptional = (a ^ b ^ c) == h
            need(len(words) == (5 * n // 4 if exceptional else 2 * n), f"Orbit mismatch at {(n, a, b, c)}")
            short_orbits += exceptional
        need(short_orbits == (n - 1) * (n - 2) // 6, f"Incorrect number of exceptional triples at n={n}")
        print(f"XOR classification: checked {math.comb(n - 1, 3)} triples with one fixed wildcard for n={n}.")


def check_table(observations):
    tex = manuscript_text().replace("{,}", ",")
    printed = re.findall(
        r"^(Packed|Bao-A[12])(?:\s*\(\$D=2\^\{(?:16|20)\}\$\))?\s*&\s*([\d,]+)\s*&\s*([\d,]+)\s*&\s*([\d.]+)\s*&\s*([\d.]+)",
        tex, re.MULTILINE)
    expected = re.findall(r"^  (Packed|Bao-A[12]): .*?\((\d+)/\d+[^)]*\); POST (\d+), PRE \d+, "
                          r"POST/model ([\d.]+), POST/PRE ([\d.]+)$", observations, re.MULTILINE)
    printed = [(m, k.replace(",", ""), f.replace(",", ""), model, pre) for m, k, f, model, pre in printed]
    need(len(printed) == 10 and printed == expected, "Small-AES table differs from four archived datasets")
    print("Small-AES: all ten manuscript rows agree with the per-trial observations.")


def check_costs():
    paper = manuscript_text()
    abstract = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", paper, re.DOTALL)
    need(abstract is not None, "Missing abstract")
    abstract_text = abstract.group(1)
    need("2^{113.9}" in abstract_text and "2^{112.7}" in abstract_text and "2^{112.0}" not in abstract_text,
         "Abstract must use the complete conservative offline bound and online bound")
    need("counts S-box evaluations only" in paper and "< 2^{113.6} < 2^{113.9}" in paper,
         "Manuscript must distinguish Bao S-box-only work from conservative XOR-inclusive offline work")
    need("2^{116} \\cdot 2^{104} \\cdot 2^{-212} = 2^8" in paper
         and "2^{116} \\cdot 2^{108} \\cdot 2^{-216} = 2^8" in paper,
         "Both false-match accountings, including probe reduction, are required")
    need("BGLW26b" in paper and "github.com/drhl/aes-coset-packing" in paper
         and "upon request" not in paper,
         "Preprint must cite BGLW26b and link directly to the public repository")
    tifs_path = ROOT / "paper/tifs/tifs_main.tex"
    need(tifs_path.is_file(), "Missing synced IEEE TIFS manuscript paper/tifs/tifs_main.tex")
    tifs_paper = tifs_path.read_text(encoding="utf-8")
    tifs_abstract = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tifs_paper, re.DOTALL)
    need(tifs_abstract is not None, "Missing abstract in paper/tifs/tifs_main.tex")
    tifs_abs_text = tifs_abstract.group(1)
    need("2^{113.9}" in tifs_abs_text and "2^{112.7}" in tifs_abs_text
         and "2^{112.0}" not in tifs_abs_text and "\\cite" not in tifs_abs_text,
         "IEEE TIFS abstract must use conservative bounds and omit \\cite commands")
    need("< 2^{113.6} < 2^{113.9}" in tifs_paper
         and "2^{116} \\cdot 2^{104} \\cdot 2^{-212} = 2^8" in tifs_paper
         and "2^{116} \\cdot 2^{108} \\cdot 2^{-216} = 2^8" in tifs_paper
         and "BGLW26b" in tifs_paper
         and "github.com/drhl/aes-coset-packing" in tifs_paper,
         "IEEE TIFS manuscript consistency check failed")
    proof = (ATTACK_VERIF / "PROOF.md").read_text(encoding="utf-8")
    need("verify_offline_ledger.py" in proof, "Proof must reference the offline ledger checker")
    verbatim_log = (ATTACK_VERIF / "logs/verify_alg1_alg2_verbatim.log").read_text(encoding="utf-8")
    need("ALL VERBATIM ALGORITHM 1 & ALGORITHM 2 CHECKS PASSED!" in verbatim_log
         and "78 / 78 conforming" in verbatim_log
         and "Wrong keys accepted    : 0" in verbatim_log
         and "a=36 (0x24): dz1..5=(0x01,0x02,0x04,0x08,0xe0)" in verbatim_log,
         "Verbatim Algorithm 1 & 2 verification log check failed")
    manifest(ATTACK_VERIF, "SHA256SUMS")
    checker_source = (TOOLS / "verify_offline_ledger.py").read_text(encoding="utf-8")
    need("expected_returned = 1 << 116" not in checker_source
         and "expected_per_probe = list_entries >> index_bits" in checker_source
         and "expected_returned = ab_pairs * expected_per_probe" in checker_source,
         "Derive the returned-record count from algorithmic sizes")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    need("four expected returned" not in readme and "16 expected returned records" in readme,
         "Stale per-probe wording in release README")
    numeric_ledger = set((DATA / "excerpts/exp6_numeric_ledger.txt").read_text(encoding="utf-8").splitlines())
    need(any("S-box Enc = 2^74.1" in line and "Full arithmetic < 2^113.9" in line
             and "Med MA < 2^116.2" in line for line in numeric_ledger),
         "Current numeric ledger must preserve the conservative bound signs")
    need(any("Total < 2^116.8" in line for line in numeric_ledger),
         "Current numeric ledger must preserve the memory bound")
    current_ledger = DATA / "ledger/complexity.log"
    need(current_ledger.is_file(), "The full current ledger must be included")
    source_paths = {
        "complexity.log": DATA / "ledger/complexity.log",
        "exp3_256translate_packing.log": DATA / "raw/exp3_256translate_packing.log",
        "exp10_bonus_discoveries_and_bench.c": ROOT / "code/exp10_bonus_discoveries_and_bench.c",
    }
    with (DATA / "excerpts/SOURCES.tsv").open(encoding="utf-8", newline="") as stream:
        for entry in csv.DictReader(stream, delimiter="\t"):
            excerpt = DATA / entry["member"]
            need(digest(excerpt) == entry["member_sha256"], "Cost source-map member digest")
            source_path = source_paths.get(entry["source_basename"])
            need(source_path is not None and source_path.is_file(), "Missing indexed source")
            need(digest(source_path) == entry["source_sha256"], "Indexed full-source digest")
            if entry["source_basename"] == "complexity.log":
                need(set(excerpt.read_text(encoding="utf-8").splitlines()) <= numeric_ledger,
                     "Quoted ledger lines absent from complete accounting section")
    print("Manuscript costs, dual false-match accountings, and verbatim Algorithm 1-2 log verified.")
    print(run(TOOLS / "verify_offline_ledger.py"), end="")


def main():
    hashes = manifest(ROOT, "SHA256SUMS")
    listed = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
              if p.is_file() and ".git" not in p.relative_to(ROOT).parts}
    need(listed == set(hashes) | {"SHA256SUMS"}, "Extract into a clean directory; files differ from manifest")
    need(sorted(f for f in hashes if f.endswith(".pdf"))
         == ["paper/aes-7r-128.pdf", "paper/tifs/tifs_main.pdf", "paper/tifs/tifs_supplementary.pdf"],
         "Submission PDF count")
    print(f"SHA-256: all {len(hashes)} release members, including the synced preprint and IEEE TIFS PDFs.")
    check_xor()
    exp3 = (DATA / "raw/exp3_256translate_packing.log").read_text(encoding="utf-8")
    need("Constants: ASYMMETRIC c_i = i (distinct)" in exp3, "Indexed-label comparator provenance")
    exp14 = (DATA / "raw/exp14_apn_and_cc_packing.log").read_text(encoding="utf-8")
    need("P(>=1 hit @1/p)=161/256" in exp14, "Early chosen-ciphertext series aggregate")
    verify_paired()
    print(run(TOOLS / "verify_value_label_evidence.py", ROOT), end="")
    print(run(TOOLS / "verify_cc_replication.py", DATA / "cc_replication",
              DATA / "raw/exp17_single_key_and_nist_erratum.log"), end="")
    print(run(TOOLS / "verify_packing_example.py"), end="")
    for name in ("check_cmr_reference.py", "verify_cmr_reference_4x4.py"):
        print(run(TOOLS / name), end="")
    print(run(TOOLS / "verify_cmr_kats.py", DATA / "reference/cmr_forward_kats.csv"), end="")
    check_table(run(TOOLS / "verify_cmr_observations.py", DATA / "cmr-series"))
    print(run(TOOLS / "replay_cmr_bootstrap.py", DATA / "cmr-series"), end="")
    check_costs()
    print("PASS. This run recomputed the statistics. The separate C replay commands rerun the AES observations.")


if __name__ == "__main__":
    main()
