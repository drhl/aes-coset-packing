"""Recompute all frozen four-round CC indicators in an x64 MSVC developer prompt."""

import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import time
from datetime import datetime, timezone


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def main():
    frozen = Path(__file__).resolve().parent.parent / "cc_replication"
    source = frozen / "cc_measurement.c"
    inputs = frozen / "start_states.csv"
    reference = frozen / "outcomes.csv"
    recorded = json.loads((frozen / "measurement.json").read_bytes())
    for path, field in [(source, "measurement_source_sha256"), (inputs, "input_sha256"),
                        (reference, "outcome_sha256")]:
        if sha256(path.read_bytes()) != recorded[field]:
            raise ValueError(f"{path.name} differs from its recorded SHA-256")

    with inputs.open(encoding="ascii", newline="") as file:
        rows = list(csv.DictReader(file))
    if [r["trial_id"] for r in rows] != [str(i) for i in range(1, 8193)]:
        raise ValueError("Expected trial IDs 1..8192 in their original order")
    stdin = "".join(f"{r['trial_id']},{r['start_state_hex']}\n" for r in rows)

    compiler = shutil.which("cl")
    if not compiler:
        raise SystemExit("Run from an x64 Native Tools Command Prompt for Visual Studio.")
    environment = {**os.environ, "VSLANG": "1033", "OMP_NUM_THREADS": "16"}
    with tempfile.TemporaryDirectory(prefix="cc-replay-") as build:
        exe = Path(build) / "cc_replay.exe"
        compiled = subprocess.run(
            [compiler, "/O2", "/openmp", "/std:c11", "/Fe:cc_replay.exe", str(source)],
            cwd=build, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            check=True,
        )
        banner = next(line for line in compiled.stdout.decode("ascii", errors="replace").splitlines()
                      if "Compiler Version" in line)
        binary_sha = sha256(exe.read_bytes())
        started = datetime.now(timezone.utc)
        clock = time.perf_counter()
        measured = subprocess.run(
            [str(exe)], input=stdin, text=True, encoding="ascii", capture_output=True,
            check=True, env=environment, cwd=build,
        )
        elapsed = time.perf_counter() - clock

    actual = measured.stdout.splitlines()
    expected = reference.read_text(encoding="ascii").splitlines()
    if expected[0] != "trial_id,hit" or len(expected) != 8193 or len(actual) != 8192:
        raise ValueError("Unexpected output length or reference header")
    hits = 0
    for i, line in enumerate(actual, start=1):
        if line not in (f"{i},0", f"{i},1"):
            raise ValueError(f"Invalid or out-of-order computed result at ID {i}")
        hits += int(line.endswith(",1"))
    matches = sum(a == b for a, b in zip(actual, expected[1:]))
    generated_sha = sha256(("trial_id,hit\n" + "\n".join(actual) + "\n").encode("ascii"))
    print("Four-round AES-128 CC replay of the frozen measurement-host inputs")
    print("From the repository root, in an x64 MSVC developer prompt:")
    print(r"  python -B experiments\cc_windows_replay\replay_windows.py")
    print("Build command: cl /O2 /openmp /std:c11 /Fe:cc_replay.exe cc_measurement.c")
    print(f"Platform: {platform.platform()} ({platform.machine()})")
    print(f"Python: {platform.python_version()}; {banner.strip()}")
    print(f"OpenMP threads requested: {environment['OMP_NUM_THREADS']}")
    print(f"Run start UTC: {started.isoformat()}")
    print(f"Elapsed seconds (single process, input/output included, build excluded): {elapsed:.3f}")
    print(f"SHA-256 MSVC executable from this build: {binary_sha}")
    print(f"SHA-256 frozen cc_measurement.c: {recorded['measurement_source_sha256']}")
    print(f"SHA-256 frozen start_states.csv: {recorded['input_sha256']}")
    print(f"SHA-256 original measurement-host outcomes.csv: {recorded['outcome_sha256']}")
    print(f"SHA-256 regenerated outcomes.csv (ASCII, header, LF): {generated_sha}")
    print(f"Ordered trial IDs 1..8192: {matches}/8192 matching (ID, hit) pairs")
    print(f"Hits: {hits}/8192. Mismatches: {8192 - matches}.")
    print("This replay reuses the frozen public inputs and current measurement source.")
    if matches != 8192 or generated_sha != recorded["outcome_sha256"]:
        raise SystemExit("Reproduction check failed")
    print("PASS")


if __name__ == "__main__":
    main()
