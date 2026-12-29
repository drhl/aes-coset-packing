"""Check the adapted binary against the ninth row of the original exp17 log."""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import time
from datetime import datetime, timezone


def main():
    folder = Path(__file__).resolve().parent
    measurement = json.loads((folder / "measurement.json").read_text("utf-8"))
    executable = folder / ("cc_measurement.exe" if os.name == "nt" else "cc_measurement")
    binary_hash = hashlib.sha256(executable.read_bytes()).hexdigest()
    if binary_hash != measurement["measurement_binary_sha256"]:
        raise ValueError("Control must use the confirmatory measurement executable")
    receipt = folder / "historical_control.txt"
    if receipt.exists():
        raise FileExistsError(receipt)
    # Reference driver: ninth configuration; within-trial initialization as in exp17.
    base_seed = 0x2026120600000000 + 9 * 0x10001
    starts = [base_seed ^ ((trial * 0x9E3779B97F4A7C15) & ((1 << 64) - 1))
              for trial in range(1, 501)]
    trial_input = "".join(f"{trial},{seed:016x}\n" for trial, seed in enumerate(starts, 1))
    before = time.perf_counter()
    result = subprocess.run([str(executable)], input=trial_input, capture_output=True,
                            encoding="ascii", check=True,
                            env={**os.environ, "OMP_NUM_THREADS": "16"})
    elapsed = time.perf_counter() - before
    lines = result.stdout.splitlines()
    if len(lines) != 500 or any(
            line not in (f"{trial},0", f"{trial},1") for trial, line in enumerate(lines, 1)):
        raise ValueError("Invalid or incomplete control output")
    hits = sum(int(line.split(",")[1]) for line in lines)
    report = (
        f"Historical implementation control, after completion of the new series\n"
        f"UTC: {datetime.now(timezone.utc).isoformat()}\n"
        f"Host: {platform.node()}, 16 OpenMP threads\n"
        f"Build: gcc -O3 -std=c11 -fopenmp cc_measurement.c -o cc_measurement -lm\n"
        f"Binary SHA-256: {binary_hash}\n"
        f"Compared inputs: the 500 historical exp17 start states, ninth row, original ID order\n"
        f"Original data: exp17_single_key_and_nist_erratum.log, line 28\n"
        f"Measured count: {hits}/500. Archived count: 342/500.\n"
        f"Elapsed seconds: {elapsed:.6f}\n"
        f"Scope: implementation control only. These observations are excluded from the new series.\n"
    )
    with receipt.open("x", encoding="utf-8", newline="\n") as output:
        output.write(report)
    print(report, end="")
    if hits != 342:
        raise SystemExit("Historical positive control did not reproduce the archived count")


if __name__ == "__main__":
    main()
