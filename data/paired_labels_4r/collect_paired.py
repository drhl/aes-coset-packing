"""Prepare fresh public test inputs or run the frozen paired measurement in this directory."""

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time


def utc():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_new(name, record):
    with Path(name).open("x", encoding="utf-8", newline="\n") as output:
        json.dump(record, output, indent=2)
        output.write("\n")


def prepare():
    if Path("inputs.csv").exists() or Path("freeze.json").exists():
        raise SystemExit("An input list or freeze receipt already exists")
    before = utc()
    compiler = subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0]
    build = ["gcc", "-O3", "-std=c11", "-fopenmp", "measure.c", "-o", "measure"]
    subprocess.run(build, check=True)
    preflight = subprocess.check_output(["./measure", "--self-test"], text=True).splitlines()
    with Path("inputs.csv").open("x", encoding="ascii", newline="\n") as inputs:
        inputs.write("trial_id,key_hex,passive_hex\n")
        for trial_id in range(1, 32769):
            draw = os.urandom(31)
            inputs.write(f"{trial_id},{draw[:16].hex()},{draw[16:].hex()}\n")
        inputs.flush()
        os.fsync(inputs.fileno())
    record = {
        "host": platform.node(), "directory": str(Path.cwd()), "platform": platform.platform(),
        "preparation_started_utc": before, "inputs_frozen_utc": utc(),
        "protocol_sha256": sha("protocol.md"), "premeasurement_manifest_sha256": sha("input_files.sha256"),
        "inputs_sha256": sha("inputs.csv"), "executable_sha256": sha("measure"),
        "compiler": compiler, "build_command": build, "self_test": preflight,
        "rows": 32768, "sample": "OS random test keys and passive bytes; with replacement",
    }
    save_new("freeze.json", record)
    print("Frozen input SHA-256", record["inputs_sha256"])


def measure():
    frozen = json.loads(Path("freeze.json").read_bytes())
    for file, field in (("inputs.csv", "inputs_sha256"), ("measure", "executable_sha256"),
                        ("protocol.md", "protocol_sha256"), ("input_files.sha256", "premeasurement_manifest_sha256")):
        if sha(file) != frozen[field]:
            raise SystemExit(f"Changed since freeze: {file}")
    if Path("outcomes.csv").exists() or Path("run_receipt.json").exists():
        raise SystemExit("Completed measurement already present")
    with Path("inputs.csv").open("rb") as inputs, Path("outcomes.pending").open("xb") as output:
        started = utc()
        tick = time.perf_counter()
        subprocess.run(["./measure"], stdin=inputs, stdout=output, check=True,
                       env={**os.environ, "OMP_NUM_THREADS": "16", "OMP_DYNAMIC": "FALSE"})
        output.flush()
        os.fsync(output.fileno())
        elapsed = time.perf_counter() - tick
        ended = utc()
    Path("outcomes.pending").rename("outcomes.csv")
    save_new("run_receipt.json", {
        "host": platform.node(), "start_utc": started, "end_utc": ended, "elapsed_seconds": elapsed,
        "timing_scope": "measurement process, complete input/output and flush; excludes build and analysis",
        "omp_threads_requested": 16, "omp_dynamic": False, "freeze_receipt_sha256": sha("freeze.json"),
        "inputs_sha256": sha("inputs.csv"), "outcomes_sha256": sha("outcomes.csv"),
        "rows_excluding_header": len(Path("outcomes.csv").read_bytes().splitlines()) - 1,
    })
    result = subprocess.check_output([sys.executable, "-B", "analyze.py", "outcomes.csv"])
    with Path("analysis.json").open("xb") as output:
        output.write(result)
    print("Completed measurement and analysis; outcome SHA-256", sha("outcomes.csv"))


if __name__ == "__main__":
    os.chdir(Path(__file__).resolve().parent)
    if sys.argv[1:] not in (["prepare"], ["measure"]):
        raise SystemExit("Expected prepare or measure")
    subprocess.run(["sha256sum", "--strict", "--check", "input_files.sha256"], check=True)
    (prepare if sys.argv[1] == "prepare" else measure)()
