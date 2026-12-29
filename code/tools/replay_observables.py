"""Compile and rerun four-round, known-key AES observations on their frozen inputs."""

import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", choices=("paired", "cc", "values"))
    parser.add_argument("--cc", choices=("gcc", "cl"),
                        default="cl" if os.name == "nt" and shutil.which("cl") else "gcc")
    parser.add_argument("--threads", type=int, default=8, help="OpenMP threads (CC replay)")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    compiler = shutil.which(args.cc)
    if compiler is None:
        raise SystemExit(f"{args.cc} was not found. Use GCC or an x64 MSVC developer prompt.")
    if args.experiment == "values":
        subprocess.run([sys.executable, "-B", str(DATA / "value_labels/replay_value_labels.py"),
                        "--cc", args.cc], check=True)
        return

    paired = args.experiment == "paired"
    directory = DATA / ("paired_labels_4r" if paired else "cc_replication")
    source = directory / ("measure.c" if paired else "cc_measurement.c")
    case_inputs = (directory / ("inputs.csv" if paired else "start_states.csv")).read_bytes()
    expected = (directory / "outcomes.csv").read_bytes()
    if not paired:
        # The frozen CC executable accepts data rows without a header.
        case_inputs = b"\n".join(case_inputs.splitlines()[1:]) + b"\n"
    with tempfile.TemporaryDirectory(prefix="aes-observable-") as tmp:
        build = Path(tmp)
        exe = build / ("observable.exe" if os.name == "nt" else "observable")
        if args.cc == "gcc":
            flags = ["-O3", "-std=c11", str(source), "-o", str(exe)]
            if not paired:
                flags.extend(["-fopenmp", "-lm"])
        else:
            flags = ["/nologo", "/O2", "/std:c11", str(source), f"/Fe:{exe}"]
            if not paired:
                flags.append("/openmp")
        subprocess.run([compiler, *flags], cwd=build, check=True)
        if paired:
            subprocess.run([str(exe), "--self-test"], cwd=build, check=True)
        env = {**os.environ, "OMP_NUM_THREADS": str(args.threads), "OMP_DYNAMIC": "FALSE"}
        raw = subprocess.run([str(exe)], input=case_inputs, stdout=subprocess.PIPE,
                             cwd=build, env=env, check=True).stdout
    actual = raw.replace(b"\r\n", b"\n")
    if not paired:
        actual = b"trial_id,hit\n" + actual
    if actual != expected:
        raise SystemExit("Regenerated ordered observations differ from the frozen outcomes")
    rows = len(actual.splitlines()) - 1
    print(f"PASS {args.experiment}: {rows}/{rows} ordered rows, SHA-256 {hashlib.sha256(actual).hexdigest()}")


if __name__ == "__main__":
    main()
