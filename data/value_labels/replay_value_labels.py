"""Recount the first two archived exp17 configurations from their original inputs."""

import argparse
import hashlib
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path


SOURCE_SHA256 = "4f9a4aa37f7ebcc4c29abc794584e70a7b9fcb2e290eb3a3b7e50b0d6b872099"
SOURCE_NAME = "exp17_single_key_packing_and_nist_erratum.c"
EXPECTED_ROWS = ["distinct 1000 994 636", "identical 1000 984 223"]


def derive_source(original):
    before_main, main = original.split("int main(void) {")
    record = (
        '    printf("LABEL_COUNTS %s %d %lld %d\\n",\n'
        '           cfg->symmetric ? "identical" : "distinct",\n'
        '           cfg->n_keys, total_hits, keys_with_hit);\n'
    )
    before_main = before_main.replace("    double tot_ds =", record + "    double tot_ds =")
    # Reuse the archived configuration array and per-row seed expression verbatim.
    first = main.index("    static const SingleKeyTest tests[]")
    last = main.index('    printf("\\nALL EXPERIMENT')
    selected = main[first:last].replace("(int)(sizeof(tests) / sizeof(tests[0]))", "2")
    return before_main + "int main(void) {\n    init_tables();\n    init_apn_table();\n" + selected + "    return 0;\n}\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_source = Path(__file__).resolve().parents[2] / "code" / SOURCE_NAME
    parser.add_argument("--source", type=Path, default=default_source)
    parser.add_argument("--cc", choices=["gcc", "cl"], default="cl" if os.name == "nt" else "gcc")
    args = parser.parse_args()
    raw_source = args.source.read_bytes()
    if hashlib.sha256(raw_source).hexdigest() != SOURCE_SHA256:
        raise SystemExit("Archive source SHA-256 mismatch")
    derived = derive_source(raw_source.decode("utf-8").replace("\r\n", "\n")).encode("utf-8")

    with tempfile.TemporaryDirectory(prefix="exp17-values-") as tmp:
        directory = Path(tmp)
        (directory / "value_rows.c").write_bytes(derived)
        if args.cc == "cl":
            build = ["cl", "/O2", "/std:c11", "/Fe:value_rows.exe", "value_rows.c"]
            executable = directory / "value_rows.exe"
        else:
            executable = directory / ("value_rows.exe" if os.name == "nt" else "value_rows")
            build = ["gcc", "-O2", "-std=c11", "-fopenmp", "value_rows.c", "-lm", "-o", executable.name]
        result = subprocess.run(build, cwd=directory, capture_output=True)
        build_message = (result.stdout + result.stderr).decode(errors="replace")
        if result.returncode:
            raise SystemExit(build_message)
        if args.cc == "cl":
            compiler = next(line.strip() for line in build_message.splitlines() if "Compiler" in line)
        else:
            compiler = subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0]
        start = time.perf_counter()
        output = subprocess.check_output([str(executable)], cwd=directory, text=True,
                                         env={**os.environ, "OMP_NUM_THREADS": "1"})
        seconds = time.perf_counter() - start
        binary_digest = hashlib.sha256(executable.read_bytes()).hexdigest()
    rows = [line.removeprefix("LABEL_COUNTS ") for line in output.splitlines() if line.startswith("LABEL_COUNTS ")]
    if rows != EXPECTED_ROWS:
        raise SystemExit(f"Unexpected counts in replay:\n{output}")
    print("Four-round AES-128, exp17 value-label replay")
    print(f"SHA256 source: {SOURCE_SHA256}")
    print(f"SHA256 instrumented source: {hashlib.sha256(derived).hexdigest()}")
    print(f"SHA256 executable: {binary_digest}")
    print(f"System: {platform.system()} {platform.version()} {platform.machine()}")
    print(f"Python: {sys.version.split()[0]}")
    print(f"Compiler: {compiler}")
    print("Build:", " ".join(build))
    print("Execution: value_rows, one thread")
    print(f"Elapsed seconds, execution only: {seconds:.3f}")
    print("labels keys raw_hits keys_with_hit")
    print(*rows, sep="\n")
    print("PASS: both key counts and both raw counters match the archived observations.")


if __name__ == "__main__":
    main()
