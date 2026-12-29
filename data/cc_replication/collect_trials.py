"""Run the frozen single-key frequency observations with outcome-blind checkpointing."""
import argparse
import csv
import hashlib
import json
import os
import platform
import subprocess
from datetime import datetime, timezone
from pathlib import Path

SAMPLE_SIZE = 8192
BATCH_SIZE = 256


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def replace_bytes(path, data):
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("wb") as output:
        output.write(data)
        output.flush()
        os.fsync(output.fileno())
    temporary.replace(path)


def save_json(path, obj):
    replace_bytes(path, (json.dumps(obj, indent=2) + "\n").encode("utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    directory = args.directory.resolve()
    states = directory / "start_states.csv"
    code = directory / "cc_measurement.c"
    binary = directory / ("cc_measurement.exe" if os.name == "nt" else "cc_measurement")
    complete = directory / "measurement.json"
    if complete.exists():
        raise FileExistsError("The completed series is already present")
    if digest(states) != (directory / "start_states.sha256").read_text("ascii").split()[0]:
        raise ValueError("Frozen input list mismatch")
    with states.open(encoding="ascii", newline="") as source:
        reader = csv.DictReader(source)
        if reader.fieldnames != ["trial_id", "start_state_hex"]:
            raise ValueError("Invalid input-list fields")
        inputs = list(reader)
    if len(inputs) != SAMPLE_SIZE:
        raise ValueError("Wrong sample size")
    for trial_id, row in enumerate(inputs, 1):
        seed = row["start_state_hex"]
        if str(trial_id) != row["trial_id"] or f"{int(seed,16):016x}" != seed:
            raise ValueError("Invalid trial ID or start state")

    checkpoint = directory / "checkpoints"
    checkpoint.mkdir(exist_ok=True)
    start_file = directory / "measurement_start.json"
    fixed = {
        "host": platform.node(),
        "platform": platform.platform(),
        "omp_num_threads": args.threads,
        "input_sha256": digest(states),
        "measurement_source_sha256": digest(code),
        "measurement_binary_sha256": digest(binary),
        "collection_script_sha256": digest(Path(__file__)),
    }
    if start_file.exists():
        metadata = json.loads(start_file.read_text("utf-8"))
        if any(metadata.get(k) != v for k, v in fixed.items()):
            raise ValueError("Changed input or executable on resume")
        metadata["resumptions"] += 1
    else:
        metadata = {**fixed, "start_utc": timestamp(), "resumptions": 0}
    save_json(start_file, metadata)
    env = {**os.environ, "OMP_NUM_THREADS": str(args.threads)}
    raw_rows = []
    for offset in range(0, SAMPLE_SIZE, BATCH_SIZE):
        portion = inputs[offset:offset+BATCH_SIZE]
        part = checkpoint / f"{offset+1:05}.csv"
        if part.exists():
            raw = part.read_text("ascii").splitlines()
        else:
            stdin = "".join(f"{r['trial_id']},{r['start_state_hex']}\n" for r in portion)
            run = subprocess.run([str(binary)], input=stdin, capture_output=True,
                                 text=True, encoding="ascii", env=env, check=True)
            raw = run.stdout.splitlines()
        if len(raw) != len(portion) or any(
                row not in (f"{item['trial_id']},0", f"{item['trial_id']},1")
                for row, item in zip(raw, portion)):
            raise ValueError("Missing or invalid trial output")
        if not part.exists():
            replace_bytes(part, ("\n".join(raw) + "\n").encode("ascii"))
        raw_rows.extend(raw)
        print(f"Completed {len(raw_rows)}/{SAMPLE_SIZE} trials", flush=True)
    path = directory / "outcomes.csv"
    replace_bytes(path, ("trial_id,hit\n" + "\n".join(raw_rows) + "\n").encode("ascii"))
    finish = datetime.now(timezone.utc)
    elapsed = (finish - datetime.fromisoformat(metadata["start_utc"])).total_seconds()
    metadata.update(end_utc=finish.isoformat(), elapsed_seconds=elapsed, completed=len(raw_rows),
                    outcome_sha256=digest(path))
    save_json(complete, metadata)


if __name__ == "__main__":
    main()
