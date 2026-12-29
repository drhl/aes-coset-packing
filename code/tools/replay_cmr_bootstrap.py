"""Replay the four archived NumPy bootstrap analyses and compare reported intervals."""
import re
import subprocess
import sys
from pathlib import Path


SERIES = (
    ("5r", "exp19_cmr_5r_50k", "perkey"),
    ("5r", "exp21a_cmr_5r_fixedkey", "perrun"),
    ("6r", "exp20_cmr_6r_16keys", "perkey"),
    ("6r", "exp21b_cmr_6r_fixedkey", "perstruct"),
)
INTERVAL = re.compile(r"\b(?:paired )?boot95\s*\[([^\]]+)\]", re.IGNORECASE)


def intervals(text):
    # Preserve method, width and metric order from the original audit in each series.
    return INTERVAL.findall(text)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python -B replay_cmr_bootstrap.py DIRECTORY_WITH_CSVS_AND_LOGS")
    directory = Path(sys.argv[1]).resolve()
    auditor = Path(__file__).with_name("verify_cmr_audits.py")
    for rounds, stem, unit in SERIES:
        args = [sys.executable, "-B", str(auditor), "--audit-" + rounds,
                str(directory / f"{stem}_{unit}.csv"), "--log", str(directory / f"{stem}.log"),
                "--boot", "2000"]
        report = subprocess.run(args, check=True, stdout=subprocess.PIPE, text=True).stdout
        archived = (directory / f"{stem}_python_audit.log").read_text(encoding="utf-8")
        current_ci, archived_ci = intervals(report), intervals(archived)
        if not archived_ci or current_ci != archived_ci:
            raise ValueError(f"{stem}: bootstrap intervals differ from the archived Python analysis")
        print(f"{stem}: {len(current_ci)} pointwise percentile intervals reproduced at archived precision.")
    print("PASS: all four bootstrap analyses, 2,000 resamples per series.")


if __name__ == "__main__":
    main()
