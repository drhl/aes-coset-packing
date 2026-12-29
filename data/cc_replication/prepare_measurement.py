"""Freeze the trial inputs and adapt the pinned exp17 driver to report individual trials."""
import argparse
import hashlib
from pathlib import Path
import secrets

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[1] / "code" / "exp17_single_key_packing_and_nist_erratum.c"
# The current repository copy changes only the exp17 header comment.
HISTORICAL_EXP17_SHA256 = "d65ce8ade0120a0262052a3ff318faf250424e770b35ddd2764ac75c32a97ea7"
CURRENT_EXP17_SHA256 = "4f9a4aa37f7ebcc4c29abc794584e70a7b9fcb2e290eb3a3b7e50b0d6b872099"
SIZE = 8192


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def freeze_inputs():
    seeds = HERE / "start_states.csv"
    receipt = HERE / "start_states.sha256"
    if seeds.exists() and receipt.exists():
        if receipt.read_text("ascii").split()[0] != sha256(seeds.read_bytes()):
            raise ValueError("Frozen input-list hash mismatch")
        return
    if seeds.exists() or receipt.exists():
        raise FileExistsError("Incomplete input-list freeze; inspect the existing file")
    with seeds.open("x", encoding="ascii", newline="\n") as output:
        output.write("trial_id,start_state_hex\n")
        for trial in range(1, SIZE + 1):
            output.write(f"{trial},{secrets.randbits(64):016x}\n")
    with receipt.open("x", encoding="ascii", newline="\n") as output:
        output.write(f"{sha256(seeds.read_bytes())}  {seeds.name}\n")


def create_source(output):
    original = REFERENCE.read_bytes()
    if sha256(original) not in (HISTORICAL_EXP17_SHA256, CURRENT_EXP17_SHA256):
        raise ValueError("exp17 source digest matches neither pinned reference")
    text = original.decode("utf-8").replace("\r\n", "\n")
    start = text.index("static void run_single_key_test(")
    source = text[:start]
    trial = text[start:text.index("    double tot_ds", start)]
    trial = trial.replace("static void run_single_key_test", "static int one_key_hit")
    pragma = next(line for line in trial.splitlines() if "#pragma omp parallel for" in line)
    trial = trial.replace(pragma + "\n", "")
    initial_state = "base_seed ^ ((uint64_t)(kidx + 1) * 0x9e3779b97f4a7c15ULL)"
    if trial.count(initial_state) != 1:
        raise ValueError("Unexpected reference initialization")
    trial = trial.replace(initial_state, "base_seed")
    trial += "    return keys_with_hit;\n}\n"
    # The same row and cipher helpers as in exp17; the original one-key loop
    # receives the start state directly. Parallelism is across trial IDs.
    row = next(line.strip() for line in text.splitlines()
               if line.strip().startswith('{"4r AES-128 CC   m_c=5 (20b, Sidon, s=8)"'))
    if not row.endswith(",  500},"):
        raise ValueError("Unexpected exploratory row")
    row = row[:-len("500},")] + "1};"
    driver = r"""
#include <inttypes.h>
int main(void) {
    static const SingleKeyTest cfg = ROW
    /* Checkpoint boundaries delimit process invocations, never the analysis. */
    int ids[8192], hits[8192], count = 0, i;
    uint64_t states[8192];
    init_tables();
    init_apn_table();
    while (count < 8192 &&
           scanf("%d,%" SCNx64, &ids[count], &states[count]) == 2) {
        ++count;
    }
    if (count == 0) return 2;
    #pragma omp parallel for schedule(static)
    for (i = 0; i < count; ++i) {
        hits[i] = one_key_hit(&cfg, states[i]);
    }
    for (i = 0; i < count; ++i) {
        printf("%d,%d\n", ids[i], hits[i]);
    }
    return 0;
}
"""
    output.write_bytes((source + trial + driver.replace("ROW", row)).encode("utf-8"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_source", type=Path)
    args = parser.parse_args()
    create_source(args.output_source)
    freeze_inputs()
    print((HERE / "start_states.sha256").read_text("ascii").strip())
    print(f"{sha256(args.output_source.read_bytes())}  {args.output_source.name}")
