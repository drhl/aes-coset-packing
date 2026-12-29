"""Check released 4 x 4 forward vectors for the two four-cell key-word conventions."""
import csv
import sys
from pathlib import Path

import verify_cmr_reference_4x4 as ref


def alternate_keys(key, rounds):
    """Use the reversed last column as a permutation control, retaining the reference S-box."""
    keys = [key]
    for rc in ref.RCON4[:rounds]:
        old = keys[-1]
        word = [ref.S4[cell] for cell in old[12:16][::-1]]
        word[0] ^= rc
        new = []
        for col in range(4):
            word = [a ^ b for a, b in zip(old[col * 4:col * 4 + 4], word)]
            new.extend(word)
        keys.append(new)
    return keys


def encode(state):
    return "".join(format(cell, "x") for cell in state)


def check(path):
    with path.open(encoding="ascii", newline="") as source:
        rows = list(csv.DictReader(source))
    results = {}
    for row in rows:
        pt = [int(c, 16) for c in row["plaintext"]]
        key = [int(c, 16) for c in row["key"]]
        rounds, schedule = int(row["rounds"]), row["schedule"]
        if len(pt) != 16 or len(key) != 16 or rounds not in (5, 6):
            raise ValueError("Unexpected vector dimensions")
        if schedule == "cyclic":
            keys = ref.key_expand_rotword(key, rounds)
            ct = ref.sr_encrypt(pt, key, rounds)
        elif schedule == "reverse-control":
            keys = alternate_keys(key, rounds)
            ct = [a ^ b for a, b in zip(pt, key)]
            for round_key in keys[1:]:
                mixed = ref.mix_columns(ref.shift_rows([ref.S4[cell] for cell in ct]))
                ct = [a ^ b for a, b in zip(mixed, round_key)]
        else:
            raise ValueError(f"Unexpected key-word convention: {schedule}")
        expected = tuple(row[name] for name in ("round_key_1", "final_round_key", "ciphertext"))
        if (encode(keys[1]), encode(keys[-1]), encode(ct)) != expected:
            raise ValueError(f"Vector disagrees for {schedule}, rounds={rounds}, key={row['key']}")
        identity = (rounds, row["plaintext"], row["key"])
        conventions = results.setdefault(identity, {})
        if schedule in conventions:
            raise ValueError(f"Duplicate vector: {identity}, {schedule}")
        conventions[schedule] = expected
    if len(rows) != 12 or len(results) != 6 or {identity[0] for identity in results} != {5, 6}:
        raise ValueError("Incomplete vector set")
    for identity, pair in results.items():
        if pair["cyclic"][2] == pair["reverse-control"][2]:
            raise ValueError(f"Ciphertext does not distinguish schedules: {identity}")
    print("12/12 forward vectors agree on round key 1, final round key, and ciphertext.")
    print("For all six input/round pairs the ciphertext distinguishes the two key-word conventions.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python -B verify_cmr_kats.py PATH_TO_CSV")
    check(Path(sys.argv[1]))
