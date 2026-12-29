"""Extract the AES-128 forward observable from either pinned exp17 source."""
import hashlib
from pathlib import Path


# The current repository copy changes only the exp17 header comment.
HISTORICAL_EXP17_SHA256 = "d65ce8ade0120a0262052a3ff318faf250424e770b35ddd2764ac75c32a97ea7"
CURRENT_EXP17_SHA256 = "4f9a4aa37f7ebcc4c29abc794584e70a7b9fcb2e290eb3a3b7e50b0d6b872099"

directory = Path(__file__).resolve().parent
archive = directory.parents[1] / "code" / "exp17_single_key_packing_and_nist_erratum.c"
raw = archive.read_bytes()
if hashlib.sha256(raw).hexdigest() not in (HISTORICAL_EXP17_SHA256, CURRENT_EXP17_SHA256):
    raise SystemExit("exp17 source digest matches neither pinned reference")
source = raw.decode("utf-8").replace("\r\n", "\n")
regions = [
    ("static const uint8_t SBOX[256]", "static inline uint64_t splitmix64"),
    ("static void ks_aes128(", "static inline void aes_inv_round("),
    ("static void eval_4r_val_byte(", "static void eval_5r_diff_byte("),
]
parts = []
for start, stop in regions:
    first = source.index(start)
    parts.append(source[first:source.index(stop, first)].rstrip())
header = "/* Extracted from archived exp17 by prepare_forward.py. */\n" + "\n\n".join(parts) + "\n"
(directory / "exp17_forward.h").write_bytes(header.encode("ascii"))
