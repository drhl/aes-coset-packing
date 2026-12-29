"""Independent rank/Z3 checks for the two deliberately distinct EXTRA4 variants."""
from collections import Counter
from decimal import Decimal, getcontext
import z3

getcontext().prec = 70
D = [0, 1, 2, 4, 8]


def rank(rows):
    basis = {}
    for x in rows:
        while x:
            k = x.bit_length() - 1
            if k in basis:
                x ^= basis[k]
            else:
                basis[k] = x
                break
    return len(basis)


def constraints(a, b, original_bits, extra_bits):
    rows = []
    for base in (a, b):
        for i in (1, 2, 3, 4):
            for bit in original_bits:
                rows.append((1 << ((base ^ i)*8 + bit)) | (1 << (base*8 + bit)))
        for bit in extra_bits:
            rows.append((1 << ((base ^ 5)*8 + bit)) | (1 << (base*8 + bit)))
    return rows


def z3_cross_half(original_bits, extra_bits):
    outcomes = []
    for a in range(4):
        for b in range(4, 8):
            f = [z3.BitVec(f"f_{a}_{b}_{i}", 8) for i in range(8)]
            solver = z3.Solver()
            for base in (a, b):
                for i in range(1, 5):
                    for bit in original_bits:
                        solver.add(z3.Extract(bit, bit, f[base ^ i] ^ f[base]) == ((D[i] >> bit) & 1))
                solver.add(z3.Extract(3, 0, f[base ^ 5] ^ f[base]) == 0) if extra_bits == list(range(4)) else None
                if extra_bits == list(range(4, 8)):
                    solver.add(z3.Extract(7, 4, f[base ^ 5] ^ f[base]) == 0)
            outcomes.append(solver.check())
    return outcomes


print("Variant A: full-byte four differences + low4(Delta z5)=0")
ranks = Counter(rank(constraints(a, b, list(range(8)), list(range(4))))
                for a in range(4) for b in range(4, 8))
print("pair rank distribution", dict(sorted(ranks.items())))
outcomes = z3_cross_half(list(range(8)), list(range(4)))
print("Z3 outcomes", Counter(map(str, outcomes)))
assert all(x == z3.unsat for x in outcomes)
P = 1 - (1 - Decimal(2)**-33)**(2**33)
print("pairwise exclusion holds; P =", P)

print("\nVariant B: low-nibble four differences + high4(Delta z5)=0")
ranks = Counter(rank(constraints(a, b, list(range(4)), list(range(4, 8))))
                for a in range(4) for b in range(4, 8))
print("pair rank distribution", dict(sorted(ranks.items())))
assert ranks == {32: 4, 36: 12}
h = 8*Decimal(2)**-20 - (4*Decimal(2)**-32 + 12*Decimal(2)**-36)
P = 1 - (1-h)**(4096*32)
print("random-output model P =", P)
print("All triple events remain incompatible by the original Sidon argument.")
