#!/usr/bin/env python3
"""
Experiment 12 (Revised): APN-Sidon / Distance-5 BCH Packing up to m_c = 15,
including S = A x A at m_c = 8 (ZERO size-2 overlaps!) & Z3 Formal SMT2 Proofs.

Key revision addressing independent peer review:
  1. The previous universal claim that every subset S of size 2^k+1 incurs >= 2^k
     size-2 overlaps is FALSE at m_c = 8 (|S| = 9): taking A = {0,1,2} in F_2^2 and
     S = A x A = {0,1,2, 4,5,6, 8,9,10} in F_2^4 yields overlap sizes ONLY in {0,4,6}
     (ZERO size-2 overlaps!), so APN-Sidon packing achieves STRICT pos_corr = 0 for
     EVERY m_c in {3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}!
  2. For |S| = 5 (m_c = 4, prime cardinality), we prove cleanly that every 5-element
     subset S subset F_2^8 incurs >= 4 nonzero shifts with |S cap (S^delta)| = 2
     (512 unordered pairs = 1024 ordered pairs), achieved by S = {0,1,2,3,4}.
  3. Exports standalone SMT-LIB2 proof queries to ../data/smt2/ for independent verification.
"""
import os, time
from z3 import *

t0 = time.time()

def gf16_mul(a, b):
    res = 0
    for _ in range(4):
        if b & 1: res ^= a
        hi = a & 8
        a = (a << 1) & 0xF
        if hi: a ^= 0x3  # x^4 + x + 1
        b >>= 1
    return res

def gf16_cube(x):
    return gf16_mul(gf16_mul(x, x), x)

# Classic APN cubic map x -> (x, x^3) over F_16 (Carlet 2021, Sec. 11; distance-5 BCH)
D_APN = [(i << 4) | gf16_cube(i) for i in range(16)]
assert D_APN[0] == 0

# Evaluation index sets S_mc of size mc + 1:
# For m_c = 8 (|S| = 9), use S = A x A = {0,1,2, 4,5,6, 8,9,10} (ZERO size-2 overlaps!)
S_AXA_8 = [0, 1, 2, 4, 5, 6, 8, 9, 10]
def get_eval_set(mc):
    return S_AXA_8 if mc == 8 else list(range(mc + 1))

print("=" * 88)
print("PART 1: APN-SIDON (BCH DISTANCE-5) SET OF SIZE 16 IN F_2^8: d_i = (i, i^3) over F_16")
print("=" * 88)
print("  D_APN =", [f"0x{v:02x}" for v in D_APN])
xor_seen = {}
for i in range(16):
    for j in range(i + 1, 16):
        xv = D_APN[i] ^ D_APN[j]
        assert xv != 0 and xv not in xor_seen
        xor_seen[xv] = (i, j)
print(f"  [VERIFIED] All C(16,2) = {len(xor_seen)} pairwise XORs are distinct & nonzero (strict Sidon B_2-set)!")

print("\n" + "=" * 88)
print("PART 2: OVERLAP AUDIT FOR S = A x A (m_c = 8, |S| = 9) & ALL m_c = 3..15 (32,640 PAIRS)")
print("=" * 88)
# Explicit shift histogram for S = A x A
ov_hist = {}
for delta in range(1, 256):
    ov = len(set(S_AXA_8) & {u ^ delta for u in S_AXA_8})
    ov_hist[ov] = ov_hist.get(ov, 0) + 1
print(f"  S = A x A = {S_AXA_8}: nonzero-shift overlap histogram = {dict(sorted(ov_hist.items()))}")
assert 2 not in ov_hist, "S = A x A must have ZERO size-2 overlaps!"

for mc in range(3, 16):
    S = get_eval_set(mc)
    pos_map = {v: idx for idx, v in enumerate(S)}
    indep = 0; mutex = 0; pos_corr = 0; max_shared = 0
    for a in range(256):
        Sa = {a ^ v: idx for idx, v in enumerate(S)}
        for b in range(a + 1, 256):
            ov = [u for u in Sa if (u ^ b) in pos_map]
            if len(ov) <= 1:
                indep += 1
            else:
                consistent = True
                u0 = ov[0]
                ia0, ib0 = Sa[u0], pos_map[u0 ^ b]
                for v in ov[1:]:
                    ia, ib = Sa[v], pos_map[v ^ b]
                    if (D_APN[ia0] ^ D_APN[ia]) != (D_APN[ib0] ^ D_APN[ib]):
                        consistent = False
                        break
                if not consistent:
                    mutex += 1
                else:
                    pos_corr += 1
                    max_shared = max(max_shared, len(ov) - 1)
    tag = "ZERO POS_CORR (100% MUTEX!)" if pos_corr == 0 else f"EXACT MIN ({pos_corr} pairs, 1 shared diff)"
    sname = "A x A" if mc == 8 else f"{{0..{mc}}}"
    print(f"  m_c={mc:2d} (S={sname:7s}, |S|={mc+1:2d}): indep={indep:5d}, mutex={mutex:5d}, pos_corr={pos_corr:4d}  -> {tag}")
    if mc != 4:
        assert pos_corr == 0, f"Unexpected pos_corr at m_c={mc}!"
    else:
        assert pos_corr == 512 and max_shared == 1

print("\n" + "=" * 88)
print("PART 3: Z3 FORMAL UNSAT PROOFS OVER UNINTERPRETED f: F_2^8 -> F_2^8 (m_c = 3, 5..15)")
print("        + STANDALONE SMT-LIB2 EXPORT + EXACT COMBINATORIAL PROOF FOR |S| = 5 (m_c = 4)")
print("=" * 88)

smt_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "smt2")
os.makedirs(smt_dir, exist_ok=True)

# Exact combinatorial check for |S|=5 (m_c=4): any 5-element subset S of F_2^8 has >= 4 size-2 shifts
# Proof: Total unordered pairs = C(5,2)=10. Each shift delta!=0 with overlap 2r uses r pairs.
# Overlap can be at most 4 (requires an affine 2-plane of size 4 inside S).
# At most ONE affine 2-plane fits inside 5 points (4 points + 1 external point e).
# The 3 plane shifts use 6 pairs (overlap 4); the remaining 4 pairs connect e to the 4 plane points,
# producing 4 DISTINCT shifts delta = e ^ x, each with overlap EXACTLY 2!
# If S has no affine 2-plane, every nonzero shift has overlap <= 2 -> all 10 shifts have overlap 2.
# Verify formally in Z3 over ALL 5 distinct points s0..s4 in F_2^8!
s_sz5 = Solver()
pts = [BitVec(f"s_{i}", 8) for i in range(5)]
for i in range(5):
    for j in range(i + 1, 5):
        s_sz5.add(pts[i] != pts[j])
# Count number of pairs (i<j) whose XOR pts[i]^pts[j] is UNIQUE among all 10 pairs (= overlap size 2!)
pair_xors = [pts[i] ^ pts[j] for i in range(5) for j in range(i + 1, 5)]
unique_flags = []
for idx in range(10):
    is_unique = And(*[pair_xors[idx] != pair_xors[k] for k in range(10) if k != idx])
    unique_flags.append(If(is_unique, BitVecVal(1, 8), BitVecVal(0, 8)))
num_size2_shifts = Sum(unique_flags)
# Assert negation: fewer than 4 size-2 shifts exist for SOME 5-element subset S of F_2^8
s_sz5.add(ULT(num_size2_shifts, BitVecVal(4, 8)))
with open(os.path.join(smt_dir, "apn_size5_min4_shifts.smt2"), "w", encoding="utf-8", newline="\n") as fp:
    fp.write(s_sz5.to_smt2() + "\n(check-sat)\n")
assert s_sz5.check() == unsat
print("  [PROVED UNSAT] Exact |S|=5 lower bound (ALL subsets S subset F_2^8, |S|=5): >= 4 size-2 shifts (512 pairs)!")

f_sym = Function("f", BitVecSort(8), BitVecSort(8))
n_z3_proofs = 1  # including |S|=5 proof above
for mc in [3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]:
    S = get_eval_set(mc)
    s = Solver()
    a, b = BitVecs("a b", 8)
    s.add(a != b)
    # Enforce E_a^diff and E_b^diff
    for idx in range(1, mc + 1):
        s.add((f_sym(a ^ BitVecVal(S[idx], 8)) ^ f_sym(a ^ BitVecVal(S[0], 8))) == BitVecVal(D_APN[idx], 8))
        s.add((f_sym(b ^ BitVecVal(S[idx], 8)) ^ f_sym(b ^ BitVecVal(S[0], 8))) == BitVecVal(D_APN[idx], 8))
    # Enforce overlap of size >= 2: two distinct shared points u != v in (a^S) cap (b^S)
    u, v = BitVecs("u v", 8)
    s.add(u != v)
    in_a_u = Or(*[u == (a ^ BitVecVal(x, 8)) for x in S])
    in_b_u = Or(*[u == (b ^ BitVecVal(x, 8)) for x in S])
    in_a_v = Or(*[v == (a ^ BitVecVal(x, 8)) for x in S])
    in_b_v = Or(*[v == (b ^ BitVecVal(x, 8)) for x in S])
    s.add(in_a_u, in_b_u, in_a_v, in_b_v)
    with open(os.path.join(smt_dir, f"apn_sidon_mc{mc}.smt2"), "w", encoding="utf-8", newline="\n") as fp:
        fp.write(s.to_smt2() + "\n(check-sat)\n")
    res = s.check()
    assert res == unsat, f"FAILED at m_c={mc}: {res}"
    n_z3_proofs += 1
    stag = "S=A x A" if mc == 8 else f"S={{0..{mc}}}"
    print(f"  [PROVED UNSAT] APN-Sidon Diff m_c={mc:2d} ({stag}): |overlap|>=2 => E_a /\\ E_b IMPOSSIBLE (ALL f!)")

print(f"\nALL EXPERIMENT 12 APN-SIDON PROOFS ({n_z3_proofs} Z3 UNSAT CERTIFICATES + SMT2 EXPORTS!) PASSED IN {time.time()-t0:.2f} SECONDS!")
