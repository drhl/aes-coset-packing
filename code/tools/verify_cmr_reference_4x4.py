#!/usr/bin/env python3
"""Independent forward-and-inverse reference verifier for CMR Small-AES SR(n,4,4,4).

Implements Cid-Murphy-Robshaw (FSE 2005, Sec. 2.2-2.3) strictly from first principles:
  - Field GF(2^4) = F_2[X] / (X^4 + X + 1) (modulus 0x13)
  - S-box via CMR linearized polynomial S(x) = 6 ^ 5*y ^ y^2 ^ C*y^4 ^ 5*y^8 (y = x^-1, 0->0)
    asserted 16/16 against published vector 6B542E7A9DFC3108 (0 fixed points, S(1)=B)
  - Published SageMath SR(1,1,1,4) examples: P=1, K=2 -> C=0 and P=1, K=3 -> C=0
  - 4x4 state layout (column-major st[4*c + r]), ShiftRows left by r,
    MixColumns circ(2,3,1,1), InvMixColumns circ(E,B,D,9), unstarred last_mc=True
  - Standard CMR Sec. 2.3 cyclic AES RotWord key schedule: (k1, k2, k3, k0) + RCON4
    with exact backward round-key inversion K_n -> K_0

Also verifies bit-exact agreement on 100 deterministic 4x4 encryption vectors dumped
by compiled C/CUDA binaries via `--check-vectors <nr> <vectors_file>`.
"""
import argparse
import sys

CMR_OUTPUTS = "6B542E7A9DFC3108"
RCON4 = [0x1, 0x2, 0x4, 0x8, 0x3, 0x6, 0xC, 0xB]


def gf_mul(a: int, b: int) -> int:
    res = 0
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & 0x10:
            a ^= 0x13
    return res


def cmr_sbox(x: int) -> int:
    inv = 0 if x == 0 else next(y for y in range(1, 16) if gf_mul(x, y) == 1)
    p = inv
    acc = 0x6
    for coeff in (0x5, 0x1, 0xC, 0x5):
        acc ^= gf_mul(coeff, p)
        p = gf_mul(p, p)
    return acc


S4 = [cmr_sbox(x) for x in range(16)]
IS4 = [0] * 16
for _x, _y in enumerate(S4):
    IS4[_y] = _x


def shift_rows(st):
    return [
        st[0], st[5], st[10], st[15],
        st[4], st[9], st[14], st[3],
        st[8], st[13], st[2], st[7],
        st[12], st[1], st[6], st[11],
    ]


def inv_shift_rows(st):
    return [
        st[0], st[13], st[10], st[7],
        st[4], st[1], st[14], st[11],
        st[8], st[5], st[2], st[15],
        st[12], st[9], st[6], st[3],
    ]


def mix_columns(st):
    out = [0] * 16
    for c in range(4):
        a0, a1, a2, a3 = st[4 * c : 4 * c + 4]
        out[4 * c + 0] = gf_mul(2, a0) ^ gf_mul(3, a1) ^ a2 ^ a3
        out[4 * c + 1] = a0 ^ gf_mul(2, a1) ^ gf_mul(3, a2) ^ a3
        out[4 * c + 2] = a0 ^ a1 ^ gf_mul(2, a2) ^ gf_mul(3, a3)
        out[4 * c + 3] = gf_mul(3, a0) ^ a1 ^ a2 ^ gf_mul(2, a3)
    return out


def inv_mix_columns(st):
    out = [0] * 16
    for c in range(4):
        a0, a1, a2, a3 = st[4 * c : 4 * c + 4]
        out[4 * c + 0] = gf_mul(0xE, a0) ^ gf_mul(0xB, a1) ^ gf_mul(0xD, a2) ^ gf_mul(0x9, a3)
        out[4 * c + 1] = gf_mul(0x9, a0) ^ gf_mul(0xE, a1) ^ gf_mul(0xB, a2) ^ gf_mul(0xD, a3)
        out[4 * c + 2] = gf_mul(0xD, a0) ^ gf_mul(0x9, a1) ^ gf_mul(0xE, a2) ^ gf_mul(0xB, a3)
        out[4 * c + 3] = gf_mul(0xB, a0) ^ gf_mul(0xD, a1) ^ gf_mul(0x9, a2) ^ gf_mul(0xE, a3)
    return out


def key_expand_rotword(mk, nr: int):
    W = [list(mk[4 * c : 4 * c + 4]) for c in range(4)]
    for i in range(4, 4 * (nr + 1)):
        t = list(W[i - 1])
        if i % 4 == 0:
            # Standard CMR Sec. 2.3 cyclic AES RotWord: (k1, k2, k3, k0)
            t = [S4[t[1]] ^ RCON4[i // 4 - 1], S4[t[2]], S4[t[3]], S4[t[0]]]
        W.append([W[i - 4][r] ^ t[r] for r in range(4)])
    rks = []
    for rd in range(nr + 1):
        rk = []
        for c in range(4):
            rk.extend(W[4 * rd + c])
        rks.append(rk)
    return rks


def key_invert_rotword(kn, nr: int):
    W = [None] * (4 * (nr + 1))
    for c in range(4):
        W[4 * nr + c] = list(kn[4 * c : 4 * c + 4])
    for i in range(4 * (nr + 1) - 1, 3, -1):
        t = list(W[i - 1])
        if i % 4 == 0:
            t = [S4[t[1]] ^ RCON4[i // 4 - 1], S4[t[2]], S4[t[3]], S4[t[0]]]
        W[i - 4] = [W[i][r] ^ t[r] for r in range(4)]
    mk = []
    for c in range(4):
        mk.extend(W[c])
    return mk


def sr_encrypt(pt, mk, nr: int):
    rks = key_expand_rotword(mk, nr)
    st = [pt[i] ^ rks[0][i] for i in range(16)]
    for r in range(1, nr + 1):
        st = [S4[v] for v in st]
        st = shift_rows(st)
        st = mix_columns(st)
        st = [st[i] ^ rks[r][i] for i in range(16)]
    return st


def sr_decrypt(ct, mk, nr: int):
    rks = key_expand_rotword(mk, nr)
    st = list(ct)
    for r in range(nr, 0, -1):
        st = [st[i] ^ rks[r][i] for i in range(16)]
        st = inv_mix_columns(st)
        st = inv_shift_rows(st)
        st = [IS4[v] for v in st]
    return [st[i] ^ rks[0][i] for i in range(16)]


def u64_to_nibbles(val: int):
    return [(val >> (4 * i)) & 0xF for i in range(16)]


def nibbles_to_u64(nibs) -> int:
    out = 0
    for i, v in enumerate(nibs):
        out |= (v & 0xF) << (4 * i)
    return out


def self_check():
    actual = "".join(f"{v:X}" for v in S4)
    print(f"[CMR-REF] S-box expected: {CMR_OUTPUTS}")
    print(f"[CMR-REF] S-box actual  : {actual}")
    assert actual == CMR_OUTPUTS, f"S-box mismatch: {actual} != {CMR_OUTPUTS}"
    fixed_pts = [x for x in range(16) if S4[x] == x]
    assert len(fixed_pts) == 0, f"Unexpected fixed points: {fixed_pts}"
    assert all(IS4[S4[x]] == x for x in range(16))
    print("[CMR-REF] PASS: 16/16 CMR S-box values, 0 fixed points, S(1)=B, exact bijection")

    # Published SageMath SR(1,1,1,4) examples
    for k in (0x2, 0x3):
        c = S4[0x1 ^ k] ^ (S4[k] ^ 0x1)
        assert c == 0x0
    print("[CMR-REF] PASS: 2/2 published SR(1,1,1,4) forward vectors (P=1, K in {2,3} -> C=0)")

    # 4x4 MixColumns inverse check on all 16^2 basis checks
    for pos in range(16):
        for val in range(16):
            v = [0] * 16
            v[pos] = val
            assert inv_mix_columns(mix_columns(v)) == v
            assert mix_columns(inv_mix_columns(v)) == v
    print("[CMR-REF] PASS: 4x4 MixColumns <-> InvMixColumns exact identity over GF(2^4)")

    # 5-round and 6-round encrypt/decrypt and key-schedule inversion checks
    for nr in (5, 6):
        for idx in range(50):
            mk = [(idx * 7 + i * 3 + nr) & 0xF for i in range(16)]
            pt = [(idx * 11 + i * 5 + 1) & 0xF for i in range(16)]
            rks = key_expand_rotword(mk, nr)
            assert key_invert_rotword(rks[nr], nr) == mk
            ct = sr_encrypt(pt, mk, nr)
            assert sr_decrypt(ct, mk, nr) == pt
        print(f"[CMR-REF] PASS: 50/50 SR({nr},4,4,4) encrypt/decrypt + K_{nr}->K_0 inversion (cyclic RotWord, last_mc=True)")


def check_vectors(nr: int, path: str):
    n_vec = 0
    sbox_checked = False
    with open(path, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("SBOX "):
                shex = line.split()[1].upper()
                assert shex == CMR_OUTPUTS, f"Binary S-box mismatch: {shex} != {CMR_OUTPUTS}"
                sbox_checked = True
                continue
            parts = line.split()
            if parts[0] == "VEC":
                v_nr = int(parts[1])
                assert v_nr == nr, f"Expected nr={nr}, got {v_nr}"
                pt_u64 = int(parts[2], 16)
                mk_u64 = int(parts[3], 16)
                ct_u64 = int(parts[4], 16)
                kn_u64 = int(parts[5], 16)
                pt = u64_to_nibbles(pt_u64)
                mk = u64_to_nibbles(mk_u64)
                exp_ct = nibbles_to_u64(sr_encrypt(pt, mk, nr))
                exp_kn = nibbles_to_u64(key_expand_rotword(mk, nr)[nr])
                if ct_u64 != exp_ct or kn_u64 != exp_kn:
                    print(f"FAIL vec #{n_vec}: pt={pt_u64:016x} mk={mk_u64:016x} "
                          f"got_ct={ct_u64:016x} exp_ct={exp_ct:016x} "
                          f"got_kn={kn_u64:016x} exp_kn={exp_kn:016x}", file=sys.stderr)
                    sys.exit(1)
                n_vec += 1
    assert sbox_checked, "No SBOX line found in vector dump!"
    assert n_vec >= 100, f"Expected >= 100 vectors, got {n_vec}"
    print(f"[CROSS-REF] PASS: {n_vec}/{n_vec} SR({nr},4,4,4) 4x4 ciphertexts & K_{nr} round keys bit-exact vs Python CMR reference!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-vectors", nargs=2, metavar=("NR", "PATH"), action="append")
    args = ap.parse_args()
    self_check()
    if args.check_vectors:
        for nr_s, path in args.check_vectors:
            check_vectors(int(nr_s), path)


if __name__ == "__main__":
    main()
