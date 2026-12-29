"""Independent forward-only checks for the four-bit CMR substitution.

The expected substitution vector is from Cid, Murphy and Robshaw (FSE 2005),
section 2.2. The two one-cell encryption examples are published in the
SageMath cryptography manual. No experiment code or recorded counts are used.
"""


CMR_PAPER = "https://pure.royalholloway.ac.uk/ws/files/17579809/smallAES_fse05.pdf#page=4"
SAGE_MANUAL = "https://doc.sagemath.org/html/en/reference/cryptography/sage/crypto/mq/sr.html"
CMR_OUTPUTS = "6B542E7A9DFC3108"


def field_product(left, right):
    """Multiply polynomial-basis nibbles modulo X^4 + X + 1."""
    result = 0
    while right:
        if right & 1:
            result ^= left
        right >>= 1
        left <<= 1
        if left & 0x10:
            left ^= 0x13
    return result


def substitution(value):
    """Evaluate the CMR linearised polynomial on the multiplicative inverse."""
    inverse = 0 if value == 0 else next(
        x for x in range(1, 16) if field_product(value, x) == 1
    )
    power = inverse
    result = 6
    for coefficient in (0x5, 0x1, 0xC, 0x5):
        result ^= field_product(coefficient, power)
        power = field_product(power, power)
    return result


def main():
    print("Local CPU reference check | four-bit forward substitution")
    print(f"CMR05 section 2.2 | {CMR_PAPER}")
    calculated = "".join(f"{substitution(x):X}" for x in range(16))
    print(f"Inputs   0123456789ABCDEF\nExpected {CMR_OUTPUTS}\nActual   {calculated}")
    if calculated != CMR_OUTPUTS:
        raise SystemExit("FAIL: the substitution differs from the published vector")
    print("PASS: 16/16 CMR substitutions")

    # For one column and one row the CMR round subkey is S(K) + Rcon;
    # ShiftRows and MixColumns are identities. The field generator is 0x2.
    print(f"One-cell encryption examples | {SAGE_MANUAL}")
    for key in (0x2, 0x3):
        plaintext, expected = 0x1, 0x0
        round_key = substitution(key) ^ 1
        ciphertext = substitution(plaintext ^ key) ^ round_key
        print(f"SR(1,1,1,4) P={plaintext:X} K={key:X} expected={expected:X} actual={ciphertext:X}")
        if ciphertext != expected:
            raise SystemExit("FAIL: ciphertext differs from the published example")
    print("PASS: 2/2 one-cell encryption vectors")
    print("Scope: unstarred SR, one round and one cell; MixColumns is the identity.")


if __name__ == "__main__":
    main()
