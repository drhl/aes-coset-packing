"""Reproduce two finite-model calculations in the coset-packing manuscript."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product


def four_point_example():
    points = range(4)
    offsets = (0, 1, 2)
    labels = (0, 1, 2)
    hits_by_base = [0] * len(points)
    hits_per_function = Counter()
    simultaneous_pairs = 0
    for values in product(points, repeat=len(points)):
        hits = 0
        for base in points:
            if all(values[base ^ offset] == label for offset, label in zip(offsets, labels)):
                hits_by_base[base] += 1
                hits += 1
        hits_per_function[hits] += 1
        simultaneous_pairs += hits * (hits - 1) // 2

    functions = sum(hits_per_function.values())
    any_hit = functions - hits_per_function[0]
    p_base = Fraction(1, len(points) ** len(offsets))
    p_coset = len(points) * p_base
    if functions != len(points) ** len(points):
        raise ValueError("Incomplete enumeration")
    if any(Fraction(count, functions) != p_base for count in hits_by_base):
        raise ValueError("Single-base probability disagrees with the model")
    if simultaneous_pairs or Fraction(any_hit, functions) != p_coset:
        raise ValueError("Coset exclusivity or hit probability disagrees with the model")
    print(f"Four-point functions enumerated: {functions}")
    print(f"Hit counts for bases 0, 1, 2, 3: {hits_by_base}")
    print(f"Total base hits: {sum(hits_by_base)}")
    print(f"Functions with any hit: {any_hit}/{functions}")
    print(f"Simultaneous unordered pairs of distinct hit bases: {simultaneous_pairs}")
    print(f"Exact hit probabilities: one base = {p_base}, one four-base coset = {p_coset}")


def independent_retention():
    q = 256
    r = Fraction(1, 16)
    coset_hit = 8 * r / q**4 - 16 * r**2 / q**7
    if coset_hit != Fraction(1, 2**33) - Fraction(1, 2**60):
        raise ValueError("Single-coset inclusion-exclusion result disagrees with the manuscript")
    cosets = 32 * 2**28
    with localcontext() as ctx:
        ctx.prec = 80
        h = Decimal(coset_hit.numerator) / Decimal(coset_hit.denominator)
        probability = 1 - (1 - h) ** cosets
        if round(probability, 10) != Decimal("0.6321205561"):
            raise ValueError("Run hit probability disagrees with the manuscript")
        print(f"Independent-retention model: retained hit per coset = {coset_hit}")
        print(f"Independent cosets: {cosets}")
        print(f"Probability of at least one retained hit: {probability:.18f}")


if __name__ == "__main__":
    print("Local verification: abstract functions and independent retention")
    four_point_example()
    independent_retention()
    print("PASS")
