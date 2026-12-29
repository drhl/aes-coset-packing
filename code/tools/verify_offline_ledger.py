#!/usr/bin/env python3
"""Recompute the seven-round arithmetic from algorithmic sizes and explicit model charges.

This does not test uniformity of actual AES queries; that remains the stated
query-model assumption.
"""

import math


outer = 1 << 32
list_entries = 1 << 40
index_bits = 36
list_records = 3 * outer * list_entries
ab_pairs = outer * list_entries * list_entries

# Derive the query expectation before using it anywhere else. Uniformity of
# each 36-bit probe and independence from the current C contents give
# |C|/2^36 records per probe; linearity then gives the total without needing
# independence between probes. Neither quantity is hardcoded as 2^116.
expected_per_probe = list_entries >> index_bits
expected_returned = ab_pairs * expected_per_probe
returned_log2 = expected_returned.bit_length() - 1

# Every list is constructed once per outer iteration. The S-box count also
# includes the 32*4 evaluations used to propagate each outer state.
sbox_evaluations = outer * (3 * list_entries * 32 * 5 + 32 * 4)
sbox_log2 = math.log2(sbox_evaluations) - math.log2(112)

# The suffix-merge subtotal at one 32-byte
# merge charge (2^-4 Enc) per returned record. It is not total attack work.
suffix_subtotal = expected_returned / 16

# Deliberate full-arithmetic overcharge: one whole Enc per A/B pair, two
# 32-byte merge units (2^-3 Enc) per returned record, one additional Enc
# per list record for non-S-box setup, and one Enc per outer iteration.
pair_charge = float(ab_pairs)
returned_charge = expected_returned / 8
list_setup_charge = float(list_records)
outer_setup_charge = float(outer)
arithmetic = math.fsum([
    2.0 ** sbox_log2,
    pair_charge,
    returned_charge,
    list_setup_charge,
    outer_setup_charge,
])
arithmetic_log2 = math.log2(arithmetic)

# Complete memory-access accounting for the specified loop order. A is read
# once per outer/A pair, B once per A/B pair, and C is probed once per pair.
# Returned C records are read and returned H records are written. C has a
# direct 36-bit bucket-head array and linked records, not comparison sorting.
# Five accesses per branch-entry coordinate cover A/B writes and linked C
# insertion; clearing the bucket heads costs outer*2^36. The loose 2^75 term
# covers all list construction/indexing with substantial slack.
direct_index_work = 5 * outer * list_entries + outer * (1 << 36)
medium_build_index_bound = 1 << 75
assert direct_index_work <= medium_build_index_bound
a_reads = outer * list_entries
b_reads = ab_pairs
c_probes = ab_pairs
c_returned_reads = expected_returned
h_writes = expected_returned
medium_ma = medium_build_index_bound + a_reads + b_reads + c_probes + c_returned_reads
huge_ma = h_writes
all_ma = medium_ma + huge_ma
medium_log2 = math.log2(medium_ma)
huge_log2 = math.log2(huge_ma)
all_ma_log2 = math.log2(all_ma)

# Packed state equivalents. Reserve 32 bytes for each A/B/C record and a
# further 2^36 states for indexing; H uses the stated 27 bytes per record.
h_states = expected_returned * (27 / 16)
list_states = 3 * list_entries * (32 / 16)
index_states = float(1 << 36)
memory_states = h_states + list_states + index_states
memory_log2 = math.log2(memory_states)

# The two equivalent false-match accountings, before and after the nibble.
pre_nibble_candidates_log2 = 108
signature_bits = 216
nibble_bits = 4
false_before_log2 = returned_log2 + pre_nibble_candidates_log2 - signature_bits
false_after_log2 = (returned_log2 + pre_nibble_candidates_log2 - nibble_bits
                    - (signature_bits - nibble_bits))
false_without_probe_reduction_log2 = (returned_log2 + pre_nibble_candidates_log2
                                      - (signature_bits - nibble_bits))
verification_log2 = false_after_log2 + 64

assert expected_per_probe == 16
assert returned_log2 == 116
assert math.isclose(sbox_log2, 74.09953567355126, rel_tol=0, abs_tol=1e-12)
assert suffix_subtotal == 2.0 ** 112
assert arithmetic_log2 < 113.6
assert arithmetic < 2.0 ** 113.9
assert medium_log2 < 116.2
assert huge_log2 == 116.0
assert all_ma_log2 < 117.1
assert memory_log2 < 116.8
assert false_before_log2 == false_after_log2 == 8
assert false_without_probe_reduction_log2 == 12
assert verification_log2 == 72

print("7r offline ledger (expected values under the stated query model):")
print(f"  A/B pairs: 2^112; returned records: 2^{returned_log2}; records/probe: {expected_per_probe}")
print(f"  Complete S-box work: 2^{sbox_log2:.12f} Enc")
print(f"  Suffix-only subtotal: 2^{math.log2(suffix_subtotal):.1f} Enc (not total work)")
print(f"  Conservative full arithmetic: 2^{arithmetic_log2:.12f} < 2^113.6 < 2^113.9 Enc")
print(f"  Medium MA including lists/A/B/C: 2^{medium_log2:.12f} < 2^116.2")
print(f"  Huge MA (H writes): 2^{huge_log2:.1f}")
print(f"  All offline MA: 2^{all_ma_log2:.12f} < 2^117.1")
print(f"  Packed memory including lists/index: 2^{memory_log2:.12f} < 2^116.8 states")
print(f"  False matches: {returned_log2}+108-216 = {returned_log2}+104-212 = 8; verification: 2^72")
print("PASS: derived query count, conservative 7r ledger and both false-match accountings.")
