#!/usr/bin/env python3
"""
Verify Table 3 uniform-key expected cost vs. observed live run,
and verify 1-point Cheon (2^64.9426 -> 2^64.4715 at 201 SqDH) split.
"""
import math

print("=== 1. TABLE 3 OBSERVED VS. UNIFORM-KEY EXPECTED COST ===")
# Stages from paper1.pdf Table 3: (stage, Ms, r2, g, actual_ops, time_s)
stages = [
    (8, 33530554423, 1, 20, 63534080, 20.03),
    (7, 149 * 4943, 149, 1, 35332430, 10.99),
    (6, 16 * 569887, 16, 1, 16487822, 5.04),
    (5, 41 * 6985409, 1, 2, 16712448, 5.31),
    (4, 7530239, 1, 1, 1761280, 0.57),
    (3, 13 * 11636699, 1, 1, 9608960, 3.00),
    (2, 2592784379, 1, 6, 147762944, 45.82),
    (1, 17149149799, 1, 14, 235515392, 73.39),
    (0, 14868929, 1, 0, 4231680, 1.19),
]

tot_actual = sum(x[4] for x in stages)
tot_time = sum(x[5] for x in stages)
tot_worst = sum((Ms * r2 / (2 * g) if g > 0 else Ms) for _, Ms, r2, g, _, _ in stages)
tot_exp = 0.5 * tot_worst
rate = tot_actual / tot_time

assert tot_actual == 530947036
print(f"  Live run (k_bench, c=0): {tot_actual:>13,d} ops (2^{math.log2(tot_actual):.3f}), {tot_time:.2f}s (total 165.62s), 5,951 SqDH")
print(f"  Uniform expected mean:   {tot_exp:>13,.0f} ops (2^{math.log2(tot_exp):.3f}), ~{tot_exp/rate:.1f}s, ~{5951 + 331:,d} SqDH (E[c]=1)")
print(f"  Worst-case baby range:   {tot_worst:>13,.0f} ops (2^{math.log2(tot_worst):.3f}), ~{tot_worst/rate:.1f}s")
print(f"  Live / Expected ratio:   {tot_actual / tot_exp * 100:.1f}% (Stage 8 hit at {63534080 / (33530554423 / 40) * 100:.1f}% of half-range)")

print("\n=== 2. 1-POINT CHEON EXACT SPLIT (2^64.9426 -> 2^64.4715) ===")
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189

d = 24 * q57 * q67
rem = (n - 1) // d
assert d * rem == n - 1
assert d % 6 == 0 and rem % 2 == 0
N1 = d // 6        # 4 * q57 * q67 (mu_6 quotient)
N2 = rem // 2      # 4 * 149 * 631 * q108 (mu_2 quotient)
assert 12 * N1 * N2 == n - 1

k2_both = math.sqrt(math.pi * N1) + math.sqrt(math.pi * N2)
free_stage2_N1 = math.sqrt(math.pi * N1 / 2) + math.sqrt(math.pi * N2)
free_stage2_N2 = math.sqrt(math.pi * N1) + math.sqrt(math.pi * N2 / 2)
k1_16_k2_160 = math.sqrt(16 / (2 * 15) * math.pi * N2) + math.sqrt(160 / (2 * 159) * math.pi * N1)
kinf_both = math.sqrt(math.pi * N1 / 2) + math.sqrt(math.pi * N2 / 2)

print(f"  d = 24*q57*q67 ({math.log2(d):.2f}b), rem = 8*149*631*q108 ({math.log2(rem):.2f}b)")
print(f"  K=2 on both stages:                     2^{math.log2(k2_both):.4f} (paper: 2^64.9426)")
print(f"  Zero-extra-call K-base (N2/N1 only):    2^{math.log2(free_stage2_N2):.4f} / 2^{math.log2(free_stage2_N1):.4f}")
print(f"  +14 pure squarings (K1=16, K2=160):     2^{math.log2(k1_16_k2_160):.4f} (paper: 2^64.4715 at 201 SqDH)")
print(f"  Asymptotic K->inf on both stages:       2^{math.log2(kinf_both):.4f}")
