#!/usr/bin/env python3
"""Check Theorem 4 N(m) variance, 1-pt Cheon exact formula, and secp256k1 n-2 addition chain."""
import math
import numpy as np

p = 2**256 - 2**32 - 977
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
S = 2**6 * 3 * 149 * 631
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189

print("=== 1. THEOREM 4: CHECKING N(m) (COLLINEAR TRIPLES PER SLOPE m) ===")
# Curve y^2 = x^3 + 7 over p_c = 3271 (n_c = 3373)
p_c = 3271
sq = {}
for y in range(p_c):
    sq.setdefault((y*y) % p_c, []).append(y)
pts = []
for x in range(p_c):
    for y in sq.get((pow(x, 3, p_c) + 7) % p_c, []):
        pts.append((x, y))
n_c = len(pts) + 1
print(f"  Curve p={p_c}, n={n_c}, sqrt(p)={math.sqrt(p_c):.2f}")

# Count ordered distinct collinear triples (P1, P2, P3) with slope m for each m in F_p
# Wait: for each unordered pair {P1, P2} with x1 != x2, slope m = (y2-y1)/(x2-x1) determines P3 = -(P1+P2)!
# If P3 != P1 and P3 != P2 (distinct nonzero points), it's a distinct collinear triple.
counts = np.zeros(p_c, dtype=np.int64)
# Faster: for fixed m, group points by c = (y - m*x) mod p_c!
xs = np.array([pt[0] for pt in pts], dtype=np.int64)
ys = np.array([pt[1] for pt in pts], dtype=np.int64)
for m in range(p_c):
    cs = (ys - m * xs) % p_c
    # Count multiplicities of each c
    uniq, mults = np.unique(cs, return_counts=True)
    # A line with 3 distinct points contributes 3*2 = 6 ordered distinct triples (P1,P2,P3)
    # Wait: what about tangent lines (multiplicity 2, where P1=P2 != P3)? Those have 3 ordered triples (P1,P1,P3), (P1,P3,P1), (P3,P1,P1)!
    # Let's count distinct triples (mult == 3 -> 6) and all triples (mult==3 -> 6, mult==2 -> 3, mult==1 -> 1 if flex):
    counts[m] = 6 * np.sum(mults == 3)

diffs = counts - n_c
print(f"  N(m) across all {p_c} slopes:")
print(f"    mean(N(m)) = {np.mean(counts):.2f} (vs n={n_c})")
print(f"    min(N(m))  = {np.min(counts)}, max(N(m)) = {np.max(counts)}")
print(f"    max |N(m) - n| = {np.max(np.abs(diffs))} (vs sqrt(p)={math.sqrt(p_c):.2f}, 2*sqrt(p)={2*math.sqrt(p_c):.2f})")
print(f"    std(N(m) - n)  = {np.std(diffs):.2f}")
# Check whether sum_m (N(m) - n) * e^{2pi i m^2 / p} is small compared to n * G(p)!
ms = np.arange(p_c)
phases = np.exp(2j * np.pi * ((ms * ms) % p_c) / p_c)
exact_sum = np.sum(counts * phases)
gauss_term = n_c * np.sum(phases)
err_term = np.sum(diffs * phases)
print(f"    n * G(p)                 = {gauss_term.real:+.1f}{gauss_term.imag:+.1f}i (|.| = {abs(gauss_term):.1f})")
print(f"    sum (N(m)-n) e^(2pi i m^2/p) = {err_term.real:+.1f}{err_term.imag:+.1f}i (|.| = {abs(err_term):.1f}, ratio to n*sqrt(p) = {abs(err_term)/abs(gauss_term):.5f})")
print(f"    |err_term| / p           = {abs(err_term) / p_c:.3f} (i.e. O(p) = O(n)!)")

print("\n=== 2. CHECKING 1-POINT CHEON EXACT FORMULA (64.9426 -> 64.4715) ===")
# Wait: earlier we found d = 8*q57*q67 (126.82b), e1 = (n-1)/(6*d) = 4*149*631*q108 (126.60b) gave 64.9426 with sqrt(pi*e1) + sqrt(pi*d/2)!
# Let's check exact values for K=2 vs K=190 (or K=201) on that divisor!
d_opt = 8 * q57 * q67 # wait: 6*d_opt = 48 * q57 * q67; (n-1)/(6*d_opt) = 4 * 149 * 631 * q108? Wait: S = 64*3*149*631 = 6 * 32 * 149 * 631.
# So if d = 8 * q57 * q67, then (n-1)/(6*d) = 4 * 149 * 631 * q108!
e1 = 4 * 149 * 631 * q108
assert 6 * d_opt * e1 == n - 1
# Check Stage 1 (K=2 vs K-base) + Stage 2 (K=2 vs K-base vs Kangaroo):
# Wait: in 1-point Cheon with ONE auxiliary point [k^d]G:
# Stage 1: find x mod ((n-1)/d) using [k^d]G and G (two-sided, K=2 -> sqrt(pi*eff1); with free bases from chain for d -> sqrt(K/(2(K-1))*pi*eff1)!)
# Wait: if you compute [k^d]G via SqDH chain, you get K_d free bases [k^{c_i}]G, which twist into Stage 2 (NOT Stage 1? Wait: Stage 1 is mod (n-1)/d, Stage 2 is mod d!).
# Actually in 1-pt Cheon, if you compute [k^d]G:
#   Stage 1 uses ONLY [k^d]G and G to find x_0 = x mod ((n-1)/d) in H_{(n-1)/d} (size (n-1)/(6d) if 6 | (n-1)/d) -> NO extra bases for Stage 1?
#   Stage 2 knows x_0 = x mod ((n-1)/d), so twisting [k^{c_i}]G by g^{-c_i x_0} gives K free bases in the residual d-interval! Wait: does K-base work on a bounded interval?! NO, Stage 2 has order d | (n-1), wait: x_1 in [0, d) is mod d, NOT a subgroup of order d unless gcd(d, (n-1)/d) = 1!
#   HOLD ON! Check gcd(d_opt, 6*e1) = gcd(8*q57*q67, 24*149*631*q108) = 8 != 1!
#   Wait: what if d = q57*q67 (123.82b) or d = 2^6*q57*q67 (129.82b) or d = 3*q57*q67 (125.40b)?
#   Let's check ALL coprime splits of (n-1)/6 = 32 * 149 * 631 * q57 * q67 * q108!
factors_n1_over_6 = [32, 149, 631, q57, q67, q108]
print("  Coprime splits of (n-1)/6 = 32 * 149 * 631 * q57 * q67 * q108:")
for mask in range(1, 1 << 6):
    d1 = 1
    d2 = 1
    for i in range(6):
        if (mask >> i) & 1:
            d1 *= factors_n1_over_6[i]
        else:
            d2 *= factors_n1_over_6[i]
    # Note: to get mu6 in BOTH stages? No, if we work in H_{6*d1} and H_{6*d2}, each is a prime-power subgroup quotiented by mu6 ONLY IF 6 divides the group order!
    # In 1-pt Cheon: d | n-1. Stage 1: solve in subgroup of order (n-1)/d -> eff = (n-1)/(6d) if 6 | (n-1)/d.
    # Stage 2: solve k = g^{x0 + ((n-1)/d)*x1}, x1 in [0, d) -> Cheon's Stage 2 uses BSGS/rho of cost sqrt(d) or sqrt(pi*d/2)!
    # Check sqrt(pi*d1) + sqrt(pi*d2/2) and sqrt(pi*d1/2) + sqrt(pi*d2/2):
    v_k2_k2 = math.sqrt(math.pi * d1) + math.sqrt(math.pi * d2)
    v_k2_ki = math.sqrt(math.pi * d1) + math.sqrt(math.pi * d2 / 2)
    v_ki_ki = math.sqrt(math.pi * d1 / 2) + math.sqrt(math.pi * d2 / 2)
    if min(math.log2(v_k2_k2), math.log2(v_k2_ki)) < 65.5:
        print(f"    d1={math.log2(d1):6.2f}b, d2={math.log2(d2):6.2f}b | K2+K2={math.log2(v_k2_k2):.4f}, K2+Kinf={math.log2(v_k2_ki):.4f}, Kinf+Kinf={math.log2(v_ki_ki):.4f}")

# WAIT A SECOND! Check d_opt = 8*q57*q67 (non-coprime) vs 64.9426 -> 64.4715:
# Notice: 64.9426 - 64.4715 = 0.4711 bits!
# Check sqrt(pi*d1) + 2*sqrt(d2) vs sqrt(pi*d1/2) + 2*sqrt(d2) or with Kangaroo 1.72*sqrt(d2)!
print("\n  Checking Stage1(K-base rho) + Stage2(Kangaroo 1.72*sqrt or 2*sqrt or BSGS) for ALL divisors d of n-1:")
s_divs = [d for d in range(1, S+1) if S % d == 0]
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                if rem % 6 == 0:
                    e1 = rem // 6
                    # Stage 1: sqrt(pi*e1) (K=2) -> sqrt(pi*e1/2) (K-base)
                    # Wait: Stage 2 is bounded interval of length d -> Kangaroo = 1.72*sqrt(d) or 2*sqrt(d) or sqrt(pi*d/2)
                    # Check if ANY combination gives BOTH ~64.9426 (before) AND ~64.4715 (after)!
                    for mult_s2 in [1.0, math.sqrt(2), 1.72, 2.0, math.sqrt(math.pi/2), math.sqrt(math.pi)]:
                        v_before = math.sqrt(math.pi * e1) + mult_s2 * math.sqrt(d)
                        v_after_1 = math.sqrt(math.pi * e1 / 2) + mult_s2 * math.sqrt(d)
                        v_after_both = math.sqrt(math.pi * e1 / 2) + (mult_s2 / math.sqrt(2)) * math.sqrt(d)
                        if abs(math.log2(v_before) - 64.9426) < 0.01:
                            print(f"    HIT before=64.9426: mult_s2={mult_s2:.4f}, before={math.log2(v_before):.4f}, after1={math.log2(v_after_1):.4f}, afterBoth={math.log2(v_after_both):.4f} | d={math.log2(d):.2f}b, e1={math.log2(e1):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                        # Also check if K-base applies to Stage 2 (not Stage 1)!
                        v_before2 = mult_s2 * math.sqrt(e1) + math.sqrt(math.pi * d)
                        v_after2 = mult_s2 * math.sqrt(e1) + math.sqrt(math.pi * d / 2)
                        if abs(math.log2(v_before2) - 64.9426) < 0.01 and abs(math.log2(v_after2) - 64.4715) < 0.02:
                            print(f"    DOUBLE HIT (S2 K-base!): mult_s1={mult_s2:.4f}, before={math.log2(v_before2):.4f}, after={math.log2(v_after2):.4f} | d={math.log2(d):.2f}b, e1={math.log2(e1):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                # Check also: what if d is a divisor of (n-1)/6 directly, Stage 1 is K=2 rho on d, Stage 2 is on r2 = (n-1)/(6d)?
                if (n - 1) % (6 * d) == 0:
                    r2 = (n - 1) // (6 * d)
                    for mult_s2 in [1.0, math.sqrt(2), 1.72, 2.0, math.sqrt(math.pi/2), math.sqrt(math.pi)]:
                        v_before = math.sqrt(math.pi * d) + mult_s2 * math.sqrt(r2)
                        v_after_1 = math.sqrt(math.pi * d / 2) + mult_s2 * math.sqrt(r2)
                        v_after_both = math.sqrt(math.pi * d / 2) + (mult_s2 / math.sqrt(2)) * math.sqrt(r2)
                        if abs(math.log2(v_before) - 64.9426) < 0.01:
                            print(f"    HIT(6d) before=64.9426: mult_s2={mult_s2:.4f}, before={math.log2(v_before):.4f}, after1={math.log2(v_after_1):.4f}, afterBoth={math.log2(v_after_both):.4f} | d={math.log2(d):.2f}b, r2={math.log2(r2):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")

print("\n=== 3. CHECKING OPTIMAL ADDITION CHAIN FOR n-2 (337 SqDH) & (Q-1)/2 (331 SqDH) ===")
# n - 2 has 127 leading 1s!
# Compute cost of 2^127 - 1 using shortest addition chain for 127:
# 1, 2, 3, 6, 7, 14, 15, 30, 31, 62, 63, 126, 127 -> wait: 127 = 2^7 - 1
# Chain for 127: 1->2(1)->3(1+2)->6(3*2)->12(6*2)->15(12+3)->30->60->63(60+3)->126->127(126+1)?
# Even shorter: 1, 2, 3, 6, 12, 15, 30, 60, 63, 126, 127 -> length 10! (6 doublings, 4 additions? No: 2=1+1, 3=2+1, 6=3+3, 12=6+6, 15=12+3, 30=15+15, 60=30+30, 63=60+3, 126=63+63, 127=126+1 -> 10 mults!)
# Actually for x^{2^k - 1}:
# x1 = x (1)
# x2 = x1^2 * x1 (1 S, 1 M) -> 3
# x3 = x2^2 * x1 -> 7
# Better: x2 = x^{2^2-1} (1S+1M), x4 = x2^{2^2}*x2 (2S+1M), x8 (4S+1M), x16 (8S+1M), x32 (16S+1M), x64 (32S+1M), x63 = ...
# Wait: 127 = 64 + 32 + 16 + 8 + 4 + 2 + 1 -> 63+64 = 127:
# x1(1), x2(3=1+2: 1S+1M), x3(7=3*2+1: 1S+1M), x6(63=7*8+7: 3S+1M), x12(12->4095: 6S+1M), ...
# Standard chain for 127 bits of 1s: 126 squarings + 9 multiplications (chain for 127 has length 9: 1,2,3,6,12,15,30,60,63,126,127 has 10 steps; 1,2,3,6,7,14,21,42,63,126,127 has 10; minimum addition chain for 127 is length 10? Wait: l(127) = 10 -> 10 mults!).
# Let's check exact sliding-window SqDH cost for n-2 (with 127 leading 1s) and (Q-1)/2!
def fast_chain_sqdh(exp, w=4):
    """Count SqDH for exponent with leading block of 1s + w-bit sliding window on tail."""
    b = bin(exp)[2:]
    L1 = len(b) - len(b.lstrip('1'))
    tail = b[L1:]
    # For 2^{L1}-1 with L1=127: 126 squarings + 10 mults (each mult = 2 SqDH -> 20, or with cached squares ~1.5 -> 15)
    # Wait: for x^{2^a - 1} * x^{2^b - 1} -> x^{2^{a+b}-1}: you square x^{2^a-1} b times (b S), then multiply by x^{2^b-1} (1 M = 2 SqDH)!
    # Notice: 127 = 1->2->3->6->12->15->30->60->63->126->127 takes 10 steps:
    #   2=1+1 (1S+1M), 3=2+1 (1S+1M), 6=3+3 (3S+1M), 12=6+6 (6S+1M), 15=12+3 (3S+1M),
    #   30=15+15 (15S+1M), 60=30+30 (30S+1M), 63=60+3 (3S+1M), 126=63+63 (63S+1M), 127=126+1 (1S+1M)
    # Total S = 1+1+3+6+3+15+30+3+63+1 = 126 S, Total M = 10 M!
    # Wait: can we also reuse small odd powers (3, 7, 15 = 2^4-1) for the tail's window table? YES!
    # Let's count 4-bit sliding window on the tail:
    # Precomp odd powers 3,5,7,9,11,13,15 (only need 5,9,11,13 since 1,3,7,15 can be formed or standard 7 mults):
    # Let's count non-zero windows in tail:
    i = 0
    n_wins = 0
    while i < len(tail):
        if tail[i] == '0':
            i += 1
        else:
            end = min(i + w, len(tail))
            while tail[end - 1] == '0':
                end -= 1
            n_wins += 1
            i = end
    # Total squarings = len(b) - 1
    total_S = len(b) - 1
    # Multiplications: 10 (for 127 ones) + (2^(w-1) - 1) (window table) + n_wins
    precomp_M = (1 << (w - 1)) - 1
    total_M = 10 + precomp_M + n_wins
    return total_S, total_M, total_S + 2 * total_M, n_wins

Q = (n - 1) >> 6
for name, exp in [("n - 2", n - 2), ("(Q-1)/2", (Q - 1) // 2), ("Q", Q)]:
    for w in [3, 4, 5]:
        tS, tM, tot, nw = fast_chain_sqdh(exp, w)
        print(f"  {name:8s} (w={w}): {tS} S + {tM} M (wins={nw}) = {tot} SqDH (at M=2S) or ~{tS + tM} (if M=1S cached)")
