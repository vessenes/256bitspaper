#!/usr/bin/env python3
"""Check N(m) distribution for m != 0 (Theorem 4), 1-pt Cheon, and Table 5 Pade degree on (349,313)."""
import math
import numpy as np

print("=== 1. THEOREM 4: EXACT N(m) DISTRIBUTION FOR m != 0 ===")
for p_c in [1019, 3271]:
    sq = {}
    for y in range(p_c):
        sq.setdefault((y*y) % p_c, []).append(y)
    pts = []
    for x in range(p_c):
        for y in sq.get((pow(x, 3, p_c) + 7) % p_c, []):
            pts.append((x, y))
    n_c = len(pts) + 1
    xs = np.array([pt[0] for pt in pts], dtype=np.int64)
    ys = np.array([pt[1] for pt in pts], dtype=np.int64)
    counts_dist = np.zeros(p_c, dtype=np.int64)
    counts_all = np.zeros(p_c, dtype=np.int64)
    for m in range(p_c):
        cs = (ys - m * xs) % p_c
        uniq, mults = np.unique(cs, return_counts=True)
        # Distinct triples: mult==3 -> 6
        counts_dist[m] = 6 * np.sum(mults == 3)
        # All triples (including tangent P1=P2 != P3 -> mult==2? Wait: on a tangent line, P1+P1+P3=O has 2 distinct points!
        # So mult==2 actually means tangent line with P1=P2 != P3, contributing 3 ordered triples (P1,P1,P3), (P1,P3,P1), (P3,P1,P1)!
        # Wait: could a line with mult==2 have 2 rational points and 1 non-rational point? NO! By Vieta, x1+x2+x3 = m^2 in F_p, so if 2 roots are in F_p, the 3rd MUST be in F_p!
        # Thus mult==2 happens ONLY when 2 of the 3 roots coincide (tangent line) -> 3 ordered triples!
        # And mult==1 could be 1 rational + 2 conjugate quadratic roots (0 triples) OR triple flex point (1 triple).
        counts_all[m] = 6 * np.sum(mults == 3) + 3 * np.sum(mults == 2)
    nz = counts_all[1:]
    nz_dist = counts_dist[1:]
    print(f"  p={p_c}, n={n_c}:")
    print(f"    m=0:   all={counts_all[0]}, dist={counts_dist[0]}")
    print(f"    m!=0 (all triples):  min={np.min(nz)}, max={np.max(nz)}, unique values={np.unique(nz)[:10]} (total uniq={len(np.unique(nz))})")
    print(f"    m!=0 (dist triples): min={np.min(nz_dist)}, max={np.max(nz_dist)}, unique values={np.unique(nz_dist)[:10]} (total uniq={len(np.unique(nz_dist))})")
    print(f"    m!=0 max|all - n| = {np.max(np.abs(nz - n_c))}, std(all - n) = {np.std(nz - n_c):.2f}")

print("\n=== 2. CHECKING 1-POINT CHEON (64.9426 -> 64.4715) ===")
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
S = 2**6 * 3 * 149 * 631
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189
# Wait: look at d = 8 * q57 * q67 and e1 = 4 * 149 * 631 * q108 -> earlier:
# sqrt(pi * e1) + sqrt(pi * d / 2) = 2^64.9426!
# Wait: what if Stage 1 is K-base rho on e1 (with K ~ 195) AND Stage 2 is bounded interval Kangaroo (1.72 * sqrt(d)) or BSGS?!
# Wait: earlier we got:
#   sqrt(pi * (4*149*631*q108)) + sqrt(pi/2 * (8*q57*q67)) = 2^64.9426!
#   Wait: check sqrt(pi * d1) + 2 * sqrt(d2) vs BSGS 2*sqrt(d2) vs Kangaroo 1.72*sqrt(d2) for d1 = 4*149*631*q108 (126.60b), d2 = 8*q57*q67 (126.82b)!
#   Wait: what if 1-point Cheon uses Stage 1 = K=2 rho on d1 (or d2), Stage 2 = Kangaroo (1.72*sqrt(L)) or Pollard rho (sqrt(pi*L))?
# Let's check ALL divisors d | (n-1) with (n-1)/d = rem, where Stage 1 is in H_rem (mu6 if 6|rem) and Stage 2 is in [0, d) (Kangaroo = 2*sqrt(d) or 1.72*sqrt(d) or BSGS = 2*sqrt(d) or rho = sqrt(pi*d)):
# Wait: what if Stage 2 uses 4-Kangaroo (1.72*sqrt(d)) AND Stage 1 uses K=2 -> K-base?
# Wait: what is 2^64.9426 / 2^64.4715 = 2^0.4711 = 1.3862!
# Notice: if total = A + B, and A drops by sqrt(2) = 1.4142 while B stays fixed:
# (A + B) / (A/sqrt(2) + B) = 1.3862 -> impossible if A ~ B! (If A = B, ratio is 2 / (1/sqrt(2)+1) = 1.1716, only 0.228 bits!)
# To get a 0.4711-bit drop (1.3862x), EITHER:
#   (i) BOTH terms drop by ~sqrt(2) (e.g. K=2 on both -> K~16 on both, OR K=2 -> K=190 on a dominant term!), OR
#   (ii) ONE term is ~94% of the total and drops by sqrt(2)!!
# Let's check (ii)!! When is one term ~94% of the total?!
# Check d = q57 * q67 (123.82b), rem/6 = 32*149*631*q108 (129.60b)!!
d_a = q57 * q67
rem_a = (n - 1) // (6 * d_a)
print(f"  Check d = q57*q67 (123.82b), rem/6 = 32*149*631*q108 (129.60b):")
print(f"    Stage1 K=2 sqrt(pi*rem/6) = 2^{math.log2(math.sqrt(math.pi*rem_a)):.4f}")
print(f"    Stage2 2*sqrt(d)          = 2^{math.log2(2*math.sqrt(d_a)):.4f}")
print(f"    Stage2 1.72*sqrt(d)       = 2^{math.log2(1.72*math.sqrt(d_a)):.4f}")
print(f"    Stage2 sqrt(pi*d)         = 2^{math.log2(math.sqrt(math.pi*d_a)):.4f}")
for name, s2 in [("sqrt(d)", math.sqrt(d_a)), ("sqrt(2d)", math.sqrt(2*d_a)), ("1.72*sqrt(d)", 1.72*math.sqrt(d_a)), ("sqrt(pi*d)", math.sqrt(math.pi*d_a)), ("2*sqrt(d)", 2*math.sqrt(d_a))]:
    tot_before = math.sqrt(math.pi * rem_a) + s2
    tot_after = math.sqrt(math.pi * rem_a / 2) + s2
    print(f"    S1(rem/6)+{name:12s}: before=2^{math.log2(tot_before):.4f}, after(K->inf on S1)=2^{math.log2(tot_after):.4f}, diff={math.log2(tot_before)-math.log2(tot_after):.4f}")

# Check ALL divisors d | (n-1) where Stage 1 dominates and drops by ~0.4711 bits!
s_divs = [d for d in range(1, S+1) if S % d == 0]
print("\n  Searching ALL divisors for exact match to (64.9426 -> 64.4715):")
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                if rem % 6 == 0:
                    e1 = rem // 6
                    for s2_name, s2 in [("sqrt(d)", math.sqrt(d)), ("1.72sqrt(d)", 1.72*math.sqrt(d)), ("2sqrt(d)", 2*math.sqrt(d)), ("sqrt(pi*d/2)", math.sqrt(math.pi*d/2)), ("sqrt(pi*d)", math.sqrt(math.pi*d))]:
                        b0 = math.sqrt(math.pi * e1) + s2
                        a0 = math.sqrt(math.pi * e1 / 2) + s2
                        if abs(math.log2(b0) - 64.9426) < 0.05 and abs(math.log2(a0) - 64.4715) < 0.05:
                            print(f"    DOUBLE MATCH (S1=e1): {s2_name}: {math.log2(b0):.4f} -> {math.log2(a0):.4f} | d={math.log2(d):.2f}b, e1={math.log2(e1):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                        # Or what if S2 drops (not S1):
                        b1 = math.sqrt(math.pi * d) + s2 # ignore
                if d % 6 == 0:
                    e1 = d // 6
                    for s2_name, s2 in [("sqrt(rem)", math.sqrt(rem)), ("1.72sqrt(rem)", 1.72*math.sqrt(rem)), ("2sqrt(rem)", 2*math.sqrt(rem)), ("sqrt(pi*rem/2)", math.sqrt(math.pi*rem/2)), ("sqrt(pi*rem)", math.sqrt(math.pi*rem))]:
                        b0 = math.sqrt(math.pi * e1) + s2
                        a0 = math.sqrt(math.pi * e1 / 2) + s2
                        if abs(math.log2(b0) - 64.9426) < 0.05 and abs(math.log2(a0) - 64.4715) < 0.05:
                            print(f"    DOUBLE MATCH (S1=d/6): {s2_name}: {math.log2(b0):.4f} -> {math.log2(a0):.4f} | d={math.log2(d):.2f}b, rem={math.log2(rem):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")

print("\n=== 3. TABLE 5 EXACT PADE RATIONAL DEGREE ON (349, 313) ===")
p5, n5 = 349, 313
sq5 = {}
for y in range(p5): sq5.setdefault((y*y)%p5, []).append(y)
pts5 = [(x, y) for x in range(p5) for y in sq5.get((pow(x,3,p5)+7)%p5, [])]
G5 = pts5[0]
def add5(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p5 == 0: return None
        lam = (3*x1*x1) * pow(2*y1, -1, p5) % p5
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p5) % p5
    x3 = (lam*lam - x1 - x2) % p5
    y3 = (lam*(x1 - x3) - y1) % p5
    return (x3, y3)
kG = [None] * n5
cur = None
for k in range(n5):
    kG[k] = cur
    cur = add5(cur, G5)

# Reduced map S~(u) where u = x^3 mod p5 and S(x) = x^2 * S~(x^3), so S~(u) = y_sqdh / x^2 mod p5!
# There are m = (n5-1)/6 = 52 distinct values of u = x^3!
u_map = {}
for k in range(1, (n5-1)//2 + 1):
    x = kG[k][0]
    u = pow(x, 3, p5)
    y_s = kG[(k*k) % n5][0]
    val = (y_s * pow(x*x, -1, p5)) % p5
    if u in u_map:
        assert u_map[u] == val, "Beta-equivariance failed!"
    else:
        u_map[u] = val
assert len(u_map) == 52
us = list(u_map.keys())
vs = [u_map[u] for u in us]
# Check minimal rational function A(u)/B(u) = v_i with deg A <= D, deg B <= D:
# Linear system A(u_i) - v_i * B(u_i) = 0 has 52 equations in 2D + 2 unknowns.
# Check rank over F_p5 for D = 25 (52 unknowns -> nontrivial kernel?) and D = 26!
def rank_mod_p(mat, mod):
    A = [row[:] for row in mat]
    rows = len(A); cols = len(A[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] % mod != 0:
                piv = i; break
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, mod)
        A[r] = [(x * inv) % mod for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [(A[i][j] - fac * A[r][j]) % mod for j in range(cols)]
        r += 1
    return r

for D_deg in [24, 25, 26]:
    mat = []
    for u, v in zip(us, vs):
        row = [pow(u, j, p5) for j in range(D_deg + 1)] + [(-v * pow(u, j, p5)) % p5 for j in range(D_deg + 1)]
        mat.append(row)
    rk = rank_mod_p(mat, p5)
    nullity = 2*(D_deg + 1) - rk
    print(f"  Reduced Pade deg D={D_deg}: 52 eqs, {2*(D_deg+1)} vars, rank={rk}, nullity={nullity} (exists iff nullity > 0)")
