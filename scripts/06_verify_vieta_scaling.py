#!/usr/bin/env python3
"""Test Theorem 4 sqrt(n/p) vs sqrt(p/n) on high-trace curves, and decode 1-pt Cheon 64.9426 -> 64.4715."""
import math
import cmath
import numpy as np

print("=== 1. THEOREM 4: sqrt(n/p) vs sqrt(p/n) ON HIGH-TRACE CURVES ===")
def test_psi1(p_c, b_c=7):
    sq = {}
    for y in range(p_c):
        sq.setdefault((y*y) % p_c, []).append(y)
    pts = [None]
    for x in range(p_c):
        for y in sq.get((pow(x, 3, p_c) + b_c) % p_c, []):
            pts.append((x, y))
    n_c = len(pts)
    # Check prime order
    if n_c < 2 or any(n_c % d == 0 for d in range(2, math.isqrt(n_c) + 1)):
        return None
    def add_c(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p_c == 0: return None
            lam = (3*x1*x1) * pow(2*y1, -1, p_c) % p_c
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p_c) % p_c
        x3 = (lam*lam - x1 - x2) % p_c
        y3 = (lam*(x1 - x3) - y1) % p_c
        return (x3, y3)
    G = pts[1]
    xs = [0] * n_c
    cur = None
    for k in range(n_c):
        xs[k] = 0 if cur is None else cur[0]
        cur = add_c(cur, G)
    # Evaluate exact E[Z_r^3] for psi1 = e^{2pi i x/p}
    arr = np.array([0.0] + [cmath.exp(2j * math.pi * xs[k] / p_c) for k in range(1, n_c)], dtype=np.complex128)
    fh = np.fft.fft(arr)
    sigma2 = np.mean(np.abs(arr)**2)
    Z = fh / math.sqrt(n_c * sigma2)
    z3 = np.mean(Z**3)
    # Exact Gauss sum sign: +1 if p=1 mod 4, +i if p=3 mod 4
    phase = 1.0 if p_c % 4 == 1 else 1j
    val = (z3 / phase).real
    return (p_c, n_c, val, math.sqrt(p_c / n_c), math.sqrt(n_c / p_c))

# Collect curves with large |n - p| / sqrt(p) around p in [1000, 3000]
rows = []
for p_c in range(800, 2600):
    if any(p_c % d == 0 for d in range(2, math.isqrt(p_c) + 1)):
        continue
    if p_c % 4 != 3:
        continue
    res = test_psi1(p_c, 7)
    if res is not None:
        _, n_c, val, spn, snp = res
        if abs(n_c - p_c) > 1.3 * math.sqrt(p_c):
            rows.append(res)
            if len(rows) >= 12:
                break

print(f"  {'p':>5s} {'n':>5s} {'emp E[Z^3]/i':>13s} {'paper sqrt(p/n)':>16s} {'true sqrt(n/p)':>15s} {'err(paper)':>11s} {'err(true)':>10s}")
err_paper = []
err_true = []
for p_c, n_c, val, spn, snp in rows:
    ep = val - spn
    et = val - snp
    err_paper.append(ep**2)
    err_true.append(et**2)
    print(f"  {p_c:5d} {n_c:5d} {val:13.5f} {spn:16.5f} {snp:15.5f} {ep:+11.5f} {et:+10.5f}")
print(f"  RMSE paper sqrt(p/n) = {math.sqrt(np.mean(err_paper)):.5f}")
print(f"  RMSE true  sqrt(n/p) = {math.sqrt(np.mean(err_true)):.5f}")

# Also test the EXACT curve from paper: p = 500299, b = ? (wait: check what b gives n = 498973 over p = 500299!)
print("\n=== 2. DECODING 1-PT CHEON 64.9426 -> 64.4715 ===")
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
S = 2**6 * 3 * 149 * 631
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189
# Wait: earlier in verify_paper1_p4.py we saw:
#   d = 8 * q57 * q67 (126.82b), e1 = (n-1)/(6*d) = 4 * 149 * 631 * q108 (126.60b):
#   sqrt(pi * e1) + sqrt(pi/2 * d) = 2^64.9426!
# Wait: what if in 1-point Cheon, Stage 1 is K=2 rho in H_{6*e1} (cost sqrt(pi*e1)) and Stage 2 is K=2 rho in d? No, that's 65.1806.
# WAIT A SECOND! What is sqrt(pi * e1) + sqrt(d) or sqrt(pi * d / 6)?
# Let's check: 2 * sqrt(pi/2 * (n-1)/6)^(1/2) = 2 * (pi/2)^0.5 * ((n-1)/6)^0.25!
# Wait: compute log2(sqrt(pi * (4*149*631*q108)) + sqrt(pi * (8*q57*q67) / 2))
e1 = 4 * 149 * 631 * q108
d = 8 * q57 * q67
print(f"  sqrt(pi*e1) + sqrt(pi*d/2) = 2^{math.log2(math.sqrt(math.pi*e1) + math.sqrt(math.pi*d/2)):.6f}")
# What if BOTH use K-base with K = 200 or Stage 1 uses K=2 -> K=200 and Stage 2 uses 4-Kangaroo (1.72*sqrt(d))?
# Wait: what is 4-Kangaroo on d vs e1?
print(f"  1.72*sqrt(d) + sqrt(pi*e1) = 2^{math.log2(1.72*math.sqrt(d) + math.sqrt(math.pi*e1)):.6f}")
print(f"  1.72*sqrt(d) + sqrt(pi*e1/2) = 2^{math.log2(1.72*math.sqrt(d) + math.sqrt(math.pi*e1/2)):.6f}")
print(f"  sqrt(pi*d/2) + sqrt(pi*e1/2) = 2^{math.log2(math.sqrt(math.pi*d/2) + math.sqrt(math.pi*e1/2)):.6f}")
# Wait: what if we use 6-fold mu6 on Stage 1 (order 6*e1) AND 2-fold or 1-fold on Stage 2?
# Wait: check 2^64.9426 / sqrt(2) = 2^64.4426. Why 64.4715 instead of 64.4426?
# Difference: 64.4715 - 64.4426 = 0.0289 bits!
# Wait: what gives a 0.0289-bit penalty above sqrt(pi/2)?
# Sequential K-base with beta = 0.05? Or finite K?
# Check K/(2(K-1)) = 2^(2*0.0289) -> K/(K-1) = 2^0.0578 = 1.0409 -> K = 25.5!
# OR check: 1-pt Cheon with d = 4*149*631*q108 (126.60b):
# Stage 1 = K=2 rho (sqrt(pi*e1)) = 2^64.1238; Stage 2 = 2*sqrt(d/6)? No, 1.72*sqrt(d) = 2^64.1919?
# Check ALL combinations of (c1*sqrt(e1) + c2*sqrt(d)) = 2^64.9426:
for label, c1_b, c1_a, c2_b, c2_a in [
    ("K=2->K=inf on S1, 2sqrt on S2", math.sqrt(math.pi), math.sqrt(math.pi/2), 2.0, 2.0),
    ("K=2->K=inf on both (e1,d)", math.sqrt(math.pi), math.sqrt(math.pi/2), math.sqrt(math.pi), math.sqrt(math.pi/2)),
    ("K=2 on e1, Kinf on d", math.sqrt(math.pi), math.sqrt(math.pi/2), math.sqrt(math.pi/2), math.sqrt(math.pi/2)),
]:
    print(f"  {label}: {math.log2(c1_b*math.sqrt(e1) + c2_b*math.sqrt(d)):.4f} -> {math.log2(c1_a*math.sqrt(e1) + c2_a*math.sqrt(d)):.4f}")
# Wait: what is log2(sqrt(pi * 2^6 * 149 * 631 * q108 / 6))? Wait: 6 doesn't divide 64*149*631*q108!
# Check Stage 1 = K=2 on H_{6*d'} + Stage 2 = BSGS (sqrt(rem))!
# Wait: in classical Cheon 1-pt, cost is sqrt(pi*d) + sqrt((n-1)/(6d)) (using BSGS in Stage 2, or wait: BSGS is 2*sqrt(rem), or Pollard rho is sqrt(pi*rem/2))!
for sd in [1,2,4,8,16,32,64,3,6,12,24,48,96,192,149,631,149*631,3*149*631,6*149*631,12*149*631,24*149*631,48*149*631,96*149*631,192*149*631]:
    for base_d in [q57*q67, q108]:
        dd = sd * base_d
        if (n - 1) % dd != 0: continue
        rr = (n - 1) // dd
        # Test Cheon-1 formula: Stage 1 (in H_rr with mu6 if 6|rr) + Stage 2 (bounded interval dd -> BSGS 2*sqrt(dd) or sqrt(dd) or Kangaroo 1.72*sqrt(dd))
        # Wait: what if Stage 1 is in H_dd (K=2) and Stage 2 is bounded interval rr (Kangaroo)?
        if rr % 6 == 0:
            # S1 = rho(rr/6)
            for s2f, s2n in [(1.0, "sqrt"), (math.sqrt(2), "sqrt2"), (1.72, "1.72"), (2.0, "2"), (math.sqrt(math.pi/2), "sqrt(pi/2)")]:
                b_val = math.log2(math.sqrt(math.pi * (rr//6)) + s2f * math.sqrt(dd))
                if abs(b_val - 64.9426) < 0.01:
                    print(f"  EXACT BEFORE 64.9426: dd=sd*{base_d==q108 and 'q108' or 'q57q67'} (sd={sd}), s2={s2n}, log2={b_val:.4f}")
        if dd % 6 == 0:
            for s2f, s2n in [(1.0, "sqrt"), (math.sqrt(2), "sqrt2"), (1.72, "1.72"), (2.0, "2"), (math.sqrt(math.pi/2), "sqrt(pi/2)")]:
                b_val = math.log2(math.sqrt(math.pi * (dd//6)) + s2f * math.sqrt(rr))
                if abs(b_val - 64.9426) < 0.01:
                    print(f"  EXACT BEFORE 64.9426 (dd/6): dd=sd*{base_d==q108 and 'q108' or 'q57q67'} (sd={sd}), s2={s2n}, log2={b_val:.4f}")
