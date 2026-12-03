#!/usr/bin/env python3
"""Deep verification of subtle claims, edge cases, and proof steps in paper1.pdf."""
import math
import cmath

p = 2**256 - 2**32 - 977
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
S = 2**6 * 3 * 149 * 631
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189

print("=== A. 1-POINT & 2-POINT CHEON EXACT FLOOR & SLIDING-WINDOW CHAIN ===")
# Check 1-pt Cheon: paper says 201 SqDH calls, K=2 -> 2^64.9426, Free K-base -> 2^64.4715 (Table 1 says 2^64.47)
# Wait: what is the exponent d in 1-pt Cheon?
# In 1-pt Cheon, we compute [k^d]G where d | (n-1).
# Stage 1: find x mod ((n-1)/d) in subgroup of order (n-1)/d (eff size (n-1)/(6d) if 6 | (n-1)/d)
# Stage 2: find x_1 in [0, d) -> bounded interval! Kangaroo takes ~2*sqrt(d) or BSGS sqrt(d) or rho sqrt(pi*d)?
# Wait: check divisors d of n-1 near 2^128!
s_divs = [d for d in range(1, S+1) if S % d == 0]
candidates = []
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                # Try both rho formulas:
                # Model 1: Stage 1 (subgroup rem/6) + Stage 2 (subgroup d, rho = sqrt(pi*d))
                if rem % 6 == 0:
                    s1 = math.sqrt(math.pi * (rem // 6))
                    s2 = math.sqrt(math.pi * d)
                    tot_rho = s1 + s2
                    tot_kang = s1 + 2 * math.sqrt(d)
                    tot_bsgs = s1 + math.sqrt(d)
                    tot_max = max(s1, s2)
                    for name, v in [("rho+rho", tot_rho), ("rho+2sqrt", tot_kang), ("rho+sqrt", tot_bsgs), ("max", tot_max)]:
                        if abs(math.log2(v) - 64.9426) < 0.02 or abs(math.log2(v) - 64.4715) < 0.02:
                            candidates.append((name, math.log2(v), sd, a>1, b>1, c>1, math.log2(d), math.log2(rem)))
                if d % 6 == 0:
                    s1 = math.sqrt(math.pi * rem)
                    s2 = math.sqrt(math.pi * (d // 6))
                    for name, v in [("d/6 rho+rho", s1+s2), ("d/6 rho+2sqrt", s2 + 2*math.sqrt(rem)), ("d/6 rho+sqrt", s2 + math.sqrt(rem)), ("d/6 max", max(s1, s2))]:
                        if abs(math.log2(v) - 64.9426) < 0.02 or abs(math.log2(v) - 64.4715) < 0.02:
                            candidates.append((name, math.log2(v), sd, a>1, b>1, c>1, math.log2(d), math.log2(rem)))
print("  Matching 1-pt Cheon formulas near 64.9426 or 64.4715:")
for row in sorted(set(candidates)):
    print("   ", row)

# Also check if sqrt(pi * d / 6) + sqrt(pi * rem / 6) (double mu6??)
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                v = math.sqrt(math.pi * d / 6) + math.sqrt(math.pi * rem / 6)
                if abs(math.log2(v) - 64.9426) < 0.02:
                    print(f"  Double-mu6 match: log2={math.log2(v):.4f}, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                # Check single stage dominance:
                v2 = math.sqrt(math.pi * d)
                if abs(math.log2(v2) - 64.9426) < 0.01:
                    print(f"  Single sqrt(pi*d) match: log2={math.log2(v2):.4f}, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}, log2(d)={math.log2(d):.4f}, log2(rem)={math.log2(rem):.4f}")
                # Check Cheon's 1-pt formula: Stage 1 is rho in H_{(n-1)/d} (size (n-1)/(6d)), Stage 2 is Kangaroo (1.72*sqrt(d))!
                if rem % 6 == 0:
                    v3 = math.sqrt(math.pi * (rem // 6)) + 1.72 * math.sqrt(d)
                    if abs(math.log2(v3) - 64.9426) < 0.02:
                        print(f"  rho(rem/6)+1.72*sqrt(d) match: log2={math.log2(v3):.4f}, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                if d % 6 == 0:
                    v4 = math.sqrt(math.pi * (d // 6)) + 1.72 * math.sqrt(rem)
                    if abs(math.log2(v4) - 64.9426) < 0.02:
                        print(f"  rho(d/6)+1.72*sqrt(rem) match: log2={math.log2(v4):.4f}, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")

# Simulate 4-bit sliding-window SqDH chain on q108, q67, S*q57*q67, and optimal 1-pt d
def sliding_window_sqdh(exp, w=4):
    """Simulate w-bit sliding window exponentiation using SqDH (S=1, M=2)."""
    bits = bin(exp)[2:]
    L = len(bits)
    # Precompute odd powers 1, 3, ..., 2^w - 1 (plus 2)
    sqdh = 0
    powers = {0, 1}
    # k^2: 1 S
    sqdh += 1
    powers.add(2)
    max_odd = (1 << w) - 1
    # k^3 = k * k^2, k^5 = k^3 * k^2, ...
    # Note: with polarization ab = 1/4[(a+b)^2 - (a-b)^2], M = 2 SqDH (or 1 if cached)
    # Wait: let's track BOTH M=2 and M=1(cached)!
    for odd in range(3, max_odd + 1, 2):
        sqdh += 2
        powers.add(odd)
    # Walk bits left to right
    i = 0
    cur = 0
    # First window
    while i < L:
        if bits[i] == '0':
            if cur > 0:
                cur *= 2
                sqdh += 1
                powers.add(cur)
            i += 1
        else:
            # Take longest odd window of length <= w
            end = min(i + w, L)
            while bits[end - 1] == '0':
                end -= 1
            win_len = end - i
            win_val = int(bits[i:end], 2)
            if cur == 0:
                cur = win_val
            else:
                for _ in range(win_len):
                    cur *= 2
                    sqdh += 1
                    powers.add(cur)
                cur += win_val
                sqdh += 2
                powers.add(cur)
            i = end
    return sqdh, len(powers), powers

print("\n--- Sliding-Window SqDH Chain Counts ---")
for name, val in [
    ("q108", q108),
    ("q67", q67),
    ("S*q57*q67", S*q57*q67),
    ("S*q57*q108", S*q57*q108),
    ("q57*q67", q57*q67),
    ("S*q108", S*q108),
    ("2^6*149*q108", 64*149*q108),
    ("6*q57*q67", 6*q57*q67),
    ("S*q67*q108", S*q67*q108),
]:
    c4, p4, _ = sliding_window_sqdh(val, 4)
    c1, p1, _ = sliding_window_sqdh(val, 1) # binary
    print(f"  {name:14s} ({val.bit_length():3d}b): 4-bit SW = {c4:3d} SqDH, {p4:3d} distinct powers | binary = {c1:3d} SqDH, {p1:3d} powers")

# Also check if we include BOTH chains of 2-pt PH Cheon:
# Chain 1 computes [k^{q108}]G, Chain 2 computes [k^{S*q57*q67}]G
# Wait: what is c4(q108) + c4(S*q57*q67)?
c_a, p_a, set_a = sliding_window_sqdh(q108, 4)
c_b, p_b, set_b = sliding_window_sqdh(S*q57*q67, 4)
print(f"  Sum 4-bit SW(q108) + 4-bit SW(S*q57*q67) = {c_a} + {c_b} = {c_a + c_b} SqDH (paper: 389!)")
# Wait: what about computing with cached-square M (a^2, b^2 cached -> M=1 if both squares cached, or 1.5)?
# Check how many distinct bases mod q108 from set_a vs set_a | set_b:
mod_q108_a = {c % q108 for c in set_a}
mod_q108_ab = {c % q108 for c in (set_a | set_b)}
print(f"  Distinct bases mod q108 from q108-chain: {len(mod_q108_a)}, from BOTH chains: {len(mod_q108_ab)}")

# Check binary square-and-multiply vs 4-bit SW with M=1 or M=2:
def binary_sqdh(exp):
    bits = bin(exp)[2:]
    sqdh = 0
    powers = {0, 1}
    cur = 1
    for b in bits[1:]:
        cur *= 2
        sqdh += 1
        powers.add(cur)
        if b == '1':
            cur += 1
            sqdh += 2 # mul by k
            powers.add(cur)
    return sqdh, len(powers)

print("  Binary (M=2): q108 ->", binary_sqdh(q108), "S*q57*q67 ->", binary_sqdh(S*q57*q67))

# ============================================================
# B. Check Table 2 & Table 3 internal arithmetic
# ============================================================
print("\n=== B. TABLE 2 & TABLE 3 INTERNAL ARITHMETIC ===")
# Table 2:
for name, q_val, steps, claimed_ratio in [
    ("6*q57 CPU", q57, 883.36e6, 1.521),
    ("6*q57 GPU", q57, 567.28e6, 0.977),
    ("6*q67 GPU+CPU", q67, 47.24e9, 2.016),
]:
    th = math.sqrt(math.pi * q_val)
    print(f"  Table 2 {name}: steps/sqrt(pi*q) = {steps/th:.3f} (paper: {claimed_ratio})")

# Table 3 sums:
t3_sqdh = [475, 340, 347, 349, 340, 340, 377, 433, 0]
t3_g    = [20, 1, 1, 2, 1, 1, 6, 14, 0]
t3_ops  = [63534080, 35332430, 16487822, 16712448, 1761280, 9608960, 147762944, 235515392, 4231680]
t3_time = [20.03, 10.99, 5.04, 5.31, 0.57, 3.00, 45.82, 73.39, 1.19]
print(f"  Table 3 sum(g) = {sum(t3_g)} (paper: 46)")
print(f"  Table 3 sum(Stage SqDH) = {sum(t3_sqdh)} (paper: 3,001)")
print(f"  Table 3 total SqDH = 337 + 2613 + {sum(t3_sqdh)} = {337 + 2613 + sum(t3_sqdh)} (paper: 5,951)")
print(f"  Table 3 sum(Baby Ops) = {sum(t3_ops):,} (paper: 530,947,036), log2={math.log2(sum(t3_ops)):.3f} (paper: 28.984)")
print(f"  Table 3 sum(Time) = {sum(t3_time):.2f} s (paper: 165.62 s; overhead = {165.62 - sum(t3_time):.2f} s)")

# Check Stage 8..0 baby ops vs giant steps!
# Notice: for stage s with order Ms and giant steps g_s:
# Baby steps = ceil(Ms / (2 * g_s))? (Since x-only Jacobi BSGS matches +/- P simultaneously!)
t3_Ms = [33530554423, 149*4943, 16*569887, 41*6985409, 7530239, 13*11636699, 2592784379, 17149149799, 14868929]
t3_r2 = [1, 149, 16, 1, 1, 1, 1, 1, 1]
print("\n  Table 3 Stage-by-Stage Baby Ops Analysis (Ms*r2 / (2*g) vs Baby Ops):")
for idx, (st, Ms, r2, g, ops, sq) in enumerate(zip([8,7,6,5,4,3,2,1,0], t3_Ms, t3_r2, t3_g, t3_ops, t3_sqdh)):
    if g > 0:
        max_baby = Ms * r2 / (2 * g)
        print(f"    Stage {st}: Ms*r2={Ms*r2:12,d}, g={g:2d}, half-range={max_baby:13,.1f}, actual_ops={ops:11,d} ({ops/max_baby*100:5.1f}% of max), SqDH={sq}")
    else:
        print(f"    Stage {st}: Ms*r2={Ms*r2:12,d}, direct root, actual_ops={ops:11,d} ({ops/Ms*100:5.1f}% of Ms), SqDH={sq}")

# ============================================================
# C. Theorem 2(i): Check M_+ vs M_- mod 16 on Crown-Jewel & Random D=7 mod 8
# ============================================================
print("\n=== C. THEOREM 2(i) M_+ vs M_- 2-ADIC CHECK ===")
M_minus = 48570507230417867207873735322436202958119587078444147070607903198906071536 * 2384
t_cj = n + 1 - M_minus
M_plus = n + 1 + t_cj
print(f"  Crown-jewel M_- mod 256 = {M_minus % 256} (v2 = {(M_minus & -M_minus).bit_length()-1})")
print(f"  Crown-jewel M_+ mod 16  = {M_plus % 16} (v2 = {(M_plus & -M_plus).bit_length()-1}) -- NOT divisible by 16!")

# Also check Theorem 2(ii): all 3 Montgomery models of E_W
aW = 73503577402350862439791112968878233803928012923329704980949753520610798513221
bW = 102521478752262667211447492122722828963647159123861808419125011924431225347598
alphaM = 4766821164530214253449383431415711822920010167541603910122910758329348524421
# Factor X^3 + aW*X + bW = (X - alphaM)*(X^2 + alphaM*X + (alphaM^2 + aW))
c1 = alphaM
c0 = (alphaM*alphaM + aW) % n
disc = (c1*c1 - 4*c0) % n
assert pow(disc, (n-1)//2, n) == 1, "Other 2-torsion roots not in F_n!"
# Find sqrt of disc using Tonelli-Shanks
def tonelli_shanks(a, mod):
    if a == 0: return 0
    if pow(a, (mod-1)//2, mod) != 1: return None
    Q = mod - 1
    S_ts = 0
    while Q % 2 == 0:
        Q //= 2
        S_ts += 1
    z = 2
    while pow(z, (mod-1)//2, mod) != mod - 1:
        z += 1
    M_ts = S_ts
    c = pow(z, Q, mod)
    t = pow(a, Q, mod)
    R = pow(a, (Q+1)//2, mod)
    while t != 1:
        i = 1
        tmp = (t * t) % mod
        while tmp != 1:
            tmp = (tmp * tmp) % mod
            i += 1
        b = pow(c, 1 << (M_ts - i - 1), mod)
        M_ts = i
        c = (b * b) % mod
        t = (t * c) % mod
        R = (R * b) % mod
    return R

sq_disc = tonelli_shanks(disc, n)
inv2 = pow(2, -1, n)
r1 = alphaM
r2 = ((-c1 + sq_disc) * inv2) % n
r3 = ((-c1 - sq_disc) * inv2) % n
print("\n  Checking all 3 2-torsion roots of E_W for Montgomery / Twisted Edwards models:")
for idx, r in enumerate([r1, r2, r3], 1):
    assert (pow(r, 3, n) + aW*r + bW) % n == 0
    s2 = (3*r*r + aW) % n
    is_sq = (pow(s2, (n-1)//2, n) == 1)
    if is_sq:
        s = tonelli_shanks(s2, n)
        Am = (3*r * pow(s, -1, n)) % n
        am2_m4 = (Am*Am - 4) % n
        leg_am = pow(am2_m4, (n-1)//2, n)
        print(f"    Root {idx}: 3r^2+aW is QR -> Montgomery exists, Legendre((A_M^2-4)/n) = {leg_am}")
    else:
        print(f"    Root {idx}: 3r^2+aW is QNR -> no Montgomery model over F_n at this root")

# ============================================================
# D. Theorem 5: Check j = 54000 and Phi_2(X, 0) / Phi_3(X, 0) mod p
# ============================================================
print("\n=== D. THEOREM 5 ISOGENY AUDIT ===")
# Check if y^2 = x^3 + 7 has 3-torsion over F_p? No, 3 does not divide n.
# Wait: does y^2 = x^3 + 7 have a rational 3-isogeny?
# The 3-division polynomial of y^2 = x^3 + b is psi_3(x) = 3x^4 + 12bx = 3x(x^3 + 4b)!
# WAIT A SECOND! x = 0 IS A ROOT OF psi_3(x) = 3x(x^3 + 4b)!!
# And for x = 0, y^2 = 7! Is 7 a quadratic residue mod p?!
leg7 = pow(7, (p - 1)//2, p)
print(f"  Legendre(7/p) = {leg7 if leg7 == 1 else -1} (1 means (0, sqrt(7)) is in E(F_p)!)")
# Wait: if (0, +/- sqrt(7)) is in E(F_p), it would have order 3, contradicting 3 not dividing n!
# So 7 MUST be a QNR mod p!
# STILL, the subgroup {O, (0, sqrt(7)), (0, -sqrt(7))} IS Galois-stable over F_p (it's the kernel of a rational 3-isogeny)!
# Wait: what about the OTHER 3 factors of x^3 + 4*7 = x^3 + 28? Is -28 a cube mod p?!
c_m28 = pow((-28) % p, (p - 1)//3, p)
print(f"  (-28)^((p-1)/3) mod p == 1 (is -28 a cube mod p?): {c_m28 == 1}")
# Wait: how many roots does x^3 + 28 = 0 have in F_p?
# If -28 IS a cube mod p, then x^3 + 28 has 3 roots in F_p, giving THREE MORE rational 3-isogenies -> FOUR total!
# Wait: how many 3-isogenies does a j=0 curve have?!
# In Z[zeta_3], 3 = -zeta_3^2 (1 - zeta_3)^2 is RAMIFIED!
# Wait: the unique prime above 3 gives ONE horizontal/endomorphism 3-isogeny (Wait: ker(1-zeta_3) = {O, (0, sqrt(7)), (0, -sqrt(7))} is an ENDOMORPHISM to j=0 itself, since (1-zeta_3) in Z[zeta_3] has norm 3!)
# AND the remaining THREE 3-isogenies are DESCENDING to conductor f=3 (j = -12,288,000)!
# Check if -28 is a cube mod p! Since p = 1 mod 3 and 7 is NOT a cube? Let's check!
print(f"  (-7)^((p-1)/3) mod p == 1 (is -7 a cube mod p?): {pow((-7)%p, (p-1)//3, p) == 1}")
print(f"  4^((p-1)/3) mod p == 1 (is 4 a cube mod p?): {pow(4, (p-1)//3, p) == 1}")
print(f"  Check: for secp256k1, 2 is a cube? {pow(2, (p-1)//3, p) == 1}, 7 is a cube? {pow(7, (p-1)//3, p) == 1}")
# Wait: if -28 IS a cube mod p, then ALL 3 descending 3-isogenies to j=-12,288,000 are F_p-rational!
# If -28 is NOT a cube mod p, then NONE of the 3 descending 3-isogenies are F_p-rational!
print(f"  CONCLUSION: Number of F_p-rational descending 3-isogenies to j=-12,288,000 = {3 if c_m28 == 1 else 0}!")
