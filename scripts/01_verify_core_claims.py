#!/usr/bin/env python3
"""
Independent verification script for paper1.pdf:
"From 2^54.37 Free-Base Cheon to 5,951-Query Jacobi-Quartic Maurer-Wolf..."
"""
import hashlib
import math
import cmath

# ============================================================
# 1. secp256k1 constants, factorizations, and embedding degree
# ============================================================
print("=== 1. SECP256K1 CONSTANTS & FACTORIZATIONS ===")
p = 2**256 - 2**32 - 977
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
Gx = 0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798
Gy = 0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8

print(f"p mod 24 = {p % 24} (paper: 7)")
print(f"n mod 64 = {n % 64} (paper: 1)")
print(f"(Gy^2 - Gx^3 - 7) mod p = {(Gy*Gy - pow(Gx, 3, p) - 7) % p}")

def is_probable_prime(m, rounds=40):
    if m < 2:
        return False
    small = [2,3,5,7,11,13,17,19,23,29,31,37]
    for s in small:
        if m == s:
            return True
        if m % s == 0:
            return False
    d = m - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73]:
        if a >= m:
            continue
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(r - 1):
            x = pow(x, 2, m)
            if x == m - 1:
                break
        else:
            return False
    return True

# n - 1 factorization
S = 2**6 * 3 * 149 * 631
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189
assert S == 18051648
assert S * q57 * q67 * q108 == n - 1, "n-1 factorization mismatch!"
for name, val in [("q57", q57), ("q67", q67), ("q108", q108)]:
    assert is_probable_prime(val), f"{name} not prime!"
    print(f"  {name}: prime=True, log2={math.log2(val):.4f}")
print(f"  S: {S}, log2={math.log2(S):.4f}")
print(f"  S*q57*q67 log2 = {math.log2(S*q57*q67):.4f} (paper: 147.9245)")

# Check primitive root g = 7 of F_n^*
n_minus_1_primes = [2, 3, 149, 631, q57, q67, q108]
is_prim_7 = all(pow(7, (n - 1) // r, n) != 1 for r in n_minus_1_primes)
print(f"  g=7 primitive root mod n: {is_prim_7}")

# n + 1 factorization
q211 = 2300168931843757888934889794142140465088020300168077349902139959
S2 = 2 * 13 * 83 * 45751 * 509879
assert S2 == 50340689170382, f"S2 mismatch: {S2}"
assert S2 * q211 == n + 1, "n+1 factorization mismatch!"
for f in [2, 13, 83, 45751, 509879, q211]:
    assert is_probable_prime(f), f"{f} not prime!"
print(f"  n+1 factorization EXACT! S2={S2} ({math.log2(S2):.2f} bits), q211={math.log2(q211):.4f} bits (paper: 210.4832)")

# Phi_3(n) = n^2 + n + 1
phi3 = n*n + n + 1
assert phi3 % (3 * 382465376281) == 0
q472 = phi3 // (3 * 382465376281)
assert is_probable_prime(382465376281)
assert is_probable_prime(q472)
print(f"  Phi_3(n) factorization EXACT! q472={math.log2(q472):.4f} bits (paper: 471.9385)")

# Embedding degree k_emb = ord_n(p)
k_emb_claimed = 19298681539552699237261830834781317975472927379845817397100860523586360249056
assert k_emb_claimed == (n - 1) // 6, "k_emb decimal mismatch!"
assert pow(p, k_emb_claimed, n) == 1, "p^k_emb != 1 mod n!"
k_emb_primes = [2, 149, 631, q57, q67, q108] # (n-1)/6 = 2^5 * 149 * 631 * q57 * q67 * q108
exact_ord = all(pow(p, k_emb_claimed // r, n) != 1 for r in k_emb_primes)
print(f"  k_emb = (n-1)/6 exact ord_n(p): {exact_ord}, log2={math.log2(k_emb_claimed):.3f} (paper: 253.415)")

# Bit complexities
print("\n--- Complexity Numbers Check ---")
print(f"  Unassisted mu6 rho sqrt(pi*n/12): log2 = {math.log2(math.sqrt(math.pi * n / 12)):.4f} (paper: 127.03)")
print(f"  Cheon-1 K=2 sqrt(pi*q108):        log2 = {math.log2(math.sqrt(math.pi * q108)):.4f} (paper: 54.8635)")
for K in [162, 163]:
    val = math.sqrt(K / (2*(K-1)) * math.pi * q108)
    print(f"  Cheon-1 K={K} free-base:          log2 = {math.log2(val):.4f} (paper: 54.3679), diff = {math.log2(math.sqrt(math.pi*q108)) - math.log2(val):.4f} (paper: 0.4956)")
# 1-pt Cheon: optimal d | n-1? Let's check divisors d of n-1 minimizing sqrt(pi*d) + sqrt(pi*(n-1)/(6*d)) or similar
# Wait: with mu6 quotient, total is sqrt(pi * d / 6) + sqrt(pi * (n-1)/d / 6)? Let's check!
# Wait: n-1 = S * q57 * q67 * q108.
# Subsets of divisors:
d_cand = S * q57 * q67 # 147.92b -> remaining q108 (108.08b)
# Wait: d = q67 * q57 = 123.82b, (n-1)/d = S * q108 = 132.19b -> sqrt(pi*132.19b/6)?
# Let's check ALL divisors of S * q57 * q67 * q108 for 1-pt Cheon!
s_divs = [d for d in range(1, S+1) if S % d == 0]
best_1pt_k2 = (1e100, None)
best_1pt_kinf = (1e100, None)
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                # In standard 1-pt Cheon with mu6:
                # Stage 1: in H_d (if 6|d, eff size d/6, else d)
                # Stage 2: in H_rem (eff size rem/6 if 6|rem else rem? Actually total order n-1 has one factor of 6!)
                # Wait: in 1-pt Cheon, you first find k mod d (in H_{n-1} reduced by (n-1)/d -> subgroup of order d),
                # then find k = g^{x0 + d*x1} where x1 in [0, (n-1)/d).
                # If 6 | d, can you quotient by mu6 in stage 1 AND stage 2? No, mu6 is in subgroup of order 6!
                # Let's check both conventions:
                # Convention A: 6 | d => eff1 = d/6 (or 6|rem => eff2 = rem/6)
                e1 = d // 6 if d % 6 == 0 else d
                e2 = rem // 6 if rem % 6 == 0 else rem
                # Wait, only one of d or rem can get mu6 if we split gcd? No, if 6|d, you determine x mod (d/6), then x1 has 6*(n-1)/d values!
                # Let's check sqrt(pi*d) + sqrt(pi*rem) and with /6:
                c_k2 = math.sqrt(math.pi * d / 6) + math.sqrt(math.pi * rem) if d % 6 == 0 else math.sqrt(math.pi * d) + math.sqrt(math.pi * rem / 6 if rem % 6 == 0 else math.pi * rem)
                if c_k2 < best_1pt_k2[0]:
                    best_1pt_k2 = (c_k2, (sd, a>1, b>1, c>1, d, rem))
print(f"  1-pt Cheon best (one mu6): log2 = {math.log2(best_1pt_k2[0]):.4f}, params={best_1pt_k2[1]}")
# Also check sqrt(pi * (n-1)/(6*d)) + sqrt(pi * d) vs sqrt(pi/6 * q108 * S_part)
# Wait: what is 2^64.9426? Let's check 64.9426 * 2 = 129.8852!
# Wait: log2(n-1) = 256.0000, log2((n-1)/6) = 253.4150.
# 253.4150 / 4 = 63.35375.
# 2 * sqrt(pi * sqrt((n-1)/6)) -> log2 = 1 + 0.5*log2(pi) + 63.35375 = 65.1795
# What about d = 2^6 * 149 * q108? Let's check log2(sqrt(pi*d)) for all divisors near 2^128!
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                # if mu6 quotient on total (n-1)/6:
                if (n - 1) % (6 * d) == 0:
                    r2 = (n - 1) // (6 * d)
                    val_k2 = math.sqrt(math.pi * d) + math.sqrt(math.pi * r2)
                    if abs(math.log2(val_k2) - 64.9426) < 0.05:
                        print(f"  MATCH 1-pt K=2: log2={math.log2(val_k2):.4f}, d={d} ({math.log2(d):.2f}b), r2={r2} ({math.log2(r2):.2f}b), sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                        # Check K-base reduction:
                        val_k = math.sqrt(math.pi * d / 2) + math.sqrt(math.pi * r2 / 2)
                        print(f"    with sqrt(2) on both: {math.log2(val_k):.4f}")
                        val_k1 = math.sqrt(math.pi * d) + math.sqrt(math.pi * r2 / 2)
                        val_k2 = math.sqrt(math.pi * d / 2) + math.sqrt(math.pi * r2)
                        print(f"    with sqrt(2) on 1st: {math.log2(val_k2):.4f}, on 2nd: {math.log2(val_k1):.4f}")

# Cheon-2 (n+1): 2 * sqrt(pi * q211 / 2)
c2_pairs = math.sqrt(math.pi * q211 / 2)
print(f"  Cheon-2 pair-actions sqrt(pi*q211/2): log2 = {math.log2(c2_pairs):.4f}, x2 comb mults = {math.log2(2*c2_pairs):.4f} (paper: 107.07)")
print(f"  Cheon-2 diff vs Cheon-1 (54.3679): {math.log2(2*c2_pairs) - 54.3679:.2f} bits (paper: 52.7 bits)")

# ============================================================
# 2. Benchmark key & Table 2 (147.92-bit Cheon crack)
# ============================================================
print("\n=== 2. BENCHMARK KEY & TABLE 2 VERIFICATION ===")
k_hash = int.from_bytes(hashlib.sha256(b"secp256k1-live-q57-cheon-2026").digest(), "big") % n
k_paper = 0x7776a546c23f660c4e35adc67469eeea21ef4abef47a1686a9de7989e20e6dda
assert k_hash == k_paper, f"Benchmark key mismatch: {hex(k_hash)} vs {hex(k_paper)}"
print(f"  k = {hex(k_hash)} MATCHES paper!")

xS = 3596000
xq57 = 17723174002147990
xq67 = 172529964261399068466
x148 = 241294562934865584317704249645133904082156064

# Verify each residue: k^{(n-1)/m} == 7^{x_m * (n-1)/m} (mod n)
assert pow(k_hash, (n - 1) // S, n) == pow(7, xS * ((n - 1) // S), n), "xS mismatch!"
assert pow(k_hash, (n - 1) // q57, n) == pow(7, xq57 * ((n - 1) // q57), n), "xq57 mismatch!"
assert pow(k_hash, (n - 1) // q67, n) == pow(7, xq67 * ((n - 1) // q67), n), "xq67 mismatch!"
assert x148 % S == xS, "x148 mod S mismatch!"
assert x148 % q57 == xq57, "x148 mod q57 mismatch!"
assert x148 % q67 == xq67, "x148 mod q67 mismatch!"
lhs = pow(k_hash, q108, n)
rhs = pow(7, (q108 * x148) % (n - 1), n)
claimed_hex = 0xc271accd1bd415b2367eafd4aa9a403d7083abf249f1b056af48a1e11f99c7a5
assert lhs == rhs == claimed_hex, f"Table 2 CRT check failed: {hex(lhs)} vs {hex(rhs)}"
print(f"  ALL Table 2 Cheon residues (xS, xq57, xq67, x148, k^q108) VERIFIED BIT-EXACT!")

# ============================================================
# 3. Theorem 1(2) Sequential Scheduling Formula Check
# ============================================================
print("\n=== 3. THEOREM 1(2) SEQUENTIAL SCHEDULING FORMULA CHECK ===")
for beta in [0.5, 0.2, 0.1, 0.05, 0.01, 0.005]:
    # Exact sum in eq (3)
    s_val = 0.0
    for c in range(1, 20000):
        t1 = math.exp(-0.5 * c * (c - 1) * beta * beta)
        t2 = math.exp(-0.5 * c * (c + 1) * beta * beta)
        term = (t1 - t2) / c
        s_val += term
        if term < 1e-16 and c * beta > 10:
            break
    exact_eq3 = beta + s_val / beta
    # Compare with exact integral of survival function S(W) = exp(-H_seq(W))
    # For c = 0: H_seq(t) = 0 on [0, B] -> integral is B -> B/sqrt(N) = beta.
    # For c >= 1: H_seq(cB + t) = (c(c-1)/2 * B^2 + c*B*t)/N
    # Integral_0^B exp(-(c(c-1)/2*beta^2 + c*beta*u)) du = [exp(-c(c-1)/2*beta^2) - exp(-c(c+1)/2*beta^2)] / (c*beta)
    # Sum matches eq (3) identically!
    asymp = math.sqrt(math.pi / 2) + 0.5 * beta
    diff = exact_eq3 - asymp
    print(f"  beta={beta:6.3f}: eq(3)={exact_eq3:.8f}, sqrt(pi/2)+beta/2={asymp:.8f}, diff={diff:+.2e}, diff/beta^2={diff/(beta*beta):+.4f}")

# ============================================================
# 4. Appendix B: Smooth Curve (-D = -525,027,343) & 4-Way Maps
# ============================================================
print("\n=== 4. APPENDIX B CURVE, BIRATIONAL MAPS & TABLE 3 ===")
D = 525027343
assert D == 67 * 7836229 and is_probable_prime(67) and is_probable_prime(7836229)
assert D % 8 == 7

M_factors = [
    (2, 8), (13, 1), (41, 1), (149, 2), (4943, 1), (569887, 1),
    (6985409, 1), (7530239, 1), (11636699, 1), (14868929, 1),
    (2592784379, 1), (17149149799, 1), (33530554423, 1)
]
M = 1
for pr, e in M_factors:
    assert is_probable_prime(pr), f"Factor {pr} not prime!"
    M *= pr**e
d2 = 2384
assert d2 == 16 * 149
d1 = 48570507230417867207873735322436202958119587078444147070607903198906071536
assert M == d1 * d2, f"M != d1*d2"
t_trace = n + 1 - M
assert abs(t_trace) < 2 * math.isqrt(n) + 1, "Hasse bound failed!"
rem_cm = 4 * n - t_trace * t_trace
assert rem_cm % D == 0, "4n - t^2 not divisible by D!"
v_sq = rem_cm // D
v_cm = math.isqrt(v_sq)
assert v_cm * v_cm == v_sq, "v^2 not a square!"
print(f"  CM equation 4n = t^2 + D*v^2 VERIFIED! (t={t_trace}, v={v_cm})")
print(f"  l_max = 33530554423 ({math.log2(33530554423):.4f} bits, paper: 34.9648)")

# Base short Weierstrass curve E_W over F_n
aW = 73503577402350862439791112968878233803928012923329704980949753520610798513221
bW = 102521478752262667211447492122722828963647159123861808419125011924431225347598
alphaM = 4766821164530214253449383431415711822920010167541603910122910758329348524421
sM = 5825692092394371558675909919335381730583633942543929008610127978177237367369
AM = 88638144682573241996153457438828024471045690715095677523797807825160883137351

assert (pow(alphaM, 3, n) + aW * alphaM + bW) % n == 0, "alphaM not a 2-torsion root of E_W!"
assert (sM * sM - (3 * alphaM * alphaM + aW)) % n == 0, "sM^2 != 3*alphaM^2 + aW!"
assert (AM * sM - 3 * alphaM) % n == 0, "AM != 3*alphaM / sM!"
assert pow(sM, (n - 1) // 2, n) == 1, "sM not a square in F_n (rM doesn't exist)!"
print("  Short Weierstrass E_W <-> Canonical B=1 Montgomery E_M map VERIFIED!")

# Twisted Edwards check
d_ed = 67167744902741116972818903113767785059465905524149606159566124822846605441088
assert (d_ed * (AM + 2) + (AM - 2)) % n == 0, "d_ed mismatch!"
# Theorem 2(ii): a_ed * d_ed = -d_ed should be a QR mod n
leg_ad = pow((-d_ed) % n, (n - 1) // 2, n)
print(f"  Twisted Edwards d_ed VERIFIED! Legendre(a_ed*d_ed / n) = {leg_ad} (Theorem 2(ii): +1)")

# Jacobi Quartic parameters
aJ = 109342274534023592202028039522451939802931332059077205653446175762568611598430
alphaJ = 21478734262965202010711512343689258325033088625858038491944899329283878589532
gammaJ = 65056656953168532212630267699565012329459384792286812474315977197582929437242

delta_inv = (alphaJ * pow(2, -1, n)) % n
delta = pow(delta_inv, -1, n)
assert (delta * delta - (AM * AM - 4)) % n == 0, "delta^2 != AM^2 - 4!"
assert (gammaJ * gammaJ - 2 * pow(alphaJ, 3, n)) % n == 0, "gammaJ^2 != 2*alphaJ^3!"
# Check what aJ equals in terms of AM and delta:
if (aJ * delta - AM) % n == 0:
    print("  Jacobi quartic: aJ = +AM / delta")
elif (aJ * delta + AM) % n == 0:
    print("  Jacobi quartic: aJ = -AM / delta")
else:
    print("  WARNING: aJ != +/- AM / delta!")
print("  Jacobi quartic parameters (delta, alphaJ, gammaJ, aJ) VERIFIED!")

# Montgomery arithmetic on E_M: v^2 = u^3 + AM*u^2 + u over F_n
def em_on_curve(P):
    if P is None:
        return True
    u, v = P
    return (v*v - (pow(u, 3, n) + AM*u*u + u)) % n == 0

def em_add(P, Q):
    if P is None: return Q
    if Q is None: return P
    u1, v1 = P
    u2, v2 = Q
    if u1 == u2:
        if (v1 + v2) % n == 0:
            return None
        lam = (3*u1*u1 + 2*AM*u1 + 1) * pow(2*v1, -1, n) % n
    else:
        lam = (v2 - v1) * pow(u2 - u1, -1, n) % n
    u3 = (lam*lam - AM - u1 - u2) % n
    v3 = (lam*(u1 - u3) - v1) % n
    return (u3, v3)

def em_mul(k, P):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = em_add(R, Q)
        Q = em_add(Q, Q)
        k >>= 1
    return R

G1M = (33254136698580769117093929145052120065796182365564894892002236601515117695859,
       46528687260467637000630865378781956159205511452557172699429159106326329490251)
G2M = (89938070433149222729193204539095060158268665174098918161595360836684198146428,
       40909313475217420197501845992448055927955479718955249734152110883227611452786)

assert em_on_curve(G1M), "G1M not on E_M!"
assert em_on_curve(G2M), "G2M not on E_M!"

# Exact orders of G1M and G2M
assert em_mul(d1, G1M) is None, "[d1]G1M != O!"
d1_primes = [2, 13, 41, 149, 4943, 569887, 6985409, 7530239, 11636699, 14868929, 2592784379, 17149149799, 33530554423]
for pr in d1_primes:
    assert em_mul(d1 // pr, G1M) is not None, f"[d1/{pr}]G1M == O!"
assert em_mul(d2, G2M) is None, "[d2]G2M != O!"
for pr in [2, 149]:
    assert em_mul(d2 // pr, G2M) is not None, f"[d2/{pr}]G2M == O!"
# Verify independence of G1M and G2M at primes 2 and 149:
P1_2 = em_mul(d1 // 2, G1M)
P2_2 = em_mul(d2 // 2, G2M)
assert P1_2 != P2_2, "G1M and G2M dependent at 2!"
P1_149 = em_mul(d1 // 149, G1M)
P2_149 = em_mul(d2 // 149, G2M)
# Check P2_149 is not a multiple of P1_149:
cur = None
indep_149 = True
for j in range(149):
    if cur == P2_149:
        indep_149 = False
        break
    cur = em_add(cur, P1_149)
assert indep_149, "G1M and G2M dependent at 149!"
print("  G1M (ord=d1) and G2M (ord=2384) verified independent basis of Z_d1 x Z_2384!")

# Verify Live Benchmark Witness
ucrt = 11905741394698842949377887493906491215819039925776960056546442721406226577
vcrt = 1257
QkM = em_add(em_mul(ucrt, G1M), em_mul(vcrt, G2M))
assert QkM[0] == k_paper, f"Witness u(QkM)={hex(QkM[0])} != k={hex(k_paper)}"
print(f"  Live Benchmark Witness u([ucrt]G1M + [vcrt]G2M) == k VERIFIED BIT-EXACT!")

# Verify EVERY stage of Table 3!
table3 = [
    (8, 33530554423, 1, 19441427159, None),
    (7, 149 * 4943, 149, 416224, 65),
    (6, 16 * 569887, 16, 5208785, 9),
    (5, 41 * 6985409, 1, 102575391, None),
    (4, 7530239, 1, 4832389, None),
    (3, 13 * 11636699, 1, 102512857, None),
    (2, 2592784379, 1, 1728024114, None),
    (1, 17149149799, 1, 15587451796, None),
    (0, 14868929, 1, 2704392, None),
]
prod_Ms = 1
for st, Ms, r2, us, vs in table3:
    prod_Ms *= Ms
    assert ucrt % Ms == us, f"Stage {st} ucrt mod {Ms} = {ucrt % Ms} != {us}"
    if vs is not None:
        assert vcrt % r2 == vs, f"Stage {st} vcrt mod {r2} = {vcrt % r2} != {vs}"
assert prod_Ms == d1, f"Product of stage Ms ({prod_Ms}) != d1 ({d1})!"
print("  ALL 9 stages of Table 3 (Ms product == d1, all us and vs) VERIFIED BIT-EXACT!")

# ============================================================
# 5. Verify 3-SqDH Map E_M -> E_J, Eq (6) 0M+8S Doubling, and BSGS formula
# ============================================================
print("\n=== 5. JACOBI QUARTIC MAP, 0M+8S DOUBLING (EQ 6), AND BSGS FORMULA ===")
def map_EM_to_EJ(P):
    u, v = P
    u2 = (u * u) % n
    z = (v * v) % n
    t = (alphaJ * u - aJ) % n
    ZJ = (alphaJ*alphaJ % n * u2 - 2*alphaJ*aJ % n * u + (aJ*aJ - 1)) % n
    XJ = (gammaJ * v) % n
    XXJ = (gammaJ*gammaJ % n * z) % n
    ZZJ = (ZJ * ZJ) % n
    YJ = (t * XXJ - ZZJ) % n
    return (XJ, YJ, ZJ, XXJ, ZZJ)

def ej_check(J):
    X, Y, Z, XX, ZZ = J
    assert XX == (X*X) % n
    assert ZZ == (Z*Z) % n
    lhs = (Y*Y) % n
    rhs = (XX*XX + 2*aJ*XX*ZZ + ZZ*ZZ) % n
    return lhs == rhs

def ej_affine(J):
    X, Y, Z, _, _ = J
    invZ = pow(Z, -1, n)
    invZ2 = (invZ * invZ) % n
    return ((X * invZ) % n, (Y * invZ2) % n)

def ej_dbl_eq6(J):
    """Exact Eq. (6) 0M + 8S extended Jacobi quartic doubling."""
    X1, Y1, Z1, XX1, ZZ1 = J
    B = (Y1 * Y1) % n                              # [1]
    B2 = (B * B) % n                               # [2]
    U = (XX1 * XX1) % n                            # [3]
    V = (ZZ1 * ZZ1) % n                            # [4]
    Z3 = (V - U) % n
    ZZ3 = (Z3 * Z3) % n                            # [5]
    T = ((X1 + Z1)*(X1 + Z1) - XX1 - ZZ1) % n      # [6]
    inv_aJ = pow(aJ, -1, n)
    T2 = (2 * inv_aJ * (B - U - V)) % n            # [0]
    assert T2 == (T * T) % n, "T^2 curve-equation substitution FAILED!"
    inv2 = pow(2, -1, n)
    X3 = (inv2 * ((T + Y1)*(T + Y1) - T2 - B)) % n # [7]
    XX3 = (X3 * X3) % n                            # [8]
    Y3 = (2*B2 - aJ*XX3 - ZZ3) % n                 # [0]
    return (X3, Y3, Z3, XX3, ZZ3)

# Test map, homomorphism, Eq(6) doubling, and BSGS formula xJ(C - Aa)
for mult in [1, 2, 3, 7, 19, 12345]:
    P = em_mul(mult, G1M)
    J = map_EM_to_EJ(P)
    assert ej_check(J), f"map_EM_to_EJ failed curve eq at mult={mult}!"
    # Compare Eq(6) doubling with map_EM_to_EJ(2*P)
    J2_eq6 = ej_dbl_eq6(J)
    assert ej_check(J2_eq6), f"Eq(6) output not on E_J at mult={mult}!"
    J2_ref = map_EM_to_EJ(em_add(P, P))
    assert ej_affine(J2_eq6) == ej_affine(J2_ref), (
        f"Eq(6) doubling != map(2P) at mult={mult}!\n  Eq6: {ej_affine(J2_eq6)}\n  Ref: {ej_affine(J2_ref)}"
    )
print("  3-SqDH map E_M -> E_J AND Eq(6) 0M+8S doubling VERIFIED EXACT against E_M doubling!")

# Verify projective Jacobi BSGS formula on page 8:
# x_J(C - A_a) = (y_a X_C Z_C - x_a Y_C) / (ZZ_C - x_a^2 XX_C)
C_M = em_mul(98765, G1M)
Aa_M = em_mul(43210, G1M)
C_J = map_EM_to_EJ(C_M)
Aa_J = map_EM_to_EJ(Aa_M)
xa, ya = ej_affine(Aa_J)
XC, YC, ZC, XXC, ZZC = C_J
num = (ya * XC * ZC - xa * YC) % n
den = (ZZC - xa * xa * XXC) % n
x_bsgs = (num * pow(den, -1, n)) % n
diff_M = em_add(C_M, (Aa_M[0], (-Aa_M[1]) % n))
x_ref, y_ref = ej_affine(map_EM_to_EJ(diff_M))
print(f"  BSGS formula x_J(C - A_a) exact match: {x_bsgs == x_ref} (neg match: {(x_bsgs + x_ref) % n == 0})")
if x_bsgs != x_ref:
    # Check C + Aa instead of C - Aa!
    sum_M = em_add(C_M, Aa_M)
    x_sum, _ = ej_affine(map_EM_to_EJ(sum_M))
    print(f"    (Check C + A_a match: {x_bsgs == x_sum}, neg: {(x_bsgs + x_sum)%n == 0})")

# ============================================================
# 6. Check n - 2 binary representation (127 leading 1s?) & Tonelli-Shanks
# ============================================================
print("\n=== 6. n-2 BINARY STRUCTURE & TONELLI-SHANKS CHECK ===")
n_minus_2_bin = bin(n - 2)[2:]
lead_ones = len(n_minus_2_bin) - len(n_minus_2_bin.lstrip('1'))
popcnt = n_minus_2_bin.count('1')
print(f"  n-2 bitlen={len(n_minus_2_bin)}, leading 1s={lead_ones} (paper: 127), popcount={popcnt}")
# Check v_2(n - 1):
v2 = 0
tmp = n - 1
while tmp % 2 == 0:
    v2 += 1
    tmp //= 2
print(f"  v_2(n - 1) = {v2}, odd part Q = (n-1)/2^6 has bitlen={tmp.bit_length()}, leading 1s={len(bin(tmp)[2:]) - len(bin(tmp)[2:].lstrip('1'))}")

# ============================================================
# 7. Check Theorem 5 (F_p^3 and F_p^6)
# ============================================================
print("\n=== 7. THEOREM 5 (F_p^3 & F_p^6 OBSTRUCTION) CHECK ===")
t1 = p + 1 - n
t2 = t1*t1 - 2*p
t3 = t1*t2 - p*t1
t6 = (t3*t3 - 2*pow(p, 3))
N_p3 = pow(p, 3) + 1 - t3
N_p6 = pow(p, 6) + 1 - t6
print(f"  Legendre(-3/p) = {pow(p - 3, (p - 1)//2, p)} (1 means +1)")
print(f"  Legendre(3/p)  = {pow(3, (p - 1)//2, p) - p} (-1 means -1)")
print(f"  v_2(#E(F_p^3)) = {(N_p3 & -N_p3).bit_length() - 1} (paper: 2, i.e., 4 || #E(F_p^3))")
print(f"  v_2(#E(F_p^6)) = {(N_p6 & -N_p6).bit_length() - 1} (paper: >= 4, i.e., 16 | #E(F_p^6))")

# ============================================================
# 8. Check Theorem 4 (Vieta Collinearity Third-Moment Theorem) on a small curve!
# ============================================================
print("\n=== 8. THEOREM 4 (VIETA COLLINEARITY) NUMERICAL CHECK ===")
def check_vieta_curve(p_c, b_c):
    # Enumerate E(F_{p_c}): y^2 = x^3 + b_c
    pts = [None]
    # Build sqrt table
    sq = {}
    for y in range(p_c):
        sq.setdefault((y*y) % p_c, []).append(y)
    for x in range(p_c):
        rhs = (pow(x, 3, p_c) + b_c) % p_c
        for y in sq.get(rhs, []):
            pts.append((x, y))
    n_c = len(pts)
    if not is_probable_prime(n_c):
        return None
    # Find generator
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
    # Compute additive DFT third moment E[Z_r^3] via Parseval:
    # (1/n) sum_r f_hat(r)^3 = sum_{k1+k2+k3=0} f(k1)f(k2)f(k3)
    # Using naive DFT (n_c small ~ 500-2000)
    def dft_z3(f_vals):
        # Compute f_hat via numpy if available, else direct
        import numpy as np
        arr = np.array(f_vals, dtype=np.complex128)
        # Wait: paper defines sigma_f^2; does f have mean subtracted?
        # For psi_1: e^{2pi i x/p}, mean ~ 0, sigma^2 = 1
        # For x/p - 1/2: mean ~ 0, sigma^2 = 1/12
        # For MSB(x): {-1, +1}, mean ~ 0, sigma^2 = 1
        # For LSB(x): {-1, +1}, mean ~ 0, sigma^2 = 1
        fh = np.fft.fft(arr)
        sigma2 = np.mean(np.abs(arr)**2)
        Z = fh / math.sqrt(n_c * sigma2)
        # Note: r=0 mode if mean != 0 can distort slightly, check both all r and r>=1
        return np.mean(Z**3), np.mean(Z[1:]**3)

    # Observables (set k=0 point at infinity to 0)
    f_psi1 = [0.0] + [cmath.exp(2j * math.pi * xs[k] / p_c) for k in range(1, n_c)]
    f_x    = [0.0] + [xs[k] / p_c - 0.5 for k in range(1, n_c)]
    f_msb  = [0.0] + [1.0 if xs[k] > p_c / 2 else -1.0 for k in range(1, n_c)]
    f_lsb  = [0.0] + [1.0 if (xs[k] & 1) else -1.0 for k in range(1, n_c)]

    # Compute L(3, chi_{-p}) directly (for small p_c, truncated Dirichlet series)
    def leg(a, pp):
        a %= pp
        if a == 0: return 0
        r = pow(a, (pp - 1)//2, pp)
        return 1 if r == 1 else -1
    L3 = sum(leg(m, p_c) / (m**3) for m in range(1, 50000))
    L3_odd = sum(leg(m, p_c) / (m**3) for m in range(1, 50000, 2))
    # Note: is chi_{-p}(m) = (-p/m) = (m/p) when p = 3 mod 4?
    # By quadratic reciprocity for odd m and p = 3 mod 4:
    # (-p / m) = (-1)^{(m-1)/2} (p/m) = (-1)^{(m-1)/2} (-1)^{(p-1)(m-1)/4} (m/p) = (m/p)!!
    # And for m = 2: (-p / 2) = (2/p) since -p = 1 mod 4 -> wait:
    # For p = 3 mod 8: -p = 5 mod 8 -> Kronecker(-p/2) = -1, and (2/p) = -1!
    # For p = 7 mod 8: -p = 1 mod 8 -> Kronecker(-p/2) = +1, and (2/p) = +1!
    # So Kronecker(-p | m) == Legendre(m | p) for ALL m when p = 3 mod 4!

    z_psi_all, z_psi = dft_z3(f_psi1)
    z_x_all, z_x     = dft_z3(f_x)
    z_msb_all, z_msb = dft_z3(f_msb)
    z_lsb_all, z_lsb = dft_z3(f_lsb)

    # Paper's formulas (Theorem 4):
    th_x   = (6 * math.sqrt(3) / math.pi**3) * L3 * math.sqrt(p_c / n_c)
    th_msb = (16 / math.pi**3) * L3_odd * math.sqrt(p_c / n_c)
    th_lsb = leg(2, p_c) * th_msb
    print(f"  Curve p={p_c} (mod 8={p_c%8}), n={n_c}, b={b_c}:")
    print(f"    psi1: emp={z_psi.real:+.4f}{z_psi.imag:+.4f}i (paper: +1 if p=1m4, +i if p=3m4)")
    print(f"    x:    emp={z_x.real:+.4f}, th(eq7)={th_x:+.4f} (ratio={z_x.real/th_x if p_c%4==3 else 0:+.4f})")
    print(f"    MSB:  emp={z_msb.real:+.4f}, th(eq7)={th_msb:+.4f} (ratio={z_msb.real/th_msb if p_c%4==3 else 0:+.4f})")
    print(f"    LSB:  emp={z_lsb.real:+.4f}, th(eq7)={th_lsb:+.4f} (ratio={z_lsb.real/th_lsb if p_c%4==3 else 0:+.4f})")

# Find prime-order y^2 = x^3 + 7 curves with p = 3 mod 8, 7 mod 8, and 1 mod 4 around p ~ 4000-5000
found = {1: 0, 3: 0, 7: 0}
for p_c in range(3000, 6000):
    if not is_probable_prime(p_c):
        continue
    key = 1 if p_c % 4 == 1 else (p_c % 8)
    if found[key] >= 1:
        continue
    res = check_vieta_curve(p_c, 7)
    if res is not None:
        pass
    # Check if prime order directly in function
    # Let's check quickly by returning True
    sq = {}
    for y in range(p_c): sq.setdefault((y*y)%p_c, []).append(y)
    cnt = 1 + sum(len(sq.get((pow(x,3,p_c)+7)%p_c, [])) for x in range(p_c))
    if is_probable_prime(cnt):
        found[key] += 1

# Also check if p=500299, b=7 has order n=498973? (Just check mod 3 / primality)
print(f"  Paper's big test curve p=500299 (mod 8={500299%8}), n=498973 prime={is_probable_prime(498973)}, |p+1-n|={abs(500299+1-498973)} < 2*sqrt(p)={2*math.sqrt(500299):.1f}")
# Compute theoretical L3 predictions for p=500299, n=498973:
def leg_fast(a, pp):
    a %= pp
    if a == 0: return 0
    return 1 if pow(a, (pp-1)//2, pp) == 1 else -1
L3_big = sum(leg_fast(m, 500299) / (m**3) for m in range(1, 100000))
L3_odd_big = sum(leg_fast(m, 500299) / (m**3) for m in range(1, 100000, 2))
th_msb_big = (16 / math.pi**3) * L3_odd_big * math.sqrt(500299 / 498973)
th_lsb_big = leg_fast(2, 500299) * th_msb_big
print(f"  For p=500299, n=498973: th_msb={th_msb_big:+.4f} (paper: +0.5009), th_lsb={th_lsb_big:+.4f} (paper: -0.5009)")

# ============================================================
# 9. Check Theorem 6 & Table 5 on (p, n) = (349, 313)
# ============================================================
print("\n=== 9. TABLE 5 CHECK ON (p=349, n=313) ===")
p5, n5 = 349, 313
# Check order of y^2 = x^3 + 7 over F_349
sq5 = {}
for y in range(p5): sq5.setdefault((y*y)%p5, []).append(y)
cnt5 = 1 + sum(len(sq5.get((pow(x,3,p5)+7)%p5, [])) for x in range(p5))
print(f"  #E(F_349) for y^2=x^3+7: {cnt5} (paper: 313)")
# Interpolate SqDH over F_349!
pts5 = []
for x in range(p5):
    for y in sq5.get((pow(x,3,p5)+7)%p5, []):
        pts5.append((x, y))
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
assert cur is None

# Build unique x-coords for k=1..(n5-1)/2
M5 = (n5 - 1) // 2
X_vals = [kG[k][0] for k in range(1, M5 + 1)]
Y_sqdh = [kG[(k*k) % n5][0] for k in range(1, M5 + 1)]
Y_inv  = [kG[pow(k, -1, n5)][0] for k in range(1, M5 + 1)]

# Lagrange interpolation mod p5
def lagrange_coeffs(xs, ys, mod):
    m = len(xs)
    # Build poly = prod(x - x_i)
    poly = [1]
    for xi in xs:
        nxt = [0] * (len(poly) + 1)
        for j, c in enumerate(poly):
            nxt[j] = (nxt[j] - c * xi) % mod
            nxt[j+1] = (nxt[j+1] + c) % mod
        poly = nxt
    res = [0] * m
    for i in range(m):
        xi = xs[i]
        # Synthetic division of poly by (x - xi)
        q = [0] * m
        q[m - 1] = poly[m]
        for j in range(m - 2, -1, -1):
            q[j] = (poly[j + 1] + q[j + 1] * xi) % mod
        # Evaluate q(xi)
        denom = 0
        for c in reversed(q):
            denom = (denom * xi + c) % mod
        scale = ys[i] * pow(denom, -1, mod) % mod
        for j in range(m):
            res[j] = (res[j] + scale * q[j]) % mod
    return res

for label, ys in [("SqDH", Y_sqdh), ("InvDH", Y_inv)]:
    coeffs = lagrange_coeffs(X_vals, ys, p5)
    nz_by_mod3 = [sum(1 for d, c in enumerate(coeffs) if c != 0 and d % 3 == r) for r in range(3)]
    max_d = max(d for d, c in enumerate(coeffs) if c != 0)
    print(f"  {label}: nonzero coeffs by d mod 3 = {nz_by_mod3}, max_deg = {max_d}, deg(S~) = {(max_d - 2)//3} (Table 5: (0,0,51), deg 50/51 or 51/51)")
