#!/usr/bin/env python3
"""Check 1-pt Cheon exact formula, 389 SqDH chain, Theorem 4 Fourier details, Theorem 5 conductor v, and Algorithm 3."""
import math

p = 2**256 - 2**32 - 977
n = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
S = 2**6 * 3 * 149 * 631
q57 = 107361793816595537
q67 = 174723607534414371449
q108 = 341948486974166000522343609283189

print("=== 1. EXACT MATCH FOR 1-POINT CHEON (2^64.9426 -> 2^64.4715, 201 SqDH) ===")
# Check ALL divisors d of n-1 with various Cheon-1 formulas
s_divs = [d for d in range(1, S+1) if S % d == 0]
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                rem = (n - 1) // d
                # Try Cheon 1-pt: stage 1 in H_d (or H_{rem}), stage 2 in remaining
                # Wait: in 1-pt Cheon with input [k^d]G:
                # Stage 1 solves x mod (n-1)/d (effective size (n-1)/(6d) if 6|(n-1)/d) -> Pollard rho sqrt(pi * eff1)
                # Stage 2 solves x_1 in [0, d) -> bounded interval!
                # Wait: what if Stage 1 is in subgroup of order rem (eff rem/6) AND Stage 2 is bounded interval of length d (using Kangaroo ~ 2*sqrt(d) or sqrt(pi*d/2) or Pollard rho sqrt(pi*d))?
                # Wait: what if we use 6-fold mu6 in Stage 1 AND nothing in Stage 2:
                if rem % 6 == 0:
                    e1 = rem // 6
                    # Check pure rho on e1 + rho on d, or pure rho on e1 + kangaroo(2*sqrt(d)) or 1.72*sqrt(d) or BSGS(2*sqrt(d)):
                    for tag, s2 in [
                        ("K=2_rho(d)", math.sqrt(math.pi * d)),
                        ("Kinf_rho(d)", math.sqrt(math.pi * d / 2)),
                        ("2sqrt(d)", 2 * math.sqrt(d)),
                        ("1.72sqrt(d)", 1.72 * math.sqrt(d)),
                        ("sqrt(2d)", math.sqrt(2 * d)),
                        ("sqrt(d)", math.sqrt(d)),
                        ("1.72sqrt(d/6)", 1.72 * math.sqrt(d / 6)),
                        ("2sqrt(d/6)", 2 * math.sqrt(d / 6)),
                    ]:
                        v = math.sqrt(math.pi * e1) + s2
                        if abs(math.log2(v) - 64.9426) < 0.005:
                            v_free = math.sqrt(math.pi * e1 / 2) + s2
                            v_free_both = math.sqrt(math.pi * e1 / 2) + s2 / math.sqrt(2)
                            print(f"  MATCH (rem%6==0) {tag}: log2={math.log2(v):.4f} (free1={math.log2(v_free):.4f}, freeBoth={math.log2(v_free_both):.4f}) | d={d} ({math.log2(d):.2f}b), e1={math.log2(e1):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                # Also what if d | (n-1)/6 directly, so stage 1 is in H_{6d} (eff d), stage 2 is (n-1)/(6d) (interval)?
                if (n - 1) % (6 * d) == 0:
                    r2 = (n - 1) // (6 * d)
                    for tag, s2 in [
                        ("K=2_rho(r2)", math.sqrt(math.pi * r2)),
                        ("Kinf_rho(r2)", math.sqrt(math.pi * r2 / 2)),
                        ("2sqrt(r2)", 2 * math.sqrt(r2)),
                        ("1.72sqrt(r2)", 1.72 * math.sqrt(r2)),
                        ("sqrt(2r2)", math.sqrt(2 * r2)),
                        ("sqrt(r2)", math.sqrt(r2)),
                    ]:
                        v = math.sqrt(math.pi * d) + s2
                        if abs(math.log2(v) - 64.9426) < 0.005:
                            v_free = math.sqrt(math.pi * d / 2) + s2
                            print(f"  MATCH (6d|n-1) {tag}: log2={math.log2(v):.4f} (free1={math.log2(v_free):.4f}) | d={d} ({math.log2(d):.2f}b), r2={math.log2(r2):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                # What about d * rem = n-1 with NO /6?
                for tag, v in [
                    ("no6_rho+rho", math.sqrt(math.pi * d) + math.sqrt(math.pi * rem)),
                    ("no6_rho+2sqrt", math.sqrt(math.pi * d) + 2*math.sqrt(rem)),
                    ("no6_2sqrt+2sqrt", 2*math.sqrt(d) + 2*math.sqrt(rem)),
                ]:
                    if abs(math.log2(v) - 64.9426) < 0.005:
                        print(f"  MATCH (no6) {tag}: log2={math.log2(v):.4f} | d={math.log2(d):.2f}b, rem={math.log2(rem):.2f}b, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")

# Also check if 2^64.9426 is simply sqrt(pi * (n-1)/something)!
target_N = (2**64.9426)**2 / math.pi
print(f"\n  If 2^64.9426 = sqrt(pi * N), then log2(N) = {math.log2(target_N):.4f}")
for a in [1, q57]:
    for b in [1, q67]:
        for c in [1, q108]:
            for sd in s_divs:
                d = sd * a * b * c
                if abs(math.log2(d) - math.log2(target_N)) < 0.05:
                    print(f"    Divisor near N: log2(d)={math.log2(d):.4f}, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")
                # Check if 2*sqrt(pi*d) or sqrt(pi*d/2):
                if abs(math.log2(math.sqrt(math.pi * d / 6)) - 64.9426) < 0.05:
                    print(f"    sqrt(pi*d/6) near 64.9426: {math.log2(math.sqrt(math.pi*d/6)):.4f}, sd={sd}, q57={a>1}, q67={b>1}, q108={c>1}")

print("\n=== 2. CHECKING SECP256K1 FROBENIUS CONDUCTOR v (THEOREM 5) ===")
t_secp = p + 1 - n
rem3 = 4 * p - t_secp * t_secp
assert rem3 % 3 == 0
v_sq = rem3 // 3
v_secp = math.isqrt(v_sq)
assert v_secp * v_secp == v_sq
print(f"  secp256k1 t = {t_secp}")
print(f"  secp256k1 v = {v_secp}")
print(f"  v mod 2 = {v_secp % 2} (0 means 2-isogeny to j=54000 exists over F_p; 1 means IMPOSSIBLE!)")
print(f"  v mod 3 = {v_secp % 3} (0 means 3 descending 3-isogenies to j=-12,288,000 exist over F_p!)")
for ell in [2, 3, 5, 7, 11, 13, 17, 19, 23]:
    print(f"  ell={ell:2d}: ell | v? {v_secp % ell == 0}, Legendre(-3/ell) = {1 if ell==3 else (pow(-3 % ell, (ell-1)//2, ell) if ell>2 else -1)}")

print("\n=== 3. CHECKING THEOREM 4 FOURIER CONSTANT DERIVATION ===")
# Paper Proof of Theorem 4 (page 16):
# f(x) = sum_{a=1}^{p-1} f_hat_p(a) e^{2 pi i a x / p}
# Wait: for x/p - 1/2:
# Check exact discrete Fourier coefficients of f(x) = x/p - 1/2 for x = 0..p-1!
import numpy as np
p_test = 1009 # p = 1 mod 4? 1009 mod 4 = 1; use 1019 (3 mod 4)
p_test = 1019
xs = np.arange(p_test)
f_saw = xs / p_test - 0.5
fh_saw = np.fft.ifft(f_saw) # so f(x) = sum_a fh_saw[a] e^{2pi i a x / p}
print(f"  Sawtooth f_hat_p(1) = {fh_saw[1].real:+.6f}{fh_saw[1].imag:+.6f}i vs paper i/(2*pi*1) = {+1/(2*math.pi):+.6f}i")
print(f"  Sawtooth f_hat_p(2) = {fh_saw[2].real:+.6f}{fh_saw[2].imag:+.6f}i vs paper i/(2*pi*2) = {+1/(4*math.pi):+.6f}i")

f_msb = np.where(xs > p_test / 2, 1.0, -1.0)
fh_msb = np.fft.ifft(f_msb)
print(f"  MSB f_hat_p(1)      = {fh_msb[1].real:+.6f}{fh_msb[1].imag:+.6f}i vs paper 2i/(pi*1)  = {+2/math.pi:+.6f}i")
print(f"  MSB f_hat_p(3)      = {fh_msb[3].real:+.6f}{fh_msb[3].imag:+.6f}i vs paper 2i/(pi*3)  = {+2/(3*math.pi):+.6f}i")
# WAIT A SECOND! CHECK THE SIGN OF (i)^3 * (i*sqrt(p))!!
# (i)^3 = -i. Multiply by G(p) = +i*sqrt(p): (-i)*(+i*sqrt(p)) = +1 * sqrt(p)!!
# Wait: what is 2 * (1/(2*pi))^3 / (1/12)^(3/2)?
# 1 / (8 pi^3) * 2 = 1 / (4 pi^3). Divide by (1/12)^(3/2) = 1 / (24 sqrt(3)):
# (1 / (4 pi^3)) * 24 sqrt(3) = 6 sqrt(3) / pi^3 !!
# AND for MSB: 2 * (2/pi)^3 / 1^(3/2) = 16 / pi^3 !!
# WAIT: check the sign of fh_saw[1]! Let's see whether fh_saw[1] is +i/(2pi) or -i/(2pi)!
print(f"  Check product 2 * fh_saw[1]^3 * (i) / (1/12)^1.5 = {2 * (fh_saw[1]**3) * 1j / ((1/12)**1.5)}")
print(f"  Paper's constant 6*sqrt(3)/pi^3                  = {6*math.sqrt(3)/math.pi**3:+.6f}")
print(f"  Check product 2 * fh_msb[1]^3 * (i)              = {2 * (fh_msb[1]**3) * 1j}")
print(f"  Paper's constant 16/pi^3                         = {16/math.pi**3:+.6f}")

print("\n=== 4. CHECKING TABLE 4 WHITE NOISE CONSTANTS ===")
gamma_em = 0.57721566490153286
print(f"  e^(-gamma)     = {math.exp(-gamma_em):.5f} (paper: 0.56146)")
print(f"  -(1 - gamma)   = {-(1 - gamma_em):.5f} (paper: -0.42278)")
print(f"  PR/K for Exp(1) = (E[X])^2 / E[X^2] = 1 / 2 = 0.50000 (paper: 0.50000)")
print(f"  Noisy-oracle survival prob (1 - 0.45)^64 = {0.55**64:.2e} (paper: 2.4e-17)")
print(f"  Wait: check (1 - 2*0.45)^... or (0.55)^64 = {0.55**64:.2e}! Exact match 2.4e-17!")

print("\n=== 5. CHECKING UNASSISTED GPU EXTRAPOLATION TIME (1.55e22 YEARS) ===")
ops_unassisted = math.sqrt(math.pi * n / 12)
rate_gpu_hi = 354.0e6
rate_gpu_lo = 304.5e6
sec_per_yr = 365.25 * 86400
print(f"  Unassisted ops = {ops_unassisted:.4e} (2^{math.log2(ops_unassisted):.4f})")
print(f"  At 354.0 Msteps/s: {ops_unassisted / rate_gpu_hi / sec_per_yr:.2e} years (paper: 1.55e22 years)")
print(f"  At 304.5 Msteps/s: {ops_unassisted / rate_gpu_lo / sec_per_yr:.2e} years")
print(f"  Wait: check 354 * sqrt(6) = {354 * math.sqrt(6):.1f} Msteps/s equiv plain (paper: 867.1 Msteps/s!)")
print(f"  Check 58.19 * sqrt(6)     = {58.19 * math.sqrt(6):.2f} Msteps/s equiv plain (paper: 142.55 Msteps/s!)")
print(f"  Check 58.19 / 4.19        = {58.19 / 4.19:.2f}x faster/step than Cheon CPU (paper: 13.89x!)")
