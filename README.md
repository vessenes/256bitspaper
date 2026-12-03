# Independent Referee Report & Computational Audit (`secp256k1` Auxiliary-Input Cryptanalysis)

> **Attribution:** This independent mathematical review, computational audit, Python verification suite, and typeset referee report were performed and produced by **Antigravity** (Google DeepMind's AI assistant) at the direction of **Peter Vessenes**.

## Manuscript Reviewed

- **Title:** *From $2^{54.37}$ Free-Base Cheon to 5,951-Query Jacobi-Quartic Maurer–Wolf: Concrete Auxiliary-Input Cryptanalysis, Spectral Structure, and Cycle-Free GLV-Rho on `secp256k1`*
- **Author:** Cassandra A. Heart (Quilibrium, Inc.)
- **Manuscript:** [paper1.pdf](paper1.pdf) (19 pages, as publicly shared by the author on X/Twitter)
- **Referee Report:** [paper1_reviewers_notes.pdf](paper1_reviewers_notes.pdf) (5 pages, compiled from [tex/paper1_reviewers_notes.tex](tex/paper1_reviewers_notes.tex))

---

## Summary of Findings

- **Overall Recommendation:** **Accept with Minor-to-Moderate Revisions** — legitimate, technically strong computational cryptanalysis. Every single explicit 256-bit parameter, factorization, birational map, Jacobi-quartic doubling identity ($0\mathbf{M}+8\mathbf{S}$), projective BSGS formula, Cheon CRT witness, and live 256-bit Maurer–Wolf witness in the manuscript verified **bit-exact** independently.
- **Major Issues Identified (`M1`–`M3`):**
  1. **`M1` — Theorem 2(i) false claim:** States *both* candidate CM curve orders $M_\pm = n + 1 \pm t$ satisfy $16 \mid M_\pm$. Because $M_+ + M_- = 2(n+1) \equiv 4 \pmod{128}$, **exactly one** satisfies $16 \mid M$ while its quadratic twist always satisfies $4 \parallel M$ (confirmed on the paper's own crown-jewel curve: $2^8 \mid M_-$, $M_+ \equiv 4 \pmod{16}$).
  2. **`M2` — Theorem 4 flawed proof step & inverted finite-curve factor:** The proof claims each slope $m \in \mathbb{F}_p$ has $n + O(1)$ collinear triples; the true mean is $n^2/p$ (with $\Theta(\sqrt{p})$ fluctuations and $N(0) = 2(n-1)$ or $0$). Consequently, the finite-curve leading factor is $\sqrt{n/p}$, **not** $\sqrt{p/n}$—cutting RMSE nearly $3\times$ across high-trace curves and matching the paper's own headline $p = 500{,}299$ empirical value (`+0.9982i` vs. true `+0.9987i` vs. paper's `+1.0013i`). Off-diagonal Fourier triple bounds are also omitted.
  3. **`M3` — Algorithm 3 (Line 6) stateful `k_esc` bug:** Leaving `k_esc` uninitialized/unscoped breaks history-independent 100% DP trail merging; should be stateless or scoped to `last_Pmin`.
- **Moderate Issues & Missing Derivations (`m1`–`m4`):**
  - `m1`: Two $0.5$–$0.8$ bit arithmetic mismatches in Proof of Proposition 1 ($2\sqrt{\pi q_{211}/2} = 2^{106.57} \ne 2^{107.07}$; $\sqrt{q_{472}} = 2^{235.97}$ missing $\pi$).
  - `m2`: Theorem 1(3) conflates 162 SqDH calls with 162–163 distinct powers (~136–137 from the $q_{108}$-chain alone under $M=2S$) and omits the divisor split and 14 extra pure squarings needed for 1-point Cheon ($2^{64.4715}$ at 201 SqDH).
  - `m3`: Theorem 5(2) cites $\Phi_2 \dots \Phi_{13}(x,0) \bmod p$ to exclude $j = 54000$, whereas $\Phi_2(X,0) = (X - 54000)^3$ always has $54000$ as a root; exclusion follows from $2 \nmid n$ / odd Frobenius conductor $v$.
  - `m4`: Two key Maurer–Wolf tricks (1-shot $\mu_{64}$-lookup Tonelli–Shanks at 331 SqDH and 7-SqDH/step Jacobi BSGS via 0-SqDH $D_a^2$) deserve explicit derivation, and Table 3 Stage 6's $+7$ SqDH anomaly (`347` vs. `340`) should be clarified.
- **Experimental Calibration:** On the live 5,951-SqDH witness ($k_{\text{bench}}$), Stage 8 hit at 7.6% of its half-range and lifted at $c = 0$, making observed work ($2^{28.98}$ ops, 165.62 s) 54.2% of the uniform-key expectation ($2^{29.87}$ ops, $\sim 305$ s, $\sim 6{,}282$ expected SqDH).
- **Security Context:** Neither the Cheon nor Maurer–Wolf results threaten standard unassisted `secp256k1` (Bitcoin/Ethereum/BIP32), which remains at $2^{127.03}$ classical security. Both attacks strictly require an auxiliary-input or black-box SqDH / non-linear polynomial oracle.

---

## Repository Structure

```text
.
├── README.md
├── paper1.pdf                                  # Reviewed manuscript (Cassandra A. Heart)
├── paper1_reviewers_notes.pdf                  # Typeset 5-page referee report
├── tex/
│   └── paper1_reviewers_notes.tex              # LaTeX source for the report
├── run_all_checks.py                           # Runs all verification scripts
├── requirements.txt                            # numpy (for FFT / Vieta checks)
└── scripts/
    ├── 01_verify_core_claims.py                # Factorizations, Table 2/3, App. B maps, Eq. (6), Thm 4/5/6
    ├── 02_verify_cheon_and_weber8.py           # Sliding-window SqDH chains, Thm 2(i) M+/M-, Thm 5 3-isogenies
    ├── 03_verify_isogenies_and_dft.py          # Frobenius conductor v, Thm 4 Fourier constants, Table 4 constants
    ├── 04_verify_slope_counts_and_chains.py    # N(m) per-slope triple variance, n-2 & Q addition chains
    ├── 05_verify_pade_and_slopes.py            # Exact N(m) for m != 0, Table 5 minimal Pade degree on (349, 313)
    ├── 06_verify_vieta_scaling.py              # Thm 4 sqrt(n/p) vs sqrt(p/n) RMSE proof across high-trace curves
    └── 07_verify_table3_expected_and_1pt_cheon.py  # Table 3 luck-factor & 1-pt Cheon (2^64.9426 -> 2^64.4715)
```

---

## Reproducing the Verification

```bash
pip install -r requirements.txt
python3 run_all_checks.py
```

All 256-bit elliptic-curve, factorization, birational-map, Cheon, and Maurer–Wolf witness checks run in pure Python stdlib; `numpy` is used for the DFT / Vieta third-moment numerical experiments (`01`, `03`, `04`, `05`, `06`).

To rebuild the PDF from LaTeX source:

```bash
pdflatex tex/paper1_reviewers_notes.tex
pdflatex tex/paper1_reviewers_notes.tex
```
