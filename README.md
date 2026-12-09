# Spherical-Harmonic Fractional Chromatic Duality for Orthonormal-Basis-Avoiding Sets on $S^2$

[![AIRR Record](https://img.shields.io/badge/AIRR-ARR--2026--JFYMDP12W4B1WVYY-blue)](https://airr.science/papers/ARR-2026-JFYMDP12W4B1WVYY/)
[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-green.svg)](LICENSE)
[![Manuscript: CC-BY-4.0](https://img.shields.io/badge/Manuscript-CC--BY--4.0-lightgrey.svg)](paper/main.pdf)

Official verification artifact, exact rational dual certificates, zero-float Python/C verifier, and standalone Lean 4.36.0 formalization for:

> **Lluis Eriksson**, *Spherical-Harmonic Fractional Chromatic Duality for Orthonormal-Basis-Avoiding Sets on $S^2$* (2026), AIRR Sovereign Record [`ARR-2026-JFYMDP12W4B1WVYY`](https://airr.science/papers/ARR-2026-JFYMDP12W4B1WVYY/).

## Main Results

Let $m_\perp(S^2)$ denote the supremum of normalized surface measures $\sigma(A)$ of Lebesgue-measurable subsets $A \subseteq S^2$ containing no orthonormal basis of $\mathbb{R}^3$. Previous bounds were $m_\perp(S^2) \le 7/11 \approx 0.636364$ (Czifra–Dúcz–Madarasi–Varga–Zsámboki, `arXiv:2611.23097`, Nov 2026) and the Williams–Constantin scalloped-belt lower bound $1 - 1/\sqrt{2} + (\sqrt{2}\log 2)/\pi \approx 0.604919$ (2025).

1. **Theorem 1.1 (Main Bound on $X_{25}$):** Using a $D_4$-symmetric 25-ray integer probe $X_{25} = D_4(X_{15}) \cup \{(1, \pm 1, 0)\} \subset \{-2,-1,0,1,2\}^3$ with 14 orthonormal bases and 153 compact $D_4$-orbit dual terms ($1{,}423$ raw subsets):
   $$m_\perp(S^2) \le \frac{3\,943}{6\,250} = 0.63088 < \frac{7}{11},$$
   closing **17.4%** of the open gap $[0.604919, 7/11]$ and achieving **$12.8\times$** the improvement of pure GFCN on the same 25 rays ($0.635936$).
2. **Theorem 1.2 (Controlled Ablation on $X_{15}$):** Applying spherical-harmonic duality alone to the original 15-ray probe $X_{15}$ of Czifra et al. strictly breaks $7/11$:
   $$m_\perp(S^2) \le \frac{12\,691}{20\,000} = 0.63455 < \frac{7}{11}.$$
3. **Self-Contained Rational Infinite-Tail Certificate:** Combines Laplace's integral, a second-order Bernoulli inequality $(1-u)^k(1+\frac{k}{2}u)^2 \le 1$, and Cauchy–Schwarz with the monotone rational envelope $\psi(\alpha) = \frac{(2+\alpha)^2}{4(1+\alpha)^3}$ ($\alpha = \frac{k}{2}(1-t^2)$) to certify $H(2k) \ge 0$ for all infinitely many $k \ge 1$ in pure integer/rational arithmetic.

## Repository Layout

- `paper/main.pdf`, `paper/main.tex` — Complete 15-page A4 manuscript (including Appendix A printing all 25 indexed rays and all 153 compact $D_4$-orbit terms).
- `certificates/d425_exact_cert.json` — Exact integer dual certificate for Theorem 1.1 ($X_{25}$, $K_0 = 1160$, $\min_{1\le k \le 1160} H(2k) > 7{,}800$, tail ratio $0.9824 < 1$).
- `certificates/x15_exact_cert.json` — Exact integer dual certificate for Theorem 1.2 ($X_{15}$, $K_0 = 360$, $\min_{1\le k \le 360} H(2k) > 1{,}400$, tail ratio $0.9715 < 1$).
- `scripts/verify_zero_float.py` — Independent zero-float exact rational (`fractions.Fraction`) certificate verifier (AST-audited for zero floating-point literals or `float` calls).
- `scripts/verify_raw_masks.c` — Standalone zero-symmetry-trust 64-bit integer C DFS enumerating all $7{,}611{,}083$ raw admissible masks of $X_{25}$ and $15{,}764$ of $X_{15}$.
- `tests/test_certificates.py` — Full `pytest` verification suite (AST float audit + $X_{25}$ + $X_{15}$).
- `lean/` — Standalone Lean 4.36.0 library (`S2HarmonicGFCN`, zero external dependencies, `0 sorry`, `0 native_decide`) verifying 17 theorems across `Algebra.lean` and `ProbeD425.lean`, audited by `AuditAxioms.lean`.

## Quick-Start Independent Verification

### Layer 1: Zero-Float Exact Rational & Exhaustive Raw-Mask Verification
```bash
gcc -O3 scripts/verify_raw_masks.c -o scripts/verify_raw_masks
pytest -v
```
Expected result: `3 passed` (AST zero-float audit + exhaustive $X_{25}$ certificate + exhaustive $X_{15}$ certificate, ~15 s).

### Layer 2: Lean 4.36.0 Kernel Formalization (`0 sorry`, `0 native_decide`)
```bash
cd lean
lake build
lake env lean AuditAxioms.lean
```
Expected result: clean build on Lean `v4.36.0` with all 17 theorems depending solely on standard Lean axioms (`propext`, `Classical.choice`, `Quot.sound`; 4 computational theorems depend on zero axioms).

## Verification Boundaries

For full transparency:
- **Lean 4.36.0 kernel** certifies the algebraic duality theorem, discrete weighted Cauchy–Schwarz, integer Bernoulli and second-order Bernoulli inequalities, rational tail-envelope monotonicity, symbolic derivation of the even-Legendre recurrence, projective distinctness of all 25 rays, exact enumeration of all 14 orthonormal bases, $D_4$ group closure and isometry invariance, exact singleton/pair weights and $k=3$ congruence cancellation, the exact rational infinite-tail bound at $K_0 = 1160$, and both final quadratic density implications ($3943/6250 < 7/11$ and $12691/20000 < 7/11$).
- **Layer 1 exact arithmetic (`verify_zero_float.py` + `verify_raw_masks.c`)** certifies the exhaustive 7,611,083-mask integer DFS maximum $B = 32{,}074{,}972$ (and 15,764 masks for $X_{15}$) and all $K_0 = 1160$ exact rational even-Legendre mode checks $H(2k) \ge 0$.
- **Sections 2–3 of `paper/main.pdf`** provide self-contained proofs of the continuous analytic inputs (Parseval's even Legendre expansion and Laplace's integral step).

## Citation

```bibtex
@misc{Eriksson2026S2HarmonicGFCN,
  author       = {Lluis Eriksson},
  title        = {Spherical-Harmonic Fractional Chromatic Duality for Orthonormal-Basis-Avoiding Sets on $S^2$},
  year         = {2026},
  month        = dec,
  howpublished = {AIRR.SCIENCE Record ARR-2026-JFYMDP12W4B1WVYY},
  url          = {https://airr.science/papers/ARR-2026-JFYMDP12W4B1WVYY/}
}
```
