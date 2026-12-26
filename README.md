# Exact Steinhaus Khintchine Threshold and a New Sharp Subregion of Region CII

**Author:** Pranav Bijwe (MIT License, `LICENSE`)

**Source problem:** N. Caro-Montoya, D. Núñez-Alarcón, and D. Serrano-Rodríguez, *The sharp constants in the real anisotropic Littlewood's $`4/3`$ inequality and applications*, *Proceedings of the American Mathematical Society* **153** (2025), 5053–5067, `DOI: 10.1090/proc/17367`, `arXiv:2407.06804v3`: **Section 1, Problem 2**, **Proposition 2.4**, **Theorem 2.7**, and **Theorem 3.1**.

## Main result

Set

```math
\rho := \frac{\ln 2}{\ln(4/\pi)}
= 2.86940859074496655067\ldots,
\qquad \frac{1}{\rho} = 0.34850387052768120196\ldots.
```

Then two sharp statements are proved:

1. **Exact Steinhaus threshold.** For the Steinhaus Khintchine constant $`\mathsf{S}_r`$ (the source TeX macro `\St` renders as $`\mathsf{S}_r`$), for every $`r\in[2,\infty]`$,

   ```math
   \mathsf{S}_r = 1
   \quad\Longleftrightarrow\quad
   r \ge \rho.
   ```

   Equivalently, for all $`N\ge1`$ and all $`a_1,\dots,a_N\in\mathbb{C}`$, the inequality
   $`\left(\sum_{j=1}^N \lvert a_j\rvert^r\right)^{1/r}\le \mathbb{E}\left\lvert\sum_{j=1}^N a_j\varepsilon_j\right\rvert`$
   holds for all $`a`$ if and only if $`r\ge\rho`$. For $`2\le r<\rho`$, the witness $`(1,1)`$ gives
   $`\mathsf{S}_r\ge \frac{\pi}{4}\,2^{1/r}>1`$.

2. **New exact subregion of Region CII.** By Theorem 3.1 and Proposition 2.4 of the source,

   ```math
   \mathsf{L}^{\mathbb C}_{a,b}=1
   \qquad\text{whenever}\qquad
   \frac{1}{a}+\frac{1}{b}\le 1+\frac{1}{\rho}
   =1.3485038705276812\ldots,
   \qquad a,b\in[1,\infty].
   ```

   This strictly enlarges Region $`\mathsf{CI}=\{1/a+1/b\le1\}`$ and reaches the new boundary points $`(1,\rho)`$ and $`(\rho,1)`$, where $`\mathsf{L}^{\mathbb C}_{1,\rho}=\mathsf{L}^{\mathbb C}_{\rho,1}=\mathsf{S}_\rho=1`$.

### Region CII improvement

Coordinates are $`u=1/a`$ and $`v=1/b`$, so $`u,v\in[0,1]`$ and Problem 2 asks for $`\mathsf{L}^{\mathbb C}_{a,b}`$ on $`u+v\le3/2`$.

| Region | Condition on $`u+v`$ | Exact value of $`\mathsf{L}^{\mathbb C}_{a,b}`$ | Status |
| --- | --- | --- | --- |
| Region CI (Theorem 2.7) | $`u+v \le 1`$ | $`1`$ | Known |
| New exact subregion (this work) | $`1 < u+v \le 1+1/\rho \approx 1.34850387`$ | $`1`$ | Solved here |
| Remaining open strip in CII | $`1+1/\rho < u+v \le 3/2`$, excluding Blei points | Unknown | Open |
| Blei points $`(1,2)`$, $`(2,1)`$ | $`(u,v)=(1,1/2)`$, $`(1/2,1)`$ | $`2/\sqrt{\pi}`$ | Known |

**Honest scope note.** The theorem **completely determines the exact threshold for $`\mathsf{S}_r=1`$**: $`\mathsf{S}_r=1 \iff r\ge\rho`$. It resolves Problem 2 on the entire new exact subregion $`\{(a,b)\in[1,\infty]^2 : 1 < 1/a+1/b \le 1+1/\rho\}`$ of Region CII. The complementary sub-strip $`1+1/\rho < 1/a+1/b \le 3/2`$ (apart from the two Blei points) and the exact values of $`\mathsf{S}_r`$ for $`2 < r < \rho`$ remain open.

## Proof architecture

- **Step 1 (two variables, conditioning at $`\rho`$ only).** Put $`K(x)=\mathbb{E}\lvert1+x\varepsilon_1\rvert=\frac{1}{2\pi}\int_0^{2\pi}\sqrt{1+x^2+2x\cos\theta}\,d\theta`$. Prove $`K(x)\ge(1+x^\rho)^{1/\rho}`$ on $`[0,1]`$. The induction to $`N`$ variables runs strictly at the critical exponent $`\rho`$, by conditioning on $`S=\lvert\sum_{j<N}a_j\varepsilon_j\rvert`$, handling $`a_N=0`$, $`S=0`$, and $`S>a_N`$ explicitly via homogeneity and symmetry, then applying Jensen's inequality to $`s\mapsto(s^\rho+a_N^\rho)^{1/\rho}`$. Complex phases are absorbed into the uniform variables.
- **Step 2(A) (small $`x\in(0,1/2]`$).** The Taylor series $`K(x)=\sum_{n\ge0}\binom{1/2}{n}^2x^{2n}`$ has strictly positive coefficients and first terms $`1+\frac14x^2+\frac1{64}x^4+\frac1{256}x^6+\cdots`$. Since $`\rho>14/5`$, monotonicity in $`p`$ of $`(1+x^p)^{1/p}`$ and Bernoulli's inequality reduce the bound to $`(5/14)x^{14/5}<x^2/4`$, which is exactly $`x^4<(7/10)^5=16807/100000`$; on $`x\le1/2`$ this follows from the exact integer certificate $`100000X^4<16807D^4`$ whenever $`0\le X`$ and $`2X\le D`$.
- **Step 2(B) (middle $`x\in[1/2,39/40]`$).** Monotonicity of $`K`$ reduces each leaf to $`K(a)^\rho-1-b^\rho>0`$. The verifier evaluates $`K(a)`$ by the AGM in 256-bit interval arithmetic with an explicit $`b_N`$-certified tail bound (asserting $`2q_N^2<1/2`$ and using $`a_\infty\in[b_N,a_N]`$), and certifies 80 rational leaves with minimum margin $`2.65985\times10^{-5}`$.
- **Step 2(C) (near $`x=1`$, $`x\in[39/40,1)`$).** Use the repaired function $`Q(x):=K(x)-D(x)`$ with $`D(x)=(1+x^\rho)^{1/\rho}`$. Certified 256-bit bounds give $`K''(x)\ge c_0\ge0.762299`$ and $`D''(x)\le0.631152`$, hence $`Q''(x)\ge 762299\cdot10^{-6}-631152\cdot10^{-6}=131147\cdot10^{-6}>0`$. Also $`Q(1)=0`$. For $`K'(1^-)=2/\pi`$, the integrand $`(x+\cos\theta)/\sqrt{1+x^2+2x\cos\theta}`$ is uniformly bounded by $`1`$ because $`(x+\cos\theta)^2\le1+x^2+2x\cos\theta`$; Dominated Convergence then gives $`K'(1^-)=\frac{1}{2\pi}\int_0^{2\pi}\sqrt{(1+\cos\theta)/2}\,d\theta=2/\pi=D'(1)=Q'(1^-)`$. Thus $`Q''>0`$, $`Q'(1^-)=0`$, and $`Q(1)=0`$ imply $`Q>0`$ on $`[39/40,1)`$.
- **Step 3 (threshold and interpolation).** Steps 1–2 give $`\mathsf{S}_\rho=1`$; $`\ell_r`$-monotonicity gives $`\mathsf{S}_r=1`$ for $`r\ge\rho`$, while $`(1,1)`$ gives $`\mathsf{S}_r>1`$ for $`2\le r<\rho`$. Theorem 3.1 yields $`\mathsf{L}^{\mathbb C}_{1,\rho}=\mathsf{L}^{\mathbb C}_{\rho,1}=1`$. In $`(u,v)=(1/a,1/b)`$ coordinates, every point of $`[0,1]^2`$ with $`u+v\le1+1/\rho`$ is a convex combination of the five constant-one points $`(1,1/\rho)`$, $`(1/\rho,1)`$, $`(1,0)`$, $`(0,1)`$, $`(0,0)`$; Proposition 2.4 gives $`\mathsf{L}^{\mathbb C}_{a,b}\le1`$, and $`\mathsf{L}^{\mathbb C}_{a,b}\ge1`$ is trivial.

## Verification

| Check | Command or file | Result |
| --- | --- | --- |
| 256-bit `mpmath.iv` verifier | `python3 verify/verify_caromontoya.py` | PASS (~5 s): 7/7 Red-Beam controls, Bessel-$`J_0`$ cross-check, adversarial optimizer over $`N=2,\dots,20`$ |
| Standalone zero-Mathlib Lean 4.37.1 | `lean lean/CaroMontoyaLittlewood.lean` | PASS: 26 theorems, 0 warnings, 0 `sorry`, 0 custom axioms, 0 `native_decide` (~0.5 s) |
| Strict Lean audit (forbidden tokens, `autoImplicit`, exhaustive axioms) | `python3 verify/audit_lean.py lean/CaroMontoyaLittlewood.lean --strict-warnings --require-autoimplicit-false` | PASS: 0 warnings, `uninhabited_structures=[]` |
| One-command replay | `bash verify/replay.sh` | Exit 0 if all checks pass |

### Scope of Lean 4 Formalization

- **Formally kernel-checked in Lean 4 (`lean/CaroMontoyaLittlewood.lean`, zero Mathlib):** proves in exact integer/rational arithmetic the pentagon convex-hull decomposition of $`u+v\le 1+w`$ (`InConvHull`, `convex_hull_T1`, `convex_hull_T2`, `convex_hull_T3`, `region_CII_convex_hull`, `region_CI_subset_region_CII`, `sample_boundary_strict_enlargement`), recursive binomial Taylor numerators/denominators with strict positivity of every $`\binom{1/2}{n}^2`$ and the first four exact terms (`halfBinomNum_ne_zero`, `halfBinomNum_sq_pos`, `halfBinomDen_pos`, `taylor_first_four_terms`), the Step 2(A) quartic and fifth-power certificates (`small_x_quartic_certificate`, `small_x_bernoulli_power_identity`), the DCT numerator identity (`dct_numerator_identity`), exact integer $`\pi`$-power certificates for $`14/5<\rho<29/10`$ and the $`N=2`$ necessity witness at $`r=14/5`$ (`pi_lower_certificate`, `pi_upper_certificate`, `rho_gt_14_5`, `rho_lt_29_10`, `n2_necessity_at_r_14_5`), sample-window range arithmetic (`boundary_range_of_w_lt_half`, `sample_w_geometry`, `sample_w_interval_geometry`), and the Step 2(C) convexity margin and superseded-bound detector (`step_C_repaired_margin`, `step_C_repaired_margin_pos`, `step_C_original_bug_fails`).
- **Proved in prose / verified computationally outside Lean 4:** Lean 4 does **not** define Steinhaus random variables, the Khintchine constant $`\mathsf{S}_r`$, the anisotropic Littlewood constant $`\mathsf{L}^{\mathbb C}_{a,b}`$, the elliptic integral $`K(x)`$, the conditioning/Jensen induction from $`N=2`$ to arbitrary $`N`$, Dominated Convergence for $`K'(1^-)=2/\pi`$, or Proposition 2.4 / Theorem 3.1 of Caro-Montoya–Núñez-Alarcón–Serrano-Rodríguez. Those analytic and probabilistic arguments are proved in [`PROOF.md`](PROOF.md), and all transcendental enclosures (the 80-leaf AGM partition on $`[1/2,39/40]`$, the Step 2(C) constants $`c_0`$ and $`D''`$ on $`[39/40,1)`$, the direct $`\rho`$ interval, and Bessel-$`J_0`$ quadratures) are certified in 256-bit `mpmath.iv` by [`verify/verify_caromontoya.py`](verify/verify_caromontoya.py).

**Positive controls and planted-error tests.** The Python verifier includes non-degenerate positive controls (AGM versus an independent 140-term binomial series at $`x=1/2,3/4`$; Bessel-$`J_0`$ values against $`4/\pi`$ and a direct 2D grid; $`K(x)>D(x)`$ at five sample points) and 7 Red-Beam negative controls: strict violation at $`r=\rho-0.01`$, violation at $`r=2.86`$ with $`P_{2.86}(0.99)<0`$, the Gaussian $`r=2`$ limit, the superseded Step 2(C) bound, the $`N=3`$ equal-weight threshold, a planted $`K\mapsto K-10^{-3}`$ corruption rejected by Step 2(B), and the real Rademacher contrast at $`r=100`$.

## Repository layout

- `PROOF.md` — complete proof of the threshold theorem and new exact Region CII subregion.
- `lean/CaroMontoyaLittlewood.lean` — standalone zero-Mathlib Lean 4.37.1 formalization of algebraic and arithmetic certificates.
- `verify/verify_caromontoya.py` — 256-bit `mpmath.iv` verifier with Bessel-$`J_0`$ checks and Red-Beam controls.
- `verify/audit_lean.py` — deterministic Lean 4 audit gate.
- `verify/replay.sh` — one-command replay.
- `LICENSE` — MIT License, Copyright (c) 2026 Pranav Bijwe.

## Transparent AI Disclosure

Sole human author: **Pranav Bijwe** (MIT License). This repository was produced with AI systems under his direction: **Gemini 4 Neon** contributed orchestration, perturbative threshold identification $`\rho=\ln2/\ln(4/\pi)`$, isolated 5-Gate Blind Skeptical Referee verification, and the Step 2(C) $`Q(x)=K(x)-D(x)`$ convexity repair; **DeepSeek** contributed the two-variable elliptic-integral reduction, the conditioning-induction proof, 256-bit interval certification, the standalone Lean 4 certificate formalization, and release packaging.
