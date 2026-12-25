/-
  CaroMontoyaLittlewood.lean

  Standalone, zero-Mathlib Lean 4.37.1 formalization of the exact algebraic,
  arithmetic, and structural pillars in the proof of:

    * Exact Steinhaus Khintchine threshold:
          S_r = 1  <==>  r >= rho := ln(2) / ln(4/pi) = 2.8694085907...,
      with S_r = L^C_{1,r} = L^C_{r,1} in the notation of
      N. Caro-Montoya, D. Nunez-Alarcon, D. Serrano-Rodriguez,
      "The sharp constants in the real anisotropic Littlewood's 4/3
       inequality and applications", Proc. Amer. Math. Soc. 153 (2025),
      5053-5067, DOI: 10.1090/proc/17367, arXiv:2407.06804v3,
      Section 1 Problem 2, Proposition 2.4, Theorem 2.7, Theorem 3.1.

    * New exact subregion of Region CII:
          L^C_{a,b} = 1  whenever  1/a + 1/b <= 1 + 1/rho.

  What is kernel-checked here (exact Int / Nat arithmetic, no floats):
    1. Exact rational convex-hull geometry: every rational point
       (u,v) = (U/D, V/D) in [0,1]^2 with u + v <= 1 + w, w = W/D in (0,1),
       is an explicit convex combination (cleared-denominator integer
       weights) of the five constant-one points
          (1,w), (w,1), (1,0), (0,1), (0,0).
       This is the finite geometry behind Proposition 2.4 interpolation.
       Consequences: strict enlargement of Region CI (u+v <= 1) and the
       exact boundary point (1,w) = (D,W)/D being strictly outside CI.
    2. Exact Taylor coefficients of K(x) = sum_{n>=0} binom(1/2,n)^2 x^{2n}:
       recursive integer numerator/denominator, nonvanishing and square
       positivity for ALL n >= 0, and the first four exact terms
       1, (1/4)x^2, (1/64)x^4, (1/256)x^6.
    3. Exact rational power certificate for Step 2(A) on (0, 1/2]:
       if 0 <= X and 2X <= D (so 0 <= X/D <= 1/2), then
          100000 * X^4 < 16807 * D^4,
       equivalently x^4 < (7/10)^5, and the fifth-power identity
          20^5 * 16807 = 14^5 * 100000.
       Together these clear denominators in (5/14) x^{14/5} < x^2/4.
    4. Exact pi-power certificates for the rigorous bracket
          14/5 < rho < 29/10,
       using 314159/100000 < pi < 31416/10000:
          32 * 314159^14 > 4^14 * 100000^14   (rho > 14/5),
          1024 * 31416^29 < 4^29 * 10000^29   (rho < 29/10).
       The first certificate simultaneously proves the N = 2 necessity
       witness at r = 14/5: (pi/4) * 2^{5/14} > 1.
    5. Exact rational sample-window geometry for w0 = 3485/10000:
       0 < w0 < 1/2 and 1 < 1 + w0 < 3/2.
    6. Step 2(C) repaired convexity certificate:
          762299 - 631152 = 131147 > 0
       (the certified Q'' margin) and the original erroneous P'' bound
       detector: 287 * (7623 + 10000 - 28694) = -3177377 < -3176749 < 0.
    7. Algebraic numerator identity behind the Dominated Convergence
       justification of K'(1-) = 2/pi:
          (1 + x^2 + 2*x*c) - (x + c)^2 = 1 - c^2.

  The transcendental enclosures themselves (AGM tail bound on [1/2, 39/40],
  c_0 and D'' constants on [39/40, 1], and the 256-bit rho interval) are
  certified separately by verify/verify_caromontoya.py in 256-bit mpmath.iv.

  No sorry, no custom axioms, no native_decide, no Mathlib, zero warnings.
-/

set_option autoImplicit false

namespace CaroMontoyaLittlewood

/-! ## 1. Exact rational convex-hull geometry of Region CII -/

/-- A scaled rational point `(u,v) = (U/D, V/D)` lies in the convex hull of
the five vertices `(D,0)/D = (1,0)`, `(D,W)/D = (1,w)`, `(W,D)/D = (w,1)`,
`(0,D)/D = (0,1)`, and `(0,0)`. The weights `a,b,c,d,e` have common positive
denominator `N` and are nonnegative integers. -/
def InConvHull (D W U V : Int) : Prop :=
  ∃ a b c d e N : Int,
    0 < N ∧ 0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c ∧ 0 ≤ d ∧ 0 ≤ e ∧
    a + b + c + d + e = N ∧
    a * D + b * D + c * W = N * U ∧
    b * W + c * D + d * D = N * V

/-- Triangle `O A B` with `A = (1,0)`, `B = (1,w)`: condition `v <= w u`. -/
theorem convex_hull_T1 (D W U V : Int) (hD : 0 < D) (hW : 0 < W)
    (_hU : 0 ≤ U) (hU1 : U ≤ D) (hV : 0 ≤ V) (h : V * D ≤ W * U) :
    InConvHull D W U V := by
  have hUW : V * D ≤ U * W := by grind
  refine ⟨U * W - V * D, V * D, 0, 0, (D - U) * W, D * W,
    ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact Int.mul_pos hD hW
  · omega
  · exact Int.mul_nonneg hV (Int.le_of_lt hD)
  · omega
  · omega
  · exact Int.mul_nonneg (by omega) (Int.le_of_lt hW)
  · grind
  · grind
  · grind

/-- Triangle `O C D` with `C = (w,1)`, `D = (0,1)`: condition `u <= w v`. -/
theorem convex_hull_T3 (D W U V : Int) (hD : 0 < D) (hW : 0 < W)
    (hU : 0 ≤ U) (_hV : 0 ≤ V) (hV1 : V ≤ D) (h : U * D ≤ W * V) :
    InConvHull D W U V := by
  have hVW : U * D ≤ V * W := by grind
  refine ⟨0, 0, U * D, V * W - U * D, (D - V) * W, D * W,
    ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact Int.mul_pos hD hW
  · omega
  · omega
  · exact Int.mul_nonneg hU (Int.le_of_lt hD)
  · omega
  · exact Int.mul_nonneg (by omega) (Int.le_of_lt hW)
  · grind
  · grind
  · grind

/-- Central triangle `O B C` with `B = (1,w)`, `C = (w,1)`: condition
`v >= w u`, `u >= w v`, and `u + v <= 1 + w`. -/
theorem convex_hull_T2 (D W U V : Int) (hD : 0 < D) (hW : 0 < W) (hWD : W < D)
    (_hV : 0 ≤ V) (_hU : 0 ≤ U) (h1 : W * U < V * D) (h2 : W * V < U * D)
    (hsum : U + V ≤ D + W) :
    InConvHull D W U V := by
  have hDW : 0 < D - W := by omega
  have hDpW : 0 < D + W := by omega
  have hNpos : 0 < D * D - W * W := by
    have heq : D * D - W * W = (D - W) * (D + W) := by grind
    rw [heq]
    exact Int.mul_pos hDW hDpW
  refine ⟨0, U * D - W * V, V * D - W * U, 0, (D + W - U - V) * (D - W),
    D * D - W * W, hNpos, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · omega
  · omega
  · omega
  · omega
  · exact Int.mul_nonneg (by omega) (by omega)
  · grind
  · grind
  · grind

/-- **Exact pentagon convex-hull theorem.** Every rational point in
`[0,1]^2` with `u + v <= 1 + w`, for `w = W/D` with `0 < w < 1` (and in
particular every `w` with `0 < w < 1/2`), is a convex combination of
`(1,w)`, `(w,1)`, `(1,0)`, `(0,1)`, and `(0,0)`. -/
theorem region_CII_convex_hull (D W U V : Int) (hD : 0 < D) (hW : 0 < W)
    (hWD : W < D) (hU : 0 ≤ U) (hU1 : U ≤ D) (hV : 0 ≤ V) (hV1 : V ≤ D)
    (hsum : U + V ≤ D + W) : InConvHull D W U V := by
  by_cases h1 : V * D ≤ W * U
  · exact convex_hull_T1 D W U V hD hW hU hU1 hV h1
  · by_cases h2 : U * D ≤ W * V
    · exact convex_hull_T3 D W U V hD hW hU hV hV1 h2
    · exact convex_hull_T2 D W U V hD hW hWD hV hU (by omega) (by omega) hsum

/-- Strict enlargement of Region CI: every point of `u + v <= 1` also lies
in the new convex hull whenever `w > 0`. -/
theorem region_CI_subset_region_CII (D W U V : Int) (hD : 0 < D) (hW : 0 < W)
    (hWD : W < D) (hU : 0 ≤ U) (hU1 : U ≤ D) (hV : 0 ≤ V) (hV1 : V ≤ D)
    (hCI : U + V ≤ D) : InConvHull D W U V := by
  apply region_CII_convex_hull D W U V hD hW hWD hU hU1 hV hV1
  omega

/-- Positive boundary control and strictness: at `w0 = 3485/10000`,
the boundary point `(1,w0) = (10000,3485)/10000` lies in the new hull
and is strictly outside Region CI (`u + v = 13485/10000 > 1`). -/
theorem sample_boundary_strict_enlargement :
    InConvHull 10000 3485 10000 3485 ∧ ¬ (10000 + 3485 ≤ 10000) := by
  constructor
  · apply region_CII_convex_hull <;> decide
  · decide

/-! ## 2. Exact binomial Taylor coefficients and Step 2(A) certificate -/

/-- Numerator of `binom(1/2, n)`: `binom(1/2,n) = halfBinomNum n / halfBinomDen n`. -/
def halfBinomNum : Nat → Int
  | 0 => 1
  | n + 1 => halfBinomNum n * (1 - 2 * (n : Int))

/-- Denominator of `binom(1/2, n)`. -/
def halfBinomDen : Nat → Nat
  | 0 => 1
  | n + 1 => halfBinomDen n * (2 * (n + 1))

theorem halfBinomNum_ne_zero : ∀ n : Nat, halfBinomNum n ≠ 0 := by
  intro n
  induction n with
  | zero => decide
  | succ n ih =>
      have hfac : (1 : Int) - 2 * (n : Int) ≠ 0 := by omega
      simp only [halfBinomNum]
      exact Int.mul_ne_zero ih hfac

/-- Every Taylor coefficient `binom(1/2,n)^2` has strictly positive numerator. -/
theorem halfBinomNum_sq_pos (n : Nat) :
    0 < halfBinomNum n * halfBinomNum n := by
  rcases Int.lt_or_gt_of_ne (halfBinomNum_ne_zero n) with h | h
  · exact Int.mul_pos_of_neg_of_neg h h
  · exact Int.mul_pos h h

theorem halfBinomDen_pos : ∀ n : Nat, 0 < halfBinomDen n := by
  intro n
  induction n with
  | zero => decide
  | succ n ih =>
      simp only [halfBinomDen]
      exact Nat.mul_pos ih (by omega)

theorem halfBinomNum_two : halfBinomNum 2 = -1 := by decide

theorem halfBinomDen_two : halfBinomDen 2 = 8 := by decide

/-- Exact first four Taylor coefficients of
`K(x) = sum_{n>=0} binom(1/2,n)^2 x^{2n}`, cleared of denominators:
`1`, `1/4`, `1/64`, `1/256`. -/
theorem taylor_first_four_terms :
    halfBinomNum 0 * halfBinomNum 0 * 1 = halfBinomDen 0 * halfBinomDen 0 ∧
    halfBinomNum 1 * halfBinomNum 1 * 4 = halfBinomDen 1 * halfBinomDen 1 ∧
    halfBinomNum 2 * halfBinomNum 2 * 64 = halfBinomDen 2 * halfBinomDen 2 ∧
    halfBinomNum 3 * halfBinomNum 3 * 256 = halfBinomDen 3 * halfBinomDen 3 := by
  decide

/-- Exact integer certificate for `x^4 < (7/10)^5` on `0 <= x <= 1/2`.
If `x = X/D` with `0 <= X` and `2X <= D`, then
`100000 * X^4 < 16807 * D^4`, i.e. `x^4 < 16807/100000 = (7/10)^5`.
This clears denominators in `(5/14) x^{14/5} < x^2/4` on `(0, 1/2]`. -/
theorem small_x_quartic_certificate (X D : Int) (hD : 0 < D) (hX : 0 ≤ X)
    (h2X : 2 * X ≤ D) :
    100000 * X^4 < 16807 * D^4 := by
  have h2X0 : 0 ≤ 2 * X := by omega
  have hpow2 : (2 * X) * (2 * X) ≤ D * D :=
    Int.mul_self_le_mul_self h2X0 h2X
  have hsq0 : 0 ≤ (2 * X) * (2 * X) := Int.mul_nonneg h2X0 h2X0
  have hpow4 : ((2 * X) * (2 * X)) * ((2 * X) * (2 * X)) ≤ (D * D) * (D * D) :=
    Int.mul_self_le_mul_self hsq0 hpow2
  have hmul : (6250 : Int) * (((2 * X) * (2 * X)) * ((2 * X) * (2 * X)))
      ≤ 6250 * ((D * D) * (D * D)) :=
    Int.mul_le_mul_of_nonneg_left hpow4 (by decide)
  have hD2 : 0 < D * D := Int.mul_pos hD hD
  have hD4pos : 0 < (D * D) * (D * D) := Int.mul_pos hD2 hD2
  have hstrict : (6250 : Int) * ((D * D) * (D * D)) < 16807 * ((D * D) * (D * D)) :=
    Int.mul_lt_mul_of_pos_right (by decide) hD4pos
  calc
    100000 * X^4 = 6250 * (((2 * X) * (2 * X)) * ((2 * X) * (2 * X))) := by grind
    _ ≤ 6250 * ((D * D) * (D * D)) := hmul
    _ < 16807 * ((D * D) * (D * D)) := hstrict
    _ = 16807 * D^4 := by grind

/-- Exact fifth-power reduction identity: comparing `(5/14)x^{14/5}` with
`x^2/4` by fifth powers changes the constant `20^5` into `14^5`, and
`20^5 * 16807 = 14^5 * 100000`. -/
theorem small_x_bernoulli_power_identity :
    (20 : Nat)^5 * 16807 = (14 : Nat)^5 * 100000 ∧
    (20 : Nat)^5 = 3200000 ∧ (14 : Nat)^5 = 537824 := by decide

/-! ## 3. Dominated Convergence identity, rho brackets, and Step 2(C) -/

/-- Algebraic numerator identity behind the uniform bound
`|x + cos theta| / sqrt(1 + x^2 + 2x cos theta) <= 1`. -/
theorem dct_numerator_identity (x c : Int) :
    (1 + x^2 + 2 * x * c) - (x + c)^2 = 1 - c^2 := by grind

/-- Exact integer certificate `rho > 14/5`, using `pi > 314159/100000`:
`32 * pi^14 > 4^14` is implied by the displayed integer inequality. -/
theorem pi_lower_certificate :
    (32 : Nat) * 314159^14 > (4 : Nat)^14 * (100000 : Nat)^14 := by decide

/-- Exact integer certificate `rho < 29/10`, using `pi < 31416/10000`:
`1024 * pi^29 < 4^29` is implied by the displayed integer inequality. -/
theorem pi_upper_certificate :
    (1024 : Nat) * 31416^29 < (4 : Nat)^29 * (10000 : Nat)^29 := by decide

theorem rho_gt_14_5 :
    (32 : Nat) * 314159^14 > (4 : Nat)^14 * (100000 : Nat)^14 :=
  pi_lower_certificate

theorem rho_lt_29_10 :
    (1024 : Nat) * 31416^29 < (4 : Nat)^29 * (10000 : Nat)^29 :=
  pi_upper_certificate

/-- Same certificate as `rho > 14/5`, read as the `N = 2` necessity witness
at `r = 14/5`: `2^{5/14} > 4/pi`, hence `(pi/4) * 2^{5/14} > 1`. -/
theorem n2_necessity_at_r_14_5 :
    (32 : Nat) * 314159^14 > (4 : Nat)^14 * (100000 : Nat)^14 :=
  pi_lower_certificate

/-- Boundary range for any `w = W/D` in `(0, 1/2)` (in particular for the
sample window `3485/10000 < w < 3486/10000`): in cleared integer form
`1 < 1 + w < 3/2`, i.e. `D < D + W` and `2(D + W) < 3D`. -/
theorem boundary_range_of_w_lt_half (D W : Int) (_hD : 0 < D) (hW : 0 < W)
    (h2W : 2 * W < D) :
    D < D + W ∧ 2 * (D + W) < 3 * D := by
  constructor <;> omega

/-- Exact rational window for the sample value `w0 = 3485/10000`:
`0 < w0 < 1/2` and `1 < 1 + w0 < 3/2`. -/
theorem sample_w_geometry :
    (0 : Int) < 3485 ∧ 3485 < 10000 ∧ 2 * 3485 < 10000 ∧
    10000 < 10000 + 3485 ∧ 2 * (10000 + 3485) < 3 * 10000 := by decide

/-- Any rational `w = W/D` in the window `3485/10000 < w < 3486/10000`
satisfies `0 < w < 1/2` and hence `1 < 1 + w < 3/2`. -/
theorem sample_w_interval_geometry (W D : Int) (hD : 0 < D)
    (hlo : 3485 * D < 10000 * W) (hhi : 10000 * W < 3486 * D) :
    0 < W ∧ 2 * W < D ∧ D < D + W ∧ 2 * (D + W) < 3 * D := by
  have hW : 0 < W := by omega
  have h2W : 2 * W < D := by omega
  exact ⟨hW, h2W, boundary_range_of_w_lt_half D W hD hW h2W⟩

/-- Exact Step 2(C) repaired convexity margin:
`0.762299 - 0.631152 = 0.131147 > 0`. -/
theorem step_C_repaired_margin :
    (762299 : Int) - 631152 = 131147 := by decide

theorem step_C_repaired_margin_pos :
    (0 : Int) < 762299 - 631152 := by decide

/-- Exact rational detector showing that the original `P''` argument
(which subtracted `D''` instead of `(D^rho)''`) fails: the upper bound
`2.87 * (0.7623 - 2.8694 + 1) = -3177377/10^6 < -3.176749 < 0`. -/
theorem step_C_original_bug_fails :
    (287 : Int) * (7623 + 10000 - 28694) = -3177377 ∧
    (-3177377 : Int) < -3176749 := by decide

end CaroMontoyaLittlewood
