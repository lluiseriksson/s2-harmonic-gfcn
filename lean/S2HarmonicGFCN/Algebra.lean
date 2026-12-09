/-
  S2HarmonicGFCN/Algebra.lean
  Zero-sorry, zero-native_decide, zero-external-dependency Lean 4.36.0 formalization
  of the algebraic backbone of Spherical-Harmonic Geometric Fractional Chromatic Duality on S^2.
-/

namespace S2HarmonicGFCN

/-- Every integer square is nonnegative. -/
theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have h1 : 0 ≤ -x := by omega
    have h2 : (-x) * (-x) = x * x := by grind
    rw [← h2]
    exact Int.mul_nonneg h1 h1

/-- Cancellation of a strictly positive integer factor from a product inequality. -/
theorem int_nonneg_of_mul_nonneg_left {a x : Int} (ha : 0 < a) (hax : 0 ≤ a * x) : 0 ≤ x := by
  by_cases hx : 0 ≤ x
  · exact hx
  · have hneg : 0 < a * (-x) := Int.mul_pos ha (by omega)
    have : a * (-x) = -(a * x) := by grind
    omega

/-- Exact step lemma for weighted Cauchy-Schwarz over Int. -/
theorem cs_step (a s c w b : Int) (ha : 0 ≤ a) (hc : 0 ≤ c) (hw : 0 ≤ w)
    (hcs : s * s ≤ a * c) :
    (s + w * b) * (s + w * b) ≤ (a + w) * (c + w * (b * b)) := by
  by_cases ha0 : a = 0
  · subst ha0
    have hs0 : s = 0 := by
      have hsq := int_sq_nonneg s
      have h0 : s * s = 0 := by omega
      rcases Int.mul_eq_zero.mp h0 with h | h <;> exact h
    subst hs0
    have hwc : 0 ≤ w * c := Int.mul_nonneg hw hc
    have hid : (0 + w) * (c + w * (b * b)) - (0 + w * b) * (0 + w * b) = w * c := by grind
    omega
  · have hap : 0 < a := by omega
    have hid :
        a * ((a + w) * (c + w * (b * b)) - (s + w * b) * (s + w * b))
        = (a + w) * (a * c - s * s) + w * ((a * b - s) * (a * b - s)) := by grind
    have hterm1 : 0 ≤ (a + w) * (a * c - s * s) :=
      Int.mul_nonneg (by omega) (by omega)
    have hterm2 : 0 ≤ w * ((a * b - s) * (a * b - s)) :=
      Int.mul_nonneg hw (int_sq_nonneg (a * b - s))
    have hprod : 0 ≤ a * ((a + w) * (c + w * (b * b)) - (s + w * b) * (s + w * b)) := by
      rw [hid]; omega
    have hdiff := int_nonneg_of_mul_nonneg_left hap hprod
    omega

/-- Weighted Cauchy-Schwarz over lists of (weight, value) integer pairs. -/
def sumW : List (Int × Int) → Int
  | [] => 0
  | (w, _) :: xs => w + sumW xs

def sumWB : List (Int × Int) → Int
  | [] => 0
  | (w, b) :: xs => w * b + sumWB xs

def sumWB2 : List (Int × Int) → Int
  | [] => 0
  | (w, b) :: xs => w * (b * b) + sumWB2 xs

def allNonnegW : List (Int × Int) → Prop
  | [] => True
  | (w, _) :: xs => 0 ≤ w ∧ allNonnegW xs

theorem sumW_nonneg : ∀ xs, allNonnegW xs → 0 ≤ sumW xs
  | [], _ => by decide
  | (w, _) :: xs, ⟨hw, hxs⟩ => by
      simp [sumW]
      have ih := sumW_nonneg xs hxs
      omega

theorem sumWB2_nonneg : ∀ xs, allNonnegW xs → 0 ≤ sumWB2 xs
  | [], _ => by decide
  | (w, b) :: xs, ⟨hw, hxs⟩ => by
      simp [sumWB2]
      have h1 : 0 ≤ w * (b * b) := Int.mul_nonneg hw (int_sq_nonneg b)
      have ih := sumWB2_nonneg xs hxs
      omega

theorem cauchy_schwarz_int : ∀ xs, allNonnegW xs → sumWB xs * sumWB xs ≤ sumW xs * sumWB2 xs
  | [], _ => by decide
  | (w, b) :: xs, ⟨hw, hxs⟩ => by
      simp only [sumW, sumWB, sumWB2]
      have ih := cauchy_schwarz_int xs hxs
      have ha := sumW_nonneg xs hxs
      have hc := sumWB2_nonneg xs hxs
      have hstep := cs_step (sumW xs) (sumWB xs) (sumWB2 xs) w b ha hc hw ih
      grind

/-- Nonnegativity of powers of nonnegative integers. -/
theorem int_pow_nonneg (a : Int) (ha : 0 ≤ a) : ∀ n : Nat, 0 ≤ a ^ n
  | 0 => by simp
  | n + 1 => by
      rw [Int.pow_succ]
      exact Int.mul_nonneg (int_pow_nonneg a ha n) ha

/-- Exact integer formulation of Bernoulli's inequality:
    for all k : Nat and integers a >= 0, b >= 0,
    (a + k * b) * a^k <= (a + b)^k * a. -/
theorem bernoulli_int (k : Nat) (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a + (k : Int) * b) * a ^ k ≤ (a + b) ^ k * a := by
  induction k with
  | zero => simp
  | succ n ih =>
      have hpow : 0 ≤ a ^ n := int_pow_nonneg a ha n
      have hab : 0 ≤ a + b := by omega
      have h1 : (a + (n : Int) * b) * a ^ n * (a + b) ≤ (a + b) ^ n * a * (a + b) :=
        Int.mul_le_mul_of_nonneg_right ih hab
      have hnb2 : 0 ≤ (n : Int) * (b * b) * a ^ n :=
        Int.mul_nonneg (Int.mul_nonneg (Int.natCast_nonneg n) (int_sq_nonneg b)) hpow
      have h2 : (a + ((n + 1 : Nat) : Int) * b) * a ^ (n + 1) + (n : Int) * (b * b) * a ^ n
                = (a + (n : Int) * b) * a ^ n * (a + b) := by
        rw [Int.pow_succ, Int.natCast_succ]; grind
      have h3 : (a + b) ^ n * a * (a + b) = (a + b) ^ (n + 1) * a := by
        rw [Int.pow_succ]; grind
      omega

/-- One-step quadratic-Bernoulli base factor:
    (1 - u) * (1 + u/2)^2 <= 1 in cleared-denominator form for u = p/q in [0, 1]. -/
theorem second_order_base_step (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (q - p) * ((2 * q + p) * (2 * q + p)) ≤ 4 * (q * q * q) := by
  have h1 : 0 ≤ 3 * q * (p * p) := Int.mul_nonneg (by omega) (int_sq_nonneg p)
  have h2 : 0 ≤ p * (p * p) := Int.mul_nonneg hp (int_sq_nonneg p)
  have hid : (q - p) * ((2 * q + p) * (2 * q + p)) + 3 * q * (p * p) + p * (p * p)
             = 4 * (q * q * q) := by grind
  omega

/-- Combined k-th power second-order Bernoulli inequality (cleared denominators):
    for all k : Nat and 0 <= p <= q (u = p/q in [0, 1]),
      (1 - u)^k * (1 + k*u/2)^2 <= 1. -/
theorem second_order_bernoulli_int (k : Nat) (p q : Int) (hp : 0 ≤ p) (hpq : p ≤ q) :
    (q - p) ^ k * ((2 * q + (k : Int) * p) * (2 * q + (k : Int) * p))
    ≤ q ^ k * ((2 * q) * (2 * q)) := by
  have hq : 0 ≤ q := by omega
  have hqp : 0 ≤ q - p := by omega
  have hbase : (q - p) * ((2 * q + p) * (2 * q + p)) ≤ q * ((2 * q) * (2 * q)) := by
    have h := second_order_base_step p q hp hq
    have : 4 * (q * q * q) = q * ((2 * q) * (2 * q)) := by grind
    omega
  have hpow_step : ∀ m : Nat,
      (q - p) ^ m * ((2 * q + p) ^ m * (2 * q + p) ^ m)
      ≤ q ^ m * ((2 * q) ^ m * (2 * q) ^ m) := by
    intro m
    induction m with
    | zero => simp
    | succ r ihr =>
        have hL0 : 0 ≤ (q - p) ^ r * ((2 * q + p) ^ r * (2 * q + p) ^ r) :=
          Int.mul_nonneg (int_pow_nonneg _ hqp r) (int_sq_nonneg _)
        have hB0 : 0 ≤ q * ((2 * q) * (2 * q)) :=
          Int.mul_nonneg hq (int_sq_nonneg _)
        have m1 := Int.mul_le_mul_of_nonneg_left hbase hL0
        have m2 := Int.mul_le_mul_of_nonneg_right ihr hB0
        have e1 : (q - p) ^ (r + 1) * ((2 * q + p) ^ (r + 1) * (2 * q + p) ^ (r + 1))
                  = (q - p) ^ r * ((2 * q + p) ^ r * (2 * q + p) ^ r)
                    * ((q - p) * ((2 * q + p) * (2 * q + p))) := by
          rw [Int.pow_succ, Int.pow_succ]; grind
        have e2 : q ^ (r + 1) * ((2 * q) ^ (r + 1) * (2 * q) ^ (r + 1))
                  = q ^ r * ((2 * q) ^ r * (2 * q) ^ r) * (q * ((2 * q) * (2 * q))) := by
          rw [Int.pow_succ, Int.pow_succ]; grind
        omega
  have hbern := bernoulli_int k (2 * q) p (by omega) hp
  have hL_b : 0 ≤ (2 * q + (k : Int) * p) * (2 * q) ^ k :=
    Int.mul_nonneg (by have : 0 ≤ (k : Int) * p := Int.mul_nonneg (Int.natCast_nonneg k) hp; omega)
                   (int_pow_nonneg _ (by omega) k)
  have hR_b : 0 ≤ (2 * q + p) ^ k * (2 * q) :=
    Int.mul_nonneg (int_pow_nonneg _ (by omega) k) (by omega)
  have hsq_b : ((2 * q + (k : Int) * p) * (2 * q) ^ k) * ((2 * q + (k : Int) * p) * (2 * q) ^ k)
               ≤ ((2 * q + p) ^ k * (2 * q)) * ((2 * q + p) ^ k * (2 * q)) := by
    have m1 := Int.mul_le_mul_of_nonneg_left hbern hL_b
    have m2 := Int.mul_le_mul_of_nonneg_right hbern hR_b
    omega
  have hqpk : 0 ≤ (q - p) ^ k := int_pow_nonneg _ hqp k
  have hchain1 := Int.mul_le_mul_of_nonneg_left hsq_b hqpk
  have hchain2 := Int.mul_le_mul_of_nonneg_right (hpow_step k) (int_sq_nonneg (2 * q))
  have eA : (q - p) ^ k * (((2 * q + (k : Int) * p) * (2 * q) ^ k) * ((2 * q + (k : Int) * p) * (2 * q) ^ k))
            = ((2 * q) ^ k * (2 * q) ^ k) * ((q - p) ^ k * ((2 * q + (k : Int) * p) * (2 * q + (k : Int) * p))) := by grind
  have eB : (q - p) ^ k * (((2 * q + p) ^ k * (2 * q)) * ((2 * q + p) ^ k * (2 * q)))
            = (q - p) ^ k * ((2 * q + p) ^ k * (2 * q + p) ^ k) * ((2 * q) * (2 * q)) := by grind
  have eC : q ^ k * ((2 * q) ^ k * (2 * q) ^ k) * ((2 * q) * (2 * q))
            = ((2 * q) ^ k * (2 * q) ^ k) * (q ^ k * ((2 * q) * (2 * q))) := by grind
  have hcomb : ((2 * q) ^ k * (2 * q) ^ k) * ((q - p) ^ k * ((2 * q + (k : Int) * p) * (2 * q + (k : Int) * p)))
               ≤ ((2 * q) ^ k * (2 * q) ^ k) * (q ^ k * ((2 * q) * (2 * q))) := by omega
  by_cases hq0 : q = 0
  · subst hq0
    have hp0 : p = 0 := by omega
    subst hp0
    simp
  · have h2q_pos : 0 < 2 * q := by omega
    have hpow_pos : ∀ m : Nat, 0 < (2 * q) ^ m := by
      intro m
      induction m with
      | zero => simp
      | succ r ihr => rw [Int.pow_succ]; exact Int.mul_pos ihr h2q_pos
    have hfac_pos : 0 < (2 * q) ^ k * (2 * q) ^ k := Int.mul_pos (hpow_pos k) (hpow_pos k)
    have hdiff_nonneg : 0 ≤ ((2 * q) ^ k * (2 * q) ^ k)
        * (q ^ k * ((2 * q) * (2 * q)) - (q - p) ^ k * ((2 * q + (k : Int) * p) * (2 * q + (k : Int) * p))) := by
      rw [Int.mul_sub]; omega
    have hres := int_nonneg_of_mul_nonneg_left hfac_pos hdiff_nonneg
    omega

/-- Monotonicity of the m=2 rational tail envelope f(x) = (2 + x)^2 / (4*(1 + x)^3):
    for integers D >= 0 and 0 <= a <= b,
    (2*D + b)^2 * (D + a)^3 <= (2*D + a)^2 * (D + b)^3. -/
theorem tail_envelope_monotone (D a b : Int) (hD : 0 ≤ D) (ha : 0 ≤ a) (hab : a ≤ b) :
    (2 * D + b) * (2 * D + b) * ((D + a) * (D + a) * (D + a)) ≤
    (2 * D + a) * (2 * D + a) * ((D + b) * (D + b) * (D + b)) := by
  let d : Int := b - a
  let x : Int := D + a
  have hd : 0 ≤ d := by omega
  have hx : 0 ≤ x := by omega
  have t1 : 0 ≤ (D + x) * (x * x) * (3 * D + x) :=
    Int.mul_nonneg (Int.mul_nonneg (by omega) (int_sq_nonneg x)) (by omega)
  have t2 : 0 ≤ d * x * (3 * (D * D) + 6 * (D * x) + 2 * (x * x)) := by
    have p1 : 0 ≤ 3 * (D * D) := Int.mul_nonneg (by decide) (int_sq_nonneg D)
    have p2 : 0 ≤ 6 * (D * x) := Int.mul_nonneg (by decide) (Int.mul_nonneg hD hx)
    have p3 : 0 ≤ 2 * (x * x) := Int.mul_nonneg (by decide) (int_sq_nonneg x)
    exact Int.mul_nonneg (Int.mul_nonneg hd hx) (by omega)
  have t3 : 0 ≤ (d * d) * ((D + x) * (D + x)) :=
    Int.mul_nonneg (int_sq_nonneg d) (int_sq_nonneg (D + x))
  have hpos : 0 ≤ d * ((D + x) * (x * x) * (3 * D + x)
                     + d * x * (3 * (D * D) + 6 * (D * x) + 2 * (x * x))
                     + (d * d) * ((D + x) * (D + x))) :=
    Int.mul_nonneg hd (by omega)
  have hid :
      (2 * D + a) * (2 * D + a) * ((D + b) * (D + b) * (D + b))
      - (2 * D + b) * (2 * D + b) * ((D + a) * (D + a) * (D + a))
      = d * ((D + x) * (x * x) * (3 * D + x)
             + d * x * (3 * (D * D) + 6 * (D * x) + 2 * (x * x))
             + (d * d) * ((D + x) * (D + x))) := by
    dsimp [d, x]; grind
  omega

/-- Exact symbolic proof of the Even-Legendre 3-Term Recurrence directly from the
    standard 3-term Legendre recurrence (n+1)*P_{n+1} = (2n+1)*x*P_n - n*P_{n-1}. -/
theorem even_legendre_recurrence_identity
    (k : Int) (x p_m2 p_m1 p_0 p_p1 p_p2 : Int)
    (h1 : (2 * k + 2) * p_p2 = (4 * k + 3) * x * p_p1 - (2 * k + 1) * p_0)
    (h2 : (2 * k + 1) * p_p1 = (4 * k + 1) * x * p_0 - (2 * k) * p_m1)
    (h3 : (2 * k) * p_0 = (4 * k - 1) * x * p_m1 - (2 * k - 1) * p_m2) :
    (2 * k + 2) * (2 * k + 1) * (4 * k - 1) * p_p2
    = (4 * k + 1) * ((4 * k + 3) * (4 * k - 1) * (x * x) - (8 * k * k + 4 * k - 1)) * p_0
      - (2 * k) * (2 * k - 1) * (4 * k + 3) * p_m2 := by
  have c1 : (2 * k + 1) * (4 * k - 1) * ((2 * k + 2) * p_p2 - ((4 * k + 3) * x * p_p1 - (2 * k + 1) * p_0)) = 0 := by
    rw [h1]; omega
  have c2 : (4 * k + 3) * (4 * k - 1) * x * ((2 * k + 1) * p_p1 - ((4 * k + 1) * x * p_0 - (2 * k) * p_m1)) = 0 := by
    rw [h2]; omega
  have c3 : (2 * k) * (4 * k + 3) * ((2 * k) * p_0 - ((4 * k - 1) * x * p_m1 - (2 * k - 1) * p_m2)) = 0 := by
    rw [h3]; omega
  have hsum :
      (2 * k + 2) * (2 * k + 1) * (4 * k - 1) * p_p2
      - ((4 * k + 1) * ((4 * k + 3) * (4 * k - 1) * (x * x) - (8 * k * k + 4 * k - 1)) * p_0
         - (2 * k) * (2 * k - 1) * (4 * k + 3) * p_m2)
      = (2 * k + 1) * (4 * k - 1) * ((2 * k + 2) * p_p2 - ((4 * k + 3) * x * p_p1 - (2 * k + 1) * p_0))
        + (4 * k + 3) * (4 * k - 1) * x * ((2 * k + 1) * p_p1 - ((4 * k + 1) * x * p_0 - (2 * k) * p_m1))
        - (2 * k) * (4 * k + 3) * ((2 * k) * p_0 - ((4 * k - 1) * x * p_m1 - (2 * k - 1) * p_m2)) := by
    grind
  rw [c1, c2, c3] at hsum
  omega

/-- Core Spherical-Harmonic GFCN Duality Theorem (cleared-denominator exact integer form):
    From (K - a)*d + (a + W)*d^2 <= B and (K - a)*d_u + (a + W)*d_u^2 >= B with
    a + W > 0, K - a > 0, d = p/q >= 0, d_u = u_num/u_den >= 0, concludes d <= d_u. -/
theorem harmonic_gfcn_quadratic_bound
    (K a W B p q u_num u_den : Int)
    (hAq : 0 < a + W) (hBq : 0 < K - a)
    (hp : 0 ≤ p) (hq : 0 < q) (hun : 0 ≤ u_num) (hud : 0 < u_den)
    (h_ineq : (K - a) * (p * q) + (a + W) * (p * p) ≤ B * (q * q))
    (h_cert : B * (u_den * u_den) ≤ (K - a) * (u_num * u_den) + (a + W) * (u_num * u_num)) :
    p * u_den ≤ u_num * q := by
  by_cases hle : p * u_den ≤ u_num * q
  · exact hle
  · have hud2 : 0 < u_den * u_den := Int.mul_pos hud hud
    have hq2 : 0 < q * q := Int.mul_pos hq hq
    have h1 := Int.mul_le_mul_of_nonneg_right h_ineq (by omega : 0 ≤ u_den * u_den)
    have h2 := Int.mul_le_mul_of_nonneg_right h_cert (by omega : 0 ≤ q * q)
    have hchain : ((K - a) * (p * q) + (a + W) * (p * p)) * (u_den * u_den)
                  ≤ ((K - a) * (u_num * u_den) + (a + W) * (u_num * u_num)) * (q * q) := by
      have : B * (q * q) * (u_den * u_den) = B * (u_den * u_den) * (q * q) := by grind
      omega
    let y : Int := p * u_den
    let x : Int := u_num * q
    have hx0 : 0 ≤ x := Int.mul_nonneg hun (by omega)
    have hy0 : 0 ≤ y := Int.mul_nonneg hp (by omega)
    have hlin : 0 < (K - a) * (q * u_den) * (y - x) :=
      Int.mul_pos (Int.mul_pos hBq (Int.mul_pos hq hud)) (by omega)
    have hquad : 0 ≤ (a + W) * ((y - x) * (y + x)) :=
      Int.mul_nonneg (by omega) (Int.mul_nonneg (by omega) (by omega))
    have hid :
        ((K - a) * (p * q) + (a + W) * (p * p)) * (u_den * u_den)
        - ((K - a) * (u_num * u_den) + (a + W) * (u_num * u_num)) * (q * q)
        = (K - a) * (q * u_den) * (y - x) + (a + W) * ((y - x) * (y + x)) := by
      dsimp [x, y]; grind
    omega

end S2HarmonicGFCN
