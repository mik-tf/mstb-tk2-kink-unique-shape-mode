/-
  Algebraic Identities and Inequalities for the MSTB TK2 Sector B Shape Mode Proof.
  Zero Mathlib dependency; pure Lean 4.36.0.
-/

namespace MstbTk2

/-- Abstract ordered field interface (zero Mathlib dependency). -/
structure OrderedFieldOps (R : Type) where
  zero : R
  one : R
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  div : R → R → R
  neg : R → R
  le : R → R → Prop
  lt : R → R → Prop
  add_comm : ∀ a b : R, add a b = add b a
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_zero : ∀ a : R, add a zero = a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_comm : ∀ a b : R, mul a b = mul b a
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a : R, mul a one = a
  one_mul : ∀ a : R, mul one a = a
  mul_zero : ∀ a : R, mul a zero = zero
  zero_mul : ∀ a : R, mul zero a = zero
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)
  sub_eq : ∀ a b : R, sub a b = add a (neg b)
  div_mul_cancel : ∀ {a b : R}, b ≠ zero → mul (div a b) b = a
  mul_div_cancel : ∀ {a b : R}, b ≠ zero → mul b (div a b) = a
  neg_mul : ∀ a b : R, mul (neg a) b = neg (mul a b)
  mul_neg : ∀ a b : R, mul a (neg b) = neg (mul a b)
  neg_neg : ∀ a : R, neg (neg a) = a
  le_refl : ∀ a : R, le a a
  le_trans : ∀ {a b c : R}, le a b → le b c → le a c
  le_total : ∀ a b : R, le a b ∨ le b a
  lt_of_lt_of_le : ∀ {a b c : R}, lt a b → le b c → lt a c
  lt_of_le_of_lt : ∀ {a b c : R}, le a b → lt b c → lt a c
  lt_irrefl : ∀ a : R, ¬ lt a a
  le_of_lt : ∀ {a b : R}, lt a b → le a b
  lt_or_eq_of_le : ∀ {a b : R}, le a b → lt a b ∨ a = b
  add_lt_add_left : ∀ {a b : R} (c : R), lt a b → lt (add c a) (add c b)
  add_le_add_left : ∀ {a b : R} (c : R), le a b → le (add c a) (add c b)
  mul_pos : ∀ {a b : R}, lt zero a → lt zero b → lt zero (mul a b)
  mul_nonneg : ∀ {a b : R}, le zero a → le zero b → le zero (mul a b)
  sq_nonneg : ∀ a : R, le zero (mul a a)
  zero_lt_one : lt zero one
  mul_eq_zero_iff : ∀ {a b : R}, mul a b = zero → a = zero ∨ b = zero
  lt_neg_of_pos : ∀ {a : R}, lt zero a → lt (neg a) zero
  div_pos : ∀ {a b : R}, lt zero a → lt zero b → lt zero (div a b)

/-- Build positive natural scalar inside `OrderedFieldOps`. -/
def ofNat {R : Type} (F : OrderedFieldOps R) : Nat → R
  | 0 => F.zero
  | n + 1 => F.add (ofNat F n) F.one

theorem ofNat_pos {R : Type} (F : OrderedFieldOps R) :
    ∀ n : Nat, F.lt F.zero (ofNat F (n + 1))
  | 0 => by
    change F.lt F.zero (F.add F.zero F.one)
    rw [F.zero_add]
    exact F.zero_lt_one
  | n + 1 => by
    have ih := ofNat_pos F n
    change F.lt F.zero (F.add (ofNat F (n + 1)) F.one)
    have h1 : F.lt (ofNat F (n + 1)) (F.add (ofNat F (n + 1)) F.one) := by
      have h := F.add_lt_add_left (ofNat F (n + 1)) F.zero_lt_one
      rw [F.add_zero] at h
      exact h
    exact F.lt_of_lt_of_le ih (F.le_of_lt h1)

theorem pos_ne_zero {R : Type} (F : OrderedFieldOps R) {a : R} (ha : F.lt F.zero a) :
    a ≠ F.zero := by
  intro h0
  rw [h0] at ha
  exact F.lt_irrefl F.zero ha

theorem add_pos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt F.zero a) (hb : F.lt F.zero b) : F.lt F.zero (F.add a b) := by
  have h := F.add_lt_add_left a hb
  rw [F.add_zero] at h
  exact F.lt_of_lt_of_le ha (F.le_of_lt h)

theorem add_pos_nonneg {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.lt F.zero a) (hb : F.le F.zero b) : F.lt F.zero (F.add a b) := by
  have h := F.add_le_add_left a hb
  rw [F.add_zero] at h
  exact F.lt_of_lt_of_le ha h

theorem add_nonneg_pos {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.le F.zero a) (hb : F.lt F.zero b) : F.lt F.zero (F.add a b) := by
  rw [F.add_comm]
  exact add_pos_nonneg F hb ha

theorem add_nonneg {R : Type} (F : OrderedFieldOps R) {a b : R}
    (ha : F.le F.zero a) (hb : F.le F.zero b) : F.le F.zero (F.add a b) := by
  have h := F.add_le_add_left a hb
  rw [F.add_zero] at h
  exact F.le_trans ha h

theorem sub_pos_of_lt {R : Type} (F : OrderedFieldOps R) {a b : R}
    (hab : F.lt a b) : F.lt F.zero (F.sub b a) := by
  rw [F.sub_eq]
  have h := F.add_lt_add_left (F.neg a) hab
  rw [F.add_comm (F.neg a) a, F.add_neg, F.add_comm (F.neg a) b] at h
  exact h

/-- Theorem 1 (Variational existence negativity):
    For any p > 0 in an ordered field, q(p) = - (p * (17 * p^2 + p + 70)) / 105 < 0.
    In particular, this holds for every coupling p = sigma^2 in (0, 1). -/
theorem trial_quadratic_form_neg {R : Type} (F : OrderedFieldOps R) (p : R)
    (hp : F.lt F.zero p) :
    F.lt (F.neg (F.div (F.mul p (F.add (F.add (F.mul (ofNat F 17) (F.mul p p)) p) (ofNat F 70)))
                       (ofNat F 105)))
         F.zero := by
  have h17 : F.lt F.zero (ofNat F 17) := ofNat_pos F 16
  have h70 : F.lt F.zero (ofNat F 70) := ofNat_pos F 69
  have h105 : F.lt F.zero (ofNat F 105) := ofNat_pos F 104
  have hp2 : F.le F.zero (F.mul p p) := F.sq_nonneg p
  have h17p2 : F.le F.zero (F.mul (ofNat F 17) (F.mul p p)) := F.mul_nonneg (F.le_of_lt h17) hp2
  have hsum1 : F.lt F.zero (F.add (F.mul (ofNat F 17) (F.mul p p)) p) :=
    add_nonneg_pos F h17p2 hp
  have hsum2 : F.lt F.zero (F.add (F.add (F.mul (ofNat F 17) (F.mul p p)) p) (ofNat F 70)) :=
    add_pos F hsum1 h70
  have hnum : F.lt F.zero (F.mul p (F.add (F.add (F.mul (ofNat F 17) (F.mul p p)) p) (ofNat F 70))) :=
    F.mul_pos hp hsum2
  have hdiv : F.lt F.zero
      (F.div (F.mul p (F.add (F.add (F.mul (ofNat F 17) (F.mul p p)) p) (ofNat F 70)))
             (ofNat F 105)) :=
    F.div_pos hnum h105
  exact F.lt_neg_of_pos hdiv

def polyTrim (a : List Int) : List Int :=
  match a with
  | [] => []
  | x :: xs =>
    let r := polyTrim xs
    if r.isEmpty && x == 0 then [] else x :: r

def polyAdd (a b : List Int) : List Int :=
  match a, b with
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => (x + y) :: polyAdd xs ys

def polyScale (c : Int) (a : List Int) : List Int :=
  a.map (fun x => c * x)

def polyMul (a b : List Int) : List Int :=
  match a with
  | [] => []
  | x :: xs => polyAdd (polyScale x b) (0 :: polyMul xs b)

def zadd (A B : List (List Int)) : List (List Int) :=
  match A, B with
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => polyAdd x y :: zadd xs ys

def zscale (c : List Int) (A : List (List Int)) : List (List Int) :=
  A.map (polyMul c)

def zmul (A B : List (List Int)) : List (List Int) :=
  match A with
  | [] => []
  | x :: xs => zadd (zscale x B) ([] :: zmul xs B)

def integrateScaled (k : Nat) : List (List Int) → List Int
  | [] => []
  | c :: rest =>
    let w : Int := if k % 2 == 0 then (630 : Int) / Int.ofNat (k + 1) else 0
    polyAdd (polyScale w c) (integrateScaled (k + 1) rest)

/-- Exact polynomial expansion of 4 * Q_trial(t; p) in Z[p][t], integrated over
    t in [-1, 1] with common denominator 315:
    1260 * q(p) = -12 * p * (17*p^2 + p + 70) = 0 - 840*p - 12*p^2 - 204*p^3. -/
def momentSum4Integrand : List Int :=
  let p0 : List Int := [0, 1]
  let oneMinusP : List Int := [1, -1]
  let c1 : List Int := [-2, 1]
  let c2 : List Int := [0, -2]
  let one : List Int := [1]
  let negOne : List Int := [-1]
  let two : List Int := [2]
  let Pu : List (List Int) := [[], c1, [], c2]
  let Pu_prime : List (List Int) := [c1, [], polyScale 3 c2]
  let oneMinusT2 : List (List Int) := [one, [], negOne]
  let negT : List (List Int) := [[], negOne]
  let du_num := zadd (zmul negT Pu) (zmul oneMinusT2 Pu_prime)
  let term1_kinetic := zmul du_num du_num
  let threeMinus2T2 : List (List Int) := [[3], [], [-2]]
  let Pu_div_s_sq := zmul Pu Pu
  let term1_pot := zscale negOne (zmul threeMinus2T2 Pu_div_s_sq)
  let term1 := zscale oneMinusP (zadd term1_kinetic term1_pot)
  let twoV : List (List Int) := [p0, [], polyAdd two (polyScale (-3) p0), [], polyScale 2 p0]
  let twoV_prime : List (List Int) := [[], polyScale 2 (polyAdd two (polyScale (-3) p0)), [], polyScale 8 p0]
  let term2 := zadd (zmul oneMinusT2 (zmul twoV_prime twoV_prime)) (zscale [-2] (zmul twoV twoV))
  let oneMinus2T2 : List (List Int) := [one, [], [-2]]
  let term3 := zscale (polyScale 4 (polyMul p0 oneMinusP)) (zmul oneMinus2T2 oneMinus2T2)
  let total4Q := zadd (zadd term1 term2) term3
  polyTrim (integrateScaled 0 total4Q)

/-- Exact check that t * Pu + 2 * v = p * (1 - 2*t^2) in Z[p][t] (canceling the 1/p pole). -/
def checkCouplingCancellation : List (List Int) :=
  let p0 : List Int := [0, 1]
  let c1 : List Int := [-2, 1]
  let c2 : List Int := [0, -2]
  let Pu : List (List Int) := [[], c1, [], c2]
  let twoV : List (List Int) := [p0, [], polyAdd [2] (polyScale (-3) p0), [], polyScale 2 p0]
  let tPu : List (List Int) := [] :: Pu
  (zadd tPu twoV).map polyTrim

theorem coupling_cancellation_exact :
    checkCouplingCancellation = [[0, 1], [], [0, -2], [], []] := by
  decide

theorem trial_integral_coefficients_exact :
    momentSum4Integrand = [0, -840, -12, -204] := by
  decide

/-- Theorem 2 (Odd-channel positivity coefficient for Schur complement):
    For 0 < p < 1 and 0 <= t2, D := 2*p + 4*(1 - p)*t2 > 0. -/
theorem schur_odd_channel_pos {R : Type} (F : OrderedFieldOps R) (p t2 : R)
    (hp0 : F.lt F.zero p) (hp1 : F.lt p F.one) (ht2 : F.le F.zero t2) :
    F.lt F.zero (F.add (F.mul (ofNat F 2) p)
                       (F.mul (F.mul (ofNat F 4) (F.sub F.one p)) t2)) := by
  have h2 : F.lt F.zero (ofNat F 2) := ofNat_pos F 1
  have h4 : F.lt F.zero (ofNat F 4) := ofNat_pos F 3
  have h2p : F.lt F.zero (F.mul (ofNat F 2) p) := F.mul_pos h2 hp0
  have ha2 : F.lt F.zero (F.sub F.one p) := sub_pos_of_lt F hp1
  have h4a2 : F.le F.zero (F.mul (ofNat F 4) (F.sub F.one p)) :=
    F.le_of_lt (F.mul_pos h4 ha2)
  have hterm : F.le F.zero (F.mul (F.mul (ofNat F 4) (F.sub F.one p)) t2) :=
    F.mul_nonneg h4a2 ht2
  exact add_pos_nonneg F h2p hterm

/-- Theorem 3 (Schur-complement effective potential lower bound):
    Given D = 2*p + 4*(1-p)*t2 > 0, eff := -6 + 8/D satisfies -6 < eff. -/
theorem schur_effective_potential_gt_neg6 {R : Type} (F : OrderedFieldOps R) (p t2 : R)
    (hp0 : F.lt F.zero p) (hp1 : F.lt p F.one) (ht2 : F.le F.zero t2) :
    let D := F.add (F.mul (ofNat F 2) p) (F.mul (F.mul (ofNat F 4) (F.sub F.one p)) t2)
    let eff := F.add (F.neg (ofNat F 6)) (F.div (ofNat F 8) D)
    F.lt (F.neg (ofNat F 6)) eff := by
  intro D eff
  have hD : F.lt F.zero D := schur_odd_channel_pos F p t2 hp0 hp1 ht2
  have h8 : F.lt F.zero (ofNat F 8) := ofNat_pos F 7
  have h8D : F.lt F.zero (F.div (ofNat F 8) D) := F.div_pos h8 hD
  have hadd := F.add_lt_add_left (F.neg (ofNat F 6)) h8D
  rw [F.add_zero] at hadd
  exact hadd

/-- Theorem 4 (Exact algebraic Schur completion of the square in Z with cleared denominators):
    D * (D*u^2 + 8*a*s*t*u*v + (-2*p + 4*a2)*s2*v^2)
    = (D*u + 4*a*s*t*v)^2 + (-6*D + 8)*p*s2*v^2
    under a^2 = 1 - p and s^2 + t^2 = 1.
    Note: proved over `Int` as a universal polynomial ring identity (note that `0 < p < 1`
    has no integer solutions, so specialization to real `p in (0, 1)` holds because any
    commutative ring / real field satisfies the same polynomial identity). -/
theorem schur_completion_cleared_identity :
    ∀ p a s t u v : Int,
      let a2 := 1 - p
      let t2 := t * t
      let s2 := s * s
      let D := 2 * p + 4 * a2 * t2
      a * a = a2 →
      s2 + t2 = 1 →
      D * (D * (u * u) + 8 * a * s * t * u * v + (-2 * p + 4 * a2) * s2 * (v * v)) =
      (D * u + 4 * a * s * t * v) * (D * u + 4 * a * s * t * v)
        + (-6 * D + 8) * p * s2 * (v * v) := by
  intro p a s t u v a2 t2 s2 D ha2 _hs2
  have h_p1m : (1 - p) * (1 - p) - (1 - p) = -(p * (1 - p)) := by
    have h1 : (1 - p) * (1 - p) = 1 * (1 - p) - p * (1 - p) := Int.sub_mul 1 p (1 - p)
    rw [h1, Int.one_mul]; omega
  have hv_scalar :
      D * (-2 * p + 4 * a2) - 16 * a2 * t2 = (-6 * D + 8) * p := by
    dsimp [D, a2, t2]
    have hmul :
        (2 * p + 4 * (1 - p) * (t * t)) * (-2 * p + 4 * (1 - p))
        = (2 * p) * (-2 * p) + (2 * p) * (4 * (1 - p))
          + (4 * (1 - p) * (t * t)) * (-2 * p)
          + (4 * (1 - p) * (t * t)) * (4 * (1 - p)) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      omega
    have ht1 : (2 * p) * (-2 * p) = -4 * (p * p) := by
      have h1 : (2 * p) * (-2 * p) = (2 * (-2)) * (p * p) := by ac_rfl
      have h2 : (2 : Int) * (-2) = -4 := by decide
      rw [h1, h2]
    have ht2 : (2 * p) * (4 * (1 - p)) = 8 * (p * (1 - p)) := by
      have h1 : (2 * p) * (4 * (1 - p)) = (2 * 4) * (p * (1 - p)) := by ac_rfl
      have h2 : (2 : Int) * 4 = 8 := by decide
      rw [h1, h2]
    have ht3 : (4 * (1 - p) * (t * t)) * (-2 * p) = -8 * (p * (1 - p) * (t * t)) := by
      have h1 : (4 * (1 - p) * (t * t)) * (-2 * p) = (4 * (-2)) * (p * (1 - p) * (t * t)) := by ac_rfl
      have h2 : (4 : Int) * (-2) = -8 := by decide
      rw [h1, h2]
    have ht4 : (4 * (1 - p) * (t * t)) * (4 * (1 - p))
        = 16 * (((1 - p) * (1 - p)) * (t * t)) := by
      have h1 : (4 * (1 - p) * (t * t)) * (4 * (1 - p))
          = (4 * 4) * (((1 - p) * (1 - p)) * (t * t)) := by ac_rfl
      have h2 : (4 : Int) * 4 = 16 := by decide
      rw [h1, h2]
    have h16 : 16 * (((1 - p) * (1 - p)) * (t * t)) - 16 * (1 - p) * (t * t)
        = -16 * (p * (1 - p) * (t * t)) := by
      have ha : 16 * (1 - p) * (t * t) = 16 * ((1 - p) * (t * t)) := by ac_rfl
      rw [ha, ← Int.mul_sub, ← Int.sub_mul, h_p1m]
      have hneg1 : (-(p * (1 - p))) * (t * t) = -(p * (1 - p) * (t * t)) := by
        rw [Int.neg_mul]
      rw [hneg1, Int.mul_neg]
      have hneg16 : -(16 * (p * (1 - p) * (t * t))) = (-16) * (p * (1 - p) * (t * t)) := by
        rw [Int.neg_mul]
      exact hneg16
    have hrhs : (-6 * (2 * p + 4 * (1 - p) * (t * t)) + 8) * p
        = -12 * (p * p) + 8 * p - 24 * (p * (1 - p) * (t * t)) := by
      rw [Int.add_mul, Int.mul_add, Int.add_mul]
      have r1 : (-6 * (2 * p)) * p = -12 * (p * p) := by
        have h1 : (-6 * (2 * p)) * p = (-6 * 2) * (p * p) := by ac_rfl
        have h2 : (-6 : Int) * 2 = -12 := by decide
        rw [h1, h2]
      have r2 : (-6 * (4 * (1 - p) * (t * t))) * p = -24 * (p * (1 - p) * (t * t)) := by
        have h1 : (-6 * (4 * (1 - p) * (t * t))) * p = (-6 * 4) * (p * (1 - p) * (t * t)) := by ac_rfl
        have h2 : (-6 : Int) * 4 = -24 := by decide
        rw [h1, h2]
      rw [r1, r2]; omega
    have h_pp : 8 * (p * (1 - p)) - 4 * (p * p) = -12 * (p * p) + 8 * p := by
      have hxp : 8 * (p * (1 - p)) = 8 * p - 8 * (p * p) := by
        rw [Int.mul_sub, Int.mul_one, Int.mul_sub]
      rw [hxp]; omega
    rw [hmul, ht1, ht2, ht3, ht4, hrhs]
    have hcomb :
        -4 * (p * p) + 8 * (p * (1 - p)) + -8 * (p * (1 - p) * (t * t))
        + 16 * (((1 - p) * (1 - p)) * (t * t)) - 16 * (1 - p) * (t * t)
        = (8 * (p * (1 - p)) - 4 * (p * p))
          + -8 * (p * (1 - p) * (t * t))
          + (16 * (((1 - p) * (1 - p)) * (t * t)) - 16 * (1 - p) * (t * t)) := by omega
    rw [hcomb, h_pp, h16]
    omega
  have hsq :
      (D * u + 4 * a * s * t * v) * (D * u + 4 * a * s * t * v)
      = D * (D * (u * u)) + D * (8 * a * s * t * u * v)
        + 16 * a2 * t2 * s2 * (v * v) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hm0 : (D * u) * (D * u) = D * (D * (u * u)) := by ac_rfl
    have hm1 : (D * u) * (4 * a * s * t * v) = 4 * (D * (a * s * t * u * v)) := by ac_rfl
    have hm2 : (4 * a * s * t * v) * (D * u) = 4 * (D * (a * s * t * u * v)) := by ac_rfl
    have hm_mid : D * (8 * a * s * t * u * v) = 8 * (D * (a * s * t * u * v)) := by ac_rfl
    have hm3 : (4 * a * s * t * v) * (4 * a * s * t * v) = 16 * a2 * t2 * s2 * (v * v) := by
      have h1 : (4 * a * s * t * v) * (4 * a * s * t * v)
          = (4 * 4) * (a * a) * (t * t) * (s * s) * (v * v) := by ac_rfl
      have h2 : (4 : Int) * 4 = 16 := by decide
      rw [h1, h2, ha2]
    rw [hm0, hm1, hm2, hm_mid, hm3]
    omega
  have hlhs :
      D * (D * (u * u) + 8 * a * s * t * u * v + (-2 * p + 4 * a2) * s2 * (v * v))
      = D * (D * (u * u)) + D * (8 * a * s * t * u * v)
        + (D * (-2 * p + 4 * a2)) * s2 * (v * v) := by
    rw [Int.mul_add, Int.mul_add]
    have : D * ((-2 * p + 4 * a2) * s2 * (v * v))
        = (D * (-2 * p + 4 * a2)) * s2 * (v * v) := by ac_rfl
    rw [this]
  have h_diff_v :
      (D * (-2 * p + 4 * a2)) * s2 * (v * v)
      = 16 * a2 * t2 * s2 * (v * v) + (-6 * D + 8) * p * s2 * (v * v) := by
    have heq : D * (-2 * p + 4 * a2) = 16 * a2 * t2 + (-6 * D + 8) * p := by omega
    rw [heq, Int.add_mul, Int.add_mul]
  rw [hlhs, hsq, h_diff_v]
  omega

end MstbTk2
