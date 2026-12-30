/-
  Abstract Quadratic-Form Positivity and Codimension-1 Spectral Counting Assembly
  for the MSTB TK2 Sector B Shape Mode Theorem.
  Zero Mathlib dependency; pure Lean 4.36.0.
-/
import MstbTk2.AlgebraicIdentities

namespace MstbTk2

/-- Abstract vector space structure over `OrderedFieldOps R`. -/
structure LinearSpaceOps (R V : Type) (F : OrderedFieldOps R) where
  zero : V
  add : V → V → V
  sub : V → V → V
  smul : R → V → V
  sub_eq : ∀ x y : V, sub x y = add x (smul (F.neg F.one) y)
  one_smul : ∀ x : V, smul F.one x = x
  smul_zero_vec : ∀ c : R, smul c zero = zero
  zero_smul : ∀ x : V, smul F.zero x = zero
  smul_add : ∀ (c : R) (x y : V), smul c (add x y) = add (smul c x) (smul c y)
  smul_smul : ∀ (c d : R) (x : V), smul c (smul d x) = smul (F.mul c d) x
  add_zero : ∀ x : V, add x zero = x
  zero_add : ∀ x : V, add zero x = x
  add_comm : ∀ x y : V, add x y = add y x

/-- Abstract Poschl-Teller positivity theorem (E_1 > 0):
    Decompose the Sector B energy quadratic form as
      Q_H(u, v) = Q_odd(u) + Q_even(v) + Q_coup(u, v)
    where:
      - Q_odd(u) >= 0 and Q_odd(u) = 0 -> u = 0  (via u = t * w factorization),
      - Q_even(v) >= 0 and Q_even(v) = 0 -> exists c, v = smul c s  (via v = s * z),
      - Q_coup(u, v) >= 0 and Q_coup(0, smul c s) = 0 -> c = 0  (since a = sqrt(1-p) > 0).
    Then Q_H(u, v) > 0 for EVERY nonzero (u, v). -/
theorem positivity_strict {R U V : Type} (F : OrderedFieldOps R)
    (LU : LinearSpaceOps R U F) (LV : LinearSpaceOps R V F)
    (s : V)
    (Q_odd : U → R) (Q_even : V → R) (Q_coup : U → V → R)
    (h_odd_nn : ∀ u : U, F.le F.zero (Q_odd u))
    (h_even_nn : ∀ v : V, F.le F.zero (Q_even v))
    (h_coup_nn : ∀ u : U, ∀ v : V, F.le F.zero (Q_coup u v))
    (h_odd_ker : ∀ u : U, Q_odd u = F.zero → u = LU.zero)
    (h_even_ker : ∀ v : V, Q_even v = F.zero → ∃ c : R, v = LV.smul c s)
    (h_coup_ker : ∀ c : R, Q_coup LU.zero (LV.smul c s) = F.zero → c = F.zero)
    (u : U) (v : V) (h_nz : u ≠ LU.zero ∨ v ≠ LV.zero) :
    F.lt F.zero (F.add (F.add (Q_odd u) (Q_even v)) (Q_coup u v)) := by
  rcases F.lt_or_eq_of_le (h_odd_nn u) with hodd_pos | hodd_zero
  · have h_ev_cp : F.le F.zero (F.add (Q_even v) (Q_coup u v)) :=
      add_nonneg F (h_even_nn v) (h_coup_nn u v)
    rw [F.add_assoc]
    exact add_pos_nonneg F hodd_pos h_ev_cp
  · have hu : u = LU.zero := h_odd_ker u hodd_zero.symm
    have hv : v ≠ LV.zero := by
      rcases h_nz with h1 | h2
      · exact False.elim (h1 hu)
      · exact h2
    rcases F.lt_or_eq_of_le (h_even_nn v) with heven_pos | heven_zero
    · have h1 : F.lt F.zero (F.add (Q_odd u) (Q_even v)) :=
        add_nonneg_pos F (h_odd_nn u) heven_pos
      exact add_pos_nonneg F h1 (h_coup_nn u v)
    · rcases h_even_ker v heven_zero.symm with ⟨c, hc⟩
      rcases F.lt_or_eq_of_le (h_coup_nn u v) with hcoup_pos | hcoup_zero
      · have h1 : F.le F.zero (F.add (Q_odd u) (Q_even v)) :=
          add_nonneg F (h_odd_nn u) (h_even_nn v)
        exact add_nonneg_pos F h1 hcoup_pos
      · exfalso
        have h_c0_arg : Q_coup LU.zero (LV.smul c s) = F.zero := by
          rw [← hu, ← hc]; exact hcoup_zero.symm
        have hc0 : c = F.zero := h_coup_ker c h_c0_arg
        have hv0 : v = LV.zero := by
          rw [hc, hc0, LV.zero_smul]
        exact hv hv0

/-- Abstract codimension-1 spectral counting theorem (dim 1_{(-infty, sigma^2)}(H_B) <= 1):
    If a quadratic form Q_B on a linear space W is nonnegative on ker(ell) for a linear
    functional ell : W -> R, then NO two linearly independent vectors w1, w2 in W can span
    a strictly negative 2D subspace for Q_B: there exists a nonzero linear combination
    x = c1 * w1 + c2 * w2 in span(w1, w2) with Q_B(x) >= 0. -/
theorem codimension_one_no_2d_negative_subspace {R W : Type} (F : OrderedFieldOps R)
    (LW : LinearSpaceOps R W F)
    (Q_B : W → R)
    (ell : W → R)
    (h_ell_add : ∀ x y : W, ell (LW.add x y) = F.add (ell x) (ell y))
    (h_ell_smul : ∀ (c : R) (x : W), ell (LW.smul c x) = F.mul c (ell x))
    (h_ker_nn : ∀ x : W, ell x = F.zero → F.le F.zero (Q_B x))
    (w1 w2 : W)
    (h_lin_indep : ∀ c1 c2 : R,
      LW.add (LW.smul c1 w1) (LW.smul c2 w2) = LW.zero → c1 = F.zero ∧ c2 = F.zero) :
    ∃ c1 c2 : R,
      let x := LW.add (LW.smul c1 w1) (LW.smul c2 w2)
      (c1 ≠ F.zero ∨ c2 ≠ F.zero) ∧ x ≠ LW.zero ∧ F.le F.zero (Q_B x) := by
  have hw1_nz : w1 ≠ LW.zero := by
    intro h0
    have := h_lin_indep F.one F.zero (by rw [h0, LW.smul_zero_vec, LW.zero_smul, LW.add_zero])
    exact pos_ne_zero F F.zero_lt_one this.1
  have hw2_nz : w2 ≠ LW.zero := by
    intro h0
    have := h_lin_indep F.zero F.one (by rw [h0, LW.zero_smul, LW.smul_zero_vec, LW.add_zero])
    exact pos_ne_zero F F.zero_lt_one this.2
  by_cases h1 : ell w1 = F.zero
  · refine ⟨F.one, F.zero, Or.inl (pos_ne_zero F F.zero_lt_one), ?_, ?_⟩
    · rw [LW.one_smul, LW.zero_smul, LW.add_zero]; exact hw1_nz
    · rw [LW.one_smul, LW.zero_smul, LW.add_zero]; exact h_ker_nn w1 h1
  · by_cases h2 : ell w2 = F.zero
    · refine ⟨F.zero, F.one, Or.inr (pos_ne_zero F F.zero_lt_one), ?_, ?_⟩
      · rw [LW.zero_smul, LW.one_smul, LW.zero_add]; exact hw2_nz
      · rw [LW.zero_smul, LW.one_smul, LW.zero_add]; exact h_ker_nn w2 h2
    · -- Take x = ell(w2) * w1 + (-ell(w1)) * w2 in span(w1, w2)
      let c1 := ell w2
      let c2 := F.neg (ell w1)
      let x := LW.add (LW.smul c1 w1) (LW.smul c2 w2)
      have hx_nz : x ≠ LW.zero := by
        intro hx0
        have hc := h_lin_indep c1 c2 hx0
        exact h2 hc.1
      have hx_ker : ell x = F.zero := by
        dsimp [x, c1, c2]
        rw [h_ell_add, h_ell_smul, h_ell_smul, F.neg_mul, F.mul_comm (ell w1) (ell w2), F.add_neg]
      exact ⟨c1, c2, Or.inl h2, hx_nz, h_ker_nn x hx_ker⟩

/-- Regression check on the planar conclusion: no 2D span can satisfy Q_B < 0 on all
    nonzero linear combinations. -/
theorem no_strictly_negative_2d_plane {R W : Type} (F : OrderedFieldOps R)
    (LW : LinearSpaceOps R W F)
    (Q_B : W → R)
    (ell : W → R)
    (h_ell_add : ∀ x y : W, ell (LW.add x y) = F.add (ell x) (ell y))
    (h_ell_smul : ∀ (c : R) (x : W), ell (LW.smul c x) = F.mul c (ell x))
    (h_ker_nn : ∀ x : W, ell x = F.zero → F.le F.zero (Q_B x))
    (w1 w2 : W)
    (h_lin_indep : ∀ c1 c2 : R,
      LW.add (LW.smul c1 w1) (LW.smul c2 w2) = LW.zero → c1 = F.zero ∧ c2 = F.zero)
    (h_neg_plane : ∀ c1 c2 : R, (c1 ≠ F.zero ∨ c2 ≠ F.zero) →
      F.lt (Q_B (LW.add (LW.smul c1 w1) (LW.smul c2 w2))) F.zero) :
    False := by
  rcases codimension_one_no_2d_negative_subspace F LW Q_B ell
    h_ell_add h_ell_smul h_ker_nn w1 w2 h_lin_indep with ⟨c1, c2, hcnz, _, hnn⟩
  exact F.lt_irrefl F.zero (F.lt_of_le_of_lt hnn (h_neg_plane c1 c2 hcnz))

/-- Full Sector B uniqueness, simplicity, and positivity assembly:
    Combines:
    (1) Existence witness Q_B(x0) < 0 (from q(p) < 0),
    (2) Codimension-1 nonnegativity on ker(ell) (from Schur complement + Poschl-Teller -6*s^2),
    (3) Strict positivity Q_H(u, v) > 0 for all nonzero (u, v).
    Yields:
    - Any candidate eigenmode below threshold has positive energy E > 0,
    - There exists a negative witness (so at least 1 discrete mode below sigma^2),
    - Every 2D plane span(w1, w2) contains a nonzero combination c1*w1 + c2*w2 with Q_B >= 0. -/
theorem unique_simple_shape_mode_assembly {R U V : Type} (F : OrderedFieldOps R)
    (LU : LinearSpaceOps R U F) (LV : LinearSpaceOps R V F)
    (s : V)
    (Q_odd : U → R) (Q_even : V → R) (Q_coup : U → V → R)
    (h_odd_nn : ∀ u : U, F.le F.zero (Q_odd u))
    (h_even_nn : ∀ v : V, F.le F.zero (Q_even v))
    (h_coup_nn : ∀ u : U, ∀ v : V, F.le F.zero (Q_coup u v))
    (h_odd_ker : ∀ u : U, Q_odd u = F.zero → u = LU.zero)
    (h_even_ker : ∀ v : V, Q_even v = F.zero → ∃ c : R, v = LV.smul c s)
    (h_coup_ker : ∀ c : R, Q_coup LU.zero (LV.smul c s) = F.zero → c = F.zero)
    (LW : LinearSpaceOps R (U × V) F)
    (Q_B : U × V → R)
    (ell : U × V → R)
    (h_ell_add : ∀ x y : U × V, ell (LW.add x y) = F.add (ell x) (ell y))
    (h_ell_smul : ∀ (c : R) (x : U × V), ell (LW.smul c x) = F.mul c (ell x))
    (h_ker_nn : ∀ x : U × V, ell x = F.zero → F.le F.zero (Q_B x))
    (x0 : U × V) (hx0 : F.lt (Q_B x0) F.zero) :
    (∀ u : U, ∀ v : V, u ≠ LU.zero ∨ v ≠ LV.zero →
      F.lt F.zero (F.add (F.add (Q_odd u) (Q_even v)) (Q_coup u v))) ∧
    (∃ x : U × V, F.lt (Q_B x) F.zero) ∧
    (∀ w1 w2 : U × V,
      (∀ c1 c2 : R, LW.add (LW.smul c1 w1) (LW.smul c2 w2) = LW.zero → c1 = F.zero ∧ c2 = F.zero) →
      ∃ c1 c2 : R,
        let x := LW.add (LW.smul c1 w1) (LW.smul c2 w2)
        (c1 ≠ F.zero ∨ c2 ≠ F.zero) ∧ x ≠ LW.zero ∧ F.le F.zero (Q_B x)) := by
  refine ⟨fun u v hnz => positivity_strict F LU LV s Q_odd Q_even Q_coup
            h_odd_nn h_even_nn h_coup_nn h_odd_ker h_even_ker h_coup_ker u v hnz,
          ⟨x0, hx0⟩,
          fun w1 w2 hind => codimension_one_no_2d_negative_subspace F LW Q_B ell
            h_ell_add h_ell_smul h_ker_nn w1 w2 hind⟩

end MstbTk2
