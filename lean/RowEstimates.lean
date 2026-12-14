import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

/-! Recovering a vector from an energy estimate and bounding absolute row errors.
    The analytic estimates are hypotheses. -/
namespace RowEstimates

open Finset

/-- Dual projection inequality. Complex Hilbert spaces may be viewed
    as real Hilbert spaces using the real part of their inner product.
    The unnormalized error d*x - V(U x) avoids division by d. -/
theorem recover_energy {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (U : E → F) (V : F → E)
    (adj : ∀ x y, inner ℝ x (V y) = inner ℝ (U x) y)
    (d ε η : ℝ) (hd : 0 ≤ d)
    (normV : ∀ y, ‖V y‖ ^ 2 ≤ (d+η) * ‖y‖ ^ 2)
    (x : E) (sat : d * ‖x‖ ^ 2 ≤ ‖U x‖ ^ 2 + ε) :
    ‖d • x - V (U x)‖ ^ 2 ≤ d*ε + η * ‖U x‖ ^ 2 := by
  rw [norm_sub_sq_real, real_inner_smul_left, adj, real_inner_self_eq_norm_sq,
      norm_smul, Real.norm_of_nonneg hd]
  linarith only [mul_le_mul_of_nonneg_left sat hd, normV (U x)]

/-- An l1 approximation retains the total absolute row bias to l1 accuracy. -/
theorem abs_bias {ι : Type*} (s : Finset ι) (x b : ι → ℝ) :
    |(∑ i ∈ s, |x i|) - (∑ i ∈ s, |b i|)| ≤ ∑ i ∈ s, |x i - b i| := by
  rw [← Finset.sum_sub_distrib]
  exact (Finset.abs_sum_le_sum_abs _ _).trans
    (Finset.sum_le_sum fun _ _ => abs_abs_sub_abs_le_abs_sub _ _)

/-- A bounded row test orthogonal to every model term sees only the error. -/
theorem test_annihilator {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (x a : ι → ℝ) (b : κ → ι → ℝ)
    (ha : ∀ i ∈ s, |a i| ≤ 1) (hb : ∀ j ∈ t, ∑ i ∈ s, a i * b j i = 0) :
    |∑ i ∈ s, a i * x i| ≤ ∑ i ∈ s, |x i - ∑ j ∈ t, b j i| := by
  have hzero : (∑ i ∈ s, a i * (∑ j ∈ t, b j i)) = 0 := by
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_eq_zero hb
  calc
    _ = |∑ i ∈ s, a i * (x i - ∑ j ∈ t, b j i)| := by
      simp_rw [mul_sub]
      rw [Finset.sum_sub_distrib, hzero, sub_zero]
    _ ≤ _ := by
      apply (Finset.abs_sum_le_sum_abs _ _).trans
      apply Finset.sum_le_sum
      intro i hi
      rw [abs_mul]
      exact mul_le_of_le_one_left (abs_nonneg _) (ha i hi)

#print axioms recover_energy
#print axioms abs_bias
#print axioms test_annihilator

end RowEstimates
