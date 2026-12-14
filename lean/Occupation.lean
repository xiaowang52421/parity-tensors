import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace DeterminantSlots
open Finset

/-- Per-position slice occupancy bounds aggregate without counting
    the same copy twice. e is the number of determinant slots, d the
    dimension of the small block and r the allowed slice count. -/
theorem error_budget {ι : Type*} (s : Finset ι) (e d r : ℕ) (good bad : ι → ℕ)
    (total : ∀ i ∈ s, good i + bad i = e)
    (limited : ∀ i ∈ s, d * good i ≤ e * r) :
    s.card * e * (d - r) ≤ d * (∑ i ∈ s, bad i) := by
  have p : ∀ i ∈ s, e * (d-r) ≤ d * bad i := by
    intro i hi
    have he : e * d = d * good i + d * bad i := by
      rw [← mul_add, total i hi, mul_comm]
    rw [Nat.mul_sub]
    have hl := limited i hi
    omega
  have hs := Finset.sum_le_sum p
  rw [Finset.sum_const, nsmul_eq_mul, ← Finset.mul_sum] at hs
  simpa only [Nat.cast_id, mul_assoc] using hs

#print axioms error_budget

end DeterminantSlots
