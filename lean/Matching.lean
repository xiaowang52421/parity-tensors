import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

namespace RowMatching
open Finset

theorem pair_row (p n : ℤ) : 2 * min p n + |p-n| = p+n := by
  rcases le_total p n with l|l
  · rw [min_eq_left l, abs_of_nonpos (sub_nonpos.mpr l)]
    ring
  · rw [min_eq_right l, abs_of_nonneg (sub_nonneg.mpr l)]
    ring

theorem pair_table {ι : Type*} (s : Finset ι) (p n : ι → ℤ) :
    2 * (∑ i ∈ s, min (p i) (n i)) + (∑ i ∈ s, |p i-n i|)
      = ∑ i ∈ s, (p i+n i) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun _ _ => pair_row _ _

#print axioms pair_row
#print axioms pair_table

end RowMatching
