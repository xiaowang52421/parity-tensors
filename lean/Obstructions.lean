import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
Rigidity for triangular projections, order constraints on paired counts
and the sign test for a common reference.
No analytic or asymptotic claim is formalized in this file.
-/
namespace PhaseObstructions

/-- The input words have constant total score at each position. The desired
    output marginal scores have the same total. Triangularity and a strict
    ordering on each leg force every letter to remain unchanged. -/
theorem rigid_projection {X J U R : Type*} [Fintype X] [Fintype J]
    [AddCommMonoid R] [PartialOrder R] [IsOrderedCancelAddMonoid R]
    (a : X → U → R) (ha : ∀ x, Function.Injective (a x))
    (before after : X → J → U) (c : R)
    (ht : ∀ x j, a x (after x j) ≤ a x (before x j))
    (hi : ∀ j, ∑ x, a x (before x j) = c)
    (ho : ∑ x, ∑ j, a x (after x j) = ∑ _j : J, c) :
    after = before := by
  have total : ∑ x, ∑ j, a x (after x j) = ∑ x, ∑ j, a x (before x j) := by
    rw [ho, Finset.sum_comm (f := fun x j => a x (before x j))]
    exact Finset.sum_congr rfl fun j _ => (hi j).symm
  have perLeg (x : X) : ∑ j, a x (after x j) = ∑ j, a x (before x j) :=
    (Finset.sum_eq_sum_iff_of_le
      (f := fun y => ∑ j, a y (after y j))
      (g := fun y => ∑ j, a y (before y j))
      (fun y _ => Finset.sum_le_sum (fun j _ => ht y j))).mp total x (Finset.mem_univ x)
  funext x j
  apply ha x
  exact (Finset.sum_eq_sum_iff_of_le
      (f := fun k => a x (after x k)) (g := fun k => a x (before x k))
      (fun k _ => ht x k)).mp (perLeg x) j (Finset.mem_univ j)

/-- In G/H all editable labels coincide with s. Common frozen labels and
    the shorter word length cancel, leaving exactly the order condition. -/
theorem gap_iff {G : Type*} [Group G] (s frozen : G) (n gap : ℕ) :
    frozen * s^(n+gap) = frozen * s^n ↔ orderOf s ∣ gap := by
  rw [orderOf_dvd_iff_pow_eq_one, pow_add, mul_left_cancel_iff]
  exact ⟨fun h => mul_left_cancel (h.trans (mul_one _).symm),
    fun h => by rw [h, mul_one]⟩

theorem gap_even {G : Type*} [Group G] (s frozen : G) (n gap : ℕ)
    (hd : 2 ∣ orderOf s)
    (same : frozen * s^(n+gap) = frozen * s^n) :
    2 ∣ gap :=
  dvd_trans hd ((gap_iff s frozen n gap).mp same)

theorem adjacent_iff {G : Type*} [Group G] (s frozen : G) (n : ℕ) :
    frozen * s^(n+1) = frozen * s^n ↔ s = 1 := by
  rw [gap_iff, orderOf_dvd_iff_pow_eq_one, pow_one]

/-- A diagonal rescaling of the two local slots and two common columns
    producing four unit entries already forces equal signs. -/
theorem reference_square {G : Type*} [Group G] {x y e f u v : G}
    (hxe : x * e = 1) (hye : y * e = 1)
    (hxf : x * f * u = 1) (hyf : y * f * v = 1) : u = v := by
  have h : x = y := mul_right_cancel (hxe.trans hye.symm)
  subst y
  exact mul_left_cancel (hxf.trans hyf.symm)

#print axioms rigid_projection
#print axioms gap_iff
#print axioms gap_even
#print axioms adjacent_iff
#print axioms reference_square

end PhaseObstructions
