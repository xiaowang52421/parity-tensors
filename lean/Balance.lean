import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Row scaling, slot counts and a quadratic imbalance identity. -/
namespace ReferenceBalance

theorem slot_counts {p n U : ℕ} (h : p+n ≤ U) :
    (2*p + (2*U-(p+n))) + (2*n + (2*U-(p+n))) = 4*U ∧
    ((2*p + (2*U-(p+n)) : ℕ) : ℤ) = 2*(U:ℤ) + ((p:ℤ) - (n:ℤ)) ∧
    ((2*n + (2*U-(p+n)) : ℕ) : ℤ) = 2*(U:ℤ) - ((p:ℤ) - (n:ℤ)) := by
  omega

theorem decode {P Q J : ℕ} (h : P + Q ≤ J) :
    ((J+1)*P+Q)/(J+1) = P ∧ ((J+1)*P+Q)%(J+1) = Q := by
  have hq : Q < J+1 := by omega
  constructor
  · rw [Nat.add_comm, Nat.add_mul_div_left _ _ (by omega : 0 < J+1),
        Nat.div_eq_of_lt hq, zero_add]
  · rw [Nat.add_comm, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hq]

/-- With c the ambient column count divided by the output dimension,
    and Δ the common-line contribution per row, find the scaling for
    a single pair of directions. z2 denotes the positive squared length. -/
theorem row_frame {p q c Δ : ℝ} (hΔ : 0 < Δ) (hp : Δ < p) (hq : Δ < q)
    (h : p + q = c + Δ) :
    ∃ r z2 : ℝ, 0 < r ∧ r < 1 ∧ 0 < z2 ∧
      p*r/(z2+r^2) = q*(1-r)/(z2+(1-r)^2) ∧
      p*z2/(z2+r^2) + q*z2/(z2+(1-r)^2) = c ∧
      p*r^2/(z2+r^2) + q*(1-r)^2/(z2+(1-r)^2) = Δ := by
  have hc : 0 < c := by linarith
  have hD : 0 < c-Δ := by linarith
  let r := (q-Δ)/(c-Δ)
  have h0 : 0 < r := div_pos (sub_pos.mpr hq) hD
  have h1 : r < 1 := (div_lt_one hD).mpr (by linarith)
  have h2 : 0 < 1-r := by linarith
  have hr : r*(c-Δ) = q-Δ := div_mul_cancel₀ _ hD.ne'
  let z2 := c*r*(1-r)/Δ
  have hz : 0 < z2 := div_pos (mul_pos (mul_pos hc h0) h2) hΔ
  have hze : z2*Δ = c*r*(1-r) := div_mul_cancel₀ _ hΔ.ne'
  have hx : p*r/(z2+r^2) = Δ := by
    apply (div_eq_iff (by positivity : z2+r^2 ≠ 0)).mpr
    linarith only [congrArg (fun x : ℝ => r*x) h,
      congrArg (fun x : ℝ => r*x) hr, hze]
  have hy : q*(1-r)/(z2+(1-r)^2) = Δ := by
    apply (div_eq_iff (by positivity : z2+(1-r)^2 ≠ 0)).mpr
    linarith only [hr, congrArg (fun x : ℝ => r*x) hr, hze]
  refine ⟨r,z2,h0,h1,hz,hx.trans hy.symm,?_,?_⟩
  · calc
      _ = (p*r/(z2+r^2)) * z2/r +
          (q*(1-r)/(z2+(1-r)^2)) * z2/(1-r) := by
        have hnr := h0.ne'
        have hnr' := h2.ne'
        field_simp
      _ = c := by
        rw [hx,hy]
        field_simp
        nlinarith only [hze]
  · calc
      _ = p*r/(z2+r^2)*r + q*(1-r)/(z2+(1-r)^2)*(1-r) := by ring
      _ = Δ := by rw [hx,hy]; ring

theorem reference_sum {U d Δ c : ℝ}
    (h1 : Δ * (d + 1) = U) (h2 : c = 4*U - Δ) :
    3*U + d*Δ = c := by linarith

theorem gap_row (p n : ℤ) :
    (p+n)^2 - (p-n)^2 = 4*p*n := by ring

#print axioms slot_counts
#print axioms decode
#print axioms row_frame
#print axioms reference_sum
#print axioms gap_row

end ReferenceBalance
