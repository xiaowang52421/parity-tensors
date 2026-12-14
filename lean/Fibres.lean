import Mathlib.Data.Int.ModEq
import Mathlib.RingTheory.Coprime.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-!
Integer determinant charts and reflected cofactor identities.
This file contains no asymptotic or analytic estimates.
-/
namespace ReflectedFibres

def det (a b x y : ℤ) := a*y - b*x

/-- An index-N chart with primitive first column parametrizes exactly one
    determinant congruence, even if either coordinate is a non-unit mod N. -/
theorem inChart_iff {u v c d N : ℤ}
    (h : IsCoprime u v) (hd : det u v c d = N) (x y : ℤ) :
    N ∣ det u v x y ↔
      ∃ a b : ℤ, x = u*a + c*b ∧ y = v*a + d*b := by
  unfold det at *
  constructor
  · rintro ⟨b, hb⟩
    obtain ⟨s, t, hst⟩ := h
    let X := x - c*b
    let Y := y - d*b
    have hw : u*Y = v*X := by
      dsimp [X, Y]
      linear_combination hb - b*hd
    refine ⟨s*X + t*Y, b, ?_, ?_⟩
    · have hX : x = X + c*b := by dsimp [X]; ring
      linear_combination hX - X*hst - t*hw
    · have hY : y = Y + d*b := by dsimp [Y]; ring
      linear_combination hY - Y*hst + s*hw
  · rintro ⟨a, b, rfl, rfl⟩
    exact ⟨b, by rw [← hd]; ring⟩

/-- The two integer coordinates in a nondegenerate chart are unique. -/
theorem chart_injective {u v c d N a b A B : ℤ}
    (h : det u v c d = N) (hn : N ≠ 0)
    (hx : u*a + c*b = u*A + c*B) (hy : v*a + d*b = v*A + d*B) :
    a = A ∧ b = B := by
  unfold det at h
  constructor
  · apply mul_left_cancel₀ hn
    rw [← h]
    linear_combination d*hx - c*hy
  · apply mul_left_cancel₀ hn
    rw [← h]
    linear_combination u*hy - v*hx

theorem chart_covariance (u v c d a b A B : ℤ) :
    det (u*a+c*b) (v*a+d*b) (u*A+c*B) (v*A+d*B)
      = det u v c d * det a b A B := by
  unfold det
  ring

/-- Avoid discarding the extra drift in the long-shift coordinate. -/
theorem vertical_drift {u v c d N : ℤ} (hd : det u v c d = N) (a b : ℤ) :
    u*(v*a+d*b) = v*(u*a+c*b) + N*b := by
  unfold det at hd
  rw [← hd]
  ring

theorem interchange {u v c d N : ℤ} (hd : det u v c d = N) (k : ℤ) :
    det v u (k*v-d) (k*u-c) = N ∧
    u*(k*v-d) + v*c + N = k*u*v := by
  unfold det at *
  constructor <;> rw [← hd] <;> ring

/-- Dividing both endpoint contents preserves the fibre test
    when they are units at N. The determinant itself retains both factors. -/
theorem content_iff {g h N : ℤ} (hg : IsCoprime N g) (hh : IsCoprime N h)
    (u v x y : ℤ) :
    N ∣ det (g*u) (g*v) (h*x) (h*y) ↔ N ∣ det u v x y := by
  have hw : det (g*u) (g*v) (h*x) (h*y) = (g*h)*det u v x y := by
    unfold det
    ring
  rw [hw]
  exact ⟨(hg.mul_right hh).dvd_of_dvd_mul_left,
         fun h0 => dvd_mul_of_dvd_right h0 _⟩

/-- Using one primitive reference point
    suffices to propagate the congruence along a path. -/
theorem fibre_trans {u v N x y z w : ℤ}
    (hp : IsCoprime u v) (hx : N ∣ det u v x y) (hz : N ∣ det u v z w) :
    N ∣ det x y z w := by
  obtain ⟨s,t,hs⟩ := hp
  obtain ⟨i,hi⟩ := hx
  obtain ⟨j,hj⟩ := hz
  unfold det at *
  refine ⟨s*(x*j-z*i) + t*(y*j-w*i), ?_⟩
  linear_combination (s*x+t*y)*hj - (s*z+t*w)*hi - (x*w-y*z)*hs

/-- The shared-cofactor criterion requires integer equality. -/
theorem shared_cofactor {a b N u v : ℤ} (hab : IsCoprime a b) (ha : a ≠ 0) :
    (∃ h : ℤ, N-u = a*h ∧ N-v = b*h) ↔ b*u-a*v = N*(b-a) := by
  constructor
  · rintro ⟨h,hu,hv⟩
    linear_combination a*hv - b*hu
  · intro h
    have hdiv : a ∣ b*(N-u) := ⟨N-v, by linear_combination -h⟩
    obtain ⟨j,hj⟩ := hab.dvd_of_dvd_mul_left hdiv
    refine ⟨j, hj, mul_left_cancel₀ ha ?_⟩
    linear_combination h + b*hj

/-- A large common content restricts the short determinant difference. -/
theorem content_dvd_quotient {l m s a b r k N j : ℤ}
    (hl : IsCoprime l N) (hm : l ∣ m) (hs : l ∣ s)
    (hj : b*m*k - a*r*s = N*j) : l ∣ j := by
  apply hl.dvd_of_dvd_mul_left
  rw [← hj]
  exact dvd_sub (dvd_mul_of_dvd_left (dvd_mul_of_dvd_right hm _) _)
    (dvd_mul_of_dvd_right hs _)

/-- Exact lift to a product modulus. The rational phase is minus u times w. -/
theorem lift_iff {u v N j q w : ℤ} (hn : N ≠ 0) (hj : u-v = N*j) :
    v ≡ u*(1+N*w) [ZMOD N*q] ↔ j ≡ -(u*w) [ZMOD q] := by
  have hv : v = u-N*j := by linear_combination -hj
  rw [hv, Int.modEq_iff_dvd, Int.modEq_iff_dvd]
  have h : u*(1+N*w)-(u-N*j) = N * -(-(u*w)-j) := by ring
  rw [h, mul_dvd_mul_iff_left hn, dvd_neg]

/-- Fibre projection on h, without assuming that t,t' are
    units away from N. -/
theorem cofactor_class_iff {a b t t' u v M : ℤ}
    (ha : IsCoprime M a) (hb : IsCoprime M b)
    (hu : t ≡ a*u [ZMOD M]) (hv : t' ≡ b*v [ZMOD M]) :
    u ≡ v [ZMOD M] ↔ M ∣ a*t' - b*t := by
  have hmod : a*t' - b*t ≡ (a*b)*(v-u) [ZMOD M] := by
    convert (hv.mul_left a).sub (hu.mul_left b) using 1
    ring
  rw [Int.modEq_iff_dvd]
  have hdiv : M ∣ (a*b)*(v-u) - (a*t' - b*t) := Int.modEq_iff_dvd.mp hmod
  constructor
  · intro h
    have hk := dvd_mul_of_dvd_right h (a*b)
    simpa using dvd_sub hk hdiv
  · intro h
    exact (ha.mul_right hb).dvd_of_dvd_mul_left (by simpa using dvd_add hdiv h)

#print axioms inChart_iff
#print axioms chart_injective
#print axioms chart_covariance
#print axioms vertical_drift
#print axioms interchange
#print axioms content_iff
#print axioms fibre_trans
#print axioms shared_cofactor
#print axioms content_dvd_quotient
#print axioms lift_iff
#print axioms cofactor_class_iff

end ReflectedFibres
