import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.LinearIndependent.Lemmas
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! A concrete common-reference flattening over ℚ and
the cofactor exclusion for a small rough multiplier. -/
namespace RankLock
noncomputable section

variable {I A S : Type} [DecidableEq I]
abbrev V (I : Type) := (I × Bool) → ℚ

def tag (a : I × Bool) : V I := fun i =>
  if a.1 = i.1 then (if i.2 then (if a.2 then 1 else -1) else 1) else 0

def extract (a : I × Bool) : V I →ₗ[ℚ] ℚ where
  toFun v := (v (a.1,false) + (if a.2 then 1 else -1) * v (a.1,true))/2
  map_add' := by
    intros
    simp only [Pi.add_apply]
    ring
  map_smul' := by
    intros
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
    ring

theorem separated : LinearIndependent ℚ (tag (I := I)) := by
  apply LinearIndependent.of_pairwise_dual_eq_zero_one tag extract
  · rintro ⟨i,u⟩ ⟨j,v⟩ hv
    by_cases h : j = i
    · subst j
      cases u <;> cases v
      · exact (hv rfl).elim
      · norm_num [extract, tag]
      · norm_num [extract, tag]
      · exact (hv rfl).elim
    · simp [extract, tag, h]
  · rintro ⟨i,u⟩
    cases u <;> norm_num [extract, tag]

/-- Flattening of a diagonal slot array. The source is the full
matrix space, so there is no restriction on changes of basis there. -/
def flat [Fintype S] (rowColor : S → I × Bool) :
    (S × S → ℚ) →ₗ[ℚ] V I where
  toFun x := ∑ s : S, x (s,s) • tag (rowColor s)
  map_add' := by
    intros
    simp only [Pi.add_apply, add_smul, Finset.sum_add_distrib]
  map_smul' := by
    intros
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.smul_sum, smul_smul]

theorem flat_rank [Fintype S] [Fintype A] (code : A → I × Bool)
    (inj : Function.Injective code) (slot : S → A) (onto : Function.Surjective slot) :
    Module.finrank ℚ (LinearMap.range (flat (code ∘ slot))) = Fintype.card A := by
  classical
  have eq : LinearMap.range (flat (code ∘ slot)) =
      Submodule.span ℚ (Set.range (tag ∘ code)) := by
    apply le_antisymm
    · rintro _ ⟨x,rfl⟩
      change (∑ s : S, x (s,s) • tag (code (slot s))) ∈ _
      apply Submodule.sum_mem
      intro s _
      exact Submodule.smul_mem _ _ (Submodule.subset_span ⟨slot s, rfl⟩)
    · apply Submodule.span_le.mpr
      rintro _ ⟨a,rfl⟩
      obtain ⟨s,rfl⟩ := onto a
      refine ⟨fun j => if j.1 = s then 1 else 0, ?_⟩
      change (∑ t : S, (if t = s then (1 : ℚ) else 0) • tag (code (slot t))) = _
      rw [Finset.sum_eq_single s]
      · simp
      · intro t _ h
        simp [h]
      · simp
  rw [eq]
  exact finrank_span_eq_card (separated.comp code inj)

/-- More than the two separate source changes are allowed. -/
theorem gauge_rank {E F : Type} [AddCommGroup E] [Module ℚ E]
    [AddCommGroup F] [Module ℚ F] (T : E →ₗ[ℚ] F) (e : E ≃ₗ[ℚ] E) (f : F ≃ₗ[ℚ] F) :
    Module.finrank ℚ (LinearMap.range (f.toLinearMap.comp (T.comp e.toLinearMap))) =
      Module.finrank ℚ (LinearMap.range T) := by
  have h : LinearMap.range (f.toLinearMap.comp (T.comp e.toLinearMap)) =
      (LinearMap.range T).map f.toLinearMap := by
    ext y
    constructor
    · rintro ⟨x,rfl⟩
      exact ⟨T (e x), ⟨e x,rfl⟩,rfl⟩
    · rintro ⟨_,⟨x,rfl⟩,rfl⟩
      refine ⟨e.symm x, ?_⟩
      simp
  rw [h]
  exact f.finrank_map_eq _

/-- If P(y) divides N and N-mq is a central prime, no integer
between 2 and y divides m. Only that local condition enters here. -/
theorem rough_prime {y m : ℕ} (hm : 1 < m) (small : m ≤ y*y)
    (rough : ∀ d : ℕ, 1 < d → d ∣ m → y < d) : Nat.Prime m := by
  refine Nat.prime_def_lt'.mpr ⟨hm, ?_⟩
  intro d hd hlt hdvd
  have hy := rough d hd hdvd
  obtain ⟨e,rfl⟩ := hdvd
  have he : 1 < e := by
    by_contra! h
    have le := Nat.mul_le_mul_left d h
    omega
  have hy' := rough e he (dvd_mul_left e d)
  have bound : (y+1)*(y+1) ≤ d*e := Nat.mul_le_mul hy hy'
  nlinarith

#print axioms separated
#print axioms flat_rank
#print axioms gauge_rank
#print axioms rough_prime
end
end RankLock
