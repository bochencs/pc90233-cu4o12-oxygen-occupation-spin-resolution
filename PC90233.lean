import Mathlib.Algebra.Order.Star.Real
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic.Ring

/-! Spectral interval estimates and positivity on a four-dimensional parameter cell. -/

namespace ParentSpectrum

open Finset

section Spectral

variable {ι : Type*} [Fintype ι]

/-- A weighted second moment of the residual at an arbitrary shift. -/
def moment (w energy : ι → ℝ) (shift : ℝ) : ℝ :=
  ∑ i, w i * (energy i - shift) ^ 2

theorem centered_sum (w energy : ι → ℝ) (m : ℝ)
    (hunit : ∑ i, w i = 1) (hmean : ∑ i, w i * energy i = m) :
    ∑ i, w i * (energy i - m) = 0 := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hmean, hunit, one_mul, sub_self]

/-- The exact cost of changing the spectral shift. -/
theorem moment_shift (w energy : ι → ℝ) (m z : ℝ)
    (hunit : ∑ i, w i = 1) (hmean : ∑ i, w i * energy i = m) :
    moment w energy z = moment w energy m + (m - z) ^ 2 := by
  have hzero := centered_sum w energy m hunit hmean
  calc
    moment w energy z =
        ∑ i, (w i * (energy i - m) ^ 2 + w i * (energy i - m) * (2 * (m - z)) +
          w i * (m - z) ^ 2) := by
      unfold moment
      apply sum_congr rfl
      intro i _
      ring
    _ = moment w energy m + (m - z) ^ 2 := by
      rw [sum_add_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, hunit, hzero]
      simp [moment]

/-- Temple's estimate in an orthonormal eigenbasis. The bottom eigenvalue
may occur with arbitrary multiplicity. -/
theorem temple (w energy : ι → ℝ) (bottom cut m z : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hunit : ∑ i, w i = 1)
    (hmean : ∑ i, w i * energy i = m)
    (hgap : bottom < cut) (hm : m < cut)
    (hspectral : ∀ i, energy i = bottom ∨ cut ≤ energy i) :
    (m - bottom) * (cut - m) ≤ moment w energy m ∧
    moment w energy m ≤ moment w energy z ∧
    m - moment w energy z / (cut - m) ≤ bottom ∧ bottom ≤ m := by
  have hzero := centered_sum w energy m hunit hmean
  have hlow : bottom ≤ m := by
    calc
      bottom = ∑ i, w i * bottom := by rw [← sum_mul, hunit, one_mul]
      _ ≤ ∑ i, w i * energy i := by
        apply sum_le_sum
        intro i _
        apply mul_le_mul_of_nonneg_left _ (hw i)
        rcases hspectral i with h | h
        · exact h.ge
        · exact hgap.le.trans h
      _ = m := hmean
  have hpos : 0 ≤ ∑ i, w i * ((energy i - bottom) * (energy i - cut)) := by
    apply sum_nonneg
    intro i _
    apply mul_nonneg (hw i)
    rcases hspectral i with h | h
    · simp [h]
    · exact mul_nonneg (sub_nonneg.mpr (hgap.le.trans h)) (sub_nonneg.mpr h)
  have identity :
      ∑ i, w i * ((energy i - bottom) * (energy i - cut)) =
          moment w energy m - (m - bottom) * (cut - m) := by
    calc
      _ = ∑ i, (w i * (energy i - m) ^ 2 + w i * (energy i - m) *
          (2 * m - bottom - cut) - w i * ((m - bottom) * (cut - m))) := by
        apply sum_congr rfl
        intro i _
        ring
      _ = _ := by
        rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, hunit, hzero]
        simp [moment]
  rw [identity, sub_nonneg] at hpos
  have hshift : moment w energy m ≤ moment w energy z := by
    rw [moment_shift w energy m z hunit hmean]
    exact le_add_of_nonneg_right (sq_nonneg _)
  refine ⟨hpos, hshift, ?_, hlow⟩
  rw [sub_le_comm, le_div_iff₀ (sub_pos.mpr hm)]
  exact hpos.trans hshift

end Spectral

section Interpolation

variable {n : Type*}

/-- Interpolation of two endpoint matrices. -/
def blend (t : ℝ) (A B : Matrix n n ℝ) := (1 - t) • A + t • B

theorem positive_blend {t : ℝ} {A B : Matrix n n ℝ}
    (ht : t ∈ Set.Icc (0 : ℝ) 1) (ha : A.PosDef) (hb : B.PosDef) :
    (blend t A B).PosDef := by
  rcases ht.1.eq_or_lt with h | h
  · subst t
    simpa [blend] using ha
  rcases ht.2.eq_or_lt with k | k
  · subst t
    simpa [blend] using hb
  exact (ha.smul (sub_pos.mpr k)).add (hb.smul h)

/-- Positive definiteness at all sixteen vertices gives positive definiteness
throughout the cell for any matrix family separately affine in each coordinate. -/
theorem positive_cell (A : ℝ → ℝ → ℝ → ℝ → Matrix n n ℝ)
    (hx : ∀ x y z t, A x y z t = blend x (A 0 y z t) (A 1 y z t))
    (hy : ∀ x y z t, A x y z t = blend y (A x 0 z t) (A x 1 z t))
    (hz : ∀ x y z t, A x y z t = blend z (A x y 0 t) (A x y 1 t))
    (ht : ∀ x y z t, A x y z t = blend t (A x y z 0) (A x y z 1))
    (hcorner : ∀ a ∈ ({0, 1} : Set ℝ), ∀ b ∈ ({0, 1} : Set ℝ),
        ∀ c ∈ ({0, 1} : Set ℝ), ∀ d ∈ ({0, 1} : Set ℝ), (A a b c d).PosDef)
    (x y z t : ℝ) (ux : x ∈ Set.Icc (0 : ℝ) 1) (uy : y ∈ Set.Icc (0 : ℝ) 1)
    (uz : z ∈ Set.Icc (0 : ℝ) 1) (ut : t ∈ Set.Icc (0 : ℝ) 1) :
    (A x y z t).PosDef := by
  have h₃ (a b c : ℝ) (ha : a ∈ ({0, 1} : Set ℝ)) (hb : b ∈ ({0, 1} : Set ℝ))
      (hc : c ∈ ({0, 1} : Set ℝ)) : (A a b c t).PosDef := by
    rw [ht]
    apply positive_blend ut
    · exact hcorner a ha b hb c hc 0 (by simp)
    · exact hcorner a ha b hb c hc 1 (by simp)
  have h₂ (a b : ℝ) (ha : a ∈ ({0, 1} : Set ℝ)) (hb : b ∈ ({0, 1} : Set ℝ)) :
      (A a b z t).PosDef := by
    rw [hz]
    exact positive_blend uz (h₃ a b 0 ha hb (by simp)) (h₃ a b 1 ha hb (by simp))
  have h₁ (a : ℝ) (ha : a ∈ ({0, 1} : Set ℝ)) : (A a y z t).PosDef := by
    rw [hy]
    exact positive_blend uy (h₂ a 0 ha (by simp)) (h₂ a 1 ha (by simp))
  rw [hx]
  exact positive_blend ux (h₁ 0 (by simp)) (h₁ 1 (by simp))

end Interpolation

#print axioms centered_sum
#print axioms moment_shift
#print axioms temple
#print axioms positive_blend
#print axioms positive_cell

end ParentSpectrum
