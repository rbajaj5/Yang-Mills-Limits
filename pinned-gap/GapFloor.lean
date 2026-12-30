module

public import PinnedGap
public import Refinement

/-!
# A finite certificate for the fully pinned gap

The Fourier sum estimate, physical comparison and sampling error are
inputs. These lemmas check the rational margins and the application
of the two-time stability estimate in PinnedGap.
-/

public section
noncomputable section
open Real
namespace PinnedGap

/-- Upper bound for the secular sum with u equal to the inverse square
of the lattice count. -/
theorem secular_cap {S u : ℝ} (hu : 0 ≤ u)
    (h : S ≤ (1-u)/12 + (1+10*u-11*u^2)/675) :
    S ≤ 229/2700 := by
  linarith only [h, hu, sq_nonneg u]

/-- Apply the secular equation and the cap at its root. -/
theorem frequency_sq_floor {μ S u : ℝ} (hu : 0 ≤ u)
    (h : S ≤ (1-u)/12 + (1+10*u-11*u^2)/675)
    (heq : μ^2 * (1+S) = 1) :
    2700/2929 ≤ μ^2 := by
  have hmul := mul_le_mul_of_nonneg_left (secular_cap hu h) (sq_nonneg μ)
  linarith only [hmul, heq]

theorem frequency_floor {μ : ℝ} (hμ : 0 < μ) (hμ2 : 2700/2929 ≤ μ^2) :
    9601/10000 < μ := by
  by_contra! h
  have hm := mul_le_mul h h hμ.le (by norm_num)
  linarith only [hm, hμ2]

namespace Excitations

/-- The small-count localization estimate suffices after its uniform
error drops below one ten-thousandth. -/
theorem small_count_floor (P : Excitations) {μ : ℝ}
    (hμ : 0 < μ) (hμ2 : 2700/2929 ≤ μ^2)
    (hP : 2*μ - 1/10000 ≤ P.gap) :
    48/25 < P.gap := by
  linarith only [frequency_floor hμ hμ2, hP]

/-- The finite observation time is fixed independently of the lattice.
The physical and sampled oscillator traces are both ground-shifted. -/
theorem large_count_floor (P G : Excitations) {μ t : ℝ}
    (hμ : 0 < μ) (hμ2 : 2700/2929 ≤ μ^2)
    (hg : 2*μ - 1/10000 ≤ G.gap) (hmax : G.gap ≤ 2)
    (ht : 1000000 ≤ t)
    (hP : P.trace 41 ≤ 3/2) (hG : G.trace 41 ≤ 3/2)
    (hd : |P.defect t - G.defect t| ≤ exp (-2*t)/4) :
    48/25 < P.gap := by
  have ht0 : 0 < t := by linarith only [ht]
  have hstep : -2*t ≤ -t*G.gap := by
    linarith only [mul_le_mul_of_nonneg_left hmax ht0.le]
  have hd' : |P.defect t - G.defect t| ≤ exp (-t*G.gap)/4 :=
    hd.trans (div_le_div_of_nonneg_right (exp_le_exp.mpr hstep) (by norm_num))
  have hwin := (P.gap_window G (by norm_num : (0:ℝ) < 41)
    (by linarith only [ht]) hP hG hd').1
  have loss : (41 * G.gap + log 3) / t ≤ 84/1000000 := by
    rw [div_le_iff₀ ht0]
    linarith only [ht, hmax, log_le_sub_one_of_pos (by norm_num : (0:ℝ) < 3)]
  linarith only [frequency_floor hμ hμ2, hg, loss, hwin]

/-- A complete scalar chain. The sequences are log traces shifted by
the same ground energy at every refinement of each circumference.
The slope a therefore includes the difference of ground energies. -/
theorem floor_from_samples (P G : Excitations)
    {μ S u t B a ε : ℝ} {L₁ L₂ : ℕ → ℝ}
    (hu : 0 ≤ u) (hμ : 0 < μ)
    (sumBound : S ≤ (1-u)/12 + (1+10*u-11*u^2)/675)
    (secular : μ^2 * (1+S) = 1)
    (hg : 2*μ - 1/10000 ≤ G.gap) (hmax : G.gap ≤ 2)
    (ht : 1000000 ≤ t)
    (hP : P.trace 41 ≤ 3/2) (hG : G.trace 41 ≤ 3/2)
    (h₁ : Refinement.Control B L₁ (log (P.trace t)))
    (h₂ : Refinement.Control B L₂ (log (P.trace (2*t))))
    (hB : 0 ≤ B) (small : 4*B/3 ≤ 1)
    (short : |L₁ 0 - (a*t + log (G.trace t))| ≤ ε)
    (long : |L₂ 0 - (a*(2*t) + log (G.trace (2*t)))| ≤ ε)
    (budget : 3*ε + 2*(4*B/3) ≤ exp (-2*t)/4) :
    48/25 < P.gap := by
  have hμ2 := frequency_sq_floor hu sumBound secular
  exact P.large_count_floor G hμ hμ2 hg hmax ht hP hG
    ((Refinement.match_defect h₁ h₂ hB small short long).trans budget)


end Excitations
end PinnedGap

#print axioms PinnedGap.secular_cap
#print axioms PinnedGap.frequency_sq_floor
#print axioms PinnedGap.frequency_floor
#print axioms PinnedGap.Excitations.small_count_floor
#print axioms PinnedGap.Excitations.large_count_floor
#print axioms PinnedGap.Excitations.floor_from_samples
