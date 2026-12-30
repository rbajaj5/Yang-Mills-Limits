module

public import Mathlib.Topology.Instances.Real.Lemmas
public import Mathlib.Topology.Order.OrderClosed
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum

/-!
# Passing from sampled log traces to continuous time

At refinement j the mesh is divided by 2^j. The loss estimate need only
hold while the loss accumulated so far is at most one. Convergence at
each fixed lattice and the one-step estimates are analytic inputs.
-/

public section
open Filter Topology
namespace PinnedGap.Refinement

/-- L j is a sampled log trace and z is its continuous-time limit. -/
structure Control (B : ℝ) (L : ℕ → ℝ) (z : ℝ) : Prop where
  step : ∀ j : ℕ, L 0 - L j ≤ 1 →
    0 ≤ L j - L (j + 1) ∧ L j - L (j + 1) ≤ B * (1/4 : ℝ)^j
  limit : Tendsto L atTop (𝓝 z)

variable {B z : ℝ} {L : ℕ → ℝ}

/-- The geometric remainder pays for the next step, including at 4 B / 3 = 1. -/
theorem Control.finite_loss (h : Control B L z) (hB : 0 ≤ B) (small : 4*B/3 ≤ 1)
    (j : ℕ) : 0 ≤ L 0 - L j ∧ L 0 - L j ≤ 4*B/3 * (1 - (1/4 : ℝ)^j) := by
  induction j with
  | zero => simp
  | succ j ih =>
    have rem := mul_nonneg hB (pow_nonneg (by norm_num : (0:ℝ) ≤ 1/4) j)
    have safe : L 0 - L j ≤ 1 := by linarith only [ih.2, rem, small]
    obtain ⟨lo, hi⟩ := h.step j safe
    constructor
    · linarith only [ih.1, lo]
    · rw [pow_succ]
      linarith only [ih.2, hi]

/-- The bound is independent of the number of refinements. -/
theorem Control.limit_loss (h : Control B L z) (hB : 0 ≤ B) (small : 4*B/3 ≤ 1) :
    0 ≤ L 0 - z ∧ L 0 - z ≤ 4*B/3 := by
  have upper : z ≤ L 0 := le_of_tendsto' h.limit fun j =>
    sub_nonneg.mp (h.finite_loss hB small j).1
  have lower : L 0 - 4*B/3 ≤ z := by
    refine ge_of_tendsto' h.limit ?_
    intro j
    have rem := mul_nonneg hB (pow_nonneg (by norm_num : (0:ℝ) ≤ 1/4) j)
    linarith only [(h.finite_loss hB small j).2, rem]
  exact ⟨sub_nonneg.mpr upper, by linarith only [lower]⟩

/-- A sampled comparison with linear shift a*t transfers to the limit. -/
theorem Control.match_limit (h : Control B L z) (hB : 0 ≤ B) (small : 4*B/3 ≤ 1)
    {a t g ε : ℝ} (sample : |L 0 - (a*t + g)| ≤ ε) :
    |z - (a*t + g)| ≤ ε + 4*B/3 := by
  obtain ⟨lo, hi⟩ := h.limit_loss hB small
  obtain ⟨p, q⟩ := abs_le.mp sample
  apply abs_le.mpr
  constructor <;> linarith only [lo, hi, p, q, hB]

/-- The two sampled log traces use the same energy shift. The signs of
the losses give a refinement penalty of 2 * (4 B / 3) in the defect. -/
theorem match_defect {L₁ L₂ : ℕ → ℝ} {z₁ z₂ a t g₁ g₂ ε : ℝ}
    (h₁ : Control B L₁ z₁) (h₂ : Control B L₂ z₂)
    (hB : 0 ≤ B) (small : 4*B/3 ≤ 1)
    (short : |L₁ 0 - (a*t + g₁)| ≤ ε) (long : |L₂ 0 - (a*(2*t) + g₂)| ≤ ε) :
    |(2*z₁ - z₂) - (2*g₁ - g₂)| ≤ 3*ε + 2*(4*B/3) := by
  obtain ⟨x, y⟩ := h₁.limit_loss hB small
  obtain ⟨u, v⟩ := h₂.limit_loss hB small
  obtain ⟨p, q⟩ := abs_le.mp short
  obtain ⟨r, s⟩ := abs_le.mp long
  apply abs_le.mpr
  constructor <;> linarith only [x, y, u, v, p, q, r, s, hB]

end PinnedGap.Refinement

#print axioms PinnedGap.Refinement.Control.limit_loss
#print axioms PinnedGap.Refinement.Control.match_limit
#print axioms PinnedGap.Refinement.match_defect
