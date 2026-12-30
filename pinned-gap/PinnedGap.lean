module

public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Topology.Algebra.InfiniteSum.Real
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-!
# Two-time estimates for a ground-shifted spectrum

The applications in Pinned-Gap.tex use Yu Tong's finite-volume comparison
hypotheses. This file works directly with nonnegative excitation energies.
One ground state is removed before indexing, so index zero is the first
excitation. There is no ordering requirement on any subsequent levels.
-/

public section
noncomputable section
open Real
namespace PinnedGap

structure Excitations where
  energy : ℕ → ℝ
  bottom : 0 ≤ energy 0
  least : ∀ j, energy 0 ≤ energy j
  finite : ∀ s : ℝ, 0 < s → Summable (fun j => exp (-s * energy j))

namespace Excitations
variable (S : Excitations) {t u : ℝ}

@[expose] def gap := S.energy 0
@[expose] def trace (s : ℝ) := 1 + ∑' j, exp (-s * S.energy j)
@[expose] def defect (s : ℝ) := 2 * log (S.trace s) - log (S.trace (2*s))

theorem first_weight (ht : 0 < t) : 1 + exp (-t * S.gap) ≤ S.trace t :=
  add_le_add le_rfl ((S.finite t ht).le_tsum 0 (fun _ _ => (exp_pos _).le))

theorem unit_bound (s : ℝ) : 1 ≤ S.trace s :=
  le_add_of_nonneg_right (tsum_nonneg fun _ => (exp_pos _).le)

theorem tail_decay (ht : 0 < t) (hu : t ≤ u) :
    S.trace u - 1 ≤ exp (-(u-t) * S.gap) * (S.trace t - 1) := by
  unfold trace
  rw [add_sub_cancel_left, add_sub_cancel_left, ← tsum_mul_left]
  apply (S.finite u (ht.trans_le hu)).tsum_le_tsum _ ((S.finite t ht).mul_left _)
  intro j
  rw [← exp_add, exp_le_exp]
  unfold gap
  linarith only [mul_le_mul_of_nonneg_right (S.least j) (sub_nonneg.mpr hu)]

private theorem decay_at_double (ht : 0 < t) :
    S.trace (2*t) ≤ 1 + exp (-t * S.gap) * (S.trace t-1) := by
  have h := S.tail_decay ht (show t ≤ 2*t by linarith)
  rw [show 2*t-t = t by ring] at h
  linarith only [h]

private theorem at_most_one (ht : 0 < t) : exp (-t*S.gap) ≤ 1 :=
  exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr ht.le) S.bottom)

private theorem bracket (ht : 0 < t) :
    log (S.trace t) ≤ S.defect t ∧ S.defect t ≤ 2 * log (S.trace t) := by
  have b := S.unit_bound (2*t)
  have k : S.trace (2*t) ≤ S.trace t := by
    linarith only [S.decay_at_double ht,
      mul_le_mul_of_nonneg_right (S.at_most_one ht) (sub_nonneg.mpr (S.unit_bound t))]
  unfold defect
  constructor <;> linarith only [log_le_log (zero_lt_one.trans_le b) k, log_nonneg b]

private theorem two_weights {q r : ℝ} (hr : 0 ≤ r) (hr' : r ≤ 1) (hq : 1+r ≤ q) :
    (1+r)^2 * (1 + r*(q-1)) ≤ (1+r^2)*q^2 := by
  have h : 0 ≤ 2-r+r^2 := by linarith [sq_nonneg r]
  have hp := mul_nonneg (sub_nonneg.mpr hq)
    (add_nonneg (mul_nonneg (show 0 ≤ 1+r^2 by positivity) (sub_nonneg.mpr hq))
      (mul_nonneg (show 0 ≤ 1+r by positivity) h))
  linarith only [hp]

/-- Sharp lower bound for the ratio in terms of the gap alone. -/
theorem two_time_refined (ht : 0 < t) :
    (1 + exp (-t * S.gap))^2 ≤
      (1 + exp (-t * S.gap)^2) * exp (S.defect t) := by
  let r := exp (-t * S.gap)
  have ht2 := zero_lt_one.trans_le (S.unit_bound (2*t))
  have ht1 := zero_lt_one.trans_le (S.unit_bound t)
  have eq : exp (S.defect t) * S.trace (2*t) = S.trace t ^ 2 := by
    rw [defect, exp_sub, two_mul, exp_add, exp_log ht1, exp_log ht2,
      div_mul_cancel₀ _ ht2.ne', sq]
  apply le_of_mul_le_mul_right _ ht2
  rw [mul_assoc, eq]
  exact (mul_le_mul_of_nonneg_left (S.decay_at_double ht) (sq_nonneg (1+r))).trans
    (two_weights (exp_pos _).le (S.at_most_one ht) (S.first_weight ht))

/-- The function (1+r)^2/(1+r^2) is strictly increasing on [0,1]. -/
theorem factor_of_defect (ht : 0 < t) {a : ℝ} (ha : 0 ≤ a) (ha' : a < 1)
    (h : exp (S.defect t) ≤ (1+a)^2 / (1+a^2)) :
    exp (-t * S.gap) ≤ a := by
  let r := exp (-t * S.gap)
  have hr : r ≤ 1 := S.at_most_one ht
  have k : (1+r)^2 * (1+a^2) ≤ (1+r^2) * (1+a)^2 := by
    apply (mul_le_mul_of_nonneg_right (S.two_time_refined ht) (by positivity : 0 ≤ 1+a^2)).trans
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left ((le_div_iff₀ (by positivity)).mp h) (by positivity)
  change r ≤ a
  by_contra! w
  have p : 0 < 1-a*r :=
    sub_pos.mpr ((mul_le_of_le_one_right ha hr).trans_lt ha')
  linarith only [k, mul_pos (sub_pos.mpr w) p]

/-- The sufficient log-error budget after cancellation of the energy shift. -/
theorem trace_floor {T : ℝ} (ht : 0 < t) (horizon : t ≤ T)
    (h : S.defect t ≤ 2*log (11/10) + 3/20) : log (9/2) / T ≤ S.gap := by
  have k : exp (-t * S.gap) ≤ 2/9 := by
    apply S.factor_of_defect ht (by norm_num) (by norm_num)
    apply (exp_le_exp.mpr h).trans
    rw [exp_add, two_mul, exp_add, exp_log (by norm_num : (0:ℝ) < 11/10)]
    linarith only [exp_bound_div_one_sub_of_interval
      (by norm_num : (0:ℝ) ≤ 3/20) (by norm_num)]
  have b : exp (-t * S.gap) ≤ exp (-log (9/2)) := by
    rw [exp_neg, exp_log (by norm_num : (0:ℝ) < 9/2)]
    exact k.trans (by norm_num)
  rw [exp_le_exp] at b
  apply (div_le_div_of_nonneg_left (log_pos (by norm_num : (1:ℝ) < 9/2)).le ht horizon).trans
  rw [div_le_iff₀ ht]
  linarith only [b]

/-- Work with two shifted traces. A linear term includes the difference
of their ground energies. The two one-sided errors need not be equal. -/
theorem comparison_floor (G : Excitations) {T : ℝ} (ht : 0 < t) (htT : t ≤ T)
    (cap : G.trace t ≤ 11/10)
    (budget : ∃ slope short long : ℝ,
      log (S.trace t) - log (G.trace t) ≤ slope*t + short ∧
      slope*(2*t) - long ≤ log (S.trace (2*t)) - log (G.trace (2*t)) ∧
      short + short + long ≤ 3/20) :
    log (9/2) / T ≤ S.gap := by
  obtain ⟨a, x, y, hx, hy, cost⟩ := budget
  apply S.trace_floor ht htT
  unfold defect
  linarith only [hx, hy, cost, log_nonneg (G.unit_bound (2*t)),
    log_le_log (zero_lt_one.trans_le (G.unit_bound t)) cap]

/-- Exponential bounds on the log defect from one earlier trace cap. -/
theorem defect_window {s : ℝ} (hs : 0 < s) (ht : s ≤ t) (hQ : S.trace s ≤ 3/2) :
    exp (-t * S.gap) / 2 ≤ S.defect t ∧
      S.defect t ≤ exp (-(t-s) * S.gap) := by
  have hp := hs.trans_le ht
  have hpos := zero_lt_one.trans_le (S.unit_bound t)
  constructor
  · let r := exp (-t * S.gap)
    have hr : 0 < r := exp_pos _
    have h1 : r ≤ 1 := exp_le_one_iff.mpr
      (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hp.le) S.bottom)
    have h2 : 0 < 1+r := by positivity
    have h3 := log_le_sub_one_of_pos (inv_pos.mpr h2)
    rw [log_inv] at h3
    have h4 : (1+r)⁻¹ ≤ 1-r/2 := by
      rw [inv_eq_one_div, div_le_iff₀ h2]
      linarith only [mul_nonneg hr.le (sub_nonneg.mpr h1)]
    have h5 := (log_le_log h2 (S.first_weight hp)).trans (S.bracket hp).1
    change r / 2 ≤ _
    linarith only [h3,h4,h5]
  · have h := mul_le_mul_of_nonneg_left
      (show S.trace s - 1 ≤ 1/2 by linarith only [hQ]) (exp_pos (-(t-s) * S.gap)).le
    linarith only [(S.bracket hp).2, log_le_sub_one_of_pos hpos,
      (S.tail_decay hs ht).trans h]

/-- A two-sided stability estimate. Any positive reference time s works.
The hypotheses bound the absolute log-defect error at t. -/
theorem gap_window (G : Excitations) {s : ℝ} (hs : 0 < s) (ht : s < t)
    (hS : S.trace s ≤ 3/2) (hG : G.trace s ≤ 3/2)
    (hd : |S.defect t - G.defect t| ≤ exp (-t * G.gap) / 4) :
    G.gap - (s * G.gap + log 3) / t ≤ S.gap ∧
    S.gap ≤ G.gap + (s * G.gap + log 4) / (t-s) := by
  obtain ⟨a,b⟩ := S.defect_window hs ht.le hS
  obtain ⟨p,q⟩ := G.defect_window hs ht.le hG
  obtain ⟨l,u⟩ := abs_le.mp hd
  constructor
  · have h : exp (-t*S.gap) ≤ exp (log 3 + (-(t-s)*G.gap)) := by
      rw [exp_add, exp_log (by norm_num : (0:ℝ) < 3)]
      linarith only [a,p,q,u]
    rw [exp_le_exp] at h
    rw [sub_le_comm, le_div_iff₀ (hs.trans ht)]
    linarith only [h]
  · have h : exp (-t*G.gap) ≤ exp (log 4 + (-(t-s)*S.gap)) := by
      rw [exp_add, exp_log (by norm_num : (0:ℝ) < 4)]
      linarith only [l,p,b]
    rw [exp_le_exp] at h
    rw [← sub_le_iff_le_add', le_div_iff₀ (sub_pos.mpr ht)]
    linarith only [h]

end Excitations

namespace Transfer

/-- Comparison coefficient in the two-slice estimate of Yu Tong. -/
def previous (c : ℝ) := min (1/100) (36/25 * c)

/-- The factor 999/1000 accounts for the error in each overlap estimate.
Cap the minorization at the point where the coefficient of the unused
contraction bound would change sign. -/
def refinedSeparation (c : ℝ) : ℝ :=
  let b := min c (500/999)
  2*b*(999/1000)^2 / (1 + 2*b*(999/1000))

variable {c : ℝ}

theorem separation_lt_refined (hc : 0 < c) : previous c < refinedSeparation c := by
  let b := min c (500/999)
  have hb : 0 < b := lt_min hc (by norm_num)
  have hl : previous c ≤ 1/100 := min_le_left _ _
  have hs : previous c ≤ 36/25*b := by
    unfold b
    rcases le_total c (500/999) with h|h
    · rw [min_eq_left h]
      exact min_le_right _ _
    · rw [min_eq_right h]
      linarith only [hl]
  apply (lt_div_iff₀ (show 0 < 1 + 2*b*(999/1000) by positivity)).mpr
  linarith only [hs, hb, mul_le_mul_of_nonneg_right hl hb.le]

theorem refinedSeparation_lt_one (hc : 0 < c) : refinedSeparation c < 1 := by
  let b := min c (500/999)
  have hb : 0 < b := lt_min hc (by norm_num)
  apply (div_lt_iff₀ (show 0 < 1 + 2*b*(999/1000) by positivity)).mpr
  linarith only [hb]

/-- Gain in the exponent, before converting from the transfer time. -/
def refinedRate (c : ℝ) : ℝ := -log (1 - refinedSeparation c)

theorem separation_lt_rate (hc : 0 < c) : previous c < refinedRate c := by
  refine (separation_lt_refined hc).trans_le ?_
  unfold refinedRate
  linarith only [log_le_sub_one_of_pos (sub_pos.mpr (refinedSeparation_lt_one hc))]

/-- Here R is the sum of both diagonal losses, C the sum of both cross
terms. Contraction on the absolute value gives C ≤ R. -/
private theorem combine_losses {R C z : ℝ} (hc : 0 < c) (he : R + C ≤ 1 - z)
    (hk : C ≤ R) (hm : min c (500/999) * ((999/1000)^2 - 2*(999/1000)*R) ≤ C) :
    z ≤ 1 - refinedSeparation c := by
  let b := min c (500/999)
  have hb : 0 < b := lt_min hc (by norm_num)
  have hcap : 0 ≤ 1 - 2*b*(999/1000) := by
    linarith only [show b ≤ 500/999 from min_le_right _ _]
  have hd : 0 < 1 + 2*b*(999/1000) := by positivity
  rw [le_sub_comm]
  apply (div_le_iff₀ hd).mpr
  linarith only [hm, mul_nonneg hcap (sub_nonneg.mpr hk),
    mul_le_mul_of_nonneg_right he hd.le]

/-- Evidence from one direction of a balanced sign pair. A and B
are nonnegative overlaps multiplied by the norm of the corresponding
sign part. Both norms are 1/√2, which gives the factor 2 below. -/
def oriented (c r s cross : ℝ) : Prop :=
  ∃ A B : ℝ, 0 ≤ A ∧ 0 ≤ B ∧ 999/2000 - r ≤ A ∧ 999/2000 - s ≤ B ∧
    2*c*(A*B) ≤ cross

private theorem oriented_bound {r s cross : ℝ} (hc : 0 < c)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (ho : oriented c r s cross) :
    min c (500/999) * ((999/1000)^2 / 2 - (999/1000)*(r+s)) ≤ cross := by
  obtain ⟨A,B,hA,hB,ha,hb,h⟩ := ho
  have hprod : (999/1000)^2 / 2 - (999/1000)*(r+s) ≤ 2*(A*B) := by
    rcases le_total (r+s) (999/2000) with low|high
    · have k := mul_le_mul ha hb (by linarith only [low,hr]) hA
      linarith only [k,mul_nonneg hr hs]
    · linarith only [high,mul_nonneg hA hB]
  have hcap : 0 < min c (500/999) := lt_min hc (by norm_num)
  apply (mul_le_mul_of_nonneg_left hprod hcap.le).trans
  linarith only [mul_le_mul_of_nonneg_right (min_le_left c (500/999))
    (mul_nonneg hA hB), h]

/-- The compact estimate in scalar form. r and s are the diagonal losses.
The two cross pairings can differ. The first two inequalities are obtained
by testing on the signed vector and its absolute value respectively. -/
theorem compact_rate {r s p n z : ℝ} (hc : 0 < c) (hz : 0 < z)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (signedTest : r+s+(p+n) ≤ 1-z)
    (absoluteTest : p+n ≤ r+s) (forward : oriented c r s p)
    (backward : oriented c s r n) :
    previous c < refinedRate c ∧ refinedRate c ≤ -log z := by
  have upper : z ≤ 1 - refinedSeparation c := by
    apply combine_losses hc signedTest absoluteTest
    linarith only [oriented_bound hc hr hs forward, oriented_bound hc hs hr backward]
  exact ⟨separation_lt_rate hc, neg_le_neg (log_le_log hz upper)⟩

end Transfer
end PinnedGap

#print axioms PinnedGap.Excitations.comparison_floor
#print axioms PinnedGap.Excitations.gap_window
#print axioms PinnedGap.Transfer.compact_rate
