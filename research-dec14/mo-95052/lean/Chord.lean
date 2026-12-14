import Question
import Mathlib.Probability.ProductMeasure
import Mathlib.Probability.ConditionalProbability
import Mathlib.Tactic
open OMA.S_mo_95052 MeasureTheory ProbabilityTheory Set Filter Real
open scoped ENNReal Topology
namespace ChordCheck
noncomputable section

abbrev PathSpace := ℕ → Draw

theorem memSquare (x : Point) :
    x ∈ region square ↔ |x.1| ≤ 1 / 2 ∧ |x.2| ≤ 1 / 2 := by
  simp [region, square, abs_le, neg_le, and_comm, and_left_comm, and_assoc]

theorem projection_bound (θ : ℝ) (x : Point) (hx : x ∈ region square) :
    |cos θ * x.1 + sin θ * x.2| ≤ (|cos θ| + |sin θ|) / 2 := by
  obtain ⟨h, k⟩ := (memSquare x).mp hx
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  linarith [mul_le_mul_of_nonneg_left h (abs_nonneg (cos θ)),
    mul_le_mul_of_nonneg_left k (abs_nonneg (sin θ))]

theorem width_pos (θ : ℝ) : 0 < |cos θ| + |sin θ| := by
  have hc : cos θ ^ 2 ≤ |cos θ| := by
    rw [← sq_abs]
    nlinarith [abs_nonneg (cos θ), abs_cos_le_one θ]
  have hs : sin θ ^ 2 ≤ |sin θ| := by
    rw [← sq_abs]
    nlinarith [abs_nonneg (sin θ), abs_sin_le_one θ]
  linarith [sin_sq_add_cos_sq θ]

theorem offset_attained (d : Draw) :
    (∃ x ∈ region square, offset d x = 0) ↔
      |d.2.1| ≤ (|cos d.1| + |sin d.1|) / 2 := by
  constructor
  · rintro ⟨x,h,e⟩
    unfold offset at e
    rw [← sub_eq_zero.mp e]
    exact projection_bound d.1 x h
  · intro h
    let t := d.2.1 / (|cos d.1| + |sin d.1|)
    have w := width_pos d.1
    have ht : |t| ≤ 1 / 2 := by
      unfold t
      rw [abs_div, abs_of_pos w, div_le_iff₀ w]
      linarith
    let s (a : ℝ) := if 0 ≤ a then t else -t
    have h1 (a : ℝ) : |s a| ≤ 1/2 := by unfold s; split <;> simpa using ht
    have h2 (a : ℝ) : a * s a = |a| * t := by
      unfold s
      split
      · next ha => rw [abs_of_nonneg ha]
      · next ha => rw [abs_of_neg (not_le.mp ha)]; ring
    refine ⟨(s (cos d.1), s (sin d.1)), (memSquare _).mpr ⟨h1 _,h1 _⟩, ?_⟩
    change cos d.1 * s (cos d.1) + sin d.1 * s (sin d.1) - d.2.1 = 0
    rw [h2, h2, ← add_mul, mul_div_cancel₀ _ w.ne', sub_self]

theorem hit_formula :
    hitsSquare = {d : Draw | d.1 ∈ Ico 0 Real.pi ∧ d.2.2 ∈ Ico 0 1 ∧
        |d.2.1| ≤ (|cos d.1| + |sin d.1|) / 2} := by
  ext d
  simp only [hitsSquare, mem_ofPred_eq, offset_attained]

theorem hit_measurable : MeasurableSet hitsSquare := by
  rw [hit_formula]
  exact (measurable_fst measurableSet_Ico).inter
    (((measurable_snd.comp measurable_snd) measurableSet_Ico).inter
      (measurableSet_le (show Measurable (fun z : Draw => |z.2.1|) by fun_prop)
        (show Measurable (fun z : Draw => (|cos z.1| + |sin z.1|) / 2) by fun_prop)))

theorem hit_pos : 0 < volume hitsSquare := by
  have h : (Ico 0 Real.pi ×ˢ (Icc (-(1/2) : ℝ) (1/2) ×ˢ Ico (0:ℝ) 1)) ⊆ hitsSquare := by
    rintro ⟨θ,t,c⟩ ⟨hθ,ht,hc⟩
    refine ⟨hθ,hc,⟨(cos θ*t, sin θ*t), (memSquare _).mpr ?_, ?_⟩⟩
    · have ht' : |t| ≤ 1/2 := abs_le.mpr ht
      simp only [abs_mul]
      exact ⟨(mul_le_of_le_one_left (abs_nonneg _) (abs_cos_le_one _)).trans ht',
        (mul_le_of_le_one_left (abs_nonneg _) (abs_sin_le_one _)).trans ht'⟩
    · change cos θ * (cos θ*t) + sin θ * (sin θ*t) - t = 0
      linear_combination t * (sin_sq_add_cos_sq θ)
  apply lt_of_lt_of_le _ (measure_mono h)
  rw [Measure.volume_eq_prod ℝ (ℝ × ℝ), Measure.prod_prod,
    Measure.volume_eq_prod ℝ ℝ, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico, Real.volume_Icc]
  exact ENNReal.mul_pos (ENNReal.ofReal_pos.mpr (by linarith [Real.pi_pos])).ne'
    (ENNReal.mul_pos (ENNReal.ofReal_pos.mpr (by norm_num)).ne'
      (ENNReal.ofReal_pos.mpr (by norm_num)).ne').ne'

theorem hit_finite : volume hitsSquare < ∞ := by
  have h : hitsSquare ⊆ (Ico 0 Real.pi ×ˢ (Icc (-1 : ℝ) 1 ×ˢ Ico (0:ℝ) 1)) := by
    rw [hit_formula]
    rintro ⟨θ,t,c⟩ ⟨hθ,hc,ht⟩
    refine ⟨hθ,?_,hc⟩
    change |t| ≤ (|cos θ| + |sin θ|) / 2 at ht
    apply abs_le.mp
    linarith [abs_cos_le_one θ, abs_sin_le_one θ]
  apply lt_of_le_of_lt (measure_mono h)
  rw [Measure.volume_eq_prod ℝ (ℝ × ℝ), Measure.prod_prod,
    Measure.volume_eq_prod ℝ ℝ, Measure.prod_prod, Real.volume_Ico, Real.volume_Ico, Real.volume_Icc]
  exact ENNReal.mul_lt_top ENNReal.ofReal_lt_top
    (ENNReal.mul_lt_top ENNReal.ofReal_lt_top ENNReal.ofReal_lt_top)

instance draw_probability : IsProbabilityMeasure drawLaw :=
  cond_isProbabilityMeasure_of_finite hit_pos.ne' hit_finite.ne

def iid : Measure PathSpace := Measure.infinitePi (fun _ : ℕ => drawLaw)

instance iid_probability : IsProbabilityMeasure iid := by unfold iid; infer_instance

theorem eval_law (i : ℕ) : iid.map (fun ω => ω i) = drawLaw :=
  Measure.infinitePi_map_eval (fun _ : ℕ => drawLaw) i

theorem eval_indep : iIndepFun (fun (n : ℕ) (ω : PathSpace) => ω n) iid := by
  apply iIndepFun_iff_measure_inter_preimage_eq_mul.mpr
  intro s A hA
  have he : (⋂ i ∈ s, (fun ω : PathSpace => ω i) ⁻¹' A i) = (s : Set ℕ).pi A := by
    ext x; simp [Set.mem_pi]
  rw [he, iid, Measure.infinitePi_pi _ hA]
  refine Finset.prod_congr rfl fun i hi => ?_
  have h := eval_law i
  exact (congrArg (fun μ : Measure Draw => μ (A i)) h.symm).trans
    (Measure.map_apply (measurable_pi_apply i) (hA i hi))

theorem empty_later {ω : PathSpace} {n m : ℕ} (h : remaining ω n = ∅) (le : n ≤ m) :
    remaining ω m = ∅ := by
  induction le with
  | refl => exact h
  | step _ ih => simp [remaining, ih, advance]

def survival : Set PathSpace := {ω | ∀ n : ℕ, remaining ω n ≠ ∅}

theorem negative_of_survival (h : 0 < iid survival) :
    ¬ OMA.S_mo_95052.question := by
  intro ht
  have he := ht PathSpace iid (fun n ω => ω n) (fun n => measurable_pi_apply n)
    eval_indep eval_law
  rw [ae_iff] at he
  simp only [not_exists] at he
  exact h.ne' he

end
end ChordCheck

open OMA.S_mo_95052 MeasureTheory ProbabilityTheory Set Filter Real
open scoped ENNReal Topology
namespace ChordCheck
noncomputable section

/-- A deterministic iteration for the pruned second moments. -/
theorem bounded_moments (v c : ℕ → ℝ) (hv : ∀ n, 0 ≤ v n) (hc : ∀ n, 0 ≤ c n)
    (hs : Summable c) (hstep : ∀ n, v (n+1) ≤ (1+c n)*v n+c n) :
    ∃ B : ℝ, 0 < B ∧ ∀ n, v n ≤ B := by
  have h0 : 0 < v 0 + 1 := by linarith [hv 0]
  have hbound (n : ℕ) :
      v n + 1 ≤ (v 0+1) * exp (∑ i ∈ Finset.range n, c i) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Finset.sum_range_succ, Real.exp_add, ← mul_assoc]
      have h1 : 0 ≤ v n + 1 := by linarith [hv n]
      calc
        _ ≤ (v n + 1) * (c n + 1) := by linarith [hstep n]
        _ ≤ _ := mul_le_mul ih (add_one_le_exp _) (by linarith [hc n]) (h1.trans ih)
  refine ⟨(v 0 + 1) * exp (∑' i, c i), mul_pos h0 (exp_pos _), fun n => ?_⟩
  apply (show v n ≤ v n + 1 by linarith).trans
  apply (hbound n).trans
  apply mul_le_mul_of_nonneg_left _ h0.le
  exact Real.exp_le_exp.mpr (hs.sum_le_tsum _ (fun i _ => hc i))

/-- If a mass vanishes on extinction, retains mean at least 1/2,
and satisfies the summable second-moment recursion in the paper,
then perpetual survival has positive probability. No independence
is needed here beyond the supplied moment inequalities. -/
theorem positive_of_mass (M : ℕ → PathSpace → ℝ) (c : ℕ → ℝ)
    (hc : ∀ n, 0 ≤ c n) (hs : Summable c)
    (hint : ∀ n, Integrable (M n) iid)
    (hsq : ∀ n, Integrable (fun ω => (M n ω)^2) iid)
    (hnn : ∀ n, ∀ᵐ ω ∂iid, 0 ≤ M n ω)
    (hempty : ∀ n, ∀ᵐ ω ∂iid, remaining ω n = ∅ → M n ω = 0)
    (hmean : ∀ n, 1/2 ≤ ∫ ω, M n ω ∂iid)
    (hstep : ∀ n, (∫ ω, (M (n+1) ω)^2 ∂iid) ≤
      (1+c n) * (∫ ω, (M n ω)^2 ∂iid) + c n) :
    0 < iid survival := by
  obtain ⟨B,hB,hv⟩ := bounded_moments (fun n => ∫ ω, (M n ω)^2 ∂iid) c
    (fun n => integral_nonneg (fun _ => sq_nonneg _)) hc hs hstep
  let R := 4 * B
  have hR : 0 < R := by unfold R; positivity
  let T (n : ℕ) (ω : PathSpace) := min (M n ω) R
  have ht (n : ℕ) : AEStronglyMeasurable (T n) iid := by
    exact (hint n).aestronglyMeasurable.inf aestronglyMeasurable_const
  have hnorm (n : ℕ) : ∀ᵐ ω ∂iid, ‖T n ω‖ ≤ R := by
    filter_upwards [hnn n] with ω h
    rw [Real.norm_eq_abs, abs_of_nonneg (le_min h hR.le)]
    exact min_le_right _ _
  have htint (n : ℕ) : Integrable (T n) iid := by
    refine (integrable_const R).mono' (ht n) (hnorm n)
  have hlo (n : ℕ) : 1/4 ≤ ∫ ω, T n ω ∂iid := by
    have hineq : M n ≤ (fun ω => T n ω + (M n ω)^2/R) := by
      intro ω
      dsimp [T]
      rcases le_total (M n ω) R with h|h
      · rw [min_eq_left h]
        exact le_add_of_nonneg_right (div_nonneg (sq_nonneg _) hR.le)
      · rw [min_eq_right h]
        have ha : M n ω ≤ (M n ω)^2 / R := by
          rw [le_div_iff₀ hR]
          nlinarith
        linarith
    have hb := integral_mono (hint n) ((htint n).add ((hsq n).div_const R)) hineq
    simp only [Pi.add_apply] at hb
    rw [integral_add (htint n) ((hsq n).div_const R), integral_div] at hb
    have hu : (∫ ω, (M n ω)^2 ∂iid) / R ≤ 1/4 := by
      rw [div_le_iff₀ hR]
      unfold R
      linarith [hv n]
    linarith [hmean n]
  by_contra! h
  have hz : ∀ᵐ ω ∂iid, ∃ n, remaining ω n = ∅ := by
    rw [ae_iff]
    simp only [not_exists]
    exact nonpos_iff_eq_zero.mp h
  have hlim : ∀ᵐ ω ∂iid, Tendsto (fun n => T n ω) atTop (𝓝 0) := by
    filter_upwards [hz, ae_all_iff.mpr hempty] with ω hex hw
    obtain ⟨n,hn⟩ := hex
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_ge_atTop n] with m hm
    simp [T, hw m (empty_later hn hm), min_eq_left hR.le]
  have hdom := tendsto_integral_of_dominated_convergence (μ:=iid) (F:=T)
    (f:=fun _ => (0:ℝ)) (fun _ => R) ht (integrable_const R) hnorm hlim
  have hfinal := ge_of_tendsto hdom (Eventually.of_forall hlo)
  norm_num at hfinal

/-- This is a sufficient criterion. All mass hypotheses must still be supplied. -/
theorem negative_of_mass (M : ℕ → PathSpace → ℝ) (c : ℕ → ℝ)
    (hc : ∀ n, 0 ≤ c n) (hs : Summable c)
    (hint : ∀ n, Integrable (M n) iid)
    (hsq : ∀ n, Integrable (fun ω => (M n ω)^2) iid)
    (hnn : ∀ n, ∀ᵐ ω ∂iid, 0 ≤ M n ω)
    (hempty : ∀ n, ∀ᵐ ω ∂iid, remaining ω n = ∅ → M n ω = 0)
    (hmean : ∀ n, 1/2 ≤ ∫ ω, M n ω ∂iid)
    (hstep : ∀ n, (∫ ω, (M (n+1) ω)^2 ∂iid) ≤
      (1+c n) * (∫ ω, (M n ω)^2 ∂iid) + c n) :
    ¬ OMA.S_mo_95052.question :=
  negative_of_survival (positive_of_mass M c hc hs hint hsq hnn hempty hmean hstep)

end
end ChordCheck

open OMA.S_mo_95052 MeasureTheory ProbabilityTheory Set Filter Real
open scoped ENNReal Topology
namespace ChordCheck
noncomputable section

/-! Weight of an arc with k old transitions. A chord whose color
differs from the color on the first old incident edge contributes
a transition there. At the second edge its contribution is determined
by the parity of k. -/
def arcChanges (k : ℕ) (different : Bool) : ℕ :=
  k + (if different then 1 else 0) +
    if k % 2 = 0 then (if different then 1 else 0) else (if different then 0 else 1)

def arcWeight (k : ℕ) (different : Bool) : ℕ := arcChanges k different / 2 - 1
def output (i j : ℕ) (different : Bool) : ℕ :=
  arcWeight i different + arcWeight j different

theorem arc_sum (k : ℕ) : arcWeight k false + arcWeight k true = k - 1 := by
  simp [arcWeight, arcChanges]
  split <;> omega

theorem weight_change (i j w : ℕ) (h : i+j=2*w+2) :
    output i j false + output i j true = 2*w + (if i=0 ∨ j=0 then 1 else 0) ∧
    ∀ b, output i j b ≤ w+1 := by
  constructor
  · have hi := arc_sum i
    have hj := arc_sum j
    unfold output
    split <;> omega
  · intro b
    cases b <;> simp only [output, arcWeight, arcChanges, Bool.false_eq_true, if_false, if_true]
      <;> split_ifs <;> omega

/-- Renormalization with the actual sign likelihood. -/
def totalAfter (i j w : ℕ) (b : Bool) (a probability : ℝ) : ℝ :=
  a * w / ((output i j false + output i j true : ℕ) : ℝ) *
    output i j b / probability

theorem mass_change (i j w : ℕ) (h : i+j=2*w+2) (hw : 0 < w)
    (a p : ℝ) (ha : 0 ≤ a) (hp : 1/4 ≤ p) (hq : p ≤ 3/4) :
    (1-p) * totalAfter i j w false a (1-p) +
      p * totalAfter i j w true a p = a * w ∧
    |totalAfter i j w true a p - a * w| ≤ 4 * (a * w) := by
  have hn := (weight_change i j w h).1
  have hs : 0 < output i j false + output i j true := by split_ifs at hn <;> omega
  have hp0 : 0 < p := by linarith
  have hq0 : 0 < 1-p := by linarith
  have hr : 0 < (output i j false : ℝ) + output i j true := by exact_mod_cast hs
  have haw : 0 ≤ a * w := by positivity
  simp only [totalAfter, Nat.cast_add]
  constructor
  · field_simp
  · let z := a * w / ((output i j false : ℝ) + output i j true) * output i j true
    have hz : 0 ≤ z := by unfold z; positivity
    have hl : z ≤ a * w := by
      unfold z
      rw [div_mul_eq_mul_div, div_le_iff₀ hr]
      exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_left (by positivity)) haw
    have hv : z / p ≤ 4 * (a * w) := by
      rw [div_le_iff₀ hp0]
      nlinarith
    change |z / p - a * w| ≤ _
    rw [abs_le]
    constructor <;> linarith [div_nonneg hz hp0.le]

section Pairs
variable {ι : Type} [Fintype ι]
open Finset

/-- A deterministic bound on a sum of possibly correlated hitting probabilities. -/
theorem sum_pairs (m : ι → ℝ) (P : ι → ι → ℝ) (near : ι → Finset ι)
    (d r B t : ℝ) (hd : 0 ≤ d) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (hm : ∀ i, 0 ≤ m i) (hmax : ∀ i, m i ≤ t)
    (hb : ∀ i, ((near i).card : ℝ) ≤ B)
    (hP : ∀ i j, P i j ≤ d) (hfar : ∀ i j, j ∉ near i → P i j ≤ r) :
    (∑ i, ∑ j, m i * m j * P i j) ≤ r * (∑ i, m i)^2 + d * B * t * (∑ i, m i) := by
  classical
  have hrow (i : ι) :
      ∑ j, m i * m j * P i j ≤ m i * (r * (∑ j, m j) + d*B*t) := by
    calc
      _ ≤ ∑ j, m i * (r * m j + if j ∈ near i then d*t else 0) := by
        apply Finset.sum_le_sum
        intro j _
        rw [mul_assoc]
        apply mul_le_mul_of_nonneg_left _ (hm i)
        by_cases e : j ∈ near i
        · rw [if_pos e, mul_comm (m j)]
          exact le_add_of_nonneg_of_le (mul_nonneg hr (hm j))
            (mul_le_mul (hP i j) (hmax j) (hm j) hd)
        · rw [if_neg e, add_zero, mul_comm (m j)]
          exact mul_le_mul_of_nonneg_right (hfar i j e) (hm j)
      _ ≤ _ := by
        rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_filter]
        have e : univ.filter (fun j => j ∈ near i) = near i := by ext; simp
        rw [e, Finset.sum_const, nsmul_eq_mul]
        apply mul_le_mul_of_nonneg_left _ (hm i)
        apply add_le_add le_rfl
        calc
          _ ≤ B * (d*t) := mul_le_mul_of_nonneg_right (hb i) (mul_nonneg hd ht)
          _ = d*B*t := by ring
  apply (Finset.sum_le_sum (fun i (_ : i ∈ Finset.univ) => hrow i)).trans
  rw [← Finset.sum_mul]
  exact le_of_eq (by ring)

variable {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]

def hitMass (m : ι → ℝ) (E : ι → Set Ω) (x : Ω) : ℝ :=
  ∑ i, (E i).indicator (fun _ => m i) x

theorem hit_sq (m : ι → ℝ) (E : ι → Set Ω) (he : ∀ i, MeasurableSet (E i)) :
    Integrable (fun x => hitMass m E x ^ 2) μ ∧
    (∫ x, hitMass m E x ^ 2 ∂μ) = ∑ i, ∑ j, m i * m j * μ.real (E i ∩ E j) := by
  classical
  let F (i j : ι) := (E i ∩ E j).indicator (fun _ => m i * m j)
  have hf (i j : ι) : Integrable (F i j) μ :=
    (integrable_const _).indicator ((he i).inter (he j))
  have hg (i : ι) : Integrable (fun x => ∑ j, F i j x) μ :=
    integrable_finsetSum _ (fun j _ => hf i j)
  have h (x : Ω) : hitMass m E x ^ 2 = ∑ i, ∑ j, F i j x := by
    unfold hitMass
    rw [sq, Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    by_cases hi : x ∈ E i <;> by_cases hj : x ∈ E j <;> simp [F,Set.indicator,hi,hj]
  simp_rw [h]
  constructor
  · exact integrable_finsetSum _ (fun i _ => hg i)
  · rw [integral_finsetSum _ (fun i _ => hg i)]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [integral_finsetSum _ (fun j _ => hf i j)]
    refine Finset.sum_congr rfl fun j _ => ?_
    unfold F
    rw [integral_indicator ((he i).inter (he j)), setIntegral_const, smul_eq_mul, mul_comm]

/-- Squaring after one common draw, with arbitrary simultaneous pruning. -/
theorem common_step (m : ι → ℝ) (E : ι → Set Ω) (he : ∀ i, MeasurableSet (E i))
    (X Y : Ω → ℝ) (M : ℝ) (hx : Integrable X μ)
    (hmean : (∫ x, X x ∂μ) = 0)
    (hy : Integrable (fun x => (Y x)^2) μ)
    (hs : ∀ᵐ x ∂μ, |X x| ≤ 4 * hitMass m E x ∧ 0 ≤ Y x ∧ Y x ≤ M + X x) :
    (∫ x, (Y x)^2 ∂μ) ≤ M^2 +
      16 * ∑ i, ∑ j, m i * m j * μ.real (E i ∩ E j) := by
  have ht := hit_sq μ m E he
  have h1 : Integrable (fun x => M^2 + 2*M*X x) μ := (integrable_const (μ:=μ) (M^2)).add (hx.const_mul (2*M))
  have h2 := ht.1.const_mul 16
  have hu : ∀ᵐ x ∂μ, (Y x)^2 ≤ M^2 + 2*M*X x + 16*(hitMass m E x)^2 := by
    filter_upwards [hs] with x h
    obtain ⟨hl, hn, hh⟩ := h
    have hv := pow_le_pow_left₀ (abs_nonneg _) hl 2
    rw [sq_abs] at hv
    have hw := pow_le_pow_left₀ hn hh 2
    nlinarith
  have hb := integral_mono_ae hy (h1.add h2) hu
  simp only [Pi.add_apply] at hb
  rw [integral_add h1 h2, integral_add (integrable_const _) (hx.const_mul _),
    integral_const_mul, integral_const_mul, ht.2, hmean, integral_const] at hb
  simpa using hb

end Pairs

end
end ChordCheck
