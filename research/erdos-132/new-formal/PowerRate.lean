import factory
import ThresholdPolynomial
import RateInversion

/-! Polynomial rate for the growth question in Erdős problem 132.

The geometric lemmas are from Factory's revision 8c50928c7717ecd9409cd1afda9776eb951b90db.
We reuse its explicit layer multiplier but keep it separate from its internal
rare-count parameter. See replay.ps1 for the dependency and build checks. -/

namespace RareDistanceRate

open Erdos132 Erdos132.New Finset
open scoped Classical

private theorem threshold_matches (t : ℕ) :
    threshold.eval t = bigN (2*(t+1)) (16*758^3) (96^3) + (3+2*t^2) := rfl

/-- The retained chain has adequate density with a parameter linear in t.
The source's parameter chosen by max(t, layer multiplier, 2) is quadratic. -/
private theorem layer_budget (t : ℕ) :
    4 * (t*(4*t-3)+1) ≤ alphaInv (2*(t+1)) := by
  have h := Nat.mul_le_mul_left t (Nat.sub_le (4*t) 3)
  unfold alphaInv
  rw [show 2*(2*(t+1))-1 = 4*t+3 by omega]
  nlinarith

theorem explicit_complex (t : ℕ) (X : Finset ℂ)
    (hsize : threshold.eval t ≤ X.card) : t ≤ (rare X).card := by
  rw [threshold_matches] at hsize
  let p : Par := ⟨2*(t+1), 16*758^3, 96^3⟩
  have ok : p.Ok := ⟨by dsimp [p]; omega, by norm_num [p], by norm_num [p]⟩
  have hN : p.N₀ ≤ X.card :=
    (Nat.le_add_right (bigN _ _ _) _).trans hsize
  by_contra few
  obtain ⟨index, _, hLayer⟩ := first_step_explicit t X
    (labels_of_card (by omega)) (Nat.lt_of_not_ge few)
  let Y := peel X index
  obtain ⟨j, v, l, hv, hl, hch⟩ := Chain.l103 Y
  obtain ⟨hn, _, _, hrare⟩ := Chain.d5 j X
  have hr : (rare X).card ≤ p.R := by
    change (rare X).card ≤ 2*(t+1)-1
    omega
  have hX : Sit p (rot j X) :=
    ⟨Constants.kf p ok, Constants.sf p _ ok (hn ▸ hN), hrare ▸ hr,
      TwoBridge.circleBound _ _, conicBound, twoCirclesBound⟩
  have hw : SeqIn (rot j X) (fun i => Complex.I^j * v i) l :=
    ⟨hch, fun i hi => mem_image_of_mem _
      (peel_subset X index (FirstStep.mem_layer.1 (hv i hi)).1)⟩
  have length_nat : X.card < alphaInv p.k * l := by
    calc
      X.card < (t*(4*t-3)+1)*(layer Y).card := hLayer
      _ ≤ (t*(4*t-3)+1)*(4*l) := Nat.mul_le_mul_left _ hl
      _ = (4*(t*(4*t-3)+1))*l := by ring
      _ ≤ alphaInv p.k * l := Nat.mul_le_mul_right l (layer_budget t)
  have length_real : p.α * X.card < l := by
    rw [Par.α, one_div, inv_mul_lt_iff₀ (by exact_mod_cast Constants.alphaInv_pos ok.1)]
    exact_mod_cast length_nat
  obtain ⟨o, w, L, hcen⟩ := centre p _ hX _ l hw (hn ▸ length_real)
  obtain ⟨S, b, hs⟩ := scale p _ hX o w L hcen
  exact ScaleTwo.p146 p hX.K TwoBridge.lemmaO_shift o w S b hs

open OMA.S_erdos_132 (rareDistances minRareCount)

theorem explicit_plane (t : ℕ) (A : Finset (EuclideanSpace ℝ (Fin 2)))
    (hsize : threshold.eval t ≤ A.card) : t ≤ (rareDistances A).card :=
  (TwoBridge.level_statement_iff t (threshold.eval t)).mp (explicit_complex t) A hsize

def rateConstant : ℕ := threshold.coeff + 1

theorem rateConstant_pos : 0 < rateConstant := Nat.zero_lt_succ _

private theorem increase_constant (z : ℕ) : threshold.coeff * z ≤ rateConstant * z :=
  Nat.mul_le_mul_right z (Nat.le_succ threshold.coeff)

/-- Natural-number power inequality for every finite planar point set. -/
theorem cardinality_bound (A : Finset (EuclideanSpace ℝ (Fin 2))) :
    A.card < rateConstant * ((rareDistances A).card + 2)^247400 := by
  have h : A.card < threshold.eval ((rareDistances A).card+1) :=
    lt_of_not_ge (fun h => (Nat.not_succ_le_self _) (explicit_plane _ A h))
  have hb := threshold_bound ((rareDistances A).card+1)
  have hr := (h.trans_le hb).trans_le
    (increase_constant (((rareDistances A).card + 1 + 1)^247400))
  exact hr.trans_eq (congrArg (fun z : ℕ => rateConstant * z^247400)
    (Nat.add_assoc (rareDistances A).card 1 1))

private theorem minimum_attained (n : ℕ) :
    ∃ A : Finset (EuclideanSpace ℝ (Fin 2)),
      A.card = n ∧ (rareDistances A).card = minRareCount n := by
  let vals : Set ℕ := {j | ∃ A : Finset (EuclideanSpace ℝ (Fin 2)),
    A.card = n ∧ (rareDistances A).card = j}
  obtain ⟨A, hA⟩ := OMA.R_erdos_132_R1.configuration_exists n
  have hn : vals.Nonempty := ⟨_, A, hA, rfl⟩
  exact Nat.sInf_mem hn

/-- The official minimum rare-distance count has an unconditional power lower
bound for all sufficiently large n, on the Euclidean plane. -/
theorem power_rate_247400 :
    ∃ c : ℝ, 0 < c ∧ ∀ᶠ n : ℕ in Filter.atTop,
      c * (n : ℝ)^(1/247400 : ℝ) ≤ (minRareCount n : ℝ) := by
  have hC : (0 : ℝ) < rateConstant := by exact_mod_cast rateConstant_pos
  refine ⟨1/(3*(rateConstant:ℝ)), by positivity, ?_⟩
  filter_upwards [Filter.eventually_ge_atTop (threshold.eval 1)] with n hn
  obtain ⟨A, card, count⟩ := minimum_attained n
  have hr := explicit_plane 1 A (card ▸ hn)
  have h := root_lower (d := 247400) rateConstant_pos (by decide) hr (cardinality_bound A)
  rw [card, count] at h
  simpa only [one_div, Nat.cast_ofNat] using h

#print axioms explicit_plane
#print axioms cardinality_bound
#print axioms power_rate_247400

end RareDistanceRate
