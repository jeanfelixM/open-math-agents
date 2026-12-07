import Mathlib.Probability.ProbabilityMassFunction.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.Stirling
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Std
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Choose.Central
import Mathlib.Topology.Algebra.InfiniteSum.ENNReal
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Probability.ProbabilityMassFunction.Constructions

/-!
# Poisson-weighted returns of a random walk on the integer lattice

Source: https://mathoverflow.net/questions/92417/n-th-return-of-a-random-walk-on-bbb-zd

At site z, P z is the law of the next increment. This permits the
site-dependent transitions specified in the author's comment. The kernel is
time homogeneous so that successive return durations are identically
distributed. We start at the origin and use the first strictly positive
return. The sum retains the source's lower cutoff n ≥ 2k.

We read the author's unnamed g as g₁ and the approximation of positive
quantities as comparability up to constants. The large-return claim asks
for one positive exponential rate uniform in both x and k as x tends
to infinity. The constants may depend on the walk and the tail exponent.
-/

namespace OMA.S_mo_92417

noncomputable section

abbrev Lattice (d : ℕ) := Fin d → ℤ

/-- P z is the increment law at the current site z. -/
def killedFor {d : ℕ} (P : Lattice d → PMF (Lattice d)) : ℕ → Lattice d → ℝ
  | 0, y => if y = 0 then 1 else 0
  | n+1, y => if y = 0 then 0 else
      ∑' z : Lattice d, killedFor P n z * ((P z) (y-z)).toReal

def returnFor {d : ℕ} (P : Lattice d → PMF (Lattice d)) : ℕ → ℝ
  | 0 => 0
  | n+1 => ∑' z : Lattice d, killedFor P n z * ((P z) (-z)).toReal

/-- Mass at n in the k-fold convolution, with zeroth power the point mass at zero. -/
def convPower (f : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, n => if n = 0 then 1 else 0
  | k + 1, n => ∑ j ∈ Finset.range (n + 1), f j * convPower f k (n - j)

def poissonAtom (x : ℝ) (n : ℕ) : ℝ :=
  Real.exp (-x) * x ^ n / (n.factorial : ℝ)

def poissonized (f : ℕ → ℝ) (k : ℕ) (x : ℝ) : ℝ :=
  ∑' r : ℕ, convPower f k (2 * k + r) * poissonAtom x (2 * k + r)

def PowerTail (f : ℕ → ℝ) (α : ℝ) : Prop :=
  ∃ c C : ℝ, 0 < c ∧ 0 < C ∧ ∃ N : ℕ, 1 ≤ N ∧
    ∀ n : ℕ, N ≤ n →
      c * (n : ℝ) ^ (-(1 + α)) ≤ f n ∧
      f n ≤ C * (n : ℝ) ^ (-(1 + α))

def SmallRegime (f : ℕ → ℝ) (α : ℝ) : Prop :=
  ∃ c C x₀ : ℝ, 0 < c ∧ 0 < C ∧ 0 < x₀ ∧
    ∀ (x : ℝ) (k : ℕ), x₀ ≤ x → 1 ≤ k → (k : ℝ) < x ^ α →
      c * (k : ℝ) * poissonized f 1 x ≤ poissonized f k x ∧
      poissonized f k x ≤ C * (k : ℝ) * poissonized f 1 x

def LargeRegime (f : ℕ → ℝ) (α : ℝ) : Prop :=
  ∃ a C x₀ : ℝ, 0 < a ∧ 0 < C ∧ 0 < x₀ ∧
    ∀ (x : ℝ) (k : ℕ), x₀ ≤ x → 1 ≤ k → x ^ α < (k : ℝ) →
      poissonized f k x ≤ C * Real.exp (-(a * x))

def LatticeReturnConjecture : Prop :=
  ∀ (d : ℕ) (_hd : 0 < d) (P : Lattice d → PMF (Lattice d)) (α : ℝ),
    0 < α → α < 1 → HasSum (returnFor P) 1 → PowerTail (returnFor P) α →
      SmallRegime (returnFor P) α ∧ LargeRegime (returnFor P) α

/-- Endpoint mass after avoiding the origin at all positive times through n.
At time zero all mass starts at the origin. -/
def killedMass {d : ℕ} (μ : PMF (Lattice d)) : ℕ → Lattice d → ℝ
  | 0, y => if y = 0 then 1 else 0
  | n + 1, y =>
    if y = 0 then 0 else
      ∑' z : Lattice d, killedMass μ n z * (μ (y - z)).toReal

/-- Law of the first strictly positive return for the iid-increment walk. -/
def firstReturn {d : ℕ} (μ : PMF (Lattice d)) : ℕ → ℝ
  | 0 => 0
  | n + 1 => ∑' z : Lattice d, killedMass μ n z * (μ (-z)).toReal

end
end OMA.S_mo_92417


/-!
# A lower bound from one sequence of return times

The source truncates the Poisson sum below twice the
number of returns. The last theorem retains exactly this cutoff.
-/

namespace OMA.S_mo_92417

noncomputable section

variable {f : ℕ → ℝ}

theorem convPower_nonneg (hf : ∀ i, 0 ≤ f i) (k n : ℕ) :
    0 ≤ convPower f k n := by
  induction k generalizing n with
  | zero =>
    simp only [convPower]
    split <;> norm_num
  | succ k ih =>
    exact Finset.sum_nonneg fun j _ => mul_nonneg (hf j) (ih _)

theorem convPower_le_one (hf : ∀ i, 0 ≤ f i) (hprob : HasSum f 1) (k n : ℕ) :
    convPower f k n ≤ 1 := by
  induction k generalizing n with
  | zero =>
    simp only [convPower]
    split <;> norm_num
  | succ k ih =>
    calc
      convPower f (k+1) n ≤ ∑ j ∈ Finset.range (n+1), f j := by
        apply Finset.sum_le_sum
        intro j _
        simpa using mul_le_mul_of_nonneg_left (ih (n-j)) (hf j)
      _ ≤ ∑' j, f j := hprob.summable.sum_le_tsum _ (fun j _ => hf j)
      _ = 1 := hprob.tsum_eq

private theorem convPower_prepend (hf : ∀ i, 0 ≤ f i) (k j b : ℕ) :
    f j * convPower f k b ≤ convPower f (k+1) (j+b) := by
  change _ ≤ ∑ i ∈ Finset.range (j+b+1), f i * convPower f k (j+b-i)
  have hj : j ∈ Finset.range (j+b+1) := Finset.mem_range.mpr (by omega)
  have h := Finset.single_le_sum
    (f := fun i => f i * convPower f k (j+b-i))
    (fun i _ => mul_nonneg (hf i) (convPower_nonneg hf k _)) hj
  simpa using h

/-- Take k returns of duration j followed by a single return of duration b. -/
theorem repeated_atom_le_convPower (hf : ∀ i, 0 ≤ f i) (j b k : ℕ) :
    f j ^ k * f b ≤ convPower f (k+1) (k*j+b) := by
  induction k with
  | zero =>
    simpa [convPower] using convPower_prepend hf 0 b 0
  | succ k ih =>
    calc
      f j ^ (k+1) * f b = f j * (f j ^ k * f b) := by ring
      _ ≤ f j * convPower f (k+1) (k*j+b) := mul_le_mul_of_nonneg_left ih (hf j)
      _ ≤ convPower f ((k+1)+1) (j+(k*j+b)) := convPower_prepend hf (k+1) j _
      _ = convPower f ((k+1)+1) ((k+1)*j+b) := by congr 1; ring

theorem poissonAtom_nonneg {x : ℝ} (hx : 0 ≤ x) (n : ℕ) :
    0 ≤ poissonAtom x n := by
  unfold poissonAtom
  positivity

theorem summable_poissonAtom (x : ℝ) : Summable (poissonAtom x) := by
  change Summable (fun n : ℕ => Real.exp (-x) * x ^ n / (n.factorial : ℝ))
  simpa only [mul_div_assoc] using
    (Real.summable_pow_div_factorial x).mul_left (Real.exp (-x))

theorem poissonized_summable (hf : ∀ i, 0 ≤ f i) (hprob : HasSum f 1)
    {x : ℝ} (hx : 0 ≤ x) (k : ℕ) :
    Summable fun r => convPower f k (2*k+r) * poissonAtom x (2*k+r) := by
  have h := (summable_nat_add_iff (f := poissonAtom x) (2*k)).mpr (summable_poissonAtom x)
  have h' : Summable fun r => poissonAtom x (2*k+r) := by simpa [Nat.add_comm] using h
  apply Summable.of_nonneg_of_le _ _ h'
  · intro r
    exact mul_nonneg (convPower_nonneg hf k _) (poissonAtom_nonneg hx _)
  · intro r
    simpa using mul_le_mul_of_nonneg_right (convPower_le_one hf hprob k (2*k+r))
      (poissonAtom_nonneg hx (2*k+r))

/-- Exact quantitative witness for the lower bound. No summability condition
on the Poissonized convolution is assumed separately. -/
theorem repeated_atom_le_poissonized (hf : ∀ i, 0 ≤ f i) (hprob : HasSum f 1)
    {x : ℝ} (hx : 0 ≤ x) (j b k : ℕ) (hcut : 2*(k+1) ≤ k*j+b) :
    (f j ^ k * f b) * poissonAtom x (k*j+b) ≤ poissonized f (k+1) x := by
  let r := k*j+b-2*(k+1)
  have hr : 2*(k+1)+r = k*j+b := by dsimp [r]; omega
  have hs := (poissonized_summable hf hprob hx (k+1)).le_tsum r
    (fun i _ => mul_nonneg (convPower_nonneg hf (k+1) _) (poissonAtom_nonneg hx _))
  rw [hr] at hs
  exact (mul_le_mul_of_nonneg_right (repeated_atom_le_convPower hf j b k)
    (poissonAtom_nonneg hx _)).trans hs

/-- Every central Poisson atom dominates a fixed positive multiple of 1/n. -/
theorem exists_poisson_mode_lower :
    ∃ c : ℝ, 0 < c ∧ ∀ n : ℕ, 1 ≤ n → c / (n:ℝ) ≤ poissonAtom (n:ℝ) n := by
  let a := Stirling.stirlingSeq 1
  have ha : 0 < a := Stirling.stirlingSeq'_pos 0
  refine ⟨(2*a)⁻¹, by positivity, ?_⟩
  intro n hn
  have hnR : (0 : ℝ) < n := by exact_mod_cast (show 0 < n by omega)
  have hseq : Stirling.stirlingSeq n ≤ a := by
    rcases n with _ | n
    · omega
    · exact Stirling.stirlingSeq'_antitone (Nat.zero_le n)
  have hsqrt : 0 < Real.sqrt (2*(n:ℝ)) := Real.sqrt_pos.2 (by positivity)
  have hpow : 0 < ((n:ℝ)/Real.exp 1)^n := by positivity
  have hfact : 0 < (n.factorial:ℝ) := by positivity
  have hexp : Real.exp (n:ℝ) = Real.exp 1 ^ n := by
    simp
  have hs : Real.sqrt (2*(n:ℝ)) ≤ 2*(n:ℝ) := by
    nlinarith [Real.sq_sqrt (show 0 ≤ 2*(n:ℝ) by positivity),
      (show (1:ℝ) ≤ n by exact_mod_cast hn), sq_nonneg (Real.sqrt (2*(n:ℝ))-1)]
  have hfac : (n.factorial:ℝ) ≤ a * (Real.sqrt (2*(n:ℝ)) * ((n:ℝ)/Real.exp 1)^n) := by
    exact (div_le_iff₀ (mul_pos hsqrt hpow)).mp hseq
  have hfac' : (n.factorial:ℝ) ≤ 2*a*(n:ℝ)*((n:ℝ)/Real.exp 1)^n := by
    calc
      _ ≤ _ := hfac
      _ ≤ a * ((2*(n:ℝ)) * ((n:ℝ)/Real.exp 1)^n) := by gcongr
      _ = _ := by ring
  unfold poissonAtom
  rw [Real.exp_neg, hexp, le_div_iff₀ hfact]
  rw [div_pow] at hfac'
  field_simp [ne_of_gt ha, ne_of_gt hnR, ne_of_gt (Real.exp_pos 1)] at hfac' ⊢
  nlinarith only [hfac']

end

end OMA.S_mo_92417

namespace OMA.S_mo_92417

open Filter
open scoped Topology

private theorem eventually_below_return_count {α : ℝ} (hα : α < 1)
    (L : ℕ) (hL : 0 < L) :
    ∀ᶠ n : ℕ in atTop, ((L : ℝ) * n) ^ α < ((n+1 : ℕ) : ℝ) := by
  have ht := (tendsto_rpow_atTop (sub_pos.mpr hα)).comp
    (tendsto_natCast_atTop_atTop (R := ℝ))
  filter_upwards [ht.eventually_gt_atTop ((L : ℝ) ^ α), eventually_ge_atTop 1] with n hn hn1
  have hn0 : 0 < (n : ℝ) := by exact_mod_cast (show 0 < n by omega)
  change (L : ℝ)^α < (n : ℝ)^(1-α) at hn
  calc
    ((L : ℝ) * n)^α = (L : ℝ)^α * (n : ℝ)^α := Real.mul_rpow (by positivity) (by positivity)
    _ < (n : ℝ)^(1-α) * (n : ℝ)^α := mul_lt_mul_of_pos_right hn (Real.rpow_pos_of_pos hn0 _)
    _ = n := by rw [← Real.rpow_add hn0]; simp
    _ < _ := by push_cast; linarith

/-- Polynomial tails give a uniform inverse-square lower bound after a finite index. -/
private theorem tail_square {f : ℕ → ℝ} {α : ℝ} (hα : α < 1) (ht : PowerTail f α) :
    ∃ (c : ℝ) (j : ℕ), 0 < c ∧ 1 ≤ j ∧ 0 < f j ∧
      ∀ n ≥ j, c / (n : ℝ)^2 ≤ f n := by
  obtain ⟨c, _, hc, _, j, hj, h⟩ := ht
  have hs (n : ℕ) (hn : j ≤ n) : c / (n : ℝ)^2 ≤ f n := by
    have hn1 : (1 : ℝ) ≤ n := by exact_mod_cast le_trans hj hn
    have hpow := Real.rpow_le_rpow_of_exponent_le hn1 (show (-(2:ℝ)) ≤ -(1+α) by linarith)
    rw [Real.rpow_neg (by positivity), Real.rpow_two] at hpow
    calc
      c / (n : ℝ)^2 = c * ((n : ℝ)^2)⁻¹ := div_eq_mul_inv _ _
      _ ≤ c * (n : ℝ)^(-(1+α)) := mul_le_mul_of_nonneg_left hpow hc.le
      _ ≤ f n := (h n hn).1
  refine ⟨c, j, hc, hj, ?_, hs⟩
  have hj0 : 0 < (j : ℝ) := by exact_mod_cast (show 0 < j by omega)
  exact lt_of_lt_of_le (div_pos hc (pow_pos hj0 2)) (hs j le_rfl)

/-- A sufficiently long linear time scale contradicts any proposed exponential
rate, even when the return count is strictly above x^α.  The two quantitative
bounds are supplied by the return convolution and the Poisson mode lemma. -/
theorem not_largeRegime_of_cell {f : ℕ → ℝ} {α : ℝ} (hα : α < 1) (ht : PowerTail f α)
    (hmode : ∃ d : ℝ, 0 < d ∧ ∀ n : ℕ, 1 ≤ n → d / (n:ℝ) ≤ poissonAtom (n:ℝ) n)
    (hcell : ∀ j b k : ℕ, 2*(k+1) ≤ k*j+b →
      (f j ^ k * f b) * poissonAtom ((k*j+b : ℕ):ℝ) (k*j+b) ≤
        poissonized f (k+1) ((k*j+b : ℕ):ℝ)) : ¬LargeRegime f α := by
  rintro ⟨a, C, x₀, ha, hC, _, hlarge⟩
  obtain ⟨c,j,hc,hj,hp,hf⟩ := tail_square hα ht
  obtain ⟨d,hd,hm⟩ := hmode
  obtain ⟨K,hK⟩ := exists_nat_gt (-Real.log (f j) / a)
  let L := j + (K+4)
  have hL : 0 < L := by dsimp [L]; omega
  have hLR : 0 < (L:ℝ) := by exact_mod_cast hL
  have hK' : (K:ℝ) ≤ L := by exact_mod_cast (show K ≤ L by dsimp [L]; omega)
  have hex : -a*(L:ℝ) < Real.log (f j) := by
    have hv := (div_lt_iff₀ ha).mp hK
    nlinarith [mul_le_mul_of_nonneg_left hK' ha.le]
  let r := Real.exp (-a*(L:ℝ)) / f j
  have hr0 : 0 < r := div_pos (Real.exp_pos _) hp
  have hr1 : r < 1 := by
    apply (div_lt_one hp).mpr
    simpa [Real.exp_log hp] using Real.exp_lt_exp.mpr hex
  have hpoly := tendsto_pow_const_mul_const_pow_of_abs_lt_one 3 (r := r)
    (by simpa [abs_of_pos hr0] using hr1)
  have hD : 0 < c*d/(C*(L:ℝ)^3) := by positivity
  have htime := (tendsto_natCast_atTop_atTop (R := ℝ)).eventually_ge_atTop x₀
  obtain ⟨n,hs,hnreg,hnj,hnx⟩ :=
    (Filter.Eventually.and (hpoly.eventually_lt_const hD)
      ((eventually_below_return_count hα L hL).and ((eventually_ge_atTop j).and htime))).exists
  have hn : 1 ≤ n := hj.trans hnj
  have hnR : 0 < (n:ℝ) := by exact_mod_cast (show 0 < n by omega)
  let b := (K+4)*n
  let N := L*n
  have heq : n*j+b = N := by dsimp [b,N,L]; ring
  have hb : n ≤ b := by dsimp [b]; nlinarith only [Nat.zero_le (K*n)]
  have hbN : b ≤ N := by omega
  have hnN : n ≤ N := hb.trans hbN
  have hN0 : 0 < (N:ℝ) := by exact_mod_cast (show 0 < N by omega)
  have hb0 : 0 < (b:ℝ) := by exact_mod_cast (show 0 < b by omega)
  have hbNR : (b:ℝ) ≤ N := by exact_mod_cast hbN
  have hcut : 2*(n+1) ≤ n*j+b := by dsimp [b]; nlinarith only [hn, Nat.zero_le (K*n), Nat.zero_le (n*j)]
  have hfb : c/(N:ℝ)^2 ≤ f b := by
    apply le_trans _ (hf b (hnj.trans hb))
    exact div_le_div_of_nonneg_left hc.le (pow_pos hb0 2) (pow_le_pow_left₀ hb0.le hbNR 2)
  have hsingle := hcell j b n hcut
  rw [heq] at hsingle
  have hN1 : 1 ≤ N := hn.trans hnN
  have hjoin := mul_le_mul (mul_le_mul_of_nonneg_left hfb (pow_nonneg hp.le n))
    (hm N hN1) (div_nonneg hd.le hN0.le)
    (mul_nonneg (pow_nonneg hp.le _) ((div_nonneg hc.le (sq_nonneg _)).trans hfb))
  have hNcast : (N:ℝ) = (L:ℝ)*n := by simp [N]
  have hu := hlarge (N:ℝ) (n+1) (hnx.trans (by exact_mod_cast hnN)) (by omega)
    (hNcast ▸ hnreg)
  have hbnd := hjoin.trans (hsingle.trans hu)
  have hidentity : Real.exp (-(a*(N:ℝ))) = (Real.exp (-a*(L:ℝ)))^n := by
    rw [← Real.exp_nat_mul, hNcast]; congr 1; ring
  rw [hidentity, hNcast] at hbnd
  change (n:ℝ)^3 * r^n < c*d/(C*(L:ℝ)^3) at hs
  rw [div_pow] at hs
  have hsmall := (lt_div_iff₀ (show 0 < C*(L:ℝ)^3 by positivity)).mp hs
  have hpow : 0 < f j ^ n := pow_pos hp n
  field_simp [hpow.ne'] at hsmall
  field_simp [hLR.ne', hnR.ne'] at hbnd
  rw [mul_comm (L:ℝ) a] at hbnd
  nlinarith only [hsmall, hbnd]

end OMA.S_mo_92417

namespace OMA.S_mo_92417

/-- No normalized nonnegative law with this power tail admits the proposed
uniform positive exponential rate above x^α. -/
theorem powerTail_not_largeRegime {f : ℕ → ℝ} {α : ℝ} (hα : α < 1)
    (hf : ∀ i, 0 ≤ f i) (hprob : HasSum f 1) (ht : PowerTail f α) :
    ¬ LargeRegime f α :=
  not_largeRegime_of_cell hα ht exists_poisson_mode_lower fun j b k hcut =>
    repeated_atom_le_poissonized hf hprob (Nat.cast_nonneg _) j b k hcut

end OMA.S_mo_92417

/-!
# Exact integer kernels for the lazy nearest-neighbor walk

The four equally likely moves are left, stay in either of two colors, and
right. Transition multiplicities are therefore 1, 2, 1. Every count below is
for one endpoint, so only the update of the free kernel at the origin doubles
the contributions from the two neighbors. This file uses Lean's standard
library and proves integer identities independently of the conjecture draft.
-/

namespace LazyCounts

/-- Number of unrestricted paths from 0 to a prescribed point at distance h. -/
def free : Nat → Nat → Nat
  | 0, h => if h = 0 then 1 else 0
  | n + 1, 0 => 2 * free n 0 + 2 * free n 1
  | n + 1, h + 1 => free n h + 2 * free n (h + 1) + free n (h + 2)

/-- Paths from 1 to h+1 on the positive half-line, killed when they reach 0. -/
def killed : Nat → Nat → Nat
  | 0, h => if h = 0 then 1 else 0
  | n + 1, 0 => 2 * killed n 0 + killed n 1
  | n + 1, h + 1 => killed n h + 2 * killed n (h + 1) + killed n (h + 2)

/-- Reflection at the absorbing boundary in a subtraction-free form. -/
theorem reflection (n h : Nat) :
    killed n h + free n (h + 2) = free n h := by
  induction n generalizing h with
  | zero =>
    simp [free, killed]
  | succ n ih =>
    cases h with
    | zero =>
      have h₀ := ih 0
      have h₁ := ih 1
      change killed n 0 + free n 2 = free n 0 at h₀
      change killed n 1 + free n 3 = free n 1 at h₁
      change (2 * killed n 0 + killed n 1) +
        (free n 1 + 2 * free n 2 + free n 3) =
        2 * free n 0 + 2 * free n 1
      omega
    | succ h =>
      have h₀ := ih h
      have h₁ := ih (h + 1)
      have h₂ := ih (h + 2)
      change killed n (h + 1) + free n (h + 3) = free n (h + 1) at h₁
      change killed n (h + 2) + free n (h + 4) = free n (h + 2) at h₂
      change (killed n h + 2 * killed n (h + 1) + killed n (h + 2)) +
        (free n (h + 2) + 2 * free n (h + 3) + free n (h + 4)) =
        free n h + 2 * free n (h + 1) + free n (h + 2)
      omega

/-- Positive first-return counts from 0. At one step either stay color
returns. Longer first returns choose one of the two signs, stay strictly
on that side in the middle, and make the forced final step towards 0. -/
def first : Nat → Nat
  | 0 => 0
  | 1 => 2
  | n + 2 => 2 * killed n 0

/-- After dividing by 4^(n+1), the return probability is u_n - u_(n+1). -/
theorem first_telescope (n : Nat) :
    first (n + 1) + free (n + 1) 0 = 4 * free n 0 := by
  cases n with
  | zero => decide
  | succ n =>
    have h := reflection n 0
    change killed n 0 + free n 2 = free n 0 at h
    change 2 * killed n 0 +
      (2 * (2 * free n 0 + 2 * free n 1) +
       2 * (free n 0 + 2 * free n 1 + free n 2)) =
       4 * (2 * free n 0 + 2 * free n 1)
    omega

end LazyCounts

namespace LazyCounts

private theorem choose_two_steps (r k : ℕ) :
    (r + 2).choose (k + 2) =
      r.choose k + 2 * r.choose (k + 1) + r.choose (k + 2) := by
  have a := Nat.choose_succ_succ' (r + 1) (k + 1)
  have b := Nat.choose_succ_succ' r k
  have c := Nat.choose_succ_succ' r (k + 1)
  change (r + 2).choose (k + 2) =
    (r + 1).choose (k + 1) + (r + 1).choose (k + 2) at a
  change (r + 1).choose (k + 2) =
    r.choose (k + 1) + r.choose (k + 2) at c
  omega

private theorem choose_two_center (n : ℕ) :
    (2 * n + 2).choose (n + 1) =
      2 * (2 * n).choose n + 2 * (2 * n).choose (n + 1) := by
  have a := Nat.choose_succ_succ' (2 * n + 1) n
  have b := Nat.choose_symm_half n
  have c := Nat.choose_succ_succ' (2 * n) n
  change (2 * n + 2).choose (n + 1) =
    (2 * n + 1).choose n + (2 * n + 1).choose (n + 1) at a
  omega

theorem free_eq_choose (n h : ℕ) : free n h = (2 * n).choose (n + h) := by
  induction n generalizing h with
  | zero =>
    cases h <;> simp [free]
  | succ n ih =>
    cases h with
    | zero =>
      simp only [free, ih, Nat.add_zero]
      rw [show 2 * (n + 1) = 2 * n + 2 by omega, choose_two_center]
    | succ h =>
      simp only [free, ih]
      rw [show 2 * (n + 1) = 2 * n + 2 by omega,
          show n + 1 + (h + 1) = (n + h) + 2 by omega, choose_two_steps]
      simp [Nat.add_assoc]

theorem free_zero_eq_central (n : ℕ) : free n 0 = (2 * n).choose n := by
  simpa using free_eq_choose n 0

end LazyCounts

/-!
# Normalization and first-return tail for the central-binomial difference

The squared estimates are preserved by the exact central-binomial ratio.
They give both divergence of the reciprocal survival probability and uniform
power-law bounds for its successive decrements.
-/

namespace OMA.S_mo_92417.LazyTail

noncomputable section
open Filter Topology

/-- Unrestricted return probability at time n. -/
def u (n : ℕ) : ℝ := (n.centralBinom : ℝ) / 4^n

/-- First-return mass as a difference of normalized central binomials. -/
def f : ℕ → ℝ
  | 0 => 0
  | n + 1 => u n - u (n + 1)

theorem u_nonneg (n : ℕ) : 0 ≤ u n := by unfold u; positivity

@[simp] theorem u_zero : u 0 = 1 := by simp [u]

theorem u_succ (n : ℕ) :
    u (n+1) = ((2*(n : ℝ)+1)/(2*((n : ℝ)+1))) * u n := by
  have h : ((n : ℝ) + 1) * ((n+1).centralBinom : ℝ) =
      2 * (2*(n : ℝ)+1) * (n.centralBinom : ℝ) := by
    exact_mod_cast Nat.succ_mul_centralBinom_succ n
  unfold u
  rw [pow_succ]
  field_simp
  nlinarith

theorem f_succ (n : ℕ) : f (n+1) = u n / (2*((n : ℝ)+1)) := by
  rw [f, u_succ]
  field_simp
  ring

theorem f_nonneg (n : ℕ) : 0 ≤ f n := by
  cases n with
  | zero => rfl
  | succ n => rw [f_succ]; exact div_nonneg (u_nonneg n) (by positivity)

theorem u_square_bounds (n : ℕ) :
    1 ≤ u n ^ 2 * (4*(n : ℝ)+1) ∧ u n ^ 2 *((n : ℝ)+1) ≤ 1 := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rcases ih with ⟨hl,hu⟩
    rw [u_succ, Nat.cast_succ]
    constructor
    · apply hl.trans
      field_simp
      nlinarith [sq_nonneg (u n)]
    · apply le_trans _ hu
      field_simp
      nlinarith [sq_nonneg (u n), mul_nonneg (sq_nonneg (u n)) (Nat.cast_nonneg (α := ℝ) n)]

theorem u_root_bounds (n : ℕ) :
    1 / (2 * Real.sqrt ((n : ℝ)+1)) ≤ u n ∧
      u n ≤ 1 / Real.sqrt ((n : ℝ)+1) := by
  have hs : 0 < Real.sqrt ((n : ℝ)+1) := Real.sqrt_pos.2 (by positivity)
  have hsq := Real.sq_sqrt (show 0 ≤ (n : ℝ)+1 by positivity)
  have hprod : 0 ≤ u n * Real.sqrt ((n : ℝ)+1) := mul_nonneg (u_nonneg n) hs.le
  have hident : (u n * Real.sqrt ((n : ℝ)+1))^2 = (u n)^2*((n : ℝ)+1) := by
    rw [mul_pow, hsq]
  obtain ⟨hl,hu⟩ := u_square_bounds n
  constructor
  · apply (div_le_iff₀ (by positivity)).2
    nlinarith [sq_nonneg (u n), sq_nonneg (u n * Real.sqrt ((n : ℝ)+1) - 1/2)]
  · apply (le_div_iff₀ hs).2
    nlinarith [sq_nonneg (u n * Real.sqrt ((n : ℝ)+1)-1)]

theorem powers_eq (t : ℝ) (ht : 0 < t) :
    t^(-(1 + (1/2 : ℝ))) = 1 / (t*Real.sqrt t) := by
  rw [Real.rpow_neg ht.le, Real.rpow_add ht, Real.rpow_one, ← Real.sqrt_eq_rpow]
  simp [one_div]

theorem powerTail : PowerTail f (1/2 : ℝ) := by
  refine ⟨1/4, 1/2, by norm_num, by norm_num, 1, by decide, ?_⟩
  intro n hn
  obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : n ≠ 0)
  rw [Nat.cast_succ, powers_eq _ (by positivity), f_succ]
  obtain ⟨hl,hu⟩ := u_root_bounds m
  have a : 0 < (m : ℝ)+1 := by positivity
  have b : 0 < Real.sqrt ((m : ℝ)+1) := Real.sqrt_pos.2 a
  constructor
  · calc
      _ = (1/(2*Real.sqrt ((m : ℝ)+1))) / (2*((m : ℝ)+1)) := by field_simp; ring
      _ ≤ _ := div_le_div_of_nonneg_right hl (by positivity)
  · calc
      _ ≤ (1/Real.sqrt ((m : ℝ)+1))/(2*((m : ℝ)+1)) :=
        div_le_div_of_nonneg_right hu (by positivity)
      _ = _ := by field_simp

theorem u_tendsto : Tendsto u atTop (𝓝 0) := by
  apply squeeze_zero u_nonneg (fun n => (u_root_bounds n).2)
  apply tendsto_const_nhds.div_atTop
  apply Real.tendsto_sqrt_atTop.comp
  exact tendsto_atTop_add_const_right atTop (1 : ℝ) tendsto_natCast_atTop_atTop

theorem hasSum_f : HasSum f 1 := by
  have h : HasSum (fun n => f (n+1)) (1 : ℝ) := by
    apply (hasSum_iff_tendsto_nat_of_nonneg (fun n => f_nonneg (n+1)) _).2
    have hsum (n : ℕ) : ∑ j ∈ Finset.range n, f (j+1) = 1-u n := by
      induction n with
      | zero => simp
      | succ n ih => rw [Finset.sum_range_succ, ih, f]; ring
    simp_rw [hsum]
    simpa using (tendsto_const_nhds (x := (1 : ℝ))).sub u_tendsto
  apply (hasSum_nat_add_iff' 1).1
  simpa [f] using h

end
end OMA.S_mo_92417.LazyTail

/-! Identification of the normalized integer first-return counts with the
central-binomial difference whose normalization and tails are proved in LazyTail. -/

namespace OMA.S_mo_92417.LazyTail

theorem counts_eq_f (n : ℕ) : (LazyCounts.first n : ℝ) / 4^n = f n := by
  cases n with
  | zero => norm_num [LazyCounts.first, f]
  | succ n =>
    have h := LazyCounts.first_telescope n
    rw [LazyCounts.free_zero_eq_central, LazyCounts.free_zero_eq_central] at h
    change LazyCounts.first (n+1) + (n+1).centralBinom = 4 * n.centralBinom at h
    have hr : (LazyCounts.first (n+1) : ℝ) + ((n+1).centralBinom : ℝ)
        = 4 * (n.centralBinom : ℝ) := by exact_mod_cast h
    rw [f, u, u, pow_succ]
    field_simp
    linarith

theorem counts_one : (LazyCounts.first 1 : ℝ) / 4^1 = 1/2 := by
  norm_num [LazyCounts.first]

theorem hasSum_counts :
    HasSum (fun n => (LazyCounts.first n : ℝ) / 4^n) 1 := by
  simpa only [counts_eq_f] using hasSum_f

theorem powerTail_counts :
    PowerTail (fun n => (LazyCounts.first n : ℝ) / 4^n) (1/2 : ℝ) := by
  simpa only [counts_eq_f] using powerTail

end OMA.S_mo_92417.LazyTail

noncomputable section

open OMA.S_mo_92417
open scoped ENNReal

namespace LazyLattice

def point (x : ℤ) : Lattice 1 := fun _ => x

@[simp] theorem point_eq (x y : ℤ) : point x = point y ↔ x = y := by
  constructor
  · intro h
    exact congrFun h 0
  · rintro rfl
    rfl

@[simp] theorem point_sub (x y : ℤ) : point x - point y = point (x-y) := rfl
@[simp] theorem zero_eq_point : (0 : Lattice 1) = point 0 := rfl

theorem point_coord (z : Lattice 1) : point (z 0) = z := by
  funext i
  have : i = 0 := Subsingleton.elim _ _
  subst i
  rfl

def mass (z : Lattice 1) : ℝ≥0∞ :=
  if z = point 0 then ENNReal.ofReal (1/2)
  else if z = point (-1) ∨ z = point 1 then ENNReal.ofReal (1/4) else 0

def law : PMF (Lattice 1) := PMF.ofFinset mass {point (-1), point 0, point 1}
  (by
    norm_num [Finset.sum_insert, mass, ← ENNReal.ofReal_add])
  (by
    intro x h
    simp only [Finset.mem_insert, Finset.mem_singleton] at h
    simp [mass, show x ≠ point 0 by tauto, show ¬ (x = point (-1) ∨ x = point 1) by tauto])

theorem law_point (j : ℤ) :
    (law (point j)).toReal =
      if j = 0 then 1/2 else if j = -1 ∨ j = 1 then 1/4 else 0 := by
  simp only [law, PMF.ofFinset_apply, mass, point_eq]
  split_ifs <;> norm_num

theorem law_zero : (law (0 : Lattice 1)).toReal = 1/2 := by
  rw [zero_eq_point, law_point]
  norm_num

/-- Sum against a translated step law, for an arbitrary real function. -/
theorem transition (F : Lattice 1 → ℝ) (s : ℤ) :
    (∑' u : Lattice 1, F u * (law (point s - u)).toReal) =
      (F (point (s-1)) + 2 * F (point s) + F (point (s+1))) / 4 := by
  classical
  rw [tsum_eq_sum (s := {point (s-1), point s, point (s+1)})]
  · have hs : point s ≠ point (s+1) := fun h => by
      have := (point_eq _ _).mp h
      omega
    have ht : point (s-1) ∉ ({point s, point (s+1)} : Finset (Lattice 1)) := by
      simp only [Finset.mem_insert, Finset.mem_singleton, point_eq]
      omega
    rw [Finset.sum_insert ht, Finset.sum_pair hs]
    simp only [point_sub, law_point, sub_self, law_zero,
      show s - (s-1) = 1 by omega, show s - (s+1) = -1 by omega]
    norm_num
    ring
  · intro u hu
    rw [← point_coord u] at hu ⊢
    simp only [Finset.mem_insert, Finset.mem_singleton, point_eq] at hu
    have hz : s - u 0 ≠ 0 := by omega
    have h₁ : ¬ (s - u 0 = -1 ∨ s - u 0 = 1) := by omega
    simp [law_point, hz, h₁]

def K (n : ℕ) (s : ℤ) := killedMass law n (point s)

theorem K_zero (s : ℤ) : K 0 s = if s = 0 then 1 else 0 := by
  simp [K, killedMass, zero_eq_point]

theorem K_succ (n : ℕ) (s : ℤ) :
    K (n+1) s = if s = 0 then 0 else
      (K n (s-1) + 2 * K n s + K n (s+1)) / 4 := by
  simp only [K, killedMass, zero_eq_point, point_eq, transition]

theorem K_symm (n : ℕ) (s : ℤ) : K n (-s) = K n s := by
  induction n generalizing s with
  | zero => simp [K_zero]
  | succ n ih =>
    by_cases h : s = 0
    · subst s; simp
    · rw [K_succ, K_succ, if_neg h, if_neg (by omega : -s ≠ 0),
        show -s - 1 = -(s+1) by omega, show -s + 1 = -(s-1) by omega,
        ih (s+1), ih s, ih (s-1)]
      ring

theorem K_positive (n h : ℕ) :
    K (n + 1) ((h : ℤ) + 1) = (LazyCounts.killed n h : ℝ) / 4 ^ (n + 1) := by
  induction n generalizing h with
  | zero =>
    cases h with
    | zero => norm_num [K_succ, K_zero, LazyCounts.killed]
    | succ h =>
      rw [K_succ]
      simp only [Nat.cast_succ, K_zero, LazyCounts.killed]
      split_ifs <;> first | omega | norm_num
      contradiction
  | succ n ih =>
    cases h with
    | zero =>
      rw [K_succ]
      norm_num only [Nat.cast_zero, zero_add, sub_self, one_ne_zero, if_false,
        Nat.cast_succ, Nat.cast_ofNat]
      rw [show K (n+1) 0 = 0 by rw [K_succ, if_pos rfl]]
      have a := ih 0
      have b := ih 1
      norm_num at a b
      rw [a, b]
      simp only [LazyCounts.killed, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat,
        pow_succ]
      ring
    | succ h =>
      rw [K_succ]
      simp only [Nat.cast_succ]
      rw [if_neg (by omega : (h : ℤ) + 1 + 1 ≠ 0),
        show (h : ℤ) + 1 + 1 - 1 = h + 1 by omega]
      have a := ih h
      have b := ih (h + 1)
      have c := ih (h + 2)
      simp only [Nat.cast_add, Nat.cast_one, Nat.cast_ofNat] at b c
      rw [show (h : ℤ) + 1 + 1 + 1 = h + 2 + 1 by omega, a, b, c]
      simp only [LazyCounts.killed, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat,
        pow_succ]
      ring

theorem first_step (n : ℕ) :
    firstReturn law (n+1) = (K n (-1) + 2 * K n 0 + K n 1) / 4 := by
  have h := transition (killedMass law n) 0
  simpa only [firstReturn, K, ← zero_eq_point, zero_sub, zero_add] using h

theorem firstReturn_eq (n : ℕ) :
    firstReturn law n = (LazyCounts.first n : ℝ) / 4 ^ n := by
  cases n with
  | zero => norm_num [firstReturn, LazyCounts.first]
  | succ n =>
    rw [first_step]
    cases n with
    | zero => norm_num [K_zero, LazyCounts.first]
    | succ n =>
      rw [K_symm (n+1) 1, show K (n+1) 0 = 0 by rw [K_succ, if_pos rfl]]
      have a := K_positive n 0
      norm_num at a
      rw [a]
      simp only [LazyCounts.first, Nat.cast_mul, Nat.cast_ofNat, pow_succ]
      ring

end LazyLattice

/-! A recurrent integer-lattice walk that realizes power exponent one half. -/

open OMA.S_mo_92417
namespace LazyLattice

theorem firstReturn_fun_eq : firstReturn law =
    fun n => (LazyCounts.first n : ℝ) / 4^n := funext firstReturn_eq

theorem normalized : HasSum (firstReturn law) 1 :=
  firstReturn_fun_eq.symm ▸ LazyTail.hasSum_counts

theorem powerTail : PowerTail (firstReturn law) (1/2 : ℝ) :=
  firstReturn_fun_eq.symm ▸ LazyTail.powerTail_counts

theorem nonnegative (n : ℕ) : 0 ≤ firstReturn law n := by
  rw [firstReturn_eq]
  positivity

theorem firstReturn_one : firstReturn law 1 = 1/2 := by
  rw [firstReturn_eq, LazyTail.counts_one]

end LazyLattice

namespace OMA.S_mo_92417

noncomputable section

theorem killed_constant {d : ℕ} (μ : PMF (Lattice d)) (n : ℕ) (y : Lattice d) :
    killedFor (fun _ => μ) n y = killedMass μ n y := by
  induction n generalizing y with
  | zero => rfl
  | succ n ih => simp only [killedFor, killedMass, ih]

theorem return_constant {d : ℕ} (μ : PMF (Lattice d)) :
    returnFor (fun _ => μ) = firstReturn μ := by
  funext n
  cases n with
  | zero => rfl
  | succ n => simp only [returnFor, firstReturn, killed_constant]

/-- The proposed large-return bound fails for the explicit recurrent lazy
walk on the integer lattice with exponent 1/2. -/
theorem refutation : ¬ LatticeReturnConjecture := by
  intro h
  have hw := h 1 (by decide) (fun _ => LazyLattice.law) (1/2) (by norm_num) (by norm_num)
  rw [return_constant] at hw
  exact powerTail_not_largeRegime (by norm_num : (1/2:ℝ) < 1) LazyLattice.nonnegative
    LazyLattice.normalized LazyLattice.powerTail
    (hw LazyLattice.normalized LazyLattice.powerTail).2

end
end OMA.S_mo_92417

#check OMA.S_mo_92417.refutation
#print axioms OMA.S_mo_92417.refutation
#print axioms OMA.S_mo_92417.powerTail_not_largeRegime
