import ReturnRefutation
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Data.EReal.Basic
import Mathlib.Order.LiminfLimsup

/-!
# Sharp exponential threshold for Poisson-weighted returns

For arbitrary real means tending to infinity and eventually positive integer
return counts, the exponential rate is negative precisely when the return
density has positive lower limit. Extended real limits include infinite
densities and decay rates. See the last theorem for the exact statement.
-/

/-! A Chernoff bound that retains the posted Poisson cutoff. -/

namespace OMA.S_mo_92417

theorem convPower_tilted_le {f : ℕ → ℝ} (hf : ∀ j, 0 ≤ f j) (hprob : HasSum f 1)
    {s : ℝ} (hs : 0 ≤ s) (k n : ℕ) :
    convPower f k n * Real.exp (-s*(n : ℝ)) ≤
      (∑' j : ℕ, f j * Real.exp (-s*(j : ℝ)))^k := by
  let w (j : ℕ) := f j * Real.exp (-s*(j:ℝ))
  have hw (j) : 0 ≤ w j := mul_nonneg (hf _) (Real.exp_pos _).le
  have hw_sum : Summable w := by
    refine Summable.of_nonneg_of_le hw (fun j => ?_) hprob.summable
    exact mul_le_of_le_one_right (hf j) (Real.exp_le_one_iff.mpr (by nlinarith [Nat.cast_nonneg (α := ℝ) j]))
  change _ ≤ (∑' j, w j)^k
  induction k generalizing n with
  | zero =>
    by_cases hn : n = 0 <;> simp [convPower, hn]
  | succ k ih =>
    rw [convPower, Finset.sum_mul, pow_succ]
    calc
      _ ≤ ∑ j ∈ Finset.range (n+1), w j * (∑' j, w j)^k := by
        apply Finset.sum_le_sum
        intro j hj
        have hjn : j ≤ n := by simpa [Nat.lt_succ_iff] using Finset.mem_range.mp hj
        have hsplit : Real.exp (-s*(n:ℝ)) =
            Real.exp (-s*(j:ℝ)) * Real.exp (-s*((n-j:ℕ):ℝ)) := by
          rw [← Real.exp_add, Nat.cast_sub hjn]
          congr 1; ring
        calc
          f j * convPower f k (n-j) * Real.exp (-s*(n:ℝ)) =
              w j * (convPower f k (n-j) * Real.exp (-s*((n-j:ℕ):ℝ))) := by
                rw [hsplit]; dsimp [w]; ring
          _ ≤ _ := mul_le_mul_of_nonneg_left (ih _) (hw j)
      _ = (∑ j ∈ Finset.range (n+1), w j) * (∑' j, w j)^k := by rw [Finset.sum_mul]
      _ ≤ _ := by
        rw [mul_comm ((∑' j, w j)^k)]
        exact mul_le_mul_of_nonneg_right (hw_sum.sum_le_tsum _ (fun j _ => hw j))
          (pow_nonneg (tsum_nonneg hw) _)

theorem hasSum_tilted_poisson (x s : ℝ) :
    HasSum (fun n : ℕ => Real.exp (s*(n:ℝ)) * poissonAtom x n)
      (Real.exp (x * (Real.exp s - 1))) := by
  have h := (NormedSpace.expSeries_div_hasSum_exp (x*Real.exp s)).mul_left (Real.exp (-x))
  rw [← Real.exp_eq_exp_ℝ, ← Real.exp_add,
    show -x + x * Real.exp s = x * (Real.exp s - 1) by ring] at h
  refine h.congr_fun (fun n => ?_)
  rw [mul_comm s (n:ℝ), Real.exp_nat_mul, mul_pow]
  unfold poissonAtom
  ring

/-- Exponential tilting bounds the coefficient convolution by the kth power
of the return transform, then sums the tilted Poisson masses. -/
theorem poissonized_le_tilt {f : ℕ → ℝ} (hf : ∀ i, 0 ≤ f i) (hprob : HasSum f 1)
    {x s : ℝ} (hx : 0 ≤ x) (hs : 0 ≤ s) (k : ℕ) :
    poissonized f k x ≤ Real.exp (x * (Real.exp s - 1)) *
      (∑' j : ℕ, f j * Real.exp (-s * (j:ℝ)))^k := by
  let L := ∑' j : ℕ, f j * Real.exp (-s * (j:ℝ))
  have hL : 0 ≤ L := tsum_nonneg fun j => mul_nonneg (hf j) (Real.exp_pos _).le
  have hP := (hasSum_tilted_poisson x s).mul_right (L^k)
  calc
    _ ≤ ∑' n : ℕ, (Real.exp (s*(n:ℝ)) * poissonAtom x n) * L^k := by
      apply Summable.tsum_le_tsum_of_inj (fun r : ℕ => 2*k+r) (fun _ _ h => Nat.add_left_cancel h)
      · intro n _
        exact mul_nonneg (mul_nonneg (Real.exp_pos _).le (poissonAtom_nonneg hx n)) (pow_nonneg hL k)
      · intro r
        let n := 2*k+r
        change convPower f k n * poissonAtom x n ≤ (Real.exp (s*(n:ℝ)) * poissonAtom x n) * L^k
        have hconv := convPower_tilted_le hf hprob hs k n
        change _ ≤ L^k at hconv
        have hv : convPower f k n ≤ L^k * Real.exp (s*(n:ℝ)) := by
          rw [neg_mul, Real.exp_neg, ← div_eq_mul_inv] at hconv
          exact (div_le_iff₀ (Real.exp_pos _)).mp hconv
        calc
          _ ≤ (L^k * Real.exp (s*(n:ℝ))) * poissonAtom x n := mul_le_mul_of_nonneg_right hv (poissonAtom_nonneg hx _)
          _ = _ := by ring
      · exact poissonized_summable hf hprob hx k
      · exact hP.summable
    _ = _ := hP.tsum_eq


/-- A fixed tilt with negative cumulant at density ε gives a bound for every
larger density, and even for finite x. -/
theorem poissonized_le_of_tilt {f : ℕ → ℝ} (hf : ∀ i, 0 ≤ f i) (hprob : HasSum f 1)
    {x s ε a : ℝ} (hx : 0 ≤ x) (hs : 0 ≤ s) (k : ℕ) (hk : ε*x ≤ k)
    (hpos : 0 < ∑' j : ℕ, f j * Real.exp (-s*(j:ℝ)))
    (hle : (∑' j : ℕ, f j * Real.exp (-s*(j:ℝ))) ≤ 1)
    (htilt : Real.exp s - 1 + ε*Real.log (∑' j : ℕ, f j * Real.exp (-s*(j:ℝ))) ≤ -a) :
    poissonized f k x ≤ Real.exp (-(a*x)) := by
  let L := ∑' j : ℕ, f j * Real.exp (-s*(j:ℝ))
  have hlog : Real.log L ≤ 0 := Real.log_nonpos hpos.le hle
  have he : L^k = Real.exp ((k:ℝ)*Real.log L) := by
    rw [Real.exp_nat_mul, Real.exp_log hpos]
  calc
    _ ≤ Real.exp (x * (Real.exp s - 1)) * L^k := poissonized_le_tilt hf hprob hx hs k
    _ = Real.exp (x * (Real.exp s - 1) + (k:ℝ) * Real.log L) := by rw [he, Real.exp_add]
    _ ≤ Real.exp (-(a*x)) := by
      apply Real.exp_le_exp.mpr
      change Real.exp s - 1 + ε*Real.log L ≤ -a at htilt
      nlinarith only [mul_le_mul_of_nonneg_right htilt hx,
        mul_le_mul_of_nonpos_right hk hlog]

end OMA.S_mo_92417

/-!
A fixed strictly beneficial Laplace tilt exists for every positive return
density. The proof uses the mass of return durations in [N,2N) and the
explicit tilt s = log(1 + 1/N).
-/

namespace OMA.S_mo_92417

open Filter

private theorem exp_tilt_half {s : ℝ} {N j : ℕ} (hN : 0 < (N:ℝ))
    (hbase : Real.exp s = 1 + 1 / (N:ℝ)) (hj : N ≤ j) :
    Real.exp (-s * (j:ℝ)) ≤ 1/2 := by
  have hjR : (N:ℝ) ≤ j := by exact_mod_cast hj
  have hlin : 1 ≤ (j:ℝ) * (1 / (N:ℝ)) := by
    rw [← div_eq_mul_one_div]
    exact (one_le_div hN).mpr hjR
  have hbern := one_add_mul_le_pow (show (-2:ℝ) ≤ 1 / (N:ℝ) by linarith [one_div_pos.mpr hN]) j
  have htwo : 2 ≤ Real.exp ((j:ℝ)*s) := by
    rw [Real.exp_nat_mul, hbase]
    linarith
  rw [show -s*(j:ℝ) = -((j:ℝ)*s) by ring, Real.exp_neg, ← one_div]
  exact one_div_le_one_div_of_le (by norm_num) htwo

/-- A positive tilt whose log-Laplace cost dominates the Poisson tilt gain. -/
theorem exists_laplace_tilt {f : ℕ → ℝ} {α ε : ℝ} (hα₀ : 0 < α) (hα₁ : α < 1)
    (hε : 0 < ε) (hf : ∀ i, 0 ≤ f i) (hp : HasSum f 1) (ht : PowerTail f α) :
    ∃ s a : ℝ, 0 < s ∧ 0 < a ∧ 0 < (∑' j : ℕ, f j * Real.exp (-s * (j:ℝ))) ∧
      (∑' j : ℕ, f j * Real.exp (-s * (j:ℝ))) ≤ 1 ∧
      Real.exp s - 1 + ε * Real.log (∑' j : ℕ, f j * Real.exp (-s * (j:ℝ))) ≤ -a := by
  obtain ⟨c, _, hc, _, J, hJ, hpower⟩ := ht
  let β := -(1+α)
  let B := (2:ℝ)^β
  have hB : 0 < B := Real.rpow_pos_of_pos (by norm_num) _
  have hβ : β ≤ 0 := by dsimp [β]; linarith
  have hinfty := (tendsto_rpow_atTop (sub_pos.mpr hα₁)).comp
    (tendsto_natCast_atTop_atTop (R := ℝ))
  obtain ⟨N,hbig,hNJ⟩ := ((hinfty.eventually_gt_atTop (2/(ε*c*B))).and (eventually_ge_atTop J)).exists
  have hN : 0 < (N:ℝ) := by exact_mod_cast (show 0 < N by omega)
  change 2/(ε*c*B) < (N:ℝ)^(1-α) at hbig
  let s := Real.log (1 + 1/(N:ℝ))
  have hs : 0 < s := Real.log_pos (by have := one_div_pos.mpr hN; linarith)
  have he : Real.exp s = 1 + 1/(N:ℝ) := Real.exp_log (by positivity)
  let w := fun j : ℕ => f j * Real.exp (-s*(j:ℝ))
  have hw (j : ℕ) : 0 ≤ w j := mul_nonneg (hf _) (Real.exp_pos _).le
  have hwf (j : ℕ) : w j ≤ f j := by
    apply mul_le_of_le_one_right (hf _)
    exact Real.exp_le_one_iff.mpr (by nlinarith [mul_nonneg hs.le (Nat.cast_nonneg (α := ℝ) j)])
  have hws : Summable w := Summable.of_nonneg_of_le hw hwf hp.summable
  have hposf : 0 < f N :=
    (mul_pos hc (Real.rpow_pos_of_pos hN _)).trans_le (hpower N hNJ).1
  have hpos : 0 < ∑' j, w j := hws.tsum_pos hw N (mul_pos hposf (Real.exp_pos _))
  have hone : (∑' j, w j) ≤ 1 := hp.tsum_eq ▸ hws.tsum_le_tsum hwf hp.summable
  have hnon (j : ℕ) : 0 ≤ f j - w j := sub_nonneg.mpr (hwf j)
  have hsum : HasSum (fun j => f j - w j) (1 - ∑' j, w j) := hp.sub hws.hasSum
  let low := c*B*(N:ℝ)^β / 2
  have hlow (j : ℕ) (hj : j ∈ Finset.Ico N (2*N)) : low ≤ f j - w j := by
    obtain ⟨hlo,hhi⟩ := Finset.mem_Ico.mp hj
    have hj0 : 0 < (j:ℝ) := hN.trans_le (by exact_mod_cast hlo)
    have hj2 : (j:ℝ) ≤ 2*(N:ℝ) := by exact_mod_cast hhi.le
    have hpow := Real.rpow_le_rpow_of_nonpos hj0 hj2 hβ
    rw [Real.mul_rpow (by norm_num) hN.le] at hpow
    have hf' : c*B*(N:ℝ)^β ≤ f j := by
      calc
        c*B*(N:ℝ)^β = c*(B*(N:ℝ)^β) := by ring
        _ ≤ c*(j:ℝ)^β := mul_le_mul_of_nonneg_left hpow hc.le
        _ ≤ f j := (hpower j (hNJ.trans hlo)).1
    have hdecay := exp_tilt_half hN he hlo
    have hprod := mul_le_mul_of_nonneg_left hdecay (hf j)
    dsimp [low, w]
    linarith
  have hcard : (Finset.Ico N (2*N)).card = N := by rw [Nat.card_Ico]; omega
  have htotal : (N:ℝ)*low ≤ 1 - ∑' j, w j := by
    calc
      (N:ℝ)*low = ∑ _j ∈ Finset.Ico N (2*N), low := by simp [hcard]
      _ ≤ ∑ j ∈ Finset.Ico N (2*N), (f j-w j) := Finset.sum_le_sum hlow
      _ ≤ ∑' j, (f j-w j) := hsum.summable.sum_le_tsum _ (fun j _ => hnon j)
      _ = 1-∑' j, w j := hsum.tsum_eq
  have hid : (N:ℝ)^(1-α) = (N:ℝ)^2 * (N:ℝ)^β := by
    rw [← Real.rpow_two, ← Real.rpow_add hN]
    congr 1; dsimp [β]; ring
  have hbig' := (div_lt_iff₀ (mul_pos (mul_pos hε hc) hB)).mp hbig
  rw [hid] at hbig'
  have hgain : 1/(N:ℝ) < ε*((N:ℝ)*low) := by
    apply (div_lt_iff₀ hN).mpr
    dsimp [low]
    nlinarith only [hbig']
  have hnegative : Real.exp s - 1 + ε * Real.log (∑' j, w j) < 0 := by
    rw [he]
    have hl := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hpos) hε.le
    have ht' := mul_le_mul_of_nonneg_left htotal hε.le
    linarith
  exact ⟨s, -(Real.exp s-1+ε*Real.log (∑' j, w j)), hs, neg_pos.mpr hnegative,
    hpos, hone, (neg_neg _).symm.le⟩

end OMA.S_mo_92417

namespace OMA.S_mo_92417

theorem positive_density_bound {f : ℕ → ℝ} {α ε : ℝ} (hα₀ : 0 < α) (hα₁ : α < 1)
    (hε : 0 < ε) (hf : ∀ i, 0 ≤ f i) (hp : HasSum f 1) (ht : PowerTail f α) :
    ∃ a : ℝ, 0 < a ∧ ∀ (x : ℝ) (k : ℕ), 0 ≤ x → ε*x ≤ k →
      poissonized f k x ≤ Real.exp (-(a*x)) := by
  obtain ⟨s,a,hs,ha,hpos,hle,htilt⟩ := exists_laplace_tilt hα₀ hα₁ hε hf hp ht
  exact ⟨a, ha, fun _ k hx hk => poissonized_le_of_tilt hf hp hx hs.le k hk hpos hle htilt⟩

end OMA.S_mo_92417

/-! A lower bound uniform at sufficiently small positive return densities. -/

namespace OMA.S_mo_92417

open Filter
open scoped Topology

/-- At the integer just below any real mean x ≥ 1, the Poisson mass is
bounded below by a fixed positive multiple of 1/x. -/
theorem poisson_floor_lower :
    ∃ d : ℝ, 0 < d ∧ ∀ x : ℝ, 1 ≤ x → d/x ≤ poissonAtom x ⌊x⌋₊ := by
  obtain ⟨d,hd,hm⟩ := exists_poisson_mode_lower
  refine ⟨Real.exp (-1)*d, mul_pos (Real.exp_pos _) hd, ?_⟩
  intro x hx
  let N := ⌊x⌋₊
  have hn : 1 ≤ N := Nat.le_floor (by simpa using hx)
  have hnpos : 0 < (N:ℝ) := by exact_mod_cast (show 0 < N by omega)
  have hnx : (N:ℝ) ≤ x := Nat.floor_le (by linarith)
  have hxt : x < (N:ℝ)+1 := Nat.lt_floor_add_one x
  have hshift : Real.exp (-1)*Real.exp (-(N:ℝ)) ≤ Real.exp (-x) := by
    rw [← Real.exp_add, Real.exp_le_exp]; linarith
  calc
    Real.exp (-1)*d/x = Real.exp (-1)*(d/x) := by ring
    _ ≤ Real.exp (-1)*(d/(N:ℝ)) :=
      mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_left hd.le hnpos hnx) (Real.exp_pos _).le
    _ ≤ Real.exp (-1)*poissonAtom (N:ℝ) N :=
      mul_le_mul_of_nonneg_left (hm N hn) (Real.exp_pos _).le
    _ = (Real.exp (-1)*Real.exp (-(N:ℝ)))*(N:ℝ)^N/(N.factorial:ℝ) := by
      unfold poissonAtom; ring
    _ ≤ _ := by
      apply div_le_div_of_nonneg_right _ (by positivity)
      exact mul_le_mul hshift (pow_le_pow_left₀ hnpos.le hnx _) (pow_nonneg hnpos.le _) (Real.exp_pos _).le

/-- Given any proposed positive exponential rate and multiplicative constant,
all sufficiently sparse return counts violate that bound, uniformly in real x. -/
theorem small_density_strict_lower {f : ℕ → ℝ} {α a C : ℝ}
    (hα : α < 1) (ha : 0 < a) (hC : 0 < C) (hf : ∀ i, 0 ≤ f i)
    (hp : HasSum f 1) (ht : PowerTail f α) :
    ∃ ε : ℝ, 0 < ε ∧ ∃ X : ℝ, 0 < X ∧ ∀ (x : ℝ) (k : ℕ),
      X ≤ x → 1 ≤ k → (k:ℝ) ≤ ε*x →
        C*Real.exp (-(a*x)) < poissonized f k x := by
  obtain ⟨d,hd,hm⟩ := poisson_floor_lower
  obtain ⟨c,_,hc,_,j,hj,hpower⟩ := ht
  have hjr : (1:ℝ) ≤ j := by exact_mod_cast hj
  have hjpos : 0 < (j:ℝ) := by linarith
  have hfj : 0 < f j := lt_of_lt_of_le (mul_pos hc (Real.rpow_pos_of_pos hjpos _)) (hpower j le_rfl).1
  let D := 1 + |Real.log (f j)|
  have hD : 0 < D := by dsimp [D]; linarith [abs_nonneg (Real.log (f j))]
  let ε := min (a/(2*D)) (1/(4*(j:ℝ)))
  have he : 0 < ε := lt_min (by positivity) (by positivity)
  have heD : ε*D ≤ a/2 := by
    have := (le_div_iff₀ (show 0 < 2*D by positivity)).mp
      (show ε ≤ a/(2*D) from min_le_left _ _)
    linarith
  have hej : ε*(j:ℝ) ≤ 1/4 := by
    have := (le_div_iff₀ (show 0 < 4*(j:ℝ) by positivity)).mp
      (show ε ≤ 1/(4*(j:ℝ)) from min_le_right _ _)
    linarith
  have hsmall := (tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero 3 (a/2) (by positivity)).eventually_lt_const
    (show 0 < c*d/C by positivity)
  obtain ⟨T,hT⟩ := Filter.eventually_atTop.1 hsmall
  refine ⟨ε,he,max T 1,lt_of_lt_of_le zero_lt_one (le_max_right _ _),?_⟩
  intro x k hX hk hkε
  have hx1 : 1 ≤ x := le_trans (le_max_right _ _) hX
  have hx : 0 < x := by linarith
  cases k with
  | zero => omega
  | succ k =>
    let N := ⌊x⌋₊
    let b := N-k*j
    have hkjx : ((k+1:ℕ):ℝ)*j ≤ x/4 := by
      have h := mul_le_mul_of_nonneg_right hkε hjpos.le
      nlinarith only [h, mul_le_mul_of_nonneg_right hej hx.le]
    have hkx : ((k+1:ℕ):ℝ) ≤ x/4 :=
      (le_mul_of_one_le_right (Nat.cast_nonneg _) hjr).trans hkjx
    have hkjN : (k+1)*j ≤ N := Nat.le_floor (by push_cast; push_cast at hkjx; linarith)
    have hcut : 2*(k+1) ≤ N := Nat.le_floor (by push_cast; push_cast at hkx; linarith)
    have hsum : k*j+b = N := by dsimp [b]; rw [Nat.add_mul, one_mul] at hkjN; omega
    have hjb : j ≤ b := by rw [Nat.add_mul, one_mul] at hkjN; omega
    have hbr : (1:ℝ) ≤ b := by exact_mod_cast (le_trans hj hjb)
    have hbx : (b:ℝ) ≤ x :=
      (show (b:ℝ) ≤ N by exact_mod_cast (show b ≤ N by omega)).trans (Nat.floor_le hx.le)
    have hfb : c/x^2 ≤ f b := by
      have hpow := Real.rpow_le_rpow_of_exponent_le hbr (show -(2:ℝ) ≤ -(1+α) by linarith)
      rw [Real.rpow_neg (by positivity), Real.rpow_two] at hpow
      calc
        c/x^2 ≤ c/(b:ℝ)^2 := div_le_div_of_nonneg_left hc.le (by positivity)
          (pow_le_pow_left₀ (by positivity) hbx _)
        _ ≤ c * (b:ℝ)^(-(1+α)) := by rw [div_eq_mul_inv]; exact mul_le_mul_of_nonneg_left hpow hc.le
        _ ≤ f b := (hpower _ hjb).1
    have hr : -D ≤ Real.log (f j) := by dsimp [D]; linarith [neg_abs_le (Real.log (f j))]
    have hpows : Real.exp (-(a/2)*x) ≤ f j ^ k := by
      rw [← Real.exp_log hfj, ← Real.exp_nat_mul, Real.exp_le_exp]
      have hkr : (k:ℝ) ≤ ε*x := by push_cast at hkε; linarith
      nlinarith only [mul_le_mul_of_nonneg_left hr (Nat.cast_nonneg (α := ℝ) k),
        mul_le_mul_of_nonneg_right hkr hD.le, mul_le_mul_of_nonneg_right heD hx.le]
    have hterm := repeated_atom_le_poissonized hf hp hx.le j b k (hsum.symm ▸ hcut)
    rw [hsum] at hterm
    have hprod := mul_le_mul (mul_le_mul hpows hfb (div_nonneg hc.le (sq_nonneg _))
      (pow_nonneg hfj.le _)) (hm x hx1) (div_nonneg hd.le hx.le) (mul_nonneg (pow_nonneg hfj.le _) (hf b))
    refine lt_of_lt_of_le ?_ (hprod.trans hterm)
    have hv := hT x ((le_max_left _ _).trans hX)
    change x^(3:ℝ) * Real.exp (-(a/2)*x) < c*d/C at hv
    rw [show (3:ℝ) = ((3:ℕ):ℝ) by norm_num, Real.rpow_natCast] at hv
    have hpoly := (lt_div_iff₀ hC).mp hv
    have heq : Real.exp (-(a*x)) = Real.exp (-(a/2)*x) * Real.exp (-(a/2)*x) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [heq]
    field_simp [hx.ne']
    rw [show -(a*x/2) = -(a/2)*x by ring]
    linarith only [hpoly]

end OMA.S_mo_92417

/-! Sequence-level consequences of uniform estimates at low and positive return density. -/

namespace OMA.S_mo_92417

open Filter
open scoped Topology

/-- The probability lies in [0,1] under the normalized mass hypothesis. -/
theorem poissonized_le_one {f : ℕ → ℝ} (hf : ∀ i, 0 ≤ f i) (hp : HasSum f 1)
    {x : ℝ} (hx : 0 ≤ x) (k : ℕ) : poissonized f k x ≤ 1 := by
  simpa [hp.tsum_eq] using poissonized_le_tilt hf hp hx (le_refl (0:ℝ)) k

private theorem sequence_criterion_of_bounds {g : ℕ → ℝ → ℝ}
    (hu : ∀ ε : ℝ, 0 < ε → ∃ a : ℝ, 0 < a ∧
      ∀ (t : ℝ) (j : ℕ), 0 ≤ t → ε*t ≤ j → g j t ≤ Real.exp (-(a*t)))
    (hl : ∀ a C : ℝ, 0 < a → 0 < C → ∃ ε : ℝ, 0 < ε ∧ ∃ X : ℝ, 0 < X ∧
      ∀ (t : ℝ) (j : ℕ), X ≤ t → 1 ≤ j → (j:ℝ) ≤ ε*t →
        C*Real.exp (-(a*t)) < g j t)
    {x : ℕ → ℝ} {k : ℕ → ℕ} (hx : Tendsto x atTop atTop) (hk : ∀ᶠ n in atTop, 1 ≤ k n) :
    (∃ (a C : ℝ), 0 < a ∧ 0 < C ∧
      ∀ᶠ n in atTop, g (k n) (x n) ≤ C * Real.exp (-(a * x n))) ↔
      ∃ ε : ℝ, 0 < ε ∧ ∀ᶠ n in atTop, ε * x n ≤ (k n : ℝ) := by
  constructor
  · rintro ⟨a,C,ha,hC,he⟩
    obtain ⟨ε,hε,X,_,hl'⟩ := hl a C ha hC
    refine ⟨ε,hε,?_⟩
    filter_upwards [he,hx.eventually_ge_atTop X,hk] with n hen hXn hkn
    by_contra! hsmall
    exact (hl' _ _ hXn hkn hsmall.le).not_ge hen
  · rintro ⟨ε,hε,hkε⟩
    obtain ⟨a,ha,hu'⟩ := hu ε hε
    refine ⟨a,1,ha,one_pos,?_⟩
    filter_upwards [hkε,hx.eventually_ge_atTop 0] with n hden hxn
    simpa using hu' _ _ hxn hden

private theorem log_rate_of_bounds {g : ℕ → ℝ → ℝ}
    (hone : ∀ (t : ℝ) (j : ℕ), 0 ≤ t → g j t ≤ 1)
    (hl : ∀ a : ℝ, 0 < a → ∃ ε : ℝ, 0 < ε ∧ ∃ X : ℝ, 0 < X ∧
      ∀ (t : ℝ) (j : ℕ), X ≤ t → 1 ≤ j → (j:ℝ) ≤ ε*t →
        Real.exp (-(a*t)) < g j t)
    {x : ℕ → ℝ} {k : ℕ → ℕ} (hx : Tendsto x atTop atTop) (hk : ∀ᶠ n in atTop, 1 ≤ k n)
    (hden : Tendsto (fun n => (k n : ℝ) / x n) atTop (𝓝 0)) :
    Tendsto (fun n => Real.log (g (k n) (x n)) / x n) atTop (𝓝 0) := by
  rw [Metric.tendsto_nhds]
  intro a ha
  obtain ⟨ε,hε,X,hX,hl'⟩ := hl a ha
  filter_upwards [hden.eventually_lt_const hε, hx.eventually_ge_atTop X, hk] with n hdn hxn hkn
  have hxpos := hX.trans_le hxn
  have hlower := hl' _ _ hxn hkn ((div_lt_iff₀ hxpos).mp hdn).le
  have hgpos := (Real.exp_pos _).trans hlower
  have hlog0 := Real.log_nonpos hgpos.le (hone _ _ hxpos.le)
  have hlo : -(a*x n) < Real.log (g (k n) (x n)) := by
    simpa using Real.log_lt_log (Real.exp_pos _) hlower
  rw [Real.dist_eq, sub_zero, abs_of_nonpos (div_nonpos_of_nonpos_of_nonneg hlog0 hxpos.le)]
  rw [neg_lt, lt_div_iff₀ hxpos]
  linarith

/-- Along any diverging sequence of Poisson means, a fixed positive rate in x
is possible exactly when k/x stays bounded away from zero. -/
theorem exponential_bound_iff_positive_density {f : ℕ → ℝ} {α : ℝ} (hα₀ : 0 < α)
    (hα₁ : α < 1) (hf : ∀ i, 0 ≤ f i) (hp : HasSum f 1) (ht : PowerTail f α)
    {x : ℕ → ℝ} {k : ℕ → ℕ} (hx : Tendsto x atTop atTop) (hk : ∀ᶠ n in atTop, 1 ≤ k n) :
    (∃ (a C : ℝ), 0 < a ∧ 0 < C ∧
      ∀ᶠ n in atTop, poissonized f (k n) (x n) ≤ C * Real.exp (-(a * x n))) ↔
      ∃ ε : ℝ, 0 < ε ∧ ∀ᶠ n in atTop, ε * x n ≤ (k n : ℝ) :=
  sequence_criterion_of_bounds (fun _ he => positive_density_bound hα₀ hα₁ he hf hp ht)
    (fun _ _ ha hC => small_density_strict_lower hα₁ ha hC hf hp ht) hx hk

/-- Under sublinear return counts, the logarithm divided by the Poisson mean
tends to zero, including sequences for which k / x^α tends to infinity. -/
theorem log_rate_zero_of_sublinear {f : ℕ → ℝ} {α : ℝ} (hα₁ : α < 1)
    (hf : ∀ i, 0 ≤ f i) (hp : HasSum f 1) (ht : PowerTail f α)
    {x : ℕ → ℝ} {k : ℕ → ℕ} (hx : Tendsto x atTop atTop) (hk : ∀ᶠ n in atTop, 1 ≤ k n)
    (hden : Tendsto (fun n => (k n : ℝ) / x n) atTop (𝓝 0)) :
    Tendsto (fun n => Real.log (poissonized f (k n) (x n)) / x n) atTop (𝓝 0) := by
  apply log_rate_of_bounds (fun _ j hxpos => poissonized_le_one hf hp hxpos j) _ hx hk hden
  intro a ha
  simpa only [one_mul] using small_density_strict_lower hα₁ ha one_pos hf hp ht

end OMA.S_mo_92417

namespace OMA.S_mo_92417

open Filter

/-- Strict positivity for every positive mean and positive return count, even
when almost all of the Poisson law lies below the 2k cutoff. -/
theorem poissonized_pos_of_powerTail {f : ℕ → ℝ} {α : ℝ} (hf : ∀ i, 0 ≤ f i)
    (hp : HasSum f 1) (ht : PowerTail f α) {x : ℝ} (hx : 0 < x)
    {k : ℕ} (hk : 1 ≤ k) : 0 < poissonized f k x := by
  obtain ⟨c,_,hc,_,N,_,hN⟩ := ht
  let j := max N 2
  have hj₂ : 2 ≤ j := le_max_right _ _
  have hj : 0 < (j:ℝ) := by exact_mod_cast (show 0 < j by omega)
  have hfj := (mul_pos hc (Real.rpow_pos_of_pos hj _)).trans_le (hN j (le_max_left _ _)).1
  cases k with
  | zero => omega
  | succ r =>
    have hcut : 2*(r+1) ≤ r*j+j := by nlinarith only [hj₂, Nat.mul_le_mul_left r hj₂]
    apply lt_of_lt_of_le _ (repeated_atom_le_poissonized hf hp hx.le j j r hcut)
    unfold poissonAtom
    positivity

/-- The exponentially small and positive-density regimes agree in the
literal extended-real limsup/liminf formulation. Extended real values allow
the logarithmic rate to approach minus infinity and k/x to approach infinity. -/
theorem limsup_log_rate_neg_iff_liminf_density_pos {f : ℕ → ℝ} {α : ℝ}
    (hα₀ : 0 < α) (hα₁ : α < 1) (hf : ∀ i, 0 ≤ f i) (hp : HasSum f 1) (ht : PowerTail f α)
    {x : ℕ → ℝ} {k : ℕ → ℕ} (hx : Tendsto x atTop atTop) (hk : ∀ᶠ n in atTop, 1 ≤ k n) :
    limsup (fun n => ((Real.log (poissonized f (k n) (x n)) / x n : ℝ) : EReal)) atTop < 0 ↔
      0 < liminf (fun n => (((k n : ℝ) / x n : ℝ) : EReal)) atTop := by
  have hxpos := hx.eventually_gt_atTop 0
  constructor
  · intro hs
    obtain ⟨b,hb,hb₀⟩ := EReal.exists_between_coe_real hs
    have hb' : b < 0 := by exact_mod_cast hb₀
    have he : ∃ (a C : ℝ), 0 < a ∧ 0 < C ∧
        ∀ᶠ n in atTop, poissonized f (k n) (x n) ≤ C * Real.exp (-(a*x n)) := by
      refine ⟨-b,1,neg_pos.mpr hb',one_pos,?_⟩
      filter_upwards [eventually_lt_of_limsup_lt hb,hxpos,hk] with n hn hxn hkn
      have hl := (div_lt_iff₀ hxn).mp (EReal.coe_lt_coe_iff.mp hn)
      have hd := (Real.log_le_iff_le_exp (poissonized_pos_of_powerTail hf hp ht hxn hkn)).mp hl.le
      simpa using hd
    obtain ⟨ε,hε,hd⟩ :=
      (exponential_bound_iff_positive_density hα₀ hα₁ hf hp ht hx hk).mp he
    have hpos : (0:EReal) < (ε:EReal) := by exact_mod_cast hε
    refine hpos.trans_le (le_liminf_of_le (h := ?_))
    filter_upwards [hd,hxpos] with n hn hnpos
    exact EReal.coe_le_coe_iff.mpr ((le_div_iff₀ hnpos).mpr hn)
  · intro hd
    obtain ⟨ε,hε,hεd⟩ := EReal.exists_between_coe_real hd
    have hε' : 0 < ε := by exact_mod_cast hε
    obtain ⟨a,ha,hu⟩ := positive_density_bound hα₀ hα₁ hε' hf hp ht
    have ha' : ((-a:ℝ):EReal) < (0:EReal) := by exact_mod_cast (neg_lt_zero.mpr ha)
    refine lt_of_le_of_lt (limsup_le_of_le (h := ?_)) ha'
    filter_upwards [eventually_lt_of_lt_liminf hεd,hxpos,hk] with n hn hnpos hkn
    have hden := (lt_div_iff₀ hnpos).mp (EReal.coe_lt_coe_iff.mp hn)
    have hbound := hu _ _ hnpos.le hden.le
    have hlog := (Real.log_le_iff_le_exp (poissonized_pos_of_powerTail hf hp ht hnpos hkn)).mpr hbound
    exact EReal.coe_le_coe_iff.mpr ((div_le_iff₀ hnpos).mpr (by simpa using hlog))

end OMA.S_mo_92417

#check OMA.S_mo_92417.limsup_log_rate_neg_iff_liminf_density_pos
#print axioms OMA.S_mo_92417.limsup_log_rate_neg_iff_liminf_density_pos
#print axioms OMA.S_mo_92417.log_rate_zero_of_sublinear
