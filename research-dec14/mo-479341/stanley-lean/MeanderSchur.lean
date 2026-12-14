import ClassicalTheory
import SiteDefs

---- Arches ----

/-!
# Parity and the two copies of a meander permutation

An arch encloses a union of pairs, so its endpoints have opposite parity.
Each matching therefore gives a bijection from the odd to the even vertices.
On the even vertices the composition of two matchings is the quotient of the
two bijections. On the odd vertices it is conjugate to its inverse.
-/

namespace MeanderSchur

open OMA.S_mo_479341
open Equiv

variable {n : ℕ}

/-- A vertex strictly inside an arch is matched inside the same arch. -/
private theorem arch_inside (u : Matching n) {a b x : Fin (2 * n)}
    (hab : u.val a = b) (hx : x ∈ Finset.Ioo a b) :
    u.val x ∈ Finset.Ioo a b := by
  obtain ⟨hl, hr⟩ := Finset.mem_Ioo.mp hx
  have hax : u.val x ≠ a := by
    intro he
    have := (u.property.1 x).1
    rw [he, hab] at this
    exact hr.ne this.symm
  have hbx : u.val x ≠ b := fun he => hl.ne (u.val.injective (hab.trans he.symm))
  apply Finset.mem_Ioo.mpr
  constructor
  · by_contra! h
    exact u.property.2 _ _ _ _ (lt_of_le_of_ne h hax) hl hr
      ⟨(u.property.1 x).1, hab⟩
  · by_contra! h
    exact u.property.2 _ _ _ _ hl hr (lt_of_le_of_ne h hbx.symm) ⟨hab, rfl⟩

private theorem arch_opposite_ordered (u : Matching n) {a b : Fin (2 * n)}
    (hab : u.val a = b) (hlt : a < b) : a.val % 2 ≠ b.val % 2 := by
  -- The matching exchanges the left and right endpoints inside this arch.
  let s := Finset.Ioo a b
  have hcard : (s.filter fun x => x < u.val x).card =
      (s.filter fun x => ¬ x < u.val x).card := by
    apply Finset.card_equiv u.val
    intro x
    have hx : x ∈ s ↔ u.val x ∈ s :=
      ⟨arch_inside u hab, fun h => (u.property.1 x).1 ▸ arch_inside u hab h⟩
    rw [Finset.mem_filter, Finset.mem_filter, (u.property.1 x).1, ← hx]
    exact and_congr Iff.rfl ⟨fun h => h.not_gt, fun h =>
      lt_of_le_of_ne (le_of_not_gt h) (u.property.1 x).2.symm⟩
  have hsum := Finset.card_filter_add_card_filter_not (s := s) (fun x => x < u.val x)
  rw [← hcard, show s.card = b.val - a.val - 1 from Fin.card_Ioo _ _] at hsum
  omega

private theorem arch_opposite (u : Matching n) (x : Fin (2 * n)) :
    x.val % 2 ≠ (u.val x).val % 2 := by
  rcases lt_or_gt_of_ne (u.property.1 x).2 with h | h
  · exact (arch_opposite_ordered u (u.property.1 x).1 h).symm
  · exact arch_opposite_ordered u rfl h

private def evenVertex (x : Fin n) : Fin (2 * n) := ⟨2 * x.val, by omega⟩
private def oddVertex (x : Fin n) : Fin (2 * n) := ⟨2 * x.val + 1, by omega⟩
private def vertexIndex (x : Fin (2 * n)) : Fin n := ⟨x.val / 2, by omega⟩

private theorem from_odd (u : Matching n) (x : Fin n) :
    evenVertex (vertexIndex (u.val (oddVertex x))) = u.val (oddVertex x) := by
  have := arch_opposite u (oddVertex x)
  apply Fin.ext
  simp only [evenVertex, vertexIndex, oddVertex] at this ⊢
  omega

private theorem from_even (u : Matching n) (x : Fin n) :
    oddVertex (vertexIndex (u.val (evenVertex x))) = u.val (evenVertex x) := by
  have := arch_opposite u (evenVertex x)
  apply Fin.ext
  simp only [evenVertex, vertexIndex, oddVertex] at this ⊢
  omega

private def archPerm (u : Matching n) : Perm (Fin n) where
  toFun x := vertexIndex (u.val (oddVertex x))
  invFun x := vertexIndex (u.val (evenVertex x))
  left_inv x := by
    dsimp only
    rw [from_odd, (u.property.1 _).1]
    apply Fin.ext
    simp only [vertexIndex, oddVertex]
    omega
  right_inv x := by
    dsimp only
    rw [from_even, (u.property.1 _).1]
    apply Fin.ext
    simp only [vertexIndex, evenVertex]
    omega

private theorem match_even (u : Matching n) (x : Fin n) :
    u.val (evenVertex x) = oddVertex ((archPerm u)⁻¹ x) :=
  (from_even u x).symm

private theorem match_odd (u : Matching n) (x : Fin n) :
    u.val (oddVertex x) = evenVertex (archPerm u x) :=
  (from_odd u x).symm

private noncomputable def interleave (n : ℕ) : Fin n ⊕ Fin n ≃ Fin (2 * n) :=
  Equiv.ofBijective (Sum.elim evenVertex oddVertex) (by
    rw [Fintype.bijective_iff_injective_and_card]
    constructor
    · rintro (a | a) (b | b) h <;> simp [evenVertex, oddVertex, Fin.ext_iff] at h ⊢ <;> omega
    · simp [two_mul])

private theorem arch_product (u v : Matching n) :
    u.val * v.val = (interleave n).permCongr
      (Equiv.sumCongr (archPerm u * (archPerm v)⁻¹) ((archPerm u)⁻¹ * archPerm v)) := by
  apply Equiv.ext
  intro x
  obtain ⟨y, rfl⟩ := (interleave n).surjective x
  rw [permCongr_apply, symm_apply_apply, Perm.mul_apply]
  cases y with
  | inl a =>
    change u.val (v.val (evenVertex a)) = evenVertex (archPerm u ((archPerm v)⁻¹ a))
    rw [match_even, match_odd]
  | inr a =>
    change u.val (v.val (oddVertex a)) = oddVertex ((archPerm u)⁻¹ (archPerm v a))
    rw [match_odd, match_even]

private theorem arch_inverse_type (σ τ : Perm (Fin n)) :
    (σ⁻¹ * τ).cycleType = (σ * τ⁻¹).cycleType := by
  have he : σ⁻¹ * τ = σ⁻¹ * (σ * τ⁻¹)⁻¹ * (σ⁻¹)⁻¹ := by group
  rw [he, Perm.cycleType_conj, Perm.cycleType_inv]

private theorem arch_cycles_one {d : ℕ} (σ : Perm (Fin d)) :
    cycles σ 1 = d - σ.cycleType.sum := by
  have h : (Finset.univ.filter fun x => σ x = x) = σ.supportᶜ := by
    ext x
    simp [Perm.mem_support]
  rw [cycles, if_pos rfl, h, Finset.card_compl, Fintype.card_fin, Perm.sum_cycleType]

private theorem arch_cycles (u v : Matching n) (i : ℕ) :
    cycles (u.val * v.val) i / 2 = cycles (archPerm u * (archPerm v)⁻¹) i := by
  have ht : (u.val * v.val).cycleType = (archPerm u * (archPerm v)⁻¹).cycleType +
      (archPerm u * (archPerm v)⁻¹).cycleType := by
    rw [arch_product, RS.cycleType_permCongr, RS.cycleType_sumCongr, arch_inverse_type]
  by_cases hi : i = 1
  · subst i
    rw [arch_cycles_one, arch_cycles_one, ht, Multiset.sum_add]
    omega
  · rw [cycles, if_neg hi, cycles, if_neg hi, ht, Multiset.count_add]
    omega

/-- After identifying each matching with its odd-to-even bijection, the meander
entry is the cycle monomial of the quotient of the two permutations. -/
theorem arch_decomposition (n : ℕ) :
    ∃ f : Matching n → Equiv.Perm (Fin n), ∀ u v : Matching n,
      meander n u v =
        ∏ i ∈ Finset.Icc 1 n, MvPolynomial.X i ^ cycles (f u * (f v)⁻¹) i := by
  refine ⟨archPerm, fun u v => ?_⟩
  apply Finset.prod_congr rfl
  intro i _
  rw [arch_cycles]

end MeanderSchur

---- Separate ----

/-!
# Distinct Young diagrams give different Jacobi–Trudi characters

The lowest term after substituting h_k = a_k X^(k²) remembers all the
parts. This supplies separation in addition to the norm-one theorem.
-/

open Finset Equiv RS

namespace MeanderSchur
noncomputable section

def prescribe (a : ℕ → ℂ) : ℕ → ℂ
  | 0 => 0
  | k + 1 => (k + 1 : ℂ) * a (k+1) -
      ∑ i : Fin k, prescribe a (i.val + 1) * a (k - i.val)
  decreasing_by omega

theorem prescribe_succ (a : ℕ → ℂ) (k : ℕ) :
    prescribe a (k+1) = (k + 1 : ℂ) * a (k+1) -
      ∑ i ∈ range k, prescribe a (i+1) * a (k-i) := by
  rw [prescribe, ← Fin.sum_univ_eq_sum_range]

theorem newton_prescribe (a : ℕ → ℂ) (ha : a 0 = 1) (k : ℕ) :
    newtonH (prescribe a) k = a k := by
  induction k using Nat.strong_induction_on with
  | h k ih =>
    cases k with
    | zero => simp [ha]
    | succ k =>
      rw [newtonH, Finset.sum_congr rfl fun i (_ : i ∈ range (k + 1)) =>
        congrArg (prescribe a (i + 1) * ·) (ih (k - i) (by omega))]
      rw [sum_range_succ, Nat.sub_self, ha, mul_one, prescribe_succ a k,
        add_sub_cancel, inv_mul_cancel_left₀]
      exact_mod_cast Nat.succ_ne_zero k

def energy (μ : YoungDiagram) := ∑ i, (μ.rowLens.get i)^2

theorem energy_lt (μ : YoungDiagram)
    (σ : Perm (Fin μ.rowLens.length)) (hne : σ ≠ 1)
    (hp : ∀ i, 0 ≤ jtSigned μ σ i) :
    energy μ < ∑ i, (jtComp μ σ i)^2 := by
  let r (i : Fin μ.rowLens.length) := (μ.rowLens.get i : ℤ)
  let x (i : Fin μ.rowLens.length) := (i.val : ℤ)
  have hr : Antitone r := by
    intro i j h
    dsimp [r]
    exact_mod_cast (List.sortedGE_iff_antitone_get.mp μ.rowLens_sorted) h
  have hx : Monotone x := by
    intro i j h
    dsimp [x]
    exact_mod_cast Fin.le_def.mp h
  have hcross := (hr.antivary hx).sum_mul_le_sum_mul_comp_perm (σ := σ)
  have hs : 0 < ∑ i, (x (σ i) - x i)^2 := by
    refine Finset.sum_pos' (fun i _ => sq_nonneg _) ?_
    have : ∃ i, σ i ≠ i := by
      by_contra! h
      exact hne (Equiv.ext h)
    obtain ⟨i, hi⟩ := this
    refine ⟨i, mem_univ _, sq_pos_of_ne_zero (sub_ne_zero.mpr ?_)⟩
    dsimp [x]
    exact_mod_cast show (σ i).val ≠ i.val from fun he => hi (Fin.ext he)
  have he (i : Fin μ.rowLens.length) :
      ((jtComp μ σ i : ℕ) : ℤ)^2 = (r i)^2 +
        2 * (r i * x (σ i) - r i * x i) + (x (σ i) - x i)^2 := by
    rw [jtComp, Int.toNat_of_nonneg (hp i)]
    unfold jtSigned r x
    ring
  have he' : (∑ i, (r i)^2) < ∑ i, ((jtComp μ σ i : ℕ) : ℤ)^2 := by
    simp_rw [he]
    rw [sum_add_distrib, sum_add_distrib, ← mul_sum, sum_sub_distrib]
    linarith
  unfold energy
  dsimp [r] at he'
  exact_mod_cast he'

open scoped Classical in
def testPoly (μ : YoungDiagram) (a : ℕ → ℂ) : Polynomial ℂ :=
  ∑ σ : Perm (Fin μ.rowLens.length), if ∀ i, 0 ≤ jtSigned μ σ i then
    Polynomial.C (((Perm.sign σ : ℤ) : ℂ) * ∏ i, a (jtComp μ σ i)) *
      Polynomial.X ^ (∑ i, (jtComp μ σ i)^2)
    else 0

theorem eval_testPoly (μ : YoungDiagram) (a : ℕ → ℂ) (ha : a 0 = 1)
    (z : ℂ) : (testPoly μ a).eval z =
      diagramSchur μ (prescribe (fun k => a k * z^(k^2))) := by
  classical
  let f (k : ℕ) := a k * z^(k^2)
  have hf : f 0 = 1 := by simp [f, ha]
  rw [testPoly, Polynomial.eval_finsetSum, diagramSchur, schurDet,
      ← Matrix.det_transpose, Matrix.det_apply']
  refine sum_congr rfl fun σ _ => ?_
  simp only [Matrix.transpose_apply, Matrix.of_apply]
  by_cases hp : ∀ i, 0 ≤ jtSigned μ σ i
  · rw [if_pos hp, Polynomial.eval_mul, Polynomial.eval_C,
        Polynomial.eval_pow, Polynomial.eval_X]
    have h (i : Fin μ.rowLens.length) :
        newtonHZ (prescribe f) (jtSigned μ σ i) = f (jtComp μ σ i) := by
      rw [newtonHZ, if_pos (hp i)]
      exact newton_prescribe f hf _
    change _ = _ * ∏ i, newtonHZ (prescribe f) (jtSigned μ σ i)
    simp_rw [h]
    simp only [f, prod_mul_distrib, mul_assoc, Finset.prod_pow_eq_pow_sum]
  · rw [if_neg hp, Polynomial.eval_zero]
    push Not at hp
    obtain ⟨i, hi⟩ := hp
    change 0 = _ * ∏ j, newtonHZ (prescribe f) (jtSigned μ σ j)
    rw [prod_eq_zero (mem_univ i) (newtonHZ_neg _ _ hi), mul_zero]

theorem low_coeff (μ : YoungDiagram) (a : ℕ → ℂ) (b : ℕ) (hb : b ≤ energy μ) :
    (testPoly μ a).coeff b =
      if b = energy μ then (μ.rowLens.map a).prod else 0 := by
  classical
  rw [show (testPoly μ a).coeff b = Polynomial.lcoeff ℂ b (testPoly μ a) by rfl,
      testPoly, map_sum, sum_eq_single (1 : Perm (Fin μ.rowLens.length))]
  · have h₀ (i : Fin μ.rowLens.length) : 0 ≤ jtSigned μ 1 i := by
      simp [jtSigned]
    have h₁ (i : Fin μ.rowLens.length) : jtComp μ 1 i = μ.rowLens.get i := by
      simp [jtComp, jtSigned]
    rw [if_pos h₀]
    simp_rw [h₁]
    have h₂ : (μ.rowLens.map a).prod = ∏ i, a (μ.rowLens.get i) := by
      conv_lhs => rw [← List.ofFn_get μ.rowLens, List.map_ofFn, List.prod_ofFn]
      rfl
    rw [Polynomial.lcoeff_apply, Polynomial.coeff_C_mul_X_pow]
    simp [h₂, energy]
  · intro σ _ hne
    by_cases h : ∀ i, 0 ≤ jtSigned μ σ i
    · rw [if_pos h]
      have ht := hb.trans_lt (energy_lt μ σ hne h)
      rw [Polynomial.lcoeff_apply, Polynomial.coeff_C_mul_X_pow, if_neg ht.ne]
    · rw [if_neg h, map_zero]
  · exact fun h => (h (mem_univ _)).elim

theorem schur_sep {μ ν : YoungDiagram}
    (h : ∀ t : ℕ → ℂ, diagramSchur μ t = diagramSchur ν t) : μ = ν := by
  have hpoly (a : ℕ → ℂ) (ha : a 0 = 1) : testPoly μ a = testPoly ν a := by
    exact Polynomial.funext fun z => by
      rw [eval_testPoly μ a ha, eval_testPoly ν a ha, h]
  have hcoef (a : ℕ → ℂ) (ha : a 0 = 1) (b : ℕ)
      (hm : b ≤ energy μ) (hn : b ≤ energy ν) :=
    (low_coeff μ a b hm).symm.trans ((congrArg (fun p : Polynomial ℂ => p.coeff b)
      (hpoly a ha)).trans (low_coeff ν a b hn))
  have he : energy μ = energy ν := by
    rcases lt_trichotomy (energy μ) (energy ν) with hlt | heq | hgt
    · have hh := hcoef (fun _ => 1) rfl _ le_rfl hlt.le
      simp [hlt.ne] at hh
    · exact heq
    · have hh := hcoef (fun _ => 1) rfl _ hgt.le le_rfl
      simp [hgt.ne] at hh
  apply YoungDiagram.equivListRowLens.injective
  apply Subtype.ext
  apply List.Perm.eq_of_pairwise' μ.rowLens_sorted.pairwise ν.rowLens_sorted.pairwise
  rw [List.perm_iff_count]
  intro k
  by_cases hk : k = 0
  · subst k
    rw [List.count_eq_zero_of_not_mem (fun h => (lt_irrefl _) (μ.pos_of_mem_rowLens 0 h)),
      List.count_eq_zero_of_not_mem (fun h => (lt_irrefl _) (ν.pos_of_mem_rowLens 0 h))]
  let a (j : ℕ) : ℂ := if j = k then 2 else 1
  have hprod (l : List ℕ) : (l.map a).prod = (2 : ℂ)^(l.count k) := by
    induction l with
    | nil => simp
    | cons j l ih =>
      by_cases hj : j = k
      · subst j
        simp [ih, a, pow_succ, mul_comm]
      · simp [List.count_cons_of_ne hj, a, hj] at ih ⊢
        exact ih
  have ha : a 0 = 1 := by simp [a, Ne.symm hk]
  have hh := hcoef a ha _ le_rfl he.le
  rw [if_pos rfl, if_pos he, hprod, hprod] at hh
  have ht : (2 : ℕ)^μ.rowLens.count k = 2^ν.rowLens.count k := by exact_mod_cast hh
  exact Nat.pow_right_injective (by decide : 2 ≤ 2) ht

end
end MeanderSchur

---- ProfilesCore ----

/-! The completed cycle partitions and the site's power-sum normalization. -/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341

abbrev Class (n : ℕ) := Nat.Partition (Fintype.card (Fin n))
abbrev GroupN (n : ℕ) := Perm (Fin n)

variable {n : ℕ}

def rows (p : Class n) : List ℕ := p.parts.sort (· ≥ ·)

theorem rows_sorted (p : Class n) : (rows p).SortedGE :=
  List.sortedGE_iff_pairwise.mpr (Multiset.pairwise_sort _ _)

theorem rows_pos (p : Class n) : ∀ i ∈ rows p, 0 < i := by
  intro i hi
  exact p.parts_pos (by simpa [rows] using hi)

def diagram (p : Class n) : YoungDiagram := YoungDiagram.ofRowLens _ (rows_sorted p)

theorem diagram_rows (p : Class n) : (diagram p).rowLens = rows p :=
  YoungDiagram.rowLens_ofRowLens_eq_self (rows_pos p)

theorem diagram_size (p : Class n) : (diagram p).card = n := by
  rw [card_eq_sum_rowLens, diagram_rows]
  have h : (↑(rows p) : Multiset ℕ) = p.parts := Multiset.sort_eq _ _
  rw [← Multiset.sum_coe, h, p.parts_sum, Fintype.card_fin]

theorem diagram_inj : Function.Injective (@diagram n) := by
  intro p q h
  have hr := congrArg YoungDiagram.rowLens h
  rw [diagram_rows, diagram_rows] at hr
  apply Nat.Partition.ext
  exact (Multiset.sort_eq p.parts (· ≥ ·)).symm.trans <|
    (congrArg (fun l : List ℕ => (↑l : Multiset ℕ)) hr).trans (Multiset.sort_eq _ _)

def charAt (μ : YoungDiagram) (h : μ.card = n) : GroupN n → ℂ := by
  subst n
  exact jtChar μ

def chi (p : Class n) : GroupN n → ℂ :=
  charAt (diagram p) (diagram_size p)

theorem charAt_frob (μ : YoungDiagram) (h : μ.card = n) (t : ℕ → ℂ) :
    (n.factorial : ℂ)⁻¹ * ∑ g : GroupN n, charAt μ h g * cycleProd t g = diagramSchur μ t := by
  subst n
  exact jtChar_frobenius' μ t

theorem charAt_native (μ : YoungDiagram) (h : μ.card = n) :
    ∃ S : Submodule (MonoidAlgebra ℂ (GroupN n)) (MonoidAlgebra ℂ (GroupN n)),
      IsSimpleModule (MonoidAlgebra ℂ (GroupN n)) S ∧ ∀ g, charAt μ h g = nChar S g := by
  subst n
  exact jtChar_eq_nChar μ

theorem charAt_inv (μ : YoungDiagram) (h : μ.card = n) (g : GroupN n) :
    charAt μ h g⁻¹ = charAt μ h g := by
  subst n
  exact jtChar_inv μ g

theorem charAt_norm (μ : YoungDiagram) (h : μ.card = n) :
    (n.factorial : ℂ)⁻¹ * ∑ g : GroupN n, charAt μ h g * charAt μ h g = 1 := by
  subst n
  exact jtChar_orthonormal μ

theorem chi_class (p : Class n) {g k : GroupN n} (h : g.partition = k.partition) :
    chi p g = chi p k := by
  obtain ⟨S, _, hS⟩ := charAt_native (diagram p) (diagram_size p)
  obtain ⟨l, hl⟩ := isConj_iff.mp (Perm.partition_eq_of_isConj.mpr h)
  rw [← hl, chi, hS, hS, nChar, nChar, Representation.char_conj]

open scoped Classical in
theorem charAt_int (μ : YoungDiagram) (h : μ.card = n) (g : GroupN n) :
    ∃ r : ℤ, charAt μ h g = r := by
  subst n
  refine ⟨∑ σ : Perm (Fin μ.rowLens.length),
    (Perm.sign σ : ℤ) * (if ∀ i, 0 ≤ jtSigned μ σ i then
      (colourChar (jtComp μ σ) g : ℤ) else 0), ?_⟩
  change jtChar μ g = _
  rw [jtChar, Int.cast_sum]
  exact sum_congr rfl fun σ _ => by split_ifs <;> simp

theorem chi_int (p : Class n) (g : GroupN n) : ∃ r : ℤ, chi p g = r :=
  charAt_int (diagram p) (diagram_size p) g

def valHom (x : ℕ → ℚ) : OMA.S_mo_479341.Sym →+* ℂ :=
  (algebraMap ℚ ℂ).comp (MvPolynomial.eval x)

theorem val_C (x : ℕ → ℚ) (a : ℚ) : valHom x (MvPolynomial.C a) = (a : ℂ) := by
  simp [valHom]

theorem val_X (x : ℕ → ℚ) (i : ℕ) : valHom x (MvPolynomial.X i) = (x i : ℂ) := by
  simp [valHom]

theorem class_count (g : GroupN n) (i : ℕ) : g.partition.parts.count i = cycles g i := by
  rw [cycles, Perm.parts_partition, Multiset.count_add]
  by_cases hi : i = 1
  · subst i
    have hc : g.cycleType.count 1 = 0 :=
      Multiset.count_eq_zero.mpr fun h => (lt_irrefl _) (Perm.one_lt_of_mem_cycleType h)
    rw [if_pos rfl, hc, zero_add, Multiset.count_replicate_self]
    have h := Perm.card_fixedPoints g
    rw [Perm.sum_cycleType] at h
    exact h.symm.trans (Fintype.card_subtype (fun i => g i = i))
  · simp [Multiset.count_replicate, hi, Ne.symm hi]

theorem prod_cycle (g : GroupN n) (t : ℕ → ℂ) :
    (∏ i ∈ Icc 1 n, (t i) ^ cycles g i) = cycleProd t g := by
  have hp : g.partition.parts.toFinset ⊆ Icc 1 n := by
    intro i hi
    have hm := Multiset.mem_toFinset.mp hi
    exact mem_Icc.mpr ⟨g.partition.parts_pos hm, by
      simpa using Nat.Partition.le_of_mem_parts hm⟩
  simp_rw [← class_count]
  rw [← prod_subset hp (fun i _ h => by
    rw [Multiset.count_eq_zero.mpr (mt Multiset.mem_toFinset.mpr h), pow_zero]),
      ← Finset.prod_multiset_map_count, Perm.parts_partition,
      Multiset.map_add, Multiset.prod_add, Multiset.map_replicate,
      Multiset.prod_replicate, Fintype.card_fin, cycleProd, Perm.sum_cycleType]

theorem val_prod (x : ℕ → ℚ) (g : GroupN n) :
    valHom x (∏ i ∈ Icc 1 n, MvPolynomial.X i ^ cycles g i) =
      cycleProd (fun i => (x i : ℂ)) g := by
  rw [map_prod]
  simp_rw [map_pow, val_X]
  exact prod_cycle _ _

theorem val_complete (x : ℕ → ℚ) (r : ℕ) :
    valHom x (complete r) = newtonH (fun i => (x i : ℂ)) r := by
  rw [complete, map_mul, val_C, map_sum]
  simp_rw [val_prod]
  rw [cycleSum_eq, Rat.cast_inv, Rat.cast_natCast, inv_mul_cancel_left₀]
  exact_mod_cast Nat.factorial_ne_zero r

theorem val_schur (x : ℕ → ℚ) (μ : YoungDiagram) :
    valHom x (schur μ.rowLens) = diagramSchur μ (fun i => (x i : ℂ)) := by
  change valHom x (Matrix.det (Matrix.of fun i j : Fin μ.rowLens.length =>
    if i.val ≤ μ.rowLens.get i + j.val then
      complete (μ.rowLens.get i + j.val - i.val) else 0)) = _
  rw [RingHom.map_det, diagramSchur, schurDet]
  congr 1
  ext i j : 2
  change valHom x (if i.val ≤ μ.rowLens.get i + j.val then
    complete (μ.rowLens.get i + j.val - i.val) else 0) = _
  simp only [Matrix.of_apply, newtonHZ]
  by_cases h : i.val ≤ μ.rowLens.get i + j.val
  · rw [if_pos h, if_pos (by omega), val_complete]
    congr 1
    omega
  · rw [if_neg h, if_neg (by omega), map_zero]

end
end MeanderSchur

---- Gram ----

/-! A rational square formula from the central projector. -/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS

variable {n : ℕ}

def charQ (p : Class n) (g : GroupN n) : ℚ := ((chi_int p g).choose : ℚ)

theorem charQ_cast (p : Class n) (g : GroupN n) : (charQ p g : ℂ) = chi p g := by
  rw [charQ, Rat.cast_intCast, ← (chi_int p g).choose_spec]

theorem gram_kernel (p : Class n) :
    ∃ c : ℚ, 0 < c ∧ ∀ u v : GroupN n,
      charQ p (u * v⁻¹) = c * ∑ k : GroupN n, charQ p (u * k⁻¹) * charQ p (v * k⁻¹) := by
  classical
  obtain ⟨S, hS, hχ⟩ := charAt_native (diagram p) (diagram_size p)
  have := IsSimpleModule.nontrivial (MonoidAlgebra ℂ (GroupN n)) S
  have : Nontrivial (subCarrier S) := inferInstanceAs (Nontrivial S)
  have hd : 0 < nDim S := Module.finrank_pos
  let c : ℚ := (nDim S : ℚ) / (Fintype.card (GroupN n) : ℚ)
  have hc : 0 < c := by unfold c; positivity
  have hc' : (c : ℂ) ≠ 0 := by exact_mod_cast hc.ne'
  have he (k : GroupN n) : (nProjector S).coeff k = (c : ℂ) * chi p k := by
    rw [nProjector, classElem_coeff, nCoeff, ← hχ, charAt_inv]
    simp [c, chi]
  refine ⟨c, hc, fun u v => ?_⟩
  have hi := congrArg (fun z : MonoidAlgebra ℂ (GroupN n) => z.coeff (u * v⁻¹))
    (nProjector_idem S hS).symm
  rw [he, MonoidAlgebra.coeff_mul_apply_right, Finsupp.sum_fintype _ _ (by simp)] at hi
  rw [← Equiv.sum_comp (Equiv.mulRight (v⁻¹))] at hi
  have hk (k : GroupN n) :
      (nProjector S).coeff (u * v⁻¹ * ((Equiv.mulRight v⁻¹) k)⁻¹) *
        (nProjector S).coeff ((Equiv.mulRight v⁻¹) k) =
        (c : ℂ) * (c * (chi p (u*k⁻¹) * chi p (v*k⁻¹))) := by
    change (nProjector S).coeff (u * v⁻¹ * (k * v⁻¹)⁻¹) *
        (nProjector S).coeff (k * v⁻¹) = _
    rw [he, he, show u * v⁻¹ * (k * v⁻¹)⁻¹ = u * k⁻¹ by group,
      show k * v⁻¹ = (v * k⁻¹)⁻¹ by group,
      show chi p (v * k⁻¹)⁻¹ = chi p (v*k⁻¹) from charAt_inv _ (diagram_size p) _]
    ring
  rw [sum_congr rfl fun k _ => hk k, ← mul_sum, ← mul_sum] at hi
  apply Rat.cast_injective (α := ℂ)
  push_cast
  simp_rw [charQ_cast]
  exact mul_left_cancel₀ hc' hi

def squareCoeff {I : Type} [Fintype I] (p : Class n)
    (f : I → GroupN n) (a : I → ℚ) :=
  ∑ i, ∑ j, a i * a j * charQ p (f i * (f j)⁻¹)

theorem sum_rotate {α β γ M : Type} [Fintype α] [Fintype β] [Fintype γ] [AddCommMonoid M]
    (F : α → β → γ → M) :
    (∑ i, ∑ j, ∑ k, F i j k) = ∑ k, ∑ i, ∑ j, F i j k := by
  rw [sum_congr rfl fun i _ => Finset.sum_comm (f := F i)]
  exact Finset.sum_comm

theorem square_nonneg {I : Type} [Fintype I] (p : Class n)
    (f : I → GroupN n) (a : I → ℚ) : 0 ≤ squareCoeff p f a := by
  obtain ⟨c, hc, h⟩ := gram_kernel p
  let w (k : GroupN n) (i : I) := a i * charQ p (f i * k⁻¹)
  have he : squareCoeff p f a = c * ∑ k, (∑ i, w k i)^2 := by
    have h' (i j : I) :
        a i * a j * charQ p (f i * (f j)⁻¹) = ∑ k, c * (w k i * w k j) := by
      rw [h (f i) (f j), mul_sum, mul_sum]
      exact sum_congr rfl fun _ _ => by unfold w; ring
    unfold squareCoeff
    simp_rw [h']
    rw [sum_rotate, mul_sum]
    refine sum_congr rfl fun k _ => ?_
    rw [pow_two, sum_mul]
    simp_rw [mul_sum]
  rw [he]
  exact mul_nonneg hc.le (sum_nonneg fun _ _ => sq_nonneg _)

end
end MeanderSchur

---- Frob ----

/-! Orthonormality and inversion of the Frobenius formula. -/

namespace MeanderSchur

noncomputable section
open Finset Equiv RS

variable {n : ℕ}

theorem chi_injective {p q : Class n} (h : ∀ g, chi p g = chi q g) : p = q := by
  apply diagram_inj
  apply schur_sep
  intro t
  rw [← charAt_frob _ (diagram_size p), ← charAt_frob _ (diagram_size q)]
  congr 1
  exact sum_congr rfl fun g _ => congrArg (· * cycleProd t g) (h g)

theorem chi_orth (p q : Class n) : (n.factorial : ℂ)⁻¹ *
    (∑ g : GroupN n, chi p g * chi q g) = if p = q then 1 else 0 := by
  classical
  by_cases he : p = q
  · subst q
    rw [if_pos rfl]
    exact charAt_norm _ (diagram_size p)
  rw [if_neg he]
  obtain ⟨S, hS, hχ⟩ := charAt_native (diagram p) (diagram_size p)
  obtain ⟨T, hT, hψ⟩ := charAt_native (diagram q) (diagram_size q)
  have := rhoS_isIrreducible S hS
  have := rhoS_isIrreducible T hT
  have hcard : (Nat.card (GroupN n) : ℂ) ≠ 0 := by
    rw [Nat.card_eq_fintype_card]
    exact_mod_cast Fintype.card_ne_zero
  have : Invertible (Nat.card (GroupN n) : ℂ) := invertibleOfNonzero hcard
  have hn : ¬Nonempty ((rhoS T).Equiv (rhoS S)) := by
    rintro ⟨e⟩
    exact he (chi_injective fun g => (hχ g).trans ((nChar_of_equiv e g).symm.trans (hψ g).symm))
  have ho := Representation.char_orthonormal (rhoS S) (rhoS T)
  rw [if_neg hn, Nat.card_eq_fintype_card,
    show Fintype.card (GroupN n) = n.factorial by rw [Fintype.card_perm, Fintype.card_fin]] at ho
  refine Eq.trans ?_ ho
  congr 1
  refine sum_congr rfl fun g _ => ?_
  change charAt _ (diagram_size p) g * charAt _ (diagram_size q) g = _
  rw [← charAt_inv _ (diagram_size q) g, hχ, hψ]
  rfl

/-- Class functions are spanned by any orthonormal system with one
member per possible class label. Surjectivity of the labelling function
is not needed as a hypothesis. -/
theorem expand_label {G I : Type} [Fintype G] [Fintype I] [DecidableEq I]
    (p : G → I) (a : I → G → ℂ) (c : ℂ)
    (hc : ∀ i g k, p g = p k → a i g = a i k)
    (ho : ∀ i j, c * (∑ g, a i g * a j g) = if i = j then 1 else 0)
    (v : I → ℂ) (g : G) : v (p g) = ∑ i, a i g * (c * ∑ k, a i k * v (p k)) := by
  classical
  let D : Matrix G I ℂ := Matrix.of fun g i => if p g = i then 1 else 0
  let A : Matrix G I ℂ := Matrix.of fun g i => a i g
  let L : Matrix I G ℂ := Matrix.of fun i g => c * a i g
  let B : Matrix I I ℂ := Matrix.of fun i j =>
    if h : ∃ k, p k = i then a j h.choose else 0
  have h₁ : D * B = A := by
    ext k j
    rw [Matrix.mul_apply]
    simp only [D, Matrix.of_apply, ite_mul, one_mul, zero_mul, Fintype.sum_ite_eq]
    have hk : ∃ l, p l = p k := ⟨k, rfl⟩
    exact (dif_pos hk).trans (hc j _ _ hk.choose_spec)
  have h₂ : L * A = 1 := by
    ext i j
    simp only [L, A, Matrix.mul_apply, Matrix.one_apply, Matrix.of_apply,
      mul_assoc, ← mul_sum, ho]
  have h₃ : B * (L * D) = 1 := by
    apply mul_eq_one_comm.mp
    rw [Matrix.mul_assoc, h₁, h₂]
  have h₄ : A * (L * D) = D := by
    rw [← h₁, Matrix.mul_assoc, h₃, Matrix.mul_one]
  have hv : D.mulVec v = (fun k => v (p k)) := by
    ext k
    simp [Matrix.mulVec, dotProduct, D]
  have he := congrArg (fun M : Matrix G I ℂ => M.mulVec v) h₄
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hv] at he
  have h := (congrFun he g).symm
  simpa only [Matrix.mulVec, dotProduct, Matrix.of_apply, L, A, mul_assoc, ← mul_sum] using h

theorem cycle_expansion (t : ℕ → ℂ) (g : GroupN n) :
    cycleProd t g = ∑ p : Class n, chi p g * diagramSchur (diagram p) t := by
  let v (p : Class n) := (p.parts.map t).prod
  have hv (k : GroupN n) : v k.partition = cycleProd t k := by
    dsimp [v]
    rw [Perm.parts_partition, Multiset.map_add, Multiset.prod_add, Multiset.map_replicate,
      Multiset.prod_replicate, Fintype.card_fin, cycleProd, Perm.sum_cycleType]
  have hh := expand_label (fun k : GroupN n => k.partition) chi (n.factorial : ℂ)⁻¹
    (fun p _ _ h => chi_class p h) chi_orth v g
  simp_rw [hv] at hh
  refine hh.trans (sum_congr rfl fun p _ => ?_)
  exact congrArg (chi p g * ·) (charAt_frob _ (diagram_size p) t)

end
end MeanderSchur

---- Positive ----

/-!
# The entry-sum clause and its weighted form
-/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341
open MvPolynomial (C X)

variable {n : ℕ}

def cycleSym (g : GroupN n) : OMA.S_mo_479341.Sym :=
  ∏ i ∈ Icc 1 n, X i ^ cycles g i

theorem cycleSym_eq (g : GroupN n) : cycleSym g =
    ∑ p : Class n, C (charQ p g) * schur (rows p) := by
  apply MvPolynomial.funext
  intro x
  apply Rat.cast_injective (α := ℂ)
  change valHom x (cycleSym g) = valHom x _
  rw [cycleSym, val_prod, cycle_expansion, map_sum]
  refine sum_congr rfl fun p _ => ?_
  rw [map_mul, val_C, charQ_cast, ← diagram_rows, val_schur]

theorem positive_sum (a : Class n → ℚ) (ha : ∀ p, 0 ≤ a p) :
    SchurPositive (∑ p : Class n, C (a p) * schur (rows p)) := by
  refine ⟨univ.toList.map (fun p : Class n => (a p, rows p)), ?_, ?_⟩
  · intro term ht
    obtain ⟨p, _, rfl⟩ := List.mem_map.mp ht
    exact ⟨ha p, (rows_sorted p).pairwise, rows_pos p⟩
  · rw [List.map_map, Finset.sum_map_toList]
    rfl

theorem square_expansion {I : Type} [Fintype I] (f : I → GroupN n) (a : I → ℚ) :
    (∑ i, ∑ j, C (a i * a j) * cycleSym (f i * (f j)⁻¹)) =
      ∑ p : Class n, C (squareCoeff p f a) * schur (rows p) := by
  simp_rw [cycleSym_eq, squareCoeff, map_sum, Finset.sum_mul, Finset.mul_sum]
  rw [sum_rotate]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ =>
    sum_congr rfl fun _ _ => by simp only [map_mul, mul_assoc]

theorem square_positive {I : Type} [Fintype I] (f : I → GroupN n) (a : I → ℚ) :
    SchurPositive (∑ i, ∑ j, C (a i * a j) * cycleSym (f i * (f j)⁻¹)) := by
  rw [square_expansion]
  exact positive_sum _ (fun p => square_nonneg p f a)

theorem weighted (n : ℕ) (a : Matching n → ℚ) :
    SchurPositive (∑ u, ∑ v, C (a u * a v) * meander n u v) := by
  obtain ⟨f, hf⟩ := arch_decomposition n
  simp_rw [hf]
  exact square_positive f a

/-- Exactly the second clause of OMA.S_mo_479341.main in every order. -/
theorem entry_sum (n : ℕ) :
    SchurPositive (∑ u : Matching n, ∑ v : Matching n, meander n u v) := by
  simpa only [one_mul, map_one] using weighted n (fun _ => 1)

end
end MeanderSchur

---- Blocks ----

/-! Block permutations multiply completed cycle monomials. -/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341
open MvPolynomial (C X)

variable {n : ℕ} {I : Type} [Fintype I]

def blocks (I : Type) [Fintype I] (n : ℕ) :
    (I → GroupN n) →* GroupN (Fintype.card (Σ _ : I, Fin n)) :=
  (Fintype.equivFin (Σ _ : I, Fin n)).permCongrHom.toMonoidHom.comp
    (Perm.sigmaCongrRightHom (fun _ : I => Fin n))

theorem cycleSym_parts (g : GroupN n) : cycleSym g =
    (g.partition.parts.map (X : ℕ → OMA.S_mo_479341.Sym)).prod := by
  have hp : g.partition.parts.toFinset ⊆ Icc 1 n := by
    intro i hi
    have hm := Multiset.mem_toFinset.mp hi
    exact mem_Icc.mpr ⟨g.partition.parts_pos hm, by
      simpa using Nat.Partition.le_of_mem_parts hm⟩
  rw [cycleSym, Finset.prod_multiset_map_count]
  simp_rw [class_count]
  symm
  refine prod_subset hp (fun i _ h => ?_)
  rw [← class_count, Multiset.count_eq_zero.mpr (mt Multiset.mem_toFinset.mpr h), pow_zero]

def copies : ℕ →+ Multiset ℕ where
  toFun k := Multiset.replicate k 1
  map_zero' := rfl
  map_add' _ _ := Multiset.replicate_add _ _ _

theorem block_parts (f : I → GroupN n) :
    (blocks I n f).partition.parts = ∑ i, (f i).partition.parts := by
  classical
  have ht : (blocks I n f).cycleType = ∑ i, (f i).cycleType := by
    change ((Fintype.equivFin (Σ _ : I, Fin n)).permCongr
      (Perm.sigmaCongrRight (β := fun _ : I => Fin n) f)).cycleType = _
    rw [cycleType_permCongr, cycleType_sigmaCongrRight]
  have hl (i : I) : (f i).cycleType.sum ≤ Fintype.card (Fin n) :=
    Perm.sum_cycleType_le _
  have aux {m : ℕ} (g : GroupN m) :
      g.partition.parts = g.cycleType + copies (Fintype.card (Fin m) - g.cycleType.sum) := by
    rw [Perm.parts_partition, Perm.sum_cycleType]
    rfl
  simp_rw [aux]
  rw [ht, sum_add_distrib, ← map_sum, Finset.sum_tsub_distrib _ (fun i _ => hl i),
    show (∑ i, (f i).cycleType).sum = ∑ i, (f i).cycleType.sum from
      map_sum Multiset.sumAddMonoidHom _ _, Fintype.card_fin,
    Fintype.card_sigma]

theorem cycleSym_blocks (f : I → GroupN n) :
    cycleSym (blocks I n f) = ∏ i, cycleSym (f i) := by
  classical
  simp_rw [cycleSym_parts, block_parts]
  generalize (univ : Finset I) = s
  induction s using Finset.induction_on with
  | empty => simp
  | insert x s hx ih =>
    rw [sum_insert hx, prod_insert hx, Multiset.map_add, Multiset.prod_add, ih]

theorem cycleSym_blocks_pair (f g : I → GroupN n) :
    cycleSym (blocks I n f * (blocks I n g)⁻¹) = ∏ i, cycleSym (f i * (g i)⁻¹) := by
  rw [← map_inv, ← map_mul, cycleSym_blocks]
  rfl

end
end MeanderSchur

---- Determinant ----

/-! Schur positivity for determinants after rational congruences. -/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341
open MvPolynomial (C X)

abbrev PowRing := OMA.S_mo_479341.Sym

variable {n : ℕ} {I J : Type} [Fintype I] [DecidableEq I] [Fintype J]

def signedQ (π : Perm I) : ℚ := ((Perm.sign π : ℤ) : ℚ)

theorem signedC (π : Perm I) :
    (C (signedQ π) : PowRing) = ((Perm.sign π : ℤ) : PowRing) := by
  rw [signedQ, map_intCast]

theorem signedC_sq (π : Perm I) :
    (C (signedQ π) : PowRing) * C (signedQ π) = 1 := by
  rw [signedC, ← Int.cast_mul, ← Units.val_mul, Int.units_mul_self, Units.val_one, Int.cast_one]

theorem alternate (M : Matrix I I PowRing) (τ : Perm I) :
    (∑ σ : Perm I, C (signedQ σ * signedQ τ) * ∏ i, M (σ i) (τ i)) = M.det := by
  have he : (M.submatrix id τ).det =
      ∑ σ : Perm I, C (signedQ σ) * ∏ i, M (σ i) (τ i) := by
    simp only [Matrix.det_apply', Matrix.submatrix_apply, id_eq, signedC]
  calc
    _ = C (signedQ τ) * (M.submatrix id τ).det := by
      rw [he, mul_sum]
      exact sum_congr rfl fun σ _ => by rw [map_mul]; ring
    _ = _ := by
      rw [Matrix.det_permute', ← signedC, ← mul_assoc, signedC_sq, one_mul]

theorem cancel_positive {p : PowRing} (r : ℚ) (hr : 0 < r)
    (h : SchurPositive (C r * p)) : SchurPositive p := by
  obtain ⟨l, hl, he⟩ := h
  refine ⟨l.map (fun t => (r⁻¹ * t.1, t.2)), ?_, ?_⟩
  · intro t ht
    obtain ⟨u, hu, rfl⟩ := List.mem_map.mp ht
    exact ⟨mul_nonneg (inv_nonneg.mpr hr.le) (hl u hu).1, (hl u hu).2⟩
  · calc
      p = C r⁻¹ * (C r * p) := by
        rw [← mul_assoc, ← map_mul, inv_mul_cancel₀ hr.ne', map_one, one_mul]
      _ = _ := by
        rw [he, List.map_map, ← List.sum_map_mul_left]
        simp only [Function.comp_def, map_mul, mul_assoc]

def compress (a : I → J → ℚ) (H : Matrix J J PowRing) : Matrix I I PowRing :=
  Matrix.of fun i j => ∑ u, ∑ v, C (a i u * a j v) * H u v

def signedRow (a : I → J → ℚ) (z : Perm I × (I → J)) : ℚ :=
  signedQ z.1 * ∏ i, a (z.1 i) (z.2 i)

def signedBlock (f : J → GroupN n) (z : Perm I × (I → J)) :=
  blocks I n (fun i => f (z.2 i))

theorem compress_det {H : Matrix J J PowRing} (f : J → GroupN n)
    (hf : ∀ u v, H u v = cycleSym (f u * (f v)⁻¹)) (a : I → J → ℚ) :
    SchurPositive (compress a H).det := by
  classical
  have hh (σ τ : Perm I) :
      (∑ u : I → J, ∑ v : I → J,
        C (signedRow a (σ,u) * signedRow a (τ,v)) *
          cycleSym (signedBlock f (σ,u) * (signedBlock f (τ,v))⁻¹)) =
      C (signedQ σ * signedQ τ) * ∏ i, compress a H (σ i) (τ i) := by
    unfold compress
    simp only [Matrix.of_apply]
    rw [Fintype.prod_sum, mul_sum]
    refine sum_congr rfl fun u _ => ?_
    rw [Fintype.prod_sum, mul_sum]
    refine sum_congr rfl fun v _ => ?_
    simp only [signedBlock, signedRow, cycleSym_blocks_pair, prod_mul_distrib, hf,
      ← map_prod, map_mul]
    ring
  have ha := square_positive (signedBlock (I := I) f) (signedRow a)
  have he : (∑ z, ∑ y,
      C (signedRow a z * signedRow a y) *
        cycleSym (signedBlock f z * (signedBlock f y)⁻¹)) =
      C (Fintype.card (Perm I) : ℚ) * (compress a H).det := by
    simp_rw [Fintype.sum_prod_type]
    rw [sum_congr rfl fun σ _ => Finset.sum_comm]
    rw [Finset.sum_comm]
    simp_rw [hh, alternate]
    rw [sum_const, card_univ, nsmul_eq_mul, map_natCast]
  rw [he] at ha
  exact cancel_positive _ (by positivity) ha

theorem meander_compression (n : ℕ) (a : I → Matching n → ℚ) :
    SchurPositive (compress a (meander n)).det := by
  obtain ⟨f, hf⟩ := arch_decomposition n
  exact compress_det f hf a

theorem meander_principal (n : ℕ) (u : I → Matching n) :
    SchurPositive ((meander n).submatrix u u).det := by
  classical
  let a (i : I) (v : Matching n) : ℚ := if u i = v then 1 else 0
  have he : (meander n).submatrix u u = compress a (meander n) := by
    ext i j : 2
    simp [compress, a, ite_mul, apply_ite, Matrix.submatrix_apply]
  rw [he]
  exact meander_compression n a

theorem meander_determinant (n : ℕ) : SchurPositive (meander n).det := by
  simpa only [Matrix.submatrix_id_id] using meander_principal n (id : Matching n → Matching n)

end
end MeanderSchur
