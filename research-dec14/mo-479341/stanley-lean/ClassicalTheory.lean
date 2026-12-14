import Mathlib

/- The following RS modules are adapted from Will Whistler, Regts-Sevenster
https://github.com/WillWhistler/Regts-Sevenster/tree/bb0a60543d48afac3f36938104b5c85c7c0396c7
Apache-2.0, see LICENSE. Combined, with imports replaced and Lean 4.33.1 port edits. -/

-- From RS.Classical.SymFun.PowerSums
/-!
# Power sums and the determinant Schur specialization

Given a sequence `t : ℕ → ℂ` of prospective power sums, this module
defines the complete homogeneous sequence `newtonH t` by the Newton
recursion `(n+1) · h (n+1) = ∑_{i ≤ n} t (i+1) · h (n−i)`, its
integer-indexed extension `newtonHZ` (zero in negative degrees), and
the Schur specialization

    `schurDet t rows = det (newtonHZ t (rows i + j − i))`,

the Jacobi–Trudi determinant read as a *definition*.  All Schur
values in this development are these determinants; the link to the
symmetric-group characters is the `frobenius` field of
`SchurPackage` in `Interfaces/SchurPackage.lean`.
-/

namespace RS

/-- The complete homogeneous sequence attached to a sequence of
power sums, via the Newton recursion
`(n+1) · h (n+1) = ∑_{i ≤ n} t (i+1) · h (n−i)`; `h 0 = 1`. -/
noncomputable def newtonH (t : ℕ → ℂ) : ℕ → ℂ
  | 0 => 1
  | n + 1 =>
      ((n : ℂ) + 1)⁻¹ *
        ∑ i ∈ Finset.range (n + 1), t (i + 1) * newtonH t (n - i)
  decreasing_by exact Nat.lt_succ_of_le (Nat.sub_le n i)

/-- Integer-indexed extension of `newtonH`, vanishing in negative
degrees — the form entering the Jacobi–Trudi determinant. -/
noncomputable def newtonHZ (t : ℕ → ℂ) (n : ℤ) : ℂ :=
  if 0 ≤ n then newtonH t n.toNat else 0

/-- The Schur specialization of a row-length list `rows`, defined as
the Jacobi–Trudi determinant `det (h_{rows i − i + j})_{i,j}`. -/
noncomputable def schurDet (t : ℕ → ℂ) (rows : List ℕ) : ℂ :=
  Matrix.det <| Matrix.of fun i j : Fin rows.length =>
    newtonHZ t ((rows.get i : ℤ) + (j : ℤ) - (i : ℤ))

/-- The Schur specialization of a Young diagram: `schurDet` on its
row-length list. -/
noncomputable def diagramSchur (μ : YoungDiagram) (t : ℕ → ℂ) : ℂ :=
  schurDet t μ.rowLens

/-- The complete homogeneous sequence starts at `1`. -/
@[simp]
theorem newtonH_zero (t : ℕ → ℂ) : newtonH t 0 = 1 := by
  simp [newtonH]

/-- Its integer extension agrees in non-negative degrees. -/
@[simp]
theorem newtonHZ_natCast (t : ℕ → ℂ) (n : ℕ) :
    newtonHZ t (n : ℤ) = newtonH t n := by
  simp [newtonHZ]

/-- And vanishes in negative ones. -/
@[simp]
theorem newtonHZ_neg (t : ℕ → ℂ) (n : ℤ) (hn : n < 0) :
    newtonHZ t n = 0 := by
  simp [newtonHZ, not_le.mpr hn]

end RS

-- From RS.Classical.SchurTheory.HVal
/-!
# Evaluated symmetric values and the power–complete Newton identity

The specialization layer works with complex
values rather than a formal symmetric-function ring: for a finite
family `x : Fin N → ℂ` we define the power sums `pVal x c` and the
complete homogeneous values `hVal x k` (a sum over size-`k`
multisets), and prove the Newton identity

    `(k+1) · h_{k+1} = ∑_{i ≤ k} p_{i+1} · h_{k−i}`

by double counting: adding `i+1` copies of a marked variable to a
size-`(k−i)` multiset produces each size-`(k+1)` multiset once per
unit of multiplicity.  Consequently `hVal x` satisfies the defining
recursion of `newtonH (pVal x)`.
-/

namespace RS

open Finset

variable {N : ℕ}

/-- The power sum of exponent `c` of a finite family. -/
noncomputable def pVal (x : Fin N → ℂ) (c : ℕ) : ℂ :=
  ∑ j : Fin N, x j ^ c

/-- The complete homogeneous value of degree `k` of a finite
family: the sum of the products of all size-`k` multisets. -/
noncomputable def hVal (x : Fin N → ℂ) (k : ℕ) : ℂ :=
  ∑ s : Sym (Fin N) k, (s.1.map x).prod

/-- The degree-zero complete homogeneous value is `1`. -/
@[simp] theorem hVal_zero (x : Fin N → ℂ) : hVal x 0 = 1 := by
  rw [hVal]
  rw [show (Finset.univ : Finset (Sym (Fin N) 0)) = {Sym.nil} from
    Finset.eq_singleton_iff_unique_mem.mpr
      ⟨Finset.mem_univ _, fun s _ => Sym.eq_nil_of_card_zero s⟩]
  simp

/-- The per-variable splitting identity: marking `i+1` copies of
`j` inside a size-`(k+1)` multiset, every multiset arises once per
unit of the multiplicity of `j`. -/
theorem sum_split_eq_count (x : Fin N → ℂ) (k : ℕ) (j : Fin N) :
    (∑ i ∈ range (k + 1), ∑ s : Sym (Fin N) (k - i),
        x j ^ (i + 1) * (s.1.map x).prod) =
      ∑ S : Sym (Fin N) (k + 1),
        (S.1.count j : ℂ) * (S.1.map x).prod := by
  classical
  rw [← Finset.sum_sigma (range (k + 1))
    (fun i => (Finset.univ : Finset (Sym (Fin N) (k - i))))
    (fun p => x j ^ (p.1 + 1) * (p.2.1.map x).prod)]
  rw [show (∑ S : Sym (Fin N) (k + 1),
      (S.1.count j : ℂ) * (S.1.map x).prod) =
    ∑ q ∈ (Finset.univ : Finset (Sym (Fin N) (k + 1))).sigma
        (fun S => range (S.1.count j)),
      ((q.1 : Sym (Fin N) (k + 1)).1.map x).prod from by
    rw [Finset.sum_sigma
      (Finset.univ : Finset (Sym (Fin N) (k + 1)))
      (fun S => range (S.1.count j))
      (fun q => ((q.1 : Sym (Fin N) (k + 1)).1.map x).prod)]
    refine Finset.sum_congr rfl fun S _ => ?_
    show (S.1.count j : ℂ) * (S.1.map x).prod =
      ∑ _s ∈ range (S.1.count j), (S.1.map x).prod
    rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]]
  refine Finset.sum_bij'
    (fun p hp => ⟨⟨p.2.1 + Multiset.replicate (p.1 + 1) j, by
      have hik : p.1 < k + 1 :=
        Finset.mem_range.mp (Finset.mem_sigma.mp hp).1
      rw [Multiset.card_add, p.2.2, Multiset.card_replicate]
      omega⟩, p.1⟩)
    (fun q hq => ⟨q.2, ⟨q.1.1 - Multiset.replicate (q.2 + 1) j, by
      have hd : q.2 < q.1.1.count j :=
        Finset.mem_range.mp (Finset.mem_sigma.mp hq).2
      have hle : Multiset.replicate (q.2 + 1) j ≤ q.1.1 :=
        Multiset.le_count_iff_replicate_le.mp hd
      rw [Multiset.card_sub hle, q.1.2, Multiset.card_replicate]
      omega⟩⟩)
    ?_ ?_ ?_ ?_ ?_
  · -- forward membership
    intro p hp
    refine Finset.mem_sigma.mpr ⟨Finset.mem_univ _, ?_⟩
    refine Finset.mem_range.mpr ?_
    show p.1 < Multiset.count j (p.2.1 + Multiset.replicate (p.1 + 1) j)
    rw [Multiset.count_add, Multiset.count_replicate, if_pos rfl]
    omega
  · -- backward membership
    intro q hq
    refine Finset.mem_sigma.mpr ⟨?_, Finset.mem_univ _⟩
    refine Finset.mem_range.mpr ?_
    have hd : q.2 < q.1.1.count j :=
      Finset.mem_range.mp (Finset.mem_sigma.mp hq).2
    have hcc := Multiset.count_le_card j q.1.1
    rw [q.1.2] at hcc
    show q.2 < k + 1
    omega
  · -- left inverse
    intro p hp
    refine Sigma.ext rfl (heq_of_eq ?_)
    refine Subtype.ext ?_
    show (p.2.1 + Multiset.replicate (p.1 + 1) j) -
      Multiset.replicate (p.1 + 1) j = p.2.1
    exact Multiset.add_sub_cancel_right
  · -- right inverse
    intro q hq
    refine Sigma.ext ?_ (heq_of_eq rfl)
    refine Subtype.ext ?_
    have hd : q.2 < q.1.1.count j :=
      Finset.mem_range.mp (Finset.mem_sigma.mp hq).2
    have hle : Multiset.replicate (q.2 + 1) j ≤ q.1.1 :=
      Multiset.le_count_iff_replicate_le.mp hd
    show (q.1.1 - Multiset.replicate (q.2 + 1) j) +
      Multiset.replicate (q.2 + 1) j = q.1.1
    exact Multiset.sub_add_cancel hle
  · -- weights
    intro p hp
    show x j ^ (p.1 + 1) * (p.2.1.map x).prod =
      ((p.2.1 + Multiset.replicate (p.1 + 1) j).map x).prod
    rw [Multiset.map_add, Multiset.prod_add, Multiset.map_replicate,
      Multiset.prod_replicate, mul_comm]

/-- **The power–complete Newton identity**, at the level of
values. -/
theorem hVal_newton (x : Fin N → ℂ) (k : ℕ) :
    ((k : ℂ) + 1) * hVal x (k + 1) =
      ∑ i ∈ range (k + 1), pVal x (i + 1) * hVal x (k - i) := by
  classical
  rw [Finset.sum_congr rfl (fun i (_ : i ∈ range (k + 1)) =>
    show pVal x (i + 1) * hVal x (k - i) =
      ∑ j : Fin N, x j ^ (i + 1) * hVal x (k - i) from by
        rw [pVal, Finset.sum_mul])]
  rw [Finset.sum_comm]
  rw [show (∑ j : Fin N, ∑ i ∈ range (k + 1),
      x j ^ (i + 1) * hVal x (k - i)) =
    ∑ j : Fin N, ∑ S : Sym (Fin N) (k + 1),
      (S.1.count j : ℂ) * (S.1.map x).prod from
    Finset.sum_congr rfl fun j _ => by
      rw [← sum_split_eq_count x k j]
      exact Finset.sum_congr rfl fun i _ => by
        rw [hVal, Finset.mul_sum]]
  rw [Finset.sum_comm]
  rw [hVal, Finset.mul_sum]
  refine Finset.sum_congr rfl fun S _ => ?_
  rw [← Finset.sum_mul]
  congr 1
  rw [← Nat.cast_sum]
  rw [show (∑ j : Fin N, S.1.count j) = Multiset.card S.1 from ?_]
  · rw [S.2, Nat.cast_add, Nat.cast_one]
  · rw [← Multiset.toFinset_sum_count_eq S.1]
    exact (Finset.sum_subset (Finset.subset_univ _)
      (fun a _ ha => Multiset.count_eq_zero.mpr
        (fun hmem => ha (Multiset.mem_toFinset.mpr hmem)))).symm

/-- `hVal` satisfies the `newtonH` recursion: the complete
homogeneous values are the Newton lifts of the power sums. -/
theorem newtonH_pVal (x : Fin N → ℂ) : ∀ k, newtonH (pVal x) k = hVal x k
  | 0 => by rw [newtonH, hVal_zero]
  | k + 1 => by
    rw [newtonH]
    have hrec : ∀ i ∈ range (k + 1),
        pVal x (i + 1) * newtonH (pVal x) (k - i) =
        pVal x (i + 1) * hVal x (k - i) := fun i _ => by
      rw [newtonH_pVal x (k - i)]
    rw [Finset.sum_congr rfl hrec, ← hVal_newton]
    rw [← mul_assoc, inv_mul_cancel₀
      (Nat.cast_add_one_ne_zero k : ((k : ℂ) + 1) ≠ 0), one_mul]
  decreasing_by exact Nat.lt_succ_of_le (Nat.sub_le k i)

end RS

-- From RS.Classical.SchurTheory.PowerSurj
/-!
# Surjectivity of the power-sum specialization

Every finite sequence of prospective power sums is realized by an
actual finite family of complex numbers: Newton-invert the
prescribed values to elementary symmetric values, build the monic
polynomial with those (sign-alternating) coefficients, split it
over ℂ, and read the roots.  The roots' elementary values match by
Vieta, and their power sums then agree with the prescription by
the triangular Newton recursion.

This is the globalization device: symmetric-function
identities are proved for genuine variable families and transferred
to arbitrary prospective power sums.
-/

namespace RS

open Finset Polynomial

/-- The elementary values prescribed by a sequence of power sums,
via the Newton recursion. -/
noncomputable def eSeq (t : ℕ → ℂ) : ℕ → ℂ
  | 0 => 1
  | k + 1 =>
    ((k : ℂ) + 1)⁻¹ * (-1) ^ (k + 2) *
      ∑ a ∈ ((antidiagonal (k + 1)).filter
          (fun a => a.1 < k + 1)).attach,
        (-1) ^ a.1.1 * eSeq t a.1.1 * t a.1.2
  decreasing_by
    exact (Finset.mem_filter.mp a.2).2

/-- The defining relation of `eSeq`, unattached and cleared of the
inverse. -/
theorem eSeq_mul (t : ℕ → ℂ) (k : ℕ) :
    ((k : ℂ) + 1) * eSeq t (k + 1) =
      (-1) ^ (k + 2) *
        ∑ a ∈ (antidiagonal (k + 1)).filter
            (fun a => a.1 < k + 1),
          (-1) ^ a.1 * eSeq t a.1 * t a.2 := by
  rw [eSeq]
  rw [← Finset.sum_attach ((antidiagonal (k + 1)).filter
      (fun a => a.1 < k + 1))
    (fun a => (-1 : ℂ) ^ a.1 * eSeq t a.1 * t a.2)]
  rw [← mul_assoc, ← mul_assoc,
    mul_inv_cancel₀ (Nat.cast_add_one_ne_zero k : ((k : ℂ) + 1) ≠ 0),
    one_mul]

/-- The prescription satisfies the solved form of the Newton
recursion. -/
theorem t_eq_of_eSeq (t : ℕ → ℂ) (c : ℕ) (hc : 0 < c) :
    t c = (-1) ^ (c + 1) * c * eSeq t c -
      ∑ a ∈ (antidiagonal c).filter (fun a => a.1 ∈ Set.Ioo 0 c),
        (-1) ^ a.1 * eSeq t a.1 * t a.2 := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_lt hc
  rw [zero_add] at *
  have h := eSeq_mul t k
  -- Split the `a.1 = 0` term off the filtered sum.
  have hsplit : ((antidiagonal (k + 1)).filter
      (fun a => a.1 < k + 1)) =
      insert ((0 : ℕ), k + 1)
        ((antidiagonal (k + 1)).filter
          (fun a => a.1 ∈ Set.Ioo 0 (k + 1))) := by
    ext a
    simp only [Finset.mem_filter, Finset.mem_insert,
      HasAntidiagonal.mem_antidiagonal, Set.mem_Ioo]
    constructor
    · rintro ⟨hsum, hlt⟩
      by_cases h0 : a.1 = 0
      · left
        obtain ⟨a1, a2⟩ := a
        simp only at h0 hsum ⊢
        subst h0
        rw [zero_add] at hsum
        rw [hsum]
      · right
        exact ⟨hsum, Nat.pos_of_ne_zero h0, hlt⟩
    · rintro (rfl | ⟨hsum, h0, hlt⟩)
      · exact ⟨by rw [zero_add], by omega⟩
      · exact ⟨hsum, hlt⟩
  rw [hsplit, Finset.sum_insert (by
    simp only [Finset.mem_filter, Set.mem_Ioo]
    rintro ⟨-, h0, -⟩
    exact absurd rfl (Nat.ne_of_gt h0))] at h
  rw [show ((-1 : ℂ)) ^ (0 : ℕ) * eSeq t 0 * t (k + 1) = t (k + 1) from by
    rw [pow_zero, eSeq, one_mul, one_mul]] at h
  have h2 : (-1 : ℂ) ^ (k + 2) * (((k : ℂ) + 1) * eSeq t (k + 1)) =
      t (k + 1) + ∑ a ∈ (antidiagonal (k + 1)).filter
          (fun a => a.1 ∈ Set.Ioo 0 (k + 1)),
        (-1) ^ a.1 * eSeq t a.1 * t a.2 := by
    rw [h, ← mul_assoc, ← pow_add,
      show k + 2 + (k + 2) = 2 * (k + 2) from by ring,
      pow_mul, neg_one_sq, one_pow, one_mul]
  push_cast
  linear_combination -h2

/-! ### The realizing polynomial and its roots -/

/-- The monic polynomial with the prescribed alternating
elementary coefficients. -/
noncomputable def ePoly (t : ℕ → ℂ) (n : ℕ) : Polynomial ℂ :=
  ∑ k ∈ range (n + 1),
    Polynomial.monomial (n - k) ((-1) ^ k * eSeq t k)

/-- The polynomial's coefficients are the prescribed elementary
values, alternating in sign. -/
theorem ePoly_coeff {t : ℕ → ℂ} {n k : ℕ} (hk : k ≤ n) :
    (ePoly t n).coeff (n - k) = (-1) ^ k * eSeq t k := by
  rw [ePoly, Polynomial.finsetSum_coeff]
  rw [Finset.sum_congr rfl (fun j hj => Polynomial.coeff_monomial)]
  rw [Finset.sum_congr rfl (fun j hj => show
      (if n - j = n - k then ((-1 : ℂ)) ^ j * eSeq t j else 0) =
      (if j = k then ((-1 : ℂ)) ^ j * eSeq t j else 0) from
    if_congr (by
      have := Finset.mem_range.mp hj
      omega) rfl rfl)]
  rw [Finset.sum_ite_eq' (range (n + 1)) k
    (fun j => ((-1 : ℂ)) ^ j * eSeq t j)]
  rw [if_pos (Finset.mem_range.mpr (by omega))]

/-- Its leading coefficient is `1`. -/
theorem ePoly_coeff_self (t : ℕ → ℂ) (n : ℕ) :
    (ePoly t n).coeff n = 1 := by
  have h := ePoly_coeff (t := t) (n := n) (k := 0) (Nat.zero_le n)
  rw [Nat.sub_zero] at h
  rw [h, pow_zero, one_mul, eSeq]

/-- Its degree is the number of prescribed values. -/
theorem ePoly_natDegree (t : ℕ → ℂ) (n : ℕ) :
    (ePoly t n).natDegree = n := by
  refine le_antisymm ?_ ?_
  · refine (Polynomial.natDegree_sum_le _ _).trans ?_
    rw [Finset.fold_max_le]
    refine ⟨Nat.zero_le n, fun j _ => ?_⟩
    exact (Polynomial.natDegree_monomial_le _).trans (Nat.sub_le n j)
  · refine Polynomial.le_natDegree_of_ne_zero ?_
    rw [ePoly_coeff_self]
    exact one_ne_zero

/-- It is monic. -/
theorem ePoly_monic (t : ℕ → ℂ) (n : ℕ) : (ePoly t n).Monic := by
  rw [Polynomial.Monic, Polynomial.leadingCoeff, ePoly_natDegree,
    ePoly_coeff_self]

/-- Hence it has exactly that many roots over ℂ — the family the
prescription is realized by. -/
theorem ePoly_card_roots (t : ℕ → ℂ) (n : ℕ) :
    Multiset.card (ePoly t n).roots = n := by
  have h := Polynomial.splits_iff_card_roots.mp
    (IsAlgClosed.splits (k := ℂ) (ePoly t n))
  rw [ePoly_natDegree] at h
  exact h

/-- Vieta: the roots of the realizing polynomial have the
prescribed elementary values. -/
theorem ePoly_roots_esymm (t : ℕ → ℂ) {n k : ℕ} (hk : k ≤ n) :
    (ePoly t n).roots.esymm k = eSeq t k := by
  have h := Polynomial.coeff_eq_esymm_roots_of_card
    (p := ePoly t n)
    (by rw [ePoly_card_roots, ePoly_natDegree])
    (k := n - k) (by rw [ePoly_natDegree]; omega)
  rw [ePoly_natDegree, show n - (n - k) = k from by omega,
    (ePoly_monic t n).leadingCoeff, one_mul, ePoly_coeff hk] at h
  exact (mul_left_cancel₀
    (pow_ne_zero k (neg_ne_zero.mpr (one_ne_zero (α := ℂ)))) h).symm

/-! ### The surjectivity of the power-sum specialization -/

/-- Evaluation of the power-sum polynomial is `pVal`. -/
theorem aeval_psum {N : ℕ} (x : Fin N → ℂ) (k : ℕ) :
    MvPolynomial.aeval x (MvPolynomial.psum (Fin N) ℂ k) =
      pVal x k := by
  rw [MvPolynomial.psum, map_sum, pVal]
  exact Finset.sum_congr rfl fun j _ => by
    rw [map_pow, MvPolynomial.aeval_X]

/-- **Every prospective power-sum sequence is realized** by a
finite family of complex numbers, up to any given degree. -/
theorem exists_pVal_eq (n : ℕ) (t : ℕ → ℂ) :
    ∃ (N : ℕ) (x : Fin N → ℂ),
      ∀ c, 1 ≤ c → c ≤ n → pVal x c = t c := by
  classical
  refine ⟨(ePoly t n).roots.toList.length,
    fun i => (ePoly t n).roots.toList.get i, ?_⟩
  set x : Fin (ePoly t n).roots.toList.length → ℂ :=
    fun i => (ePoly t n).roots.toList.get i with hx
  have hmul : (Finset.univ.val.map x) = (ePoly t n).roots := by
    rw [hx]
    rw [show (Finset.univ.val : Multiset
        (Fin (ePoly t n).roots.toList.length)) =
      ((List.finRange (ePoly t n).roots.toList.length : List _) :
        Multiset _) from rfl]
    rw [Multiset.map_coe, List.map_get_finRange,
      Multiset.coe_toList]
  have hesymm : ∀ k ≤ n,
      Multiset.esymm (Finset.univ.val.map x) k = eSeq t k := by
    intro k hk
    rw [hmul]
    exact ePoly_roots_esymm t hk
  suffices H : ∀ c, (∀ d, d < c → 1 ≤ d → d ≤ n → pVal x d = t d) →
      1 ≤ c → c ≤ n → pVal x c = t c by
    intro c
    induction c using Nat.strong_induction_on with
    | _ c ih => exact H c (fun d hd => ih d hd)
  intro c ih h1 hn
  have hps := congrArg (MvPolynomial.aeval x)
    (MvPolynomial.psum_eq_mul_esymm_sub_sum
      (Fin (ePoly t n).roots.toList.length) ℂ c (by omega))
  simp only [map_sub, map_mul, map_pow, map_neg, map_one,
    map_natCast, map_sum, aeval_psum,
    MvPolynomial.aeval_esymm_eq_multiset_esymm] at hps
  rw [hps]
  rw [t_eq_of_eSeq t c (by omega)]
  congr 1
  · rw [hesymm c hn]
  · refine Finset.sum_congr rfl fun a ha => ?_
    obtain ⟨hmem, hIoo⟩ := Finset.mem_filter.mp ha
    have hsum := HasAntidiagonal.mem_antidiagonal.mp hmem
    obtain ⟨h0, hlt⟩ := hIoo
    rw [hesymm a.1 (by omega), ih a.2 (by omega) (by omega) (by omega)]

end RS

-- From RS.Classical.SchurTheory.FibreCard
/-!
# Fibres of a colouring

Shared definitions for the cycle sums: the fibre counts of
a function `Fin n → Fin N` and its content multiset.
-/

namespace RS

open Finset

variable {n N : ℕ}

/-- The size of the fibre of a colouring over a colour. -/
noncomputable def fibreCard (f : Fin n → Fin N) (j : Fin N) : ℕ := by
  classical
  exact (Finset.univ.filter (fun i => f i = j)).card

/-- The content of a colouring: the multiset of its values. -/
def content (f : Fin n → Fin N) : Sym (Fin N) n :=
  ⟨Finset.univ.val.map f, by
    rw [Multiset.card_map]
    simp⟩

/-- Counts over all colours total the size of a multiset. -/
theorem sum_count_univ (m : Multiset (Fin N)) :
    ∑ j : Fin N, m.count j = Multiset.card m := by
  classical
  rw [← Multiset.toFinset_sum_count_eq m]
  exact (Finset.sum_subset (Finset.subset_univ _)
    (fun a _ ha => Multiset.count_eq_zero.mpr
      (fun hmem => ha (Multiset.mem_toFinset.mpr hmem)))).symm

/-- A fibre's size is the colour's multiplicity in the content. -/
theorem fibreCard_eq_count (f : Fin n → Fin N) (j : Fin N) :
    fibreCard f j = (content f).1.count j := by
  classical
  rw [fibreCard, content, Multiset.count_map]
  rw [Multiset.filter_congr
    (fun x _ => (eq_comm : j = f x ↔ f x = j))]
  rfl

/-- The fibres partition the domain. -/
theorem sum_fibreCard (f : Fin n → Fin N) :
    ∑ j : Fin N, fibreCard f j = n := by
  classical
  rw [Finset.sum_congr rfl (fun j _ => fibreCard_eq_count f j),
    sum_count_univ]
  exact (content f).2

end RS

-- From RS.Classical.SchurTheory.ContentCount
/-!
# Content-grouped counting identity

The identity
    ∑ f, (∏ j, (fibreCard f j)!) · ∏ i, x (f i) = n! · hVal x n
groups the sum over colourings `f : Fin n → Fin N` by content multiset
and uses an orbit-stabilizer argument.  The stabiliser count enters as
a hypothesis, discharged as `card_fixing_perms` in `StabCount.lean`.
-/

namespace RS

open Finset

variable {n N : ℕ}

/-! ### Basic helpers -/

/-- The weight of a colouring depends only on its content. -/
theorem prod_eq_content_prod (f : Fin n → Fin N) (x : Fin N → ℂ) :
    ∏ i : Fin n, x (f i) = ((content f).1.map x).prod := by
  show (Finset.univ.val.map (x ∘ f)).prod = ((Finset.univ.val.map f).map x).prod
  rw [Multiset.map_map]

/-- The fibre-factorial product equals the count-factorial product. -/
theorem fibreFactorial_eq_count_factorial (f : Fin n → Fin N) :
    ∏ j : Fin N, (fibreCard f j).factorial =
      ∏ j : Fin N, ((content f).1.count j).factorial :=
  Finset.prod_congr rfl fun j _ => by rw [fibreCard_eq_count]

/-- Mapping `univ.val` by a permutation gives `univ.val`. -/
private theorem perm_map_univ_val (σ : Equiv.Perm (Fin n)) :
    Finset.univ.val.map σ = Finset.univ.val := by
  have : Finset.univ.map σ.toEmbedding = Finset.univ :=
    Finset.map_univ_equiv σ
  exact_mod_cast congr_arg Finset.val this

/-- Precomposing by a permutation preserves content. -/
theorem content_comp_perm (f : Fin n → Fin N) (σ : Equiv.Perm (Fin n)) :
    content (f ∘ σ) = content f := by
  unfold content; refine Subtype.ext ?_
  show Finset.univ.val.map (f ∘ ⇑σ) = Finset.univ.val.map f
  conv_lhs => rw [show (f ∘ ⇑σ) = f ∘ ⇑σ from rfl]
  rw [← Multiset.map_map f σ, perm_map_univ_val]

/-! ### Transitivity of the content-class action -/

/-- Two monotone tuples with the same content are equal. -/
private theorem monotone_eq_of_content_eq {h₁ h₂ : Fin n → Fin N}
    (hm₁ : Monotone h₁) (hm₂ : Monotone h₂)
    (hc : content h₁ = content h₂) : h₁ = h₂ := by
  apply List.ofFn_injective
  apply List.Perm.eq_of_sortedLE hm₁.sortedLE_ofFn hm₂.sortedLE_ofFn
  rw [← Multiset.coe_eq_coe]
  show (↑(List.ofFn h₁) : Multiset (Fin N)) = ↑(List.ofFn h₂)
  rw [← Fin.univ_val_map h₁, ← Fin.univ_val_map h₂]
  exact congrArg Subtype.val hc

/-- If two colourings have the same content, some permutation maps
one to the other. -/
theorem content_eq_exists_perm (f g : Fin n → Fin N)
    (h : content f = content g) :
    ∃ σ : Equiv.Perm (Fin n), f ∘ σ = g := by
  have hsf := Tuple.monotone_sort f
  have hsg := Tuple.monotone_sort g
  have heq : f ∘ ⇑(Tuple.sort f) = g ∘ ⇑(Tuple.sort g) :=
    monotone_eq_of_content_eq hsf hsg
      ((content_comp_perm f _).trans (h.trans (content_comp_perm g _).symm))
  refine ⟨Tuple.sort f * (Tuple.sort g)⁻¹, funext fun i => ?_⟩
  show f ((Tuple.sort f) ((Tuple.sort g)⁻¹ i)) = g i
  have := congrFun heq ((Tuple.sort g).symm i)
  simp only [Function.comp_apply, Equiv.apply_symm_apply] at this
  convert this using 1
  simp [Equiv.Perm.inv_def]

/-! ### Existence of colourings with prescribed content -/

/-- Every `s : Sym (Fin N) n` is the content of some colouring. -/
theorem exists_content_eq (s : Sym (Fin N) n) :
    ∃ f : Fin n → Fin N, content f = s := by
  classical
  have hlen : s.1.toList.length = n := by
    rw [Multiset.length_toList]; exact s.2
  refine ⟨fun i => s.1.toList.get ⟨i.1, by omega⟩, Subtype.ext ?_⟩
  rw [show (content (fun i : Fin n => s.1.toList.get ⟨i.1, by omega⟩)).1 =
    Finset.univ.val.map (fun i : Fin n => s.1.toList.get ⟨i.1, by omega⟩)
    from rfl]
  rw [Fin.univ_val_map]
  rw [show (List.ofFn fun i : Fin n =>
      s.1.toList.get ⟨↑i, by omega⟩) = s.1.toList from by
    apply List.ext_get
    · simp
    · intro i hi₁ hi₂
      simp]
  exact Multiset.coe_toList s.1

/-! ### Coset counting -/

/-- The fibre of `σ ↦ f ∘ σ` over `g` bijects with the stabilizer
when `g` is in the orbit. -/
private theorem card_fibre_eq_stab (f g : Fin n → Fin N)
    (σ₀ : Equiv.Perm (Fin n)) (hσ₀ : f ∘ σ₀ = g) :
    (univ.filter (fun σ : Equiv.Perm (Fin n) => f ∘ σ = g)).card =
      (univ.filter (fun σ : Equiv.Perm (Fin n) => f ∘ σ = f)).card := by
  classical
  refine Finset.card_bij'
    (fun σ _ => σ * σ₀⁻¹) (fun τ _ => τ * σ₀) ?_ ?_ ?_ ?_
  · -- forward: f ∘ σ = g → f ∘ (σ * σ₀⁻¹) = f
    intro σ hσ
    simp only [mem_filter, mem_univ, true_and] at hσ ⊢
    ext i
    simp only [Function.comp_apply, Equiv.Perm.mul_apply, Equiv.Perm.inv_def]
    have h1 : ∀ j, f (σ j) = g j := congrFun hσ
    have h2 : ∀ j, f (σ₀ j) = g j := congrFun hσ₀
    rw [h1, ← h2, Equiv.apply_symm_apply]
  · -- backward: f ∘ τ = f → f ∘ (τ * σ₀) = g
    intro τ hτ
    simp only [mem_filter, mem_univ, true_and] at hτ ⊢
    ext i
    simp only [Function.comp_apply, Equiv.Perm.mul_apply]
    have h1 : ∀ j, f (τ j) = f j := congrFun hτ
    have h2 : ∀ j, f (σ₀ j) = g j := congrFun hσ₀
    rw [h1, h2]
  · intro σ _; simp [mul_assoc]
  · intro τ _; simp [mul_assoc]

/-- The fibre of `σ ↦ f ∘ σ` over `g` is empty when `g` is NOT
in the orbit. -/
private theorem card_fibre_eq_zero (f g : Fin n → Fin N)
    (h : ¬∃ σ : Equiv.Perm (Fin n), f ∘ σ = g) :
    (univ.filter (fun σ : Equiv.Perm (Fin n) => f ∘ σ = g)).card = 0 := by
  rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
  exact fun σ _ hfσ => h ⟨σ, hfσ⟩

/-! ### The orbit-stabilizer identity -/

/-- Orbit-stabilizer: class size times stabilizer size equals `n!`. -/
theorem orbit_stab (f₀ : Fin n → Fin N)
    (hstab₀ : (univ.filter (fun σ : Equiv.Perm (Fin n) => f₀ ∘ σ = f₀)).card =
      ∏ j : Fin N, (fibreCard f₀ j).factorial) :
    Fintype.card {g : Fin n → Fin N // content g = content f₀} *
      (∏ j : Fin N, ((content f₀).1.count j).factorial) = n.factorial := by
  classical
  have hperm : Fintype.card (Equiv.Perm (Fin n)) = n.factorial :=
    Fintype.card_perm.trans (by rw [Fintype.card_fin])
  -- Sum fiberwise: n! = ∑_g card{σ ∈ univ | f₀ ∘ σ = g}
  have hfib' : n.factorial =
      ∑ g : Fin n → Fin N,
        (univ.filter (fun σ : Equiv.Perm (Fin n) => f₀ ∘ σ = g)).card := by
    rw [← hperm]
    exact Finset.card_eq_sum_card_fiberwise (fun _ _ => mem_univ _)
  -- Each fibre depends on whether g is in the orbit
  have hfibre_val : ∀ g : Fin n → Fin N,
      (univ.filter (fun σ : Equiv.Perm (Fin n) => f₀ ∘ σ = g)).card =
      if content g = content f₀
      then (univ.filter (fun σ : Equiv.Perm (Fin n) => f₀ ∘ σ = f₀)).card
      else 0 := by
    intro g
    split
    case isTrue hc =>
      obtain ⟨σ₀, hσ₀⟩ := content_eq_exists_perm f₀ g hc.symm
      exact card_fibre_eq_stab f₀ g σ₀ hσ₀
    case isFalse hc =>
      apply card_fibre_eq_zero
      rintro ⟨σ, hσ⟩
      exact hc (show content g = content f₀ from hσ ▸ content_comp_perm f₀ σ)
  -- Simplify
  rw [Finset.sum_congr rfl (fun g _ => hfibre_val g)] at hfib'
  simp only [Finset.sum_ite, Finset.sum_const_zero, add_zero,
    Finset.sum_const, smul_eq_mul] at hfib'
  rw [show (Finset.univ.filter (fun g : Fin n → Fin N =>
        content g = content f₀)).card =
      Fintype.card {g : Fin n → Fin N // content g = content f₀} from
    (Fintype.card_subtype _).symm] at hfib'
  rw [hstab₀, fibreFactorial_eq_count_factorial] at hfib'
  exact hfib'.symm

/-! ### Main theorem -/

/-- **The content-grouped count**: weighting each colouring by its
stabiliser size and its colour product sums to the factorial times
the complete homogeneous value. -/
theorem sum_fibreFactorial_weight' {n N : ℕ} (x : Fin N → ℂ)
    (hstab : ∀ f : Fin n → Fin N,
      (Finset.univ.filter
        (fun π : Equiv.Perm (Fin n) => f ∘ π = f)).card =
      ∏ j : Fin N, (fibreCard f j).factorial) :
    ∑ f : Fin n → Fin N,
        ((∏ j : Fin N, (fibreCard f j).factorial : ℕ) : ℂ) *
          ∏ i, x (f i) =
      (n.factorial : ℂ) * hVal x n := by
  classical
  -- Step 1: Group by content
  rw [show (∑ f : Fin n → Fin N,
        ((∏ j : Fin N, (fibreCard f j).factorial : ℕ) : ℂ) *
          ∏ i, x (f i)) =
      ∑ s : Sym (Fin N) n, ∑ f : {f // content f = s},
        ((∏ j : Fin N, (fibreCard f.1 j).factorial : ℕ) : ℂ) *
          ∏ i, x (f.1 i) from
    (Fintype.sum_fiberwise content _).symm]
  -- Step 2: Within each class, the summand is constant
  have hinner : ∀ s : Sym (Fin N) n,
      (∑ f : {f // content f = s},
        ((∏ j : Fin N, (fibreCard f.1 j).factorial : ℕ) : ℂ) *
          ∏ i, x (f.1 i)) =
      ↑(Fintype.card {f // content f = s}) *
        ((∏ j : Fin N, (s.1.count j).factorial : ℕ) : ℂ) *
        ((s.1.map x).prod) := by
    intro s
    have hsummand : ∀ (f : {f // content f = s}),
        ((∏ j : Fin N, (fibreCard f.1 j).factorial : ℕ) : ℂ) *
        ∏ i, x (f.1 i) =
      ((∏ j : Fin N, (s.1.count j).factorial : ℕ) : ℂ) *
        (s.1.map x).prod := by
      rintro ⟨f, hf⟩
      show ((∏ j : Fin N, (fibreCard f j).factorial : ℕ) : ℂ) *
        ∏ i, x (f i) = _
      rw [show (∏ j : Fin N, (fibreCard f j).factorial : ℕ) =
        (∏ j : Fin N, (s.1.count j).factorial : ℕ) from by
          rw [fibreFactorial_eq_count_factorial, hf]]
      rw [show (∏ i : Fin n, x (f i)) = (s.1.map x).prod from by
        rw [prod_eq_content_prod, hf]]
    simp_rw [hsummand]
    rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_assoc]
  rw [Finset.sum_congr rfl (fun s _ => hinner s)]
  -- Step 3: Use orbit-stabilizer
  have horbstab : ∀ s : Sym (Fin N) n,
      ↑(Fintype.card {f // content f = s}) *
        ((∏ j : Fin N, (s.1.count j).factorial : ℕ) : ℂ) =
      (n.factorial : ℂ) := by
    intro s
    obtain ⟨f₀, hf₀⟩ := exists_content_eq s
    have h := orbit_stab f₀ (hstab f₀)
    rw [hf₀] at h
    exact_mod_cast h
  rw [Finset.sum_congr rfl (fun s _ => by rw [horbstab s])]
  -- Step 4: Factor out n!
  rw [← Finset.mul_sum, hVal]

end RS

-- From RS.Classical.SchurTheory.StabCount
/-!
# Stabiliser count for colourings

For `f : Fin n → Fin N`, the number of permutations `π` with `f ∘ π = f`
equals `∏ j, (fibreCard f j)!`.
-/

namespace RS

open Finset Equiv Fintype

variable {n N : ℕ}

/-! ### Simp helper for the sigma-fibre equivalence -/

private lemma sigmaFiberEquiv_symm_val {α : Type*} {β : Type*} (f : α → β) (x :
  α) :
    (sigmaFiberEquiv f).symm x = ⟨f x, x, rfl⟩ := rfl

/-! ### Forward and backward maps -/

/-- Forward: a fixing permutation restricts to each fibre. -/
private def toFibrePerms (f : Fin n → Fin N) (π : Perm (Fin n))
    (hπ : f ∘ π = f) (j : Fin N) : Perm {i : Fin n // f i = j} :=
  π.subtypePerm fun i => by
    have key : f (π i) = f i := congr_fun hπ i
    exact ⟨fun h => key.symm.trans h, fun h => key.trans h⟩

/-- Backward: fibre permutations assemble into a global fixing permutation. -/
def ofFibrePerms (f : Fin n → Fin N)
    (σ : ∀ j : Fin N, Perm {i : Fin n // f i = j}) : Perm (Fin n) :=
  (sigmaFiberEquiv f).permCongr (Perm.sigmaCongrRight σ)

/-- Permuting within each fibre fixes the colouring. -/
theorem ofFibrePerms_fixes (f : Fin n → Fin N)
    (σ : ∀ j, Perm {i : Fin n // f i = j}) : f ∘ ofFibrePerms f σ = f := by
  funext x
  simp only [Function.comp_apply, ofFibrePerms, permCongr_apply,
    sigmaFiberEquiv_symm_val, Equiv.sigmaCongrRight_apply,
      sigmaFiberEquiv_apply]
  exact (σ (f x) ⟨x, rfl⟩).property

/-! ### The fixing-perms–fibre-perms equivalence -/

/-- The bijection between fixing permutations and families of fibre
permutations. -/
def fixingEquiv (f : Fin n → Fin N) :
    {π : Perm (Fin n) // f ∘ π = f} ≃
    (∀ j : Fin N, Perm {i : Fin n // f i = j}) where
  toFun πh := toFibrePerms f πh.1 πh.2
  invFun σ := ⟨ofFibrePerms f σ, ofFibrePerms_fixes f σ⟩
  left_inv := by
    rintro ⟨π, hπ⟩
    simp only [Subtype.mk.injEq]
    refine Equiv.ext fun i => ?_
    simp only [ofFibrePerms, permCongr_apply, sigmaFiberEquiv_symm_val,
      Equiv.sigmaCongrRight_apply, toFibrePerms, Perm.subtypePerm_apply,
      sigmaFiberEquiv_apply]
  right_inv := by
    intro σ; funext j
    refine Equiv.ext fun ⟨i, hi⟩ => Subtype.ext ?_
    simp only [toFibrePerms, Perm.subtypePerm_apply, Subtype.coe_mk,
      ofFibrePerms, permCongr_apply, sigmaFiberEquiv_symm_val,
      Equiv.sigmaCongrRight_apply, sigmaFiberEquiv_apply]
    subst hi; rfl

/-- `ofFibrePerms` unfolds to the conjugated sigma-congruence. -/
theorem ofFibrePerms_def (f : Fin n → Fin N)
    (σ : ∀ j : Fin N, Perm {i : Fin n // f i = j}) :
    ofFibrePerms f σ =
      (sigmaFiberEquiv f).permCongr (Perm.sigmaCongrRight σ) :=
  rfl

/-- The inverse of the fixing equivalence is `ofFibrePerms`. -/
theorem fixingEquiv_symm_apply (f : Fin n → Fin N)
    (σ : ∀ j : Fin N, Perm {i : Fin n // f i = j}) :
    ((fixingEquiv f).symm σ : {π : Perm (Fin n) // f ∘ π = f}).1 =
      ofFibrePerms f σ :=
  rfl

/-! ### The cardinality step -/

/-- Fibre card equals the Fintype card of the fibre subtype. -/
lemma fibreCard_eq_card (f : Fin n → Fin N) (j : Fin N) :
    fibreCard f j = Fintype.card {i : Fin n // f i = j} := by
  classical
  rw [fibreCard]
  exact (Fintype.card_of_subtype _ fun x => by simp [mem_filter]).symm

/-- **The stabiliser count**: the permutations fixing a colouring
are exactly those, so there are the product of the fibre
factorials. -/
theorem card_fixing_perms {n N : ℕ} (f : Fin n → Fin N) :
    (Finset.univ.filter
        (fun π : Equiv.Perm (Fin n) => f ∘ π = f)).card =
      ∏ j : Fin N, (fibreCard f j).factorial := by
  classical
  rw [show (univ.filter _).card = Fintype.card {π : Perm (Fin n) // f ∘ π = f}
    from (Fintype.card_of_subtype _ fun x => by simp [mem_filter]).symm,
    Fintype.card_congr (fixingEquiv f), Fintype.card_pi]
  congr 1; ext j
  rw [Fintype.card_perm, fibreCard_eq_card]

end RS

-- From RS.Classical.SchurTheory.ColourWeight
/-!
# Colour classes of prescribed composition

Colourings `Fin n → Fin N` with prescribed fibre sizes
`α : Fin N → ℕ`: the class count (`n!` divided by the fibre
factorials, in product form), the fixed-colouring permutation
character `colourChar`, and the Fubini exchange expressing its
weighted permutation sum as a sum of stabilizer weights over the
class.
-/

namespace RS

open Finset

variable {n N : ℕ}

/-- The content multiset of a composition. -/
def compContent (α : Fin N → ℕ) : Multiset (Fin N) :=
  ∑ j : Fin N, Multiset.replicate (α j) j

/-- A composition's content multiset carries each colour as often as
prescribed. -/
theorem compContent_count (α : Fin N → ℕ) (j : Fin N) :
    (compContent α).count j = α j := by
  classical
  rw [compContent, Multiset.count_sum']
  rw [Finset.sum_eq_single j
    (fun b _ hb => by
      rw [Multiset.count_replicate, if_neg hb])
    (fun h => absurd (Finset.mem_univ j) h)]
  rw [Multiset.count_replicate, if_pos rfl]

/-- Its size is the composition's total. -/
theorem compContent_card (α : Fin N → ℕ) :
    Multiset.card (compContent α) = ∑ j : Fin N, α j := by
  rw [compContent]
  simp [Multiset.card_replicate]

/-- The composition content as a symmetric power, given total
`n`. -/
def compContentSym (α : Fin N → ℕ) (hsum : ∑ j : Fin N, α j = n) :
    Sym (Fin N) n :=
  ⟨compContent α, by rw [compContent_card, hsum]⟩

/-- A colouring has fibre sizes `α` iff its content is
`compContent α`. -/
theorem fibreCard_eq_iff (g : Fin n → Fin N) (α : Fin N → ℕ) :
    (∀ j, fibreCard g j = α j) ↔ (content g).1 = compContent α := by
  constructor
  · intro h
    refine Multiset.ext.mpr fun j => ?_
    rw [← fibreCard_eq_count, compContent_count, h j]
  · intro h j
    rw [fibreCard_eq_count, h, compContent_count]

/-- **The colour-class count**: the number of colourings with
fibre sizes `α` times the product of the fibre factorials is
`n!`. -/
theorem card_colourClass (α : Fin N → ℕ)
    (hsum : ∑ j : Fin N, α j = n) :
    Fintype.card {g : Fin n → Fin N // ∀ j, fibreCard g j = α j} *
      ∏ j : Fin N, (α j).factorial = n.factorial := by
  classical
  obtain ⟨f₀, hf₀⟩ := exists_content_eq (compContentSym α hsum)
  have h := orbit_stab f₀ (card_fixing_perms f₀)
  have hval : (content f₀).1 = compContent α := by
    rw [hf₀]; rfl
  have hcount : ∀ j : Fin N, (content f₀).1.count j = α j := by
    intro j
    rw [hval, compContent_count]
  have hequiv :
      Fintype.card {g : Fin n → Fin N // content g = content f₀} =
      Fintype.card
        {g : Fin n → Fin N // ∀ j, fibreCard g j = α j} := by
    apply Fintype.card_congr
    apply Equiv.subtypeEquivRight
    intro g
    constructor
    · intro hc
      refine (fibreCard_eq_iff g α).mpr ?_
      rw [congrArg Subtype.val hc, hval]
    · intro hc
      apply Subtype.ext
      rw [(fibreCard_eq_iff g α).mp hc, hval]
  rw [hequiv] at h
  rw [Finset.prod_congr rfl (fun j _ => by rw [hcount j])] at h
  exact h

open scoped Classical in
/-- The permutation character of the colour class `α`: the number
of colourings with fibre sizes `α` fixed by `π`. -/
noncomputable def colourChar (α : Fin N → ℕ)
    (π : Equiv.Perm (Fin n)) : ℕ :=
  (Finset.univ.filter
    (fun g : Fin n → Fin N =>
      (∀ j, fibreCard g j = α j) ∧ g ∘ π = g)).card

open scoped Classical in
/-- **Fubini for the colour character**: the `colourChar`-weighted
permutation sum is the sum, over the colour class, of the
stabilizer weight sums. -/
theorem sum_colourChar_weight (α : Fin N → ℕ)
    (W : Equiv.Perm (Fin n) → ℂ) :
    (∑ π : Equiv.Perm (Fin n), (colourChar α π : ℂ) * W π) =
      ∑ g : {g : Fin n → Fin N // ∀ j, fibreCard g j = α j},
        ∑ π ∈ Finset.univ.filter
          (fun π : Equiv.Perm (Fin n) => g.1 ∘ π = g.1), W π := by
  calc (∑ π : Equiv.Perm (Fin n), (colourChar α π : ℂ) * W π)
      = ∑ π : Equiv.Perm (Fin n), ∑ g : Fin n → Fin N,
          (if (∀ j, fibreCard g j = α j) ∧ g ∘ π = g
            then W π else 0) := by
        refine Finset.sum_congr rfl fun π _ => ?_
        rw [colourChar, ← Finset.sum_filter, Finset.sum_const,
          nsmul_eq_mul]
    _ = ∑ g : Fin n → Fin N, ∑ π : Equiv.Perm (Fin n),
          (if (∀ j, fibreCard g j = α j) ∧ g ∘ π = g
            then W π else 0) := Finset.sum_comm
    _ = ∑ g : Fin n → Fin N,
          (if (∀ j, fibreCard g j = α j)
            then ∑ π ∈ Finset.univ.filter
              (fun π : Equiv.Perm (Fin n) => g ∘ π = g), W π
            else 0) := by
        refine Finset.sum_congr rfl fun g _ => ?_
        by_cases hg : ∀ j, fibreCard g j = α j
        · rw [if_pos hg, Finset.sum_filter]
          exact Finset.sum_congr rfl fun π _ => by
            by_cases hf : g ∘ π = g
            · rw [if_pos ⟨hg, hf⟩, if_pos hf]
            · rw [if_neg (fun hc => hf hc.2), if_neg hf]
        · rw [if_neg hg]
          rw [Finset.sum_eq_zero fun π _ =>
            if_neg (fun hc => hg hc.1)]
    _ = ∑ g : {g : Fin n → Fin N // ∀ j, fibreCard g j = α j},
          ∑ π ∈ Finset.univ.filter
            (fun π : Equiv.Perm (Fin n) => g.1 ∘ π = g.1), W π := by
        rw [← Finset.sum_filter]
        exact Finset.sum_subtype _ (fun g => by simp) _

end RS

-- From RS.Classical.SchurTheory.SameCycleQuot
/-!
# The same-cycle quotient of a permutation

The orbit space of a permutation of `Fin n` under the same-cycle
relation, its fintype structure, orbit sizes, and the
identification of functions fixed by the permutation with
functions on the orbit space.  This is the indexing object for the
cycle-sum identity: a permutation's completed cycle-type product
expands as a sum over colourings of its orbits.
-/

namespace RS

open Finset Equiv Equiv.Perm

variable {n : ℕ} (π : Equiv.Perm (Fin n))

/-- The same-cycle setoid of a permutation. -/
def sameCycleSetoid : Setoid (Fin n) where
  r a b := π.SameCycle a b
  iseqv := ⟨Equiv.Perm.SameCycle.refl π,
    Equiv.Perm.SameCycle.symm, Equiv.Perm.SameCycle.trans⟩

/-- The orbit space of a permutation. -/
def OrbitSpace : Type :=
  Quotient (sameCycleSetoid π)

/-- The class of a point. -/
def orbitOf (i : Fin n) : OrbitSpace π :=
  Quotient.mk (sameCycleSetoid π) i

/-- Two points have the same class exactly when they are on the same
cycle. -/
theorem orbitOf_eq_iff {i j : Fin n} :
    orbitOf π i = orbitOf π j ↔ π.SameCycle i j :=
  ⟨Quotient.exact, fun h => Quotient.sound h⟩

/-- Every orbit is the class of a point. -/
theorem orbitOf_surjective : Function.Surjective (orbitOf π) :=
  Quotient.mk_surjective

/-- The orbit space is finite, being a quotient of a finite type. -/
noncomputable instance : Fintype (OrbitSpace π) := by
  classical
  exact @Quotient.fintype (Fin n) _ (sameCycleSetoid π)
    (Classical.decRel _)

/-- The fibre of an orbit: the points lying in it. -/
noncomputable def orbFibre (O : OrbitSpace π) : Finset (Fin n) := by
  classical
  exact Finset.univ.filter (fun i => orbitOf π i = O)

/-- The size of an orbit. -/
noncomputable def orbCard (O : OrbitSpace π) : ℕ :=
  (orbFibre π O).card

/-- Membership in an orbit's fibre. -/
theorem mem_orbFibre {O : OrbitSpace π} {i : Fin n} :
    i ∈ orbFibre π O ↔ orbitOf π i = O := by
  classical
  rw [orbFibre]
  simp

/-- Every fibre is nonempty. -/
theorem orbFibre_nonempty (O : OrbitSpace π) :
    (orbFibre π O).Nonempty := by
  obtain ⟨i, rfl⟩ := orbitOf_surjective π O
  exact ⟨i, (mem_orbFibre π).mpr rfl⟩

/-- Hence every orbit has positive size. -/
theorem orbCard_pos (O : OrbitSpace π) : 0 < orbCard π O :=
  Finset.card_pos.mpr (orbFibre_nonempty π O)

/-- A function fixed by `π` is constant along powers. -/
theorem fixed_comp_zpow {C : Type*} {f : Fin n → C}
    (hf : f ∘ π = f) : ∀ k : ℤ, f ∘ (π ^ k : Equiv.Perm (Fin n)) = f := by
  have hinv : f ∘ ⇑π⁻¹ = f := by
    funext a
    have := congrFun hf (π⁻¹ a)
    simpa using this.symm
  intro k
  induction k using Int.induction_on with
  | zero => simp
  | succ k ih =>
      funext a
      have h1 : (π ^ ((k : ℤ) + 1) : Equiv.Perm (Fin n)) a =
          (π ^ (k : ℤ) : Equiv.Perm (Fin n)) (π a) := by
        rw [show (π ^ ((k : ℤ) + 1) : Equiv.Perm (Fin n)) =
          (π ^ (k : ℤ)) * π from by rw [zpow_add, zpow_one]]
        rfl
      show f ((π ^ ((k : ℤ) + 1) : Equiv.Perm (Fin n)) a) = f a
      rw [h1]
      have h2 := congrFun ih (π a)
      simp only [Function.comp_apply] at h2
      rw [h2]
      exact congrFun hf a
  | pred k ih =>
      funext a
      have h1 : (π ^ ((-k : ℤ) - 1) : Equiv.Perm (Fin n)) a =
          (π ^ (-k : ℤ) : Equiv.Perm (Fin n)) (π⁻¹ a) := by
        rw [show (π ^ ((-k : ℤ) - 1) : Equiv.Perm (Fin n)) =
          (π ^ (-k : ℤ)) * π⁻¹ from by
            rw [zpow_sub, zpow_one]]
        rfl
      show f ((π ^ ((-k : ℤ) - 1) : Equiv.Perm (Fin n)) a) = f a
      rw [h1]
      have h2 := congrFun ih (π⁻¹ a)
      simp only [Function.comp_apply] at h2
      rw [h2]
      exact congrFun hinv a

/-- Functions fixed by the permutation are exactly the functions
on the orbit space. -/
noncomputable def fixedFunEquiv (C : Type*) :
    {f : Fin n → C // f ∘ π = f} ≃ (OrbitSpace π → C) where
  toFun f := Quotient.lift f.1 (by
    intro a b hab
    obtain ⟨k, hk⟩ := hab
    have := congrFun (fixed_comp_zpow π f.2 k) a
    simp only [Function.comp_apply] at this
    rw [← hk]
    exact this.symm ▸ this.symm ▸ this)
  invFun g := ⟨fun i => g (orbitOf π i), by
    funext i
    show g (orbitOf π (π i)) = g (orbitOf π i)
    refine congrArg g ((orbitOf_eq_iff π).mpr ?_)
    exact ⟨-1, by simp⟩⟩
  left_inv f := Subtype.ext (funext fun i => rfl)
  right_inv g := funext fun O => by
    obtain ⟨i, rfl⟩ := orbitOf_surjective π O
    rfl

/-- The identification reads a fixed function's value at any point
of the orbit. -/
@[simp] theorem fixedFunEquiv_apply_orbitOf {C : Type*}
    (f : {f : Fin n → C // f ∘ π = f}) (i : Fin n) :
    fixedFunEquiv π C f (orbitOf π i) = f.1 i := rfl

end RS

-- From RS.Classical.SchurTheory.CycleFactor
/-!
# The orbit factorization of a fixed-colouring sum

For a permutation `π` of `Fin n`, the sum of colouring weights
over the colourings fixed by `π` factorizes over the orbit space:
each orbit is coloured uniformly, contributing a power sum in its
size.
-/

namespace RS

open Finset Equiv Equiv.Perm

/-- The completed cycle-type product of a prospective power-sum
sequence: the product over the full cycle type, fixed points
included. -/
noncomputable def cycleProd (t : ℕ → ℂ) {n : ℕ}
    (π : Equiv.Perm (Fin n)) : ℂ :=
  (π.cycleType.map t).prod * t 1 ^ (n - π.cycleType.sum)

variable {n N : ℕ}

/-- **The orbit factorization**: the fixed-colouring weight sum of
a permutation is the product of the power sums of its orbit
sizes. -/
theorem sum_fixedFun_eq_prod_orbits (x : Fin N → ℂ)
    (π : Equiv.Perm (Fin n)) :
    (∑ f : {f : Fin n → Fin N // f ∘ π = f}, ∏ i, x (f.1 i)) =
      ∏ O : OrbitSpace π, pVal x (orbCard π O) := by
  classical
  rw [Fintype.sum_equiv (fixedFunEquiv π (Fin N))
    (fun f => ∏ i, x (f.1 i))
    (fun g => ∏ O, x (g O) ^ orbCard π O) ?_]
  · -- the coloured-orbit sum is the product of power sums
    rw [show (∏ O : OrbitSpace π, pVal x (orbCard π O)) =
      ∏ O : OrbitSpace π, ∑ j ∈ (Finset.univ : Finset (Fin N)),
        x j ^ orbCard π O from Finset.prod_congr rfl fun O _ => rfl]
    rw [Finset.prod_univ_sum]
    rw [Fintype.piFinset_univ]
  · -- pointwise: group the weight product by orbits
    intro f
    rw [← Finset.prod_fiberwise_of_maps_to
      (g := orbitOf π) (t := (Finset.univ : Finset (OrbitSpace π)))
      (fun i _ => Finset.mem_univ _) (fun i => x (f.1 i))]
    refine Finset.prod_congr rfl fun O _ => ?_
    have hfib : Finset.univ.filter (fun i => orbitOf π i = O) =
        orbFibre π O := by
      rw [orbFibre]
    rw [hfib]
    rw [Finset.prod_congr rfl (fun i hi =>
      show x (f.1 i) = x (fixedFunEquiv π (Fin N) f O) from by
        rw [← (mem_orbFibre π).mp hi]
        exact (congrArg x
          (fixedFunEquiv_apply_orbitOf π f i)).symm)]
    rw [Finset.prod_const, orbCard]

end RS

-- From RS.Classical.SchurTheory.CycleSumPrep
/-!
# Preparation for the cycle-sum identity

The Fubini exchange between permutations and their fixed
colourings, and the congruence lemmas allowing transfer of the
cycle-sum identity from realized power sums to arbitrary
prospective ones.
-/

namespace RS

open Finset Equiv Equiv.Perm

variable {n N : ℕ}

/-- `newtonH` only depends on the first `k` power sums. -/
theorem newtonH_congr {t t' : ℕ → ℂ} :
    ∀ k, (∀ c, 1 ≤ c → c ≤ k → t c = t' c) →
      newtonH t k = newtonH t' k
  | 0, _ => by rw [newtonH, newtonH]
  | k + 1, h => by
    rw [newtonH, newtonH]
    congr 1
    refine Finset.sum_congr rfl fun i hi => ?_
    have hik : i < k + 1 := Finset.mem_range.mp hi
    rw [h (i + 1) (by omega) (by omega),
      newtonH_congr (k - i) (fun c h1 hc => h c h1 (by omega))]
  decreasing_by exact Nat.lt_succ_of_le (Nat.sub_le k i)

/-- `cycleProd` only depends on the first `n` power sums. -/
theorem cycleProd_congr {t t' : ℕ → ℂ} (π : Equiv.Perm (Fin n))
    (h : ∀ c, 1 ≤ c → c ≤ n → t c = t' c) :
    cycleProd t π = cycleProd t' π := by
  rcases Nat.eq_zero_or_pos n with hn | hn
  · subst hn
    rw [cycleProd, cycleProd]
    rw [show π.cycleType = 0 from by
      rw [Equiv.Perm.cycleType_eq_zero]
      exact Subsingleton.elim π 1]
    simp
  · rw [cycleProd, cycleProd, h 1 le_rfl hn]
    congr 2
    refine Multiset.map_congr rfl fun c hc => ?_
    have h2 : 2 ≤ c := Equiv.Perm.two_le_of_mem_cycleType hc
    have hle : c ≤ π.cycleType.sum :=
      Multiset.single_le_sum (fun x _ => Nat.zero_le x) c hc
    have hsupp := Equiv.Perm.sum_cycleType π
    have hcard : π.support.card ≤ n := by
      have := Finset.card_le_univ π.support
      simpa using this
    exact h c (by omega) (by omega)

/-- **Fubini for fixed colourings**: summing a colouring weight
over all permutations and their fixed colourings counts each
colouring once per stabilizing permutation. -/
theorem sum_perm_fixed_weight (w : (Fin n → Fin N) → ℂ) :
    (∑ π : Equiv.Perm (Fin n),
        ∑ f : {f : Fin n → Fin N // f ∘ π = f}, w f.1) =
      ∑ f : Fin n → Fin N,
        ((Finset.univ.filter
            (fun π : Equiv.Perm (Fin n) => f ∘ π = f)).card : ℂ) *
          w f := by
  classical
  calc (∑ π : Equiv.Perm (Fin n),
        ∑ f : {f : Fin n → Fin N // f ∘ π = f}, w f.1)
      = ∑ π : Equiv.Perm (Fin n),
          ∑ f ∈ Finset.univ.filter
            (fun f : Fin n → Fin N => f ∘ π = f), w f :=
        Finset.sum_congr rfl (fun π _ =>
          (Finset.sum_subtype _ (fun f => by simp) w).symm)
    _ = ∑ π : Equiv.Perm (Fin n), ∑ f : Fin n → Fin N,
          if f ∘ π = f then w f else 0 :=
        Finset.sum_congr rfl (fun π _ =>
          Finset.sum_filter (fun f : Fin n → Fin N => f ∘ π = f) w)
    _ = ∑ f : Fin n → Fin N, ∑ π : Equiv.Perm (Fin n),
          if f ∘ π = f then w f else 0 := Finset.sum_comm
    _ = ∑ f : Fin n → Fin N,
          ((Finset.univ.filter
            (fun π : Equiv.Perm (Fin n) => f ∘ π = f)).card : ℂ) *
          w f :=
        Finset.sum_congr rfl (fun f _ => by
          rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul])

end RS

-- From RS.Classical.SchurTheory.OrbitBridge
/-!
# Orbit-size multiset identity

The multiset of orbit sizes of a permutation `π : Equiv.Perm (Fin n)` equals
its cycle type plus singleton fixed-point orbits.
-/

namespace RS

open Finset Equiv Equiv.Perm

variable {n : ℕ}

/-! ## Helper lemmas -/

section Helpers

variable (π : Equiv.Perm (Fin n))

/-- The fibre of a fixed-point orbit is a singleton. -/
private lemma orbFibre_of_fixed {i : Fin n} (hi : π i = i) :
    orbFibre π (orbitOf π i) = {i} := by
  classical
  ext j
  simp only [mem_orbFibre, Finset.mem_singleton]
  rw [eq_comm, orbitOf_eq_iff]
  exact ⟨fun h => (h.eq_of_left hi).symm, fun h => h ▸ SameCycle.refl _ _⟩

/-- The fibre of a non-fixed-point orbit equals the `cycleOf` support. -/
private lemma orbFibre_of_nonfixed {i : Fin n} (hi : π i ≠ i) :
    orbFibre π (orbitOf π i) = (π.cycleOf i).support := by
  classical
  ext j
  simp only [mem_orbFibre]
  rw [eq_comm, orbitOf_eq_iff]
  exact (mem_support_cycleOf_iff' hi).symm

/-- An orbit has size 1 iff its representative is a fixed point. -/
private lemma orbCard_orbitOf_eq_one (i : Fin n) :
    orbCard π (orbitOf π i) = 1 ↔ π i = i := by
  classical
  constructor
  · intro h
    by_contra hi
    rw [orbCard, orbFibre_of_nonfixed π hi] at h
    exact absurd h (Nat.ne_of_gt (isCycle_cycleOf π hi).two_le_card_support)
  · intro hi
    rw [orbCard, orbFibre_of_fixed π hi, card_singleton]

/-- A non-fixed-point orbit has size equal to the support of its `cycleOf`. -/
private lemma orbCard_eq_cycleOf_support {i : Fin n} (hi : π i ≠ i) :
    orbCard π (orbitOf π i) = (π.cycleOf i).support.card := by
  classical
  rw [orbCard, orbFibre_of_nonfixed π hi]

/-- Pick a canonical representative from an orbit fibre. -/
private noncomputable def orbRep (O : OrbitSpace π) : Fin n :=
  (orbFibre π O).min' (orbFibre_nonempty π O)

private lemma orbRep_mem (O : OrbitSpace π) : orbitOf π (orbRep π O) = O :=
  (mem_orbFibre π).mp ((orbFibre π O).min'_mem (orbFibre_nonempty π O))

/-- Singleton orbits biject with fixed points of `π`. -/
private lemma card_singleton_orbits :
    ((Finset.univ : Finset (OrbitSpace π)).filter (fun O => orbCard π O =
      1)).card =
      n - π.cycleType.sum := by
  -- n - cycleType.sum = supportᶜ.card
  suffices h : ((Finset.univ : Finset (OrbitSpace π)).filter
      (fun O => orbCard π O = 1)).card = π.supportᶜ.card by
    rwa [Finset.card_compl, Fintype.card_fin, ← sum_cycleType] at h
  symm
  apply Finset.card_bij (fun i _ => orbitOf π i)
  · intro i hi
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    rw [Finset.mem_compl, mem_support, not_not] at hi
    exact (orbCard_orbitOf_eq_one π i).mpr hi
  · intro i hi j hj hij
    rw [Finset.mem_compl, mem_support, not_not] at hi hj
    exact ((orbitOf_eq_iff π).mp hij).eq_of_left hi
  · intro O hO
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hO
    obtain ⟨i, hi⟩ := orbFibre_nonempty π O
    rw [mem_orbFibre] at hi
    refine ⟨i, ?_, hi⟩
    rw [Finset.mem_compl, mem_support, not_not]
    exact (orbCard_orbitOf_eq_one π i).mp (hi ▸ hO)

/-- Big orbits (size ≥ 2) biject with cycle factors, preserving sizes. -/
private lemma card_big_orbits_count (m : ℕ) (hm : 2 ≤ m) :
    ((Finset.univ : Finset (OrbitSpace π)).filter (fun O => orbCard π O =
      m)).card =
    (π.cycleFactorsFinset.filter (fun c => c.support.card = m)).card := by
  apply Finset.card_bij (fun O _ => π.cycleOf (orbRep π O))
  · -- MapsTo
    intro O hO
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hO
    rw [Finset.mem_filter]
    set r := orbRep π O
    have hr := orbRep_mem π O
    have hr_supp : r ∈ π.support := by
      rw [mem_support]; intro heq
      have := hr ▸ (orbCard_orbitOf_eq_one π r).mpr heq; omega
    refine ⟨cycleOf_mem_cycleFactorsFinset_iff.mpr hr_supp, ?_⟩
    rw [← orbCard_eq_cycleOf_support π (mem_support.mp hr_supp), hr, hO]
  · -- Injective
    intro O₁ hO₁ O₂ hO₂ heq
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hO₁ hO₂
    set r₁ := orbRep π O₁
    set r₂ := orbRep π O₂
    have hr₁ := orbRep_mem π O₁
    have hr₂ := orbRep_mem π O₂
    have hs₁ : r₁ ∈ π.support := by
      rw [mem_support]
      intro h
      have := hr₁ ▸ (orbCard_orbitOf_eq_one π r₁).mpr h
      omega
    have hmem : r₁ ∈ (π.cycleOf r₂).support := by
      rw [← heq, mem_support_cycleOf_iff' (mem_support.mp hs₁)]
    rw [mem_support_cycleOf_iff] at hmem
    rw [← hr₁, ← hr₂, (orbitOf_eq_iff π).mpr hmem.1.symm]
  · -- Surjective
    intro c hc
    rw [Finset.mem_filter] at hc
    obtain ⟨hc_mem, hc_card⟩ := hc
    obtain ⟨a, ha⟩ := (mem_cycleFactorsFinset_iff.mp hc_mem).1.nonempty_support
    have ha_supp : a ∈ π.support := mem_cycleFactorsFinset_support_le hc_mem ha
    have hO_mem : orbitOf π a ∈ (Finset.univ : Finset (OrbitSpace π)).filter
        (fun O => orbCard π O = m) := by
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      rw [orbCard_eq_cycleOf_support π (mem_support.mp ha_supp),
          ← cycle_is_cycleOf ha hc_mem, hc_card]
    refine ⟨orbitOf π a, hO_mem, ?_⟩
    set r := orbRep π (orbitOf π a)
    have hr := orbRep_mem π (orbitOf π a)
    have hsc : π.SameCycle r a := (orbitOf_eq_iff π).mp hr
    rw [hsc.cycleOf_eq, (cycle_is_cycleOf ha hc_mem).symm]

end Helpers

/-! ## Main theorem -/

-- Raised budget: the orbit cardinality is computed by rewriting a
-- `Finset` sum into a `Multiset` count, which unfolds both sides
-- of the correspondence.
set_option maxHeartbeats 800000 in
/-- The orbit sizes are the cycle type together with a singleton per
fixed point. -/
theorem orbCard_multiset (π : Equiv.Perm (Fin n)) :
    ((Finset.univ : Finset (OrbitSpace π)).val.map (orbCard π)) =
      π.cycleType + Multiset.replicate (n - π.cycleType.sum) 1 := by
  classical
  ext m
  simp only [Multiset.count_add, Multiset.count_map, Multiset.count_replicate]
  -- Convert Multiset.filter to Finset.filter
  have hconv : (Multiset.filter (fun a => m = orbCard π a)
      (Finset.univ : Finset (OrbitSpace π)).val).card =
      ((Finset.univ : Finset (OrbitSpace π)).filter (fun O => orbCard π O =
        m)).card := by
    congr 1; exact Multiset.filter_congr (fun _ _ => eq_comm)
  rw [hconv]
  by_cases hm0 : m = 0
  · -- m = 0: both sides are 0
    subst hm0
    have h1 : ((Finset.univ : Finset (OrbitSpace π)).filter
        (fun O => orbCard π O = 0)).card = 0 := by
      rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
      intro O _
      exact Nat.pos_of_ne_zero (fun h => absurd (orbCard_pos π O) (by omega))
        |>.ne'
    rw [h1]
    have h2 : Multiset.count 0 π.cycleType = 0 :=
      Multiset.count_eq_zero.mpr (fun h => absurd (two_le_of_mem_cycleType h)
        (by omega))
    rw [h2, zero_add, if_neg (by omega : ¬(1 : ℕ) = 0)]
  by_cases hm1 : m = 1
  · -- m = 1
    subst hm1
    have ct_no_ones : Multiset.count 1 π.cycleType = 0 :=
      Multiset.count_eq_zero.mpr (fun h => absurd (two_le_of_mem_cycleType h)
        (by omega))
    rw [ct_no_ones, zero_add, if_pos rfl]
    exact card_singleton_orbits π
  · -- m ≥ 2
    have hm_ge2 : 2 ≤ m := by omega
    rw [if_neg (fun h : (1 : ℕ) = m => hm1 h.symm), add_zero]
    rw [cycleType_def, Multiset.count_map]
    have hconv2 : (Multiset.filter (fun a => m = (Finset.card ∘
      Equiv.Perm.support) a)
        π.cycleFactorsFinset.val).card =
        (π.cycleFactorsFinset.filter (fun c => c.support.card = m)).card := by
      congr 1; exact Multiset.filter_congr (fun _ _ => by simp [eq_comm])
    rw [hconv2]
    exact card_big_orbits_count π m hm_ge2

end RS

-- From RS.Classical.SchurTheory.CycleSum
/-!
# The cycle-sum identity (assembly)

The fixed-colouring sum of a permutation is its completed
cycle-type product in the power sums of the colours; summed over
the symmetric group this yields `n! · h_n`.
-/

namespace RS

open Finset Equiv Equiv.Perm

variable {n N : ℕ}

/-- The fixed-colouring sum of a permutation is its completed
cycle-type product. -/
theorem sum_fixedFun_eq_cycleProd (x : Fin N → ℂ)
    (π : Equiv.Perm (Fin n)) :
    (∑ f : {f : Fin n → Fin N // f ∘ π = f}, ∏ i, x (f.1 i)) =
      cycleProd (pVal x) π := by
  rw [sum_fixedFun_eq_prod_orbits]
  rw [show (∏ O : OrbitSpace π, pVal x (orbCard π O)) =
    (((Finset.univ : Finset (OrbitSpace π)).val.map
      (orbCard π)).map (pVal x)).prod from by
    rw [Multiset.map_map]
    rfl]
  rw [orbCard_multiset]
  rw [Multiset.map_add, Multiset.prod_add, Multiset.map_replicate,
    Multiset.prod_replicate]
  rfl

/-- The cycle sum at a realized specialization. -/
theorem cycleSum_spec (x : Fin N → ℂ) :
    (∑ π : Equiv.Perm (Fin n), cycleProd (pVal x) π) =
      (n.factorial : ℂ) * hVal x n := by
  classical
  rw [Finset.sum_congr rfl (fun π (_ : π ∈ Finset.univ) =>
    (sum_fixedFun_eq_cycleProd x π).symm)]
  rw [sum_perm_fixed_weight (fun f => ∏ i, x (f i))]
  rw [Finset.sum_congr rfl (fun f (_ : f ∈ Finset.univ) => by
    rw [card_fixing_perms f])]
  exact sum_fibreFactorial_weight' x card_fixing_perms

/-- **The cycle-sum identity**: over any prospective power-sum
sequence, the completed cycle-type products of all permutations
sum to `n! · h_n`. -/
theorem cycleSum_eq (t : ℕ → ℂ) (n : ℕ) :
    (∑ π : Equiv.Perm (Fin n), cycleProd t π) =
      (n.factorial : ℂ) * newtonH t n := by
  classical
  obtain ⟨N, x, hx⟩ := exists_pVal_eq n t
  rw [Finset.sum_congr rfl (fun π (_ : π ∈ Finset.univ) =>
    cycleProd_congr π (fun c h1 h2 => (hx c h1 h2).symm))]
  rw [cycleSum_spec, ← newtonH_pVal x n,
    newtonH_congr n (fun c hc1 hc2 => hx c hc1 hc2)]

end RS

-- From RS.Classical.SchurTheory.FixWeight
/-!
# Weighted stabilizer factorization

The completed cycle-type weight summed over the stabilizer of a
colouring factorizes over the fibres, and the colour-character
weighted permutation sum evaluates to `n!` times the product of
the complete homogeneous values of the fibre sizes.  The two
cycle-type transport facts (invariance under `permCongr` and
additivity over `sigmaCongrRight`) enter as explicit hypotheses,
discharged in `ColourCycleSum.lean`.
-/

namespace RS

open Finset Equiv

variable {n N : ℕ}

/-- The completed cycle-type product on an arbitrary finite
carrier. -/
noncomputable def cycleProdOn {γ : Type} [Fintype γ] [DecidableEq γ]
    (t : ℕ → ℂ) (σ : Equiv.Perm γ) : ℂ :=
  (σ.cycleType.map t).prod *
    t 1 ^ (Fintype.card γ - σ.cycleType.sum)

/-- The permCongr-invariance hypothesis. -/
abbrev PermCongrCT : Prop :=
  ∀ (A B : Type) [Fintype A] [DecidableEq A] [Fintype B]
    [DecidableEq B] (e : A ≃ B) (σ : Equiv.Perm A),
    (e.permCongr σ).cycleType = σ.cycleType

/-- The sigma-additivity hypothesis. -/
abbrev SigmaCT : Prop :=
  ∀ (I : Type) [Fintype I] [DecidableEq I] (β : I → Type)
    [∀ i, Fintype (β i)] [∀ i, DecidableEq (β i)]
    (σ : ∀ i, Equiv.Perm (β i)),
    (Equiv.Perm.sigmaCongrRight σ).cycleType =
      ∑ i, (σ i).cycleType

/-- The general-carrier cycle sum, by transport along an
enumeration. -/
theorem sum_cycleProdOn_eq (H1 : PermCongrCT) {γ : Type}
    [Fintype γ] [DecidableEq γ] (t : ℕ → ℂ) :
    ∑ σ : Equiv.Perm γ, cycleProdOn t σ =
      ((Fintype.card γ).factorial : ℂ) *
        newtonH t (Fintype.card γ) := by
  classical
  set e : γ ≃ Fin (Fintype.card γ) := Fintype.equivFin γ with he
  rw [show (∑ σ : Equiv.Perm γ, cycleProdOn t σ) =
      ∑ π : Equiv.Perm (Fin (Fintype.card γ)), cycleProd t π from ?_]
  · exact cycleSum_eq t (Fintype.card γ)
  · rw [← Equiv.sum_comp (e.permCongr) (cycleProd t)]
    refine Finset.sum_congr rfl fun σ _ => ?_
    rw [cycleProdOn, cycleProd, H1 γ (Fin (Fintype.card γ)) e σ]

/-- Multiset products of mapped Finset sums split. -/
private theorem prod_map_finset_sum {ι : Type*} (t : ℕ → ℂ)
    (s : Finset ι) (F : ι → Multiset ℕ) :
    (((∑ i ∈ s, F i).map t).prod) =
      ∏ i ∈ s, ((F i).map t).prod := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, Finset.prod_insert ha,
      Multiset.map_add, Multiset.prod_add, ih]

/-- **The fiberwise cycle weight**: the completed cycle weight of
an assembled fixing permutation is the product of the fibre
weights. -/
theorem cycleProd_ofFibrePerms (H1 : PermCongrCT) (H2 : SigmaCT)
    (t : ℕ → ℂ) (f : Fin n → Fin N)
    (σ : ∀ j : Fin N, Equiv.Perm {i : Fin n // f i = j}) :
    cycleProd t (ofFibrePerms f σ) =
      ∏ j : Fin N, cycleProdOn t (σ j) := by
  classical
  have hct : (ofFibrePerms f σ).cycleType =
      ∑ j : Fin N, (σ j).cycleType := by
    rw [ofFibrePerms_def, H1 _ _ (sigmaFiberEquiv f)
      (Equiv.Perm.sigmaCongrRight σ), H2 _ _ σ]
  have hsle : ∀ j : Fin N,
      (σ j).cycleType.sum ≤ fibreCard f j := by
    intro j
    rw [Equiv.Perm.sum_cycleType, fibreCard_eq_card]
    exact le_trans (Finset.card_le_univ _)
      (le_of_eq (Finset.card_univ))
  have hsum_m : ∑ j : Fin N, fibreCard f j = n := sum_fibreCard f
  rw [cycleProd, hct, prod_map_finset_sum]
  rw [show (n - (∑ j : Fin N, (σ j).cycleType).sum) =
      ∑ j : Fin N, (fibreCard f j - (σ j).cycleType.sum) from ?_]
  · rw [← Finset.prod_pow_eq_pow_sum, ← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun j _ => ?_
    rw [cycleProdOn, fibreCard_eq_card]
  · rw [show (∑ j : Fin N, (σ j).cycleType).sum =
        ∑ j : Fin N, (σ j).cycleType.sum from
      map_sum Multiset.sumAddMonoidHom _ _]
    rw [Finset.sum_tsub_distrib _ (fun j _ => hsle j), hsum_m]

/-- **The weighted stabilizer factorization**: the completed cycle
weight summed over the stabilizer of a colouring is the product of
the fibre factorial-homogeneous values. -/
theorem sum_fixing_cycleProd (H1 : PermCongrCT) (H2 : SigmaCT)
    (t : ℕ → ℂ) (f : Fin n → Fin N) :
    ∑ π ∈ Finset.univ.filter
        (fun π : Equiv.Perm (Fin n) => f ∘ π = f),
      cycleProd t π =
    ∏ j : Fin N, ((fibreCard f j).factorial : ℂ) *
      newtonH t (fibreCard f j) := by
  classical
  calc ∑ π ∈ Finset.univ.filter
        (fun π : Equiv.Perm (Fin n) => f ∘ π = f), cycleProd t π
      = ∑ πh : {π : Equiv.Perm (Fin n) // f ∘ π = f},
          cycleProd t πh.1 :=
        Finset.sum_subtype _ (fun π => by simp) _
    _ = ∑ σ : ∀ j : Fin N, Equiv.Perm {i : Fin n // f i = j},
          cycleProd t (ofFibrePerms f σ) := by
        rw [← Equiv.sum_comp (fixingEquiv f).symm
          (fun πh : {π : Equiv.Perm (Fin n) // f ∘ π = f} =>
            cycleProd t πh.1)]
        refine Finset.sum_congr rfl fun σ _ => ?_
        rw [fixingEquiv_symm_apply]
    _ = ∑ σ : ∀ j : Fin N, Equiv.Perm {i : Fin n // f i = j},
          ∏ j : Fin N, cycleProdOn t (σ j) :=
        Finset.sum_congr rfl fun σ _ =>
          cycleProd_ofFibrePerms H1 H2 t f σ
    _ = ∏ j : Fin N, ∑ σj : Equiv.Perm {i : Fin n // f i = j},
          cycleProdOn t σj := by
        rw [Finset.prod_univ_sum, Fintype.piFinset_univ]
    _ = ∏ j : Fin N, ((fibreCard f j).factorial : ℂ) *
          newtonH t (fibreCard f j) := by
        refine Finset.prod_congr rfl fun j _ => ?_
        rw [sum_cycleProdOn_eq H1 t, ← fibreCard_eq_card]

/-- **The colour cycle sum**: the `colourChar`-weighted completed
cycle sum evaluates to `n!` times the product of the complete
homogeneous values of the composition. -/
theorem colour_cycleSum (H1 : PermCongrCT) (H2 : SigmaCT)
    (t : ℕ → ℂ) (α : Fin N → ℕ) (hsum : ∑ j : Fin N, α j = n) :
    ∑ π : Equiv.Perm (Fin n),
        (colourChar α π : ℂ) * cycleProd t π =
      (n.factorial : ℂ) * ∏ j : Fin N, newtonH t (α j) := by
  classical
  rw [sum_colourChar_weight α (cycleProd t)]
  rw [Finset.sum_congr rfl
    (fun (g : {g : Fin n → Fin N // ∀ j, fibreCard g j = α j})
      (_ : g ∈ Finset.univ) => sum_fixing_cycleProd H1 H2 t g.1)]
  rw [Finset.sum_congr rfl
    (fun (g : {g : Fin n → Fin N // ∀ j, fibreCard g j = α j})
      (_ : g ∈ Finset.univ) =>
      Finset.prod_congr rfl (fun j _ => by rw [g.2 j]))]
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rw [Finset.prod_mul_distrib, ← mul_assoc]
  congr 1
  exact_mod_cast congrArg (Nat.cast (R := ℂ))
    (card_colourClass α hsum)

end RS

-- From RS.Common.YoungDiagrams
/-!
# Young diagram helpers

Shared Young-diagram vocabulary: the square diagram and the hook
membership predicate.  The hook `IsInHook a b μ` is the confinement
region of the alive shapes in the hook-confinement argument, and the
square diagram is the shape whose dimension growth drives that
confinement.
-/

namespace RS

/-- The `s × s` square Young diagram. -/
def squareDiagram (s : ℕ) : YoungDiagram :=
  YoungDiagram.ofRowLens (List.replicate s s) <| by
    intro i j _
    simp

/-- Membership in the `(a, b)` hook: every row after the first `a`
has length at most `b` (rows are indexed from `0`, so this reads
`rowLen a ≤ b` by antitonicity of row lengths). -/
def IsInHook (a b : ℕ) (μ : YoungDiagram) : Prop :=
  μ.rowLen a ≤ b

/-! ### Square diagram: row lengths and membership -/

/-- The row-length list of the `s × s` square diagram is `s` copies
of `s`. -/
theorem squareDiagram_rowLens (s : ℕ) :
    (squareDiagram s).rowLens = List.replicate s s :=
  YoungDiagram.rowLens_ofRowLens_eq_self (fun x hx => by
    rw [List.mem_replicate] at hx; omega)

/-- A cell `(i, j)` lies in the `s × s` square diagram precisely when
both coordinates are strictly below `s`. -/
@[simp]
theorem mem_squareDiagram {s : ℕ} {c : ℕ × ℕ} :
    c ∈ squareDiagram s ↔ c.1 < s ∧ c.2 < s := by
  simp only [squareDiagram, YoungDiagram.ofRowLens, YoungDiagram.mem_mk,
    YoungDiagram.mem_cellsOfRowLens, List.length_replicate,
      List.getElem_replicate]
  exact ⟨fun ⟨h1, h2⟩ => ⟨h1, h2⟩, fun ⟨h1, h2⟩ => ⟨h1, h2⟩⟩

/-- The length of row `a` in the `s × s` square diagram is `s` when
`a < s`. -/
theorem rowLen_squareDiagram {s a : ℕ} (ha : a < s) :
    (squareDiagram s).rowLen a = s := by
  apply le_antisymm
  · -- rowLen a ≤ s: otherwise (a, s) ∈ squareDiagram s, giving s < s
    exact Nat.not_lt.mp fun h =>
      absurd (mem_squareDiagram.mp (YoungDiagram.mem_iff_lt_rowLen.mpr h)).2
        (lt_irrefl s)
  · -- s ≤ rowLen a: otherwise rowLen a < s and (a, rowLen a) ∈ squareDiagram s,
    -- giving rowLen a < rowLen a
    exact Nat.not_lt.mp fun h =>
      absurd (YoungDiagram.mem_iff_lt_rowLen.mp
        (mem_squareDiagram.mpr ⟨ha, h⟩)) (lt_irrefl _)

/-- The cardinality (number of cells) of the `s × s` square diagram
is `s²`. -/
theorem squareDiagram_card (s : ℕ) : (squareDiagram s).card = s ^ 2 := by
  have hext : (squareDiagram s).cells = Finset.range s ×ˢ Finset.range s := by
    ext c
    simp [Finset.mem_product, Finset.mem_range]
  simp [YoungDiagram.card, hext, Finset.card_product, sq]

/-! ### Square diagram containment -/

/-- If the `(s − 1)`-th row of `μ` has length at least `s`, the
`s × s` square fits inside `μ`. -/
theorem squareDiagram_le_of_rowLen {s : ℕ} {μ : YoungDiagram}
    (h : s ≤ μ.rowLen (s - 1)) : squareDiagram s ≤ μ := by
  intro c hc
  rw [mem_squareDiagram] at hc
  rw [YoungDiagram.mem_iff_lt_rowLen]
  rcases s with _ | s
  · exact absurd hc.1 (by omega)
  · simp only [Nat.succ_sub_one] at h
    calc c.2 < s + 1 := hc.2
      _ ≤ μ.rowLen s := h
      _ ≤ μ.rowLen c.1 := μ.rowLen_anti c.1 s (by omega)

/-! ### Hook predicate -/

/-- The negation of the hook predicate is equivalent to the cell
`(a, b)` belonging to the diagram. -/
theorem not_isInHook_iff {a b : ℕ} {μ : YoungDiagram} :
    ¬IsInHook a b μ ↔ b < μ.rowLen a :=
  Nat.not_le

/-! ### List-to-diagram bridge -/

/-- The row length of the diagram built from `w` at index `i` equals
`w.getD i 0`: the `i`-th entry when `i` is in range, and `0`
otherwise. -/
theorem rowLen_ofRowLens_getD {w : List ℕ} {hw : w.SortedGE} (i : ℕ) :
    (YoungDiagram.ofRowLens w hw).rowLen i = w.getD i 0 := by
  rw [List.getD_eq_getElem?_getD]
  by_cases hi : i < w.length
  · rw [List.getElem?_eq_getElem hi, Option.getD_some]
    exact YoungDiagram.rowLen_ofRowLens ⟨i, hi⟩
  · rw [List.getElem?_eq_none (by omega), Option.getD_none]
    have : ¬(0 < (YoungDiagram.ofRowLens w hw).rowLen i) := by
      rw [← YoungDiagram.mem_iff_lt_rowLen, YoungDiagram.mem_ofRowLens]
      exact fun ⟨h, _⟩ => absurd h (not_lt.mpr (by omega))
    omega

/-- Containment of diagrams is containment of cell sets, so the
cell count is monotone. -/
theorem YoungDiagram.card_le_card {lam mu : YoungDiagram}
    (hle : lam ≤ mu) : lam.card ≤ mu.card :=
  Finset.card_le_card hle

/-- Summing a function over `List.range` agrees with summing it over
`Finset.range`. -/
private theorem sum_map_range (n : ℕ) (f : ℕ → ℕ) :
    ((List.range n).map f).sum = ∑ i ∈ Finset.range n, f i := by
  rw [Finset.sum_eq_multiset_sum, Finset.range_val, ← Multiset.coe_range,
    Multiset.map_coe, Multiset.sum_coe]

/-- The number of cells of a Young diagram is the sum of its row
lengths. -/
theorem card_eq_sum_rowLens (μ : YoungDiagram) :
    μ.card = μ.rowLens.sum := by
  have hmem : ∀ c ∈ μ.cells, c.1 ∈ Finset.range (μ.colLen 0) := by
    intro c hc
    rw [Finset.mem_range]
    exact lt_of_lt_of_le (YoungDiagram.mem_iff_lt_colLen.mp hc)
      (μ.colLen_anti 0 c.2 (Nat.zero_le _))
  calc μ.card
      = ∑ i ∈ Finset.range (μ.colLen 0),
          (μ.cells.filter fun c => c.1 = i).card :=
        Finset.card_eq_sum_card_fiberwise hmem
    _ = ∑ i ∈ Finset.range (μ.colLen 0), μ.rowLen i :=
        Finset.sum_congr rfl fun i _ => (μ.rowLen_eq_card (i := i)).symm
    _ = μ.rowLens.sum := (sum_map_range _ _).symm

end RS

-- From RS.Classical.SchurTheory.JTChar
/-!
# The Jacobi–Trudi virtual character

For a Young diagram `μ` with `n = μ.card` cells and `k` rows, the
virtual character `jtChar μ` is the signed sum, over `σ ∈ S_k`, of
the colour characters of the shifted compositions
`i ↦ μᵢ + σ(i) − i` (terms with a negative part vanish).  Its
Frobenius transform is the Jacobi–Trudi determinant
`diagramSchur μ`: each Leibniz term is evaluated by the colour
cycle sum.  The two cycle-type transport facts enter as explicit
hypotheses, discharged in `ColourCycleSum.lean`.
-/

namespace RS

open Finset Equiv

/-- List sums over `Fin` indexing. -/
private theorem list_sum_eq_fin_sum (l : List ℕ) :
    l.sum = ∑ i : Fin l.length, l.get i := by
  conv_lhs => rw [← List.ofFn_get l]
  rw [List.sum_ofFn]

/-- The signed Jacobi–Trudi degree of row `i` under `σ`. -/
def jtSigned (μ : YoungDiagram)
    (σ : Equiv.Perm (Fin μ.rowLens.length))
    (i : Fin μ.rowLens.length) : ℤ :=
  (μ.rowLens.get i : ℤ) + ((σ i : ℕ) : ℤ) - ((i : ℕ) : ℤ)

/-- The shifted composition sums to the diagram's size, the shifts
cancelling. -/
theorem sum_jtSigned (μ : YoungDiagram)
    (σ : Equiv.Perm (Fin μ.rowLens.length)) :
    ∑ i, jtSigned μ σ i = (μ.card : ℤ) := by
  unfold jtSigned
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib]
  rw [show (∑ i : Fin μ.rowLens.length, ((σ i : ℕ) : ℤ)) =
      ∑ i : Fin μ.rowLens.length, ((i : ℕ) : ℤ) from
    Equiv.sum_comp σ (fun i : Fin μ.rowLens.length =>
      ((i : ℕ) : ℤ))]
  rw [add_sub_cancel_right]
  rw [card_eq_sum_rowLens, list_sum_eq_fin_sum, Nat.cast_sum]

/-- The shifted composition attached to a Leibniz term, when
nonnegative. -/
def jtComp (μ : YoungDiagram)
    (σ : Equiv.Perm (Fin μ.rowLens.length))
    (i : Fin μ.rowLens.length) : ℕ :=
  (jtSigned μ σ i).toNat

/-- Hence when no part is negative the composition itself does. -/
theorem sum_jtComp (μ : YoungDiagram)
    (σ : Equiv.Perm (Fin μ.rowLens.length))
    (hp : ∀ i, 0 ≤ jtSigned μ σ i) :
    ∑ i, jtComp μ σ i = μ.card := by
  have h1 : ((∑ i, jtComp μ σ i : ℕ) : ℤ) = (μ.card : ℤ) := by
    rw [Nat.cast_sum]
    rw [Finset.sum_congr rfl
      (fun (i : Fin μ.rowLens.length) (_ : i ∈ Finset.univ) =>
        show ((jtComp μ σ i : ℕ) : ℤ) = jtSigned μ σ i from by
          rw [jtComp, Int.toNat_of_nonneg (hp i)])]
    exact sum_jtSigned μ σ
  exact_mod_cast h1

open scoped Classical in
/-- **The Jacobi–Trudi virtual character** of shape `μ`. -/
noncomputable def jtChar (μ : YoungDiagram)
    (π : Equiv.Perm (Fin μ.card)) : ℂ :=
  ∑ σ : Equiv.Perm (Fin μ.rowLens.length),
    ((Equiv.Perm.sign σ : ℤ) : ℂ) *
      (if ∀ i, 0 ≤ jtSigned μ σ i
        then (colourChar (jtComp μ σ) π : ℂ)
        else 0)

open scoped Classical in
/-- **The Frobenius formula for the Jacobi–Trudi character**: its
normalized cycle-weighted sum is the Jacobi–Trudi determinant. -/
theorem jtChar_frobenius (H1 : PermCongrCT) (H2 : SigmaCT)
    (μ : YoungDiagram) (t : ℕ → ℂ) :
    ((μ.card.factorial : ℂ))⁻¹ *
        ∑ π : Equiv.Perm (Fin μ.card),
          jtChar μ π * cycleProd t π =
      diagramSchur μ t := by
  classical
  have hswap : (∑ π : Equiv.Perm (Fin μ.card),
      jtChar μ π * cycleProd t π) =
      ∑ σ : Equiv.Perm (Fin μ.rowLens.length),
        ((Equiv.Perm.sign σ : ℤ) : ℂ) *
          (if ∀ i, 0 ≤ jtSigned μ σ i
            then ∑ π : Equiv.Perm (Fin μ.card),
              (colourChar (jtComp μ σ) π : ℂ) * cycleProd t π
            else 0) := by
    rw [Finset.sum_congr rfl (fun π (_ : π ∈ Finset.univ) => by
      rw [jtChar, Finset.sum_mul])]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun σ _ => ?_
    by_cases hp : ∀ i, 0 ≤ jtSigned μ σ i
    · rw [if_pos hp, Finset.mul_sum]
      refine Finset.sum_congr rfl fun π _ => ?_
      rw [if_pos hp, mul_assoc]
    · rw [if_neg hp]
      rw [Finset.sum_eq_zero fun π _ => by
        rw [if_neg hp, mul_zero, zero_mul]]
      rw [mul_zero]
  have hterm : ∀ σ : Equiv.Perm (Fin μ.rowLens.length),
      ((Equiv.Perm.sign σ : ℤ) : ℂ) *
        (if ∀ i, 0 ≤ jtSigned μ σ i
          then ∑ π : Equiv.Perm (Fin μ.card),
            (colourChar (jtComp μ σ) π : ℂ) * cycleProd t π
          else 0) =
      (μ.card.factorial : ℂ) *
        (((Equiv.Perm.sign σ : ℤ) : ℂ) *
          ∏ i, newtonHZ t (jtSigned μ σ i)) := by
    intro σ
    by_cases hp : ∀ i, 0 ≤ jtSigned μ σ i
    · rw [if_pos hp]
      rw [colour_cycleSum H1 H2 t (jtComp μ σ) (sum_jtComp μ σ hp)]
      rw [show (∏ i, newtonHZ t (jtSigned μ σ i)) =
          ∏ i, newtonH t (jtComp μ σ i) from
        Finset.prod_congr rfl fun i _ => by
          rw [jtComp]
          conv_lhs => rw [← Int.toNat_of_nonneg (hp i)]
          rw [newtonHZ_natCast]]
      ring
    · rw [if_neg hp]
      rw [not_forall] at hp
      obtain ⟨i0, hi0⟩ := hp
      rw [Finset.prod_eq_zero (Finset.mem_univ i0)
        (newtonHZ_neg t _ (not_le.mp hi0))]
      ring
  rw [hswap, Finset.sum_congr rfl (fun σ _ => hterm σ),
    ← Finset.mul_sum, ← mul_assoc,
    inv_mul_cancel₀
      (by exact_mod_cast Nat.factorial_ne_zero μ.card), one_mul]
  rw [diagramSchur, schurDet, ← Matrix.det_transpose,
    Matrix.det_apply']
  refine Finset.sum_congr rfl fun σ _ => ?_
  congr 1

end RS

-- From RS.Classical.SchurTheory.CharClass
/-!
# Class-function properties of the colour and Jacobi–Trudi
characters

`colourChar α` and `jtChar μ` are invariant under conjugation, and
under inversion (a permutation is conjugate to its inverse, having
the same cycle type).
-/

namespace RS

open Finset Equiv

variable {n N : ℕ}

/-- Fibre sizes are invariant under precomposition with a
permutation. -/
theorem fibreCard_comp_perm (g : Fin n → Fin N)
    (τ : Equiv.Perm (Fin n)) (j : Fin N) :
    fibreCard (g ∘ τ) j = fibreCard g j := by
  rw [fibreCard_eq_count, fibreCard_eq_count, content_comp_perm]

open scoped Classical in
/-- **The colour character is a class function.** -/
theorem colourChar_conj (α : Fin N → ℕ)
    (π τ : Equiv.Perm (Fin n)) :
    colourChar α (τ * π * τ⁻¹) = colourChar α π := by
  rw [colourChar, colourChar]
  refine Finset.card_bij'
    (fun g _ => g ∘ ⇑τ) (fun g _ => g ∘ ⇑τ⁻¹) ?_ ?_ ?_ ?_
  · intro g hg
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      at hg ⊢
    obtain ⟨hcls, hfix⟩ := hg
    constructor
    · intro j
      rw [fibreCard_comp_perm]
      exact hcls j
    · funext i
      have h1 := congrFun hfix (τ i)
      simp only [Function.comp_apply, Equiv.Perm.mul_apply,
        Equiv.Perm.inv_def, Equiv.symm_apply_apply] at h1
      simp only [Function.comp_apply]
      exact h1
  · intro g hg
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      at hg ⊢
    obtain ⟨hcls, hfix⟩ := hg
    constructor
    · intro j
      rw [fibreCard_comp_perm]
      exact hcls j
    · funext i
      have h1 := congrFun hfix (τ⁻¹ i)
      simp only [Function.comp_apply] at h1
      simp only [Function.comp_apply, Equiv.Perm.mul_apply,
        Equiv.Perm.inv_def, Equiv.symm_apply_apply]
      exact h1
  · intro g _
    funext i
    simp [Equiv.Perm.inv_def]
  · intro g _
    funext i
    simp [Equiv.Perm.inv_def]

open scoped Classical in
/-- The colour character is invariant under inversion. -/
theorem colourChar_inv (α : Fin N → ℕ) (π : Equiv.Perm (Fin n)) :
    colourChar α π⁻¹ = colourChar α π := by
  have hconj : IsConj π π⁻¹ := by
    rw [Equiv.Perm.isConj_iff_cycleType_eq]
    exact (Equiv.Perm.cycleType_inv π).symm
  obtain ⟨τ, hτ⟩ := isConj_iff.mp hconj
  rw [← hτ, colourChar_conj]

open scoped Classical in
/-- The Jacobi–Trudi character is invariant under inversion. -/
theorem jtChar_inv (μ : YoungDiagram)
    (π : Equiv.Perm (Fin μ.card)) :
    jtChar μ π⁻¹ = jtChar μ π := by
  rw [jtChar, jtChar]
  refine Finset.sum_congr rfl fun σ _ => ?_
  congr 1
  by_cases hp : ∀ i, 0 ≤ jtSigned μ σ i
  · rw [if_pos hp, if_pos hp, colourChar_inv]
  · rw [if_neg hp, if_neg hp]

end RS

-- From RS.Common.PermCongr
/-!
# Cycle data under permutation transport

Transporting a permutation along an equivalence of finite types
preserves its cycle type and its fixed-point count: `permCongr` is
`extendDomain` over the trivial predicate, and `extendDomain`
preserves cycle types.

The consequences for a sum of permutations follow: the two factors
`sumCongr σ 1` and `sumCongr 1 τ` are disjoint, so a `sumCongr` has
the sum of the two cycle types and the sum of the two fixed-point
counts.
-/

namespace RS

open Equiv Equiv.Perm

/-- `permCongr` is `extendDomain` along the trivial subtype. -/
theorem permCongr_eq_extendDomain {α β : Type} [Fintype α]
    [DecidableEq α] [Fintype β] [DecidableEq β]
    (e : α ≃ β) (π : Equiv.Perm α) :
    e.permCongr π =
      π.extendDomain
        (e.trans (Equiv.subtypeUnivEquiv
          (fun _ => trivial : ∀ x : β, (fun _ => True) x)).symm) := by
  ext x
  rw [Equiv.permCongr_apply,
    Equiv.Perm.extendDomain_apply_subtype _ _ (by trivial)]
  rfl

/-- Transporting a permutation preserves its cycle type. -/
theorem cycleType_permCongr {α β : Type} [Fintype α]
    [DecidableEq α] [Fintype β] [DecidableEq β]
    (e : α ≃ β) (π : Equiv.Perm α) :
    (e.permCongr π).cycleType = π.cycleType := by
  rw [permCongr_eq_extendDomain e π,
    Equiv.Perm.cycleType_extendDomain]

/-- Transporting a permutation preserves its fixed points, up to
equivalence. -/
noncomputable def fixedPointsPermCongrEquiv {α β : Type}
    (e : α ≃ β) (π : Equiv.Perm α) :
    Function.fixedPoints (e.permCongr π) ≃ Function.fixedPoints π :=
  (e.subtypeEquiv (fun x => by
    simp only [Function.mem_fixedPoints, Function.IsFixedPt,
      Equiv.permCongr_apply, Equiv.symm_apply_apply]
    exact ⟨fun h => by rw [h], fun h => e.injective h⟩)).symm

/-- Transporting a permutation preserves the fixed-point count. -/
theorem card_fixedPoints_permCongr {α β : Type} [Fintype α]
    [DecidableEq α] [Fintype β] [DecidableEq β]
    (e : α ≃ β) (π : Equiv.Perm α)
    [Fintype (Function.fixedPoints π)]
    [Fintype (Function.fixedPoints (e.permCongr π))] :
    Fintype.card (Function.fixedPoints (e.permCongr π)) =
      Fintype.card (Function.fixedPoints π) :=
  Fintype.card_congr (fixedPointsPermCongrEquiv e π)

/-- Left factor in a sum preserves cycle type. -/
theorem cycleType_sumCongr_left {α β : Type}
    [Fintype α] [DecidableEq α] [Fintype β] [DecidableEq β]
    (σ : Perm α) :
    cycleType (Equiv.sumCongr σ (1 : Perm β)) = σ.cycleType := by
  -- Identify sumCongr σ 1 with σ.extendDomain via the left-injection
  -- We define the equiv α ≃ {x : α ⊕ β // x ∈ Set.range Sum.inl}
  let p : α ⊕ β → Prop := fun x => ∃ a, x = Sum.inl a
  have hdec : DecidablePred p := fun x => by
    rcases x with a | b
    · exact isTrue ⟨a, rfl⟩
    · exact isFalse (fun ⟨_, h⟩ => nomatch h)
  let e : α ≃ Subtype p :=
    { toFun := fun a => ⟨Sum.inl a, ⟨a, rfl⟩⟩
      invFun := fun ⟨x, hx⟩ => hx.choose
      left_inv := fun a => by simp
      right_inv := fun ⟨x, hx⟩ => by
        ext
        simp only [p] at hx
        exact hx.choose_spec.symm }
  suffices hsuff : Equiv.sumCongr σ (1 : Perm β) = @Perm.extendDomain α (α ⊕ β)
    σ p hdec e by
    rw [hsuff, cycleType_extendDomain]
  ext x; rcases x with a | b
  · -- inl a: both sides give inl (σ a)
    show Sum.inl (σ a) = _
    rw [@Perm.extendDomain_apply_subtype α (α ⊕ β) σ p hdec e (Sum.inl a) ⟨a,
      rfl⟩]
    simp [e]
  · -- inr b: both sides give inr b
    show Sum.inr b = _
    have hb : ¬ p (Sum.inr b) := fun ⟨_, h⟩ => nomatch h
    rw [@Perm.extendDomain_apply_not_subtype α (α ⊕ β) σ p hdec e (Sum.inr b)
      hb]

/-- `sumCongr 1 τ` equals the permCongr-transport of `sumCongr τ 1` by
`sumComm`. -/
theorem sumCongr_right_eq_permCongr {α β : Type}
    [DecidableEq α] [DecidableEq β] (τ : Perm β) :
    Equiv.sumCongr (1 : Perm α) τ =
      (Equiv.sumComm β α).permCongr (Equiv.sumCongr τ (1 : Perm α)) := by
  ext x
  rcases x with a | b <;> simp [Equiv.permCongr_apply, Equiv.sumComm]

/-- Right factor in a sum preserves cycle type. -/
theorem cycleType_sumCongr_right {α β : Type}
    [Fintype α] [DecidableEq α] [Fintype β] [DecidableEq β]
    (τ : Perm β) :
    cycleType (Equiv.sumCongr (1 : Perm α) τ) = τ.cycleType := by
  rw [sumCongr_right_eq_permCongr, cycleType_permCongr, cycleType_sumCongr_left]

/-- The factors `sumCongr σ 1` and `sumCongr 1 τ` are disjoint. -/
theorem disjoint_sumCongr {α β : Type}
    [DecidableEq α] [DecidableEq β]
    (σ : Perm α) (τ : Perm β) :
    Disjoint
      (Equiv.sumCongr σ (1 : Perm β))
      (Equiv.sumCongr (1 : Perm α) τ) := by
  intro x
  rcases x with a | b
  · right; simp
  · left; simp

/-- A sum of permutations has the sum of the two cycle types. -/
theorem cycleType_sumCongr {α β : Type}
    [Fintype α] [DecidableEq α] [Fintype β] [DecidableEq β]
    (σ : Perm α) (τ : Perm β) :
    cycleType (Equiv.sumCongr σ τ) = σ.cycleType + τ.cycleType := by
  have hfact : Equiv.sumCongr σ τ =
      Equiv.sumCongr σ (1 : Perm β) * Equiv.sumCongr (1 : Perm α) τ := by
    rw [Perm.sumCongr_mul]; simp
  rw [hfact, (disjoint_sumCongr σ τ).cycleType_mul,
    cycleType_sumCongr_left, cycleType_sumCongr_right]

/-- The fixed points of a sum of permutations are the sum of the two
fixed-point sets. -/
noncomputable def fixedPointsSumCongrEquiv {α β : Type}
    (π₁ : Perm α) (π₂ : Perm β) :
    Function.fixedPoints (Equiv.sumCongr π₁ π₂) ≃
      (Function.fixedPoints π₁ ⊕ Function.fixedPoints π₂) :=
  Equiv.subtypeSum.trans
    (Equiv.sumCongr
      (Equiv.subtypeEquivRight fun a => by
        simp only [Function.mem_fixedPoints, Function.IsFixedPt,
          Equiv.sumCongr_apply, Sum.map_inl, Sum.inl.injEq])
      (Equiv.subtypeEquivRight fun b => by
        simp only [Function.mem_fixedPoints, Function.IsFixedPt,
          Equiv.sumCongr_apply, Sum.map_inr, Sum.inr.injEq]))

/-- A sum of permutations has the sum of the two fixed-point
counts. -/
theorem card_fixedPoints_sumCongr {α β : Type}
    (π₁ : Perm α) (π₂ : Perm β)
    [Fintype (Function.fixedPoints (Equiv.sumCongr π₁ π₂))]
    [Fintype (Function.fixedPoints π₁)]
    [Fintype (Function.fixedPoints π₂)] :
    Fintype.card (Function.fixedPoints (Equiv.sumCongr π₁ π₂)) =
      Fintype.card (Function.fixedPoints π₁) +
        Fintype.card (Function.fixedPoints π₂) :=
  (Fintype.card_congr (fixedPointsSumCongrEquiv π₁ π₂)).trans
    (Fintype.card_sum)

end RS

-- From RS.Classical.SchurTheory.SigmaCycleType
/-!
# The cycle type of a fibrewise permutation

The cycle type of `Equiv.Perm.sigmaCongrRight` is the sum of the
fibres' cycle types: a fibrewise permutation moves each fibre inside
itself, so its orbits are the fibres' orbits.
-/

namespace RS

open Equiv Equiv.Perm Finset

variable {I : Type*}

/-- The equivalence between `β i` and `{x : Σ j, β j // x.1 = i}`. -/
private def eComp {β : I → Type*}
    (i : I) : β i ≃ {x : Σ j, β j // x.1 = i} where
  toFun b := ⟨⟨i, b⟩, rfl⟩
  invFun x := cast (congrArg β x.2) x.1.2
  left_inv b := by simp
  right_inv := by
    rintro ⟨⟨j, b⟩, rfl : j = i⟩
    simp

private theorem mulSingle_perm_eq_one [DecidableEq I] {β : I → Type*}
    {σ : ∀ i, Perm (β i)} {i k : I} (hki : k ≠
  i) :
    @Pi.mulSingle I (fun j => Perm (β j)) _ _ i (σ i) k = 1 :=
  @Pi.mulSingle_eq_of_ne I (fun j => Perm (β j)) _ _ i k hki (σ i)

/-- `sigmaCongrRight (Pi.mulSingle i (σ i))` equals
`(σ i).extendDomain (eComp i)`. -/
private theorem sigmaCongrRight_mulSingle_eq_extendDomain
    [DecidableEq I] {β : I → Type*}
    (σ : ∀ i, Perm (β i)) (i : I) :
    Perm.sigmaCongrRight (Pi.mulSingle i (σ i)) = (σ i).extendDomain (eComp i)
      := by
  apply Equiv.ext
  intro ⟨j, b⟩
  by_cases hij : j = i
  · subst hij
    simp only [Equiv.sigmaCongrRight_apply, Pi.mulSingle_eq_same]
    symm
    change ((σ j).extendDomain (eComp j (β := β))) ⟨j, b⟩ = ⟨j, (σ j) b⟩
    have : ⟨j, b⟩ = (↑((eComp j (β := β)) b) : Σ k, β k) := rfl
    conv_lhs => rw [this, Perm.extendDomain_apply_image]
    simp [eComp]
  · -- Both sides fix ⟨j, b⟩ since j ≠ i
    have lhs : Perm.sigmaCongrRight (Pi.mulSingle i (σ i)) ⟨j, b⟩ = ⟨j, b⟩ := by
      simp only [Equiv.sigmaCongrRight_apply]
      congr 1
      rw [mulSingle_perm_eq_one hij, Perm.one_apply]
    have rhs : ((σ i).extendDomain (eComp i (β := β))) ⟨j, b⟩ = ⟨j, b⟩ :=
      Perm.extendDomain_apply_not_subtype _ _ hij
    rw [lhs, rhs]

/-- Permutations obtained from `Pi.mulSingle` at different indices are
disjoint. -/
private theorem disjoint_sigmaCongrRight_mulSingle
    [DecidableEq I] {β : I → Type*}
    (σ : ∀ i, Perm (β i)) {i j : I} (hij : i ≠ j) :
    Perm.Disjoint (Perm.sigmaCongrRight (Pi.mulSingle i (σ i)))
      (Perm.sigmaCongrRight (Pi.mulSingle j (σ j))) := by
  intro ⟨k, b⟩
  simp only [Equiv.sigmaCongrRight_apply]
  by_cases hki : k = i <;> by_cases hkj : k = j
  · exact absurd (hki.symm.trans hkj) hij
  · right; congr 1; rw [mulSingle_perm_eq_one hkj, Perm.one_apply]
  · left; congr 1; rw [mulSingle_perm_eq_one hki, Perm.one_apply]
  · left; congr 1; rw [mulSingle_perm_eq_one hki, Perm.one_apply]

set_option backward.isDefEq.respectTransparency false in
/-- `sigmaCongrRight σ` decomposes as a `noncommProd` over indices. -/
private theorem sigmaCongrRight_eq_noncommProd
    [DecidableEq I] [Fintype I] {β : I → Type*}
    (σ : ∀ i, Perm (β i)) :
    Perm.sigmaCongrRight σ =
      univ.noncommProd (fun i => Perm.sigmaCongrRight (Pi.mulSingle i (σ i)))
        (fun _i _ _j _ hij =>
          (disjoint_sigmaCongrRight_mulSingle σ hij).commute) := by
  have h := Finset.noncommProd_mulSingle σ
  apply_fun (sigmaCongrRightHom β) at h
  rw [Finset.map_noncommProd] at h
  exact h.symm

/-- A fibrewise permutation's cycle type is the sum of the fibres':
no cycle crosses between fibres. -/
theorem cycleType_sigmaCongrRight {I : Type*} [DecidableEq I] [Fintype I]
    {β : I → Type*} [∀ i, DecidableEq (β i)] [∀ i, Fintype (β i)]
    (σ : ∀ i, Equiv.Perm (β i)) :
    (Equiv.Perm.sigmaCongrRight σ).cycleType = ∑ i, (σ i).cycleType := by
  rw [sigmaCongrRight_eq_noncommProd σ]
  rw [Equiv.Perm.Disjoint.cycleType_noncommProd
    (fun _i _ _j _ hij => disjoint_sigmaCongrRight_mulSingle σ hij)]
  congr 1
  ext i
  rw [sigmaCongrRight_mulSingle_eq_extendDomain σ i,
      Equiv.Perm.cycleType_extendDomain]

end RS

-- From RS.Classical.SchurTheory.ColourCycleSum
/-!
# Discharge of the cycle-type transport hypotheses

`cycleType_permCongr` and `cycleType_sigmaCongrRight` discharge
the `PermCongrCT` and `SigmaCT` hypotheses: the colour cycle sum
and the Frobenius formula for the Jacobi–Trudi character hold
unconditionally.
-/

namespace RS

open Finset

/-- Transport preserves cycle type, discharging the colour cycle
sum's hypothesis. -/
theorem permCongrCT : PermCongrCT :=
  fun _ _ _ _ _ _ e σ => cycleType_permCongr e σ

/-- And so does the fibrewise congruence, discharging the Frobenius
formula's. -/
theorem sigmaCT : SigmaCT :=
  fun _ _ _ _ _ _ σ => cycleType_sigmaCongrRight σ

open scoped Classical in
/-- **The Frobenius formula for the Jacobi–Trudi character**,
unconditionally: its normalized cycle-weighted sum is the
Jacobi–Trudi determinant. -/
theorem jtChar_frobenius' (μ : YoungDiagram) (t : ℕ → ℂ) :
    ((μ.card.factorial : ℂ))⁻¹ *
        ∑ π : Equiv.Perm (Fin μ.card),
          jtChar μ π * cycleProd t π =
      diagramSchur μ t :=
  jtChar_frobenius permCongrCT sigmaCT μ t

end RS

-- From RS.Classical.SymFun.DeltaSeq
/-!
# The delta power-sum sequence

At the sequence `t₀ = (1, 0, 0, …)` the completed cycle weight is
the identity indicator and the complete homogeneous values are
inverse factorials; the Frobenius formula then evaluates the
Jacobi–Trudi character degree as `n!` times the Jacobi–Trudi
determinant at `t₀`.
-/

namespace RS

open Finset

/-- The delta power-sum sequence. -/
noncomputable def deltaSeq : ℕ → ℂ :=
  fun c => if c = 1 then 1 else 0

/-- The delta sequence's first value is `1`. -/
@[simp]
theorem deltaSeq_one : deltaSeq 1 = 1 := by
  rw [deltaSeq, if_pos rfl]

/-- Complete homogeneous values of the delta sequence are inverse
factorials. -/
theorem newtonH_deltaSeq (d : ℕ) :
    newtonH deltaSeq d = ((d.factorial : ℂ))⁻¹ := by
  induction d with
  | zero =>
    rw [newtonH_zero, Nat.factorial_zero, Nat.cast_one, inv_one]
  | succ d ih =>
    rw [newtonH]
    rw [Finset.sum_eq_single 0
      (fun i _ hi => by
        rw [show deltaSeq (i + 1) = 0 from by
          rw [deltaSeq, if_neg (by omega)]]
        rw [zero_mul])
      (fun h => absurd (Finset.mem_range.mpr (by omega)) h)]
    rw [show deltaSeq (0 + 1) = 1 from by
      rw [deltaSeq]
      norm_num]
    rw [Nat.sub_zero, one_mul, ih]
    rw [Nat.factorial_succ]
    push_cast
    rw [mul_inv]

/-- The completed cycle weight of the delta sequence is the
identity indicator. -/
theorem cycleProd_deltaSeq {n : ℕ} (π : Equiv.Perm (Fin n)) :
    cycleProd deltaSeq π = if π = 1 then 1 else 0 := by
  rw [cycleProd, deltaSeq_one, one_pow, mul_one]
  by_cases hπ : π = 1
  · rw [if_pos hπ, hπ, Equiv.Perm.cycleType_one,
      Multiset.map_zero, Multiset.prod_zero]
  · rw [if_neg hπ]
    have hne : π.cycleType ≠ 0 := by
      intro hc
      exact hπ (Equiv.Perm.cycleType_eq_zero.mp hc)
    obtain ⟨c, hc⟩ := Multiset.exists_mem_of_ne_zero hne
    refine Multiset.prod_eq_zero ?_
    rw [Multiset.mem_map]
    refine ⟨c, hc, ?_⟩
    rw [deltaSeq, if_neg]
    have := Equiv.Perm.two_le_of_mem_cycleType hc
    omega

/-- **The degree evaluation**: the Jacobi–Trudi character degree
is `n!` times the Jacobi–Trudi determinant at the delta
sequence. -/
theorem jtChar_one_eq (μ : YoungDiagram) :
    jtChar μ 1 = (μ.card.factorial : ℂ) * diagramSchur μ deltaSeq := by
  have h := jtChar_frobenius' μ deltaSeq
  rw [Finset.sum_congr rfl (fun π (_ : π ∈ Finset.univ) => by
    rw [cycleProd_deltaSeq π])] at h
  rw [Finset.sum_eq_single 1
    (fun π _ hπ => by rw [if_neg hπ, mul_zero])
    (fun hmem => absurd (Finset.mem_univ _) hmem)] at h
  rw [if_pos rfl, mul_one] at h
  have hfac : ((μ.card.factorial : ℂ)) ≠ 0 := by
    exact_mod_cast Nat.factorial_ne_zero μ.card
  field_simp at h
  rw [h]

end RS

-- From RS.Classical.SymFun.DescVandermonde
/-!
# Determinant of the descending-Pochhammer evaluation matrix

The determinant of the matrix whose `(i, j)` entry is
`(descPochhammer ℂ j).eval (y i)` is the Vandermonde product
`∏ i, ∏ j ∈ Ioi i, (y j - y i)`.

This follows from the Mathlib theorem
`det_eval_matrixOfPolynomials_eq_det_vandermonde` applied to
the descending Pochhammer polynomials (which are monic of the
correct degree) combined with `det_vandermonde`.
-/

open Polynomial Matrix Finset

namespace RS

/-- The descending-Pochhammer evaluation matrix has the Vandermonde
determinant, the Pochhammers being monic of the right degrees. -/
theorem det_descPochhammer_eval {k : ℕ} (y : Fin k → ℂ) :
    (Matrix.of fun i j : Fin k =>
      (descPochhammer ℂ (j : ℕ)).eval (y i)).det =
    ∏ i : Fin k, ∏ j ∈ Finset.Ioi i, (y j - y i) := by
  rw [← det_vandermonde y]
  exact (det_eval_matrixOfPolynomials_eq_det_vandermonde y
    (fun j => descPochhammer ℂ (j : ℕ))
    (fun i => descPochhammer_natDegree (R := ℂ) (i : ℕ))
    (fun i => monic_descPochhammer (R := ℂ) (i : ℕ))).symm

end RS

-- From RS.Classical.SymFun.DimFormula
/-!
# The exact dimension determinant

Row-normalizing the Jacobi–Trudi determinant at the delta sequence
by the staircase factorials turns its entries into descending
Pochhammer evaluations; reversing both indices removes all signs
and evaluates the determinant as a manifestly positive Vandermonde
product of staircase differences.
-/

namespace RS

open Finset

/-- The staircase exponents of a diagram over its own row count. -/
noncomputable def eStair (μ : YoungDiagram)
    (i : Fin μ.rowLens.length) : ℕ :=
  μ.rowLens.get i + ((μ.rowLens.length - 1) - (i : ℕ))

/-- **The row-normalized dimension determinant**: the Jacobi–Trudi
determinant at the delta sequence times the staircase factorials
is the Vandermonde product of the staircase differences. -/
theorem diagramSchur_delta_mul (μ : YoungDiagram) :
    diagramSchur μ deltaSeq *
      ∏ i : Fin μ.rowLens.length, ((eStair μ i).factorial : ℂ) =
    ∏ i : Fin μ.rowLens.length, ∏ j ∈ Finset.Ioi i,
      (((eStair μ (Fin.revPerm j)) : ℂ) -
        ((eStair μ (Fin.revPerm i)) : ℂ)) := by
  classical
  set k := μ.rowLens.length with hk
  -- entrywise normalization
  have hentry : ∀ i j : Fin k,
      ((eStair μ i).factorial : ℂ) *
        newtonHZ deltaSeq
          ((μ.rowLens.get i : ℤ) + (j : ℕ) - (i : ℕ)) =
      (descPochhammer ℂ ((k - 1) - (j : ℕ))).eval
        ((eStair μ i : ℕ) : ℂ) := by
    intro i j
    have hi := i.isLt
    have hj := j.isLt
    have hE : eStair μ i =
        μ.rowLens.get i + ((k - 1) - (i : ℕ)) := rfl
    rw [descPochhammer_eval_eq_descFactorial]
    by_cases hpos :
        0 ≤ (μ.rowLens.get i : ℤ) + (j : ℕ) - (i : ℕ)
    · have harg : ((μ.rowLens.get i : ℤ) + (j : ℕ) -
          (i : ℕ)).toNat =
          eStair μ i - ((k - 1) - (j : ℕ)) := by
        rw [hE]
        omega
      have hle : (k - 1) - (j : ℕ) ≤ eStair μ i := by
        rw [hE]
        omega
      rw [newtonHZ, if_pos hpos, harg, newtonH_deltaSeq]
      have hfac := Nat.factorial_mul_descFactorial hle
      have hcast : ((eStair μ i - ((k - 1) - (j : ℕ))).factorial :
          ℂ) * ((eStair μ i).descFactorial
            ((k - 1) - (j : ℕ)) : ℂ) =
          ((eStair μ i).factorial : ℂ) := by
        exact_mod_cast congrArg (Nat.cast (R := ℂ)) hfac
      have hne : (((eStair μ i - ((k - 1) - (j : ℕ))).factorial :
          ℕ) : ℂ) ≠ 0 := by
        exact_mod_cast Nat.factorial_ne_zero _
      rw [← div_eq_mul_inv, div_eq_iff hne]
      linear_combination -hcast
    · rw [newtonHZ, if_neg hpos, mul_zero]
      have hlt : eStair μ i < (k - 1) - (j : ℕ) := by
        rw [hE]
        omega
      rw [Nat.descFactorial_eq_zero_iff_lt.mpr hlt]
      rw [Nat.cast_zero]
  -- normalize the determinant
  have h1 : (∏ i : Fin k, ((eStair μ i).factorial : ℂ)) *
      diagramSchur μ deltaSeq =
      (Matrix.of fun i j : Fin k =>
        (descPochhammer ℂ ((k - 1) - (j : ℕ))).eval
          ((eStair μ i : ℕ) : ℂ)).det := by
    rw [diagramSchur, schurDet]
    rw [← Matrix.det_mul_column
      (fun i => ((eStair μ i).factorial : ℂ))]
    congr 1
    refine Matrix.ext fun i j => ?_
    rw [Matrix.of_apply, Matrix.of_apply]
    exact hentry i j
  -- reverse both indices
  have h2 : (Matrix.of fun i j : Fin k =>
      (descPochhammer ℂ ((k - 1) - (j : ℕ))).eval
        ((eStair μ i : ℕ) : ℂ)).det =
      (Matrix.of fun i j : Fin k =>
        (descPochhammer ℂ (j : ℕ)).eval
          ((eStair μ (Fin.revPerm i) : ℕ) : ℂ)).det := by
    rw [← Matrix.det_submatrix_equiv_self
      (Fin.revPerm : Equiv.Perm (Fin k))]
    congr 1
    refine Matrix.ext fun i j => ?_
    rw [Matrix.submatrix_apply, Matrix.of_apply, Matrix.of_apply]
    congr 2
    have hj := j.isLt
    have hrev : ((Fin.revPerm j : Fin k) : ℕ) =
        k - ((j : ℕ) + 1) := Fin.val_rev j
    omega
  rw [mul_comm] at h1
  rw [h1, h2, det_descPochhammer_eval]

end RS

-- From RS.Classical.SchurTheory.RegularTrace
/-!
# The trace of left multiplication on a group algebra

Left multiplication by `y` on `ℂ[G]` has trace `|G| · y 1` — the
regular character.  Combined with rank-equals-trace for
idempotents this computes block dimensions without any
decomposition theory.
-/

namespace RS

open Finset LinearMap Module

variable {G : Type*}

/-- **The regular trace**: left multiplication by `y` has trace
`|G| · y 1`. -/
theorem trace_mulLeft [Group G] [Fintype G] [DecidableEq G]
    (y : MonoidAlgebra ℂ G) :
    LinearMap.trace ℂ (MonoidAlgebra ℂ G) (mulLeft ℂ y) =
      (Fintype.card G : ℂ) * y.coeff 1 := by
  classical
  rw [trace_eq_matrix_trace ℂ (MonoidAlgebra.basis G ℂ)]
  rw [Matrix.trace]
  rw [Finset.sum_congr rfl (fun g (_ : g ∈ Finset.univ) => show
      (toMatrix (MonoidAlgebra.basis G ℂ) (MonoidAlgebra.basis G ℂ)
        (mulLeft ℂ y)).diag g = y.coeff 1 from by
    rw [Matrix.diag_apply, toMatrix_apply, mulLeft_apply,
      MonoidAlgebra.basis_apply]
    rw [show ((MonoidAlgebra.basis G ℂ).repr
        (y * MonoidAlgebra.single g 1)) g =
      (y * MonoidAlgebra.single g 1).coeff g from rfl]
    rw [show (y * MonoidAlgebra.single g (1 : ℂ)).coeff g =
        y.coeff (g * g⁻¹) * 1 from
      MonoidAlgebra.coeff_mul_single_apply y 1 g g]
    rw [mul_inv_cancel, mul_one])]
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]

/-- Rank of an idempotent multiplication equals the regular
trace: the block dimension formula. -/
theorem finrank_range_mulLeft [Group G] [Fintype G] [DecidableEq G]
    (y : MonoidAlgebra ℂ G)
    (hy : y * y = y) :
    (Module.finrank ℂ (LinearMap.range (mulLeft ℂ y)) : ℂ) =
      (Fintype.card G : ℂ) * y.coeff 1 := by
  classical
  have hproj : IsProj (LinearMap.range (mulLeft ℂ y))
      (mulLeft ℂ y) := by
    constructor
    · intro z
      exact LinearMap.mem_range_self _ z
    · rintro z ⟨w, rfl⟩
      rw [mulLeft_apply, mulLeft_apply, ← mul_assoc, hy]
  rw [← hproj.trace, trace_mulLeft]

end RS

-- From RS.Classical.SchurTheory.CentralElem
/-!
# Class functions give central elements

The group-algebra element attached to a conjugation-invariant
coefficient function is central — pure coefficient algebra, no
representation theory.
-/

namespace RS

open Finset

variable {G : Type*}

/-- The group-algebra element attached to a coefficient
function. -/
noncomputable def classElem [Group G] [Fintype G]
    (c : G → ℂ) : MonoidAlgebra ℂ G :=
  ∑ g : G, c g • MonoidAlgebra.single g 1

/-- The element built from a coefficient function has exactly those
coefficients. -/
theorem classElem_coeff [Group G] [Fintype G] [DecidableEq G]
    (c : G → ℂ) (k : G) :
    (classElem c).coeff k = c k := by
  classical
  rw [classElem]
  rw [show ((∑ g : G, c g • MonoidAlgebra.single g 1).coeff k) =
    ∑ g : G, (c g • MonoidAlgebra.single g (1 : ℂ)).coeff k from by
      rw [MonoidAlgebra.coeff_sum]
      exact Finsupp.finsetSum_apply _ _ _]
  rw [Finset.sum_congr rfl (fun g _ => show
      (c g • MonoidAlgebra.single g (1 : ℂ)).coeff k =
      if g = k then c g else 0 from by
    rw [show (c g • MonoidAlgebra.single g (1 : ℂ)).coeff k =
        c g • (MonoidAlgebra.single g (1 : ℂ)).coeff k from
      MonoidAlgebra.coeff_smul_apply (c g) _ k]
    rw [show (MonoidAlgebra.single g (1 : ℂ)).coeff k =
      if g = k then 1 else 0 from Finsupp.single_apply]
    by_cases h : g = k <;> simp [h])]
  rw [Finset.sum_ite_eq' Finset.univ k c]
  rw [if_pos (Finset.mem_univ k)]

/-- **Class functions give central elements.** -/
theorem classElem_mul_comm [Group G] [Fintype G] [DecidableEq G]
    (c : G → ℂ)
    (hc : ∀ g h : G, c (h * g * h⁻¹) = c g)
    (y : MonoidAlgebra ℂ G) :
    classElem c * y = y * classElem c := by
  induction y using MonoidAlgebra.induction_on with
  | «of» m =>
    refine MonoidAlgebra.coeff_injective ?_
    ext k
    show (classElem c * MonoidAlgebra.of ℂ G m).coeff k =
      (MonoidAlgebra.of ℂ G m * classElem c).coeff k
    rw [show MonoidAlgebra.of ℂ G m =
      MonoidAlgebra.single m (1 : ℂ) from rfl]
    rw [show (classElem c * MonoidAlgebra.single m (1 : ℂ)).coeff k =
        (classElem c).coeff (k * m⁻¹) * 1 from
      MonoidAlgebra.coeff_mul_single_apply (classElem c) 1 m k,
      show (MonoidAlgebra.single m (1 : ℂ) * classElem c).coeff k =
        1 * (classElem c).coeff (m⁻¹ * k) from
      MonoidAlgebra.coeff_single_mul_apply (classElem c) 1 m k]
    rw [classElem_coeff, classElem_coeff, mul_one, one_mul]
    have := hc (k * m⁻¹) m⁻¹
    rw [show m⁻¹ * (k * m⁻¹) * m⁻¹⁻¹ = m⁻¹ * k from by group] at this
    exact this.symm
  | add a b ha hb => rw [mul_add, add_mul, ha, hb]
  | smul r a ha => rw [mul_smul_comm, smul_mul_assoc, ha]

end RS

-- From RS.Classical.SchurTheory.SchurAction
/-!
# Schur scalarity for commuting endomorphisms

Over ℂ, an endomorphism of a finite-dimensional irreducible
representation commuting with the group action is scalar: it has
an eigenvalue, and the eigenspace is an invariant subspace.  The
image of a class-function element under a representation commutes
with the action, so it acts as a scalar on every irreducible.
-/

namespace RS

open Finset LinearMap

variable {G V : Type*}

/-- Irreducibility, spelled invariant-submodule-theoretically. -/
def IsIrredRep [Group G] [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V) : Prop :=
  Nontrivial V ∧
    ∀ p : Submodule ℂ V,
      (∀ (g : G) (v : V), v ∈ p → ρ g v ∈ p) → p = ⊥ ∨ p = ⊤

/-- **Schur scalarity**: a commuting endomorphism of an
irreducible representation is scalar. -/
theorem commuting_scalar
    [Group G] [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
    {ρ : Representation ℂ G V}
    (hirr : IsIrredRep ρ) (T : Module.End ℂ V)
    (hT : ∀ g : G, T ∘ₗ (ρ g : V →ₗ[ℂ] V) =
      (ρ g : V →ₗ[ℂ] V) ∘ₗ T) :
    ∃ c : ℂ, T = c • LinearMap.id := by
  have : Nontrivial V := hirr.1
  obtain ⟨c, hc⟩ := Module.End.exists_eigenvalue T
  refine ⟨c, ?_⟩
  have hker : LinearMap.ker (T - c • LinearMap.id) ≠ ⊥ := by
    intro hbot
    obtain ⟨v, hv⟩ := hc.exists_hasEigenvector
    have hmem : v ∈ LinearMap.ker (T - c • LinearMap.id) := by
      rw [LinearMap.mem_ker, LinearMap.sub_apply,
        LinearMap.smul_apply, LinearMap.id_apply]
      rw [hv.apply_eq_smul]
      exact sub_self _
    rw [hbot, Submodule.mem_bot] at hmem
    exact hv.2 hmem
  have hinv : ∀ (g : G) (v : V),
      v ∈ LinearMap.ker (T - c • LinearMap.id) →
      ρ g v ∈ LinearMap.ker (T - c • LinearMap.id) := by
    intro g v hv
    rw [LinearMap.mem_ker] at hv ⊢
    rw [LinearMap.sub_apply, LinearMap.smul_apply,
      LinearMap.id_apply] at hv ⊢
    have hTg := congrFun (congrArg (fun (f : V →ₗ[ℂ] V) =>
      (f : V → V)) (hT g)) v
    simp only [LinearMap.coe_comp, Function.comp_apply] at hTg
    rw [hTg]
    rw [show T v = c • v from by
      have := hv
      linear_combination (norm := module) this]
    rw [map_smul]
    exact sub_self _
  rcases hirr.2 _ hinv with hbot | htop
  · exact absurd hbot hker
  · have : T - c • LinearMap.id = 0 := by
      apply LinearMap.ext
      intro v
      have hv : v ∈ LinearMap.ker (T - c • LinearMap.id) := by
        rw [htop]; exact Submodule.mem_top
      rw [LinearMap.mem_ker] at hv
      rw [hv]; rfl
    have h2 := congrArg (fun (f : Module.End ℂ V) =>
      f + c • LinearMap.id) this
    simpa using h2

/-- The image of a class-function element commutes with the
action. -/
theorem asAlgebraHom_classElem_comm
    [Group G] [Fintype G] [DecidableEq G] [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V)
    (c : G → ℂ) (hc : ∀ g h : G, c (h * g * h⁻¹) = c g) (g : G) :
    (ρ.asAlgebraHom (classElem c)) ∘ₗ (ρ g : V →ₗ[ℂ] V) =
      (ρ g : V →ₗ[ℂ] V) ∘ₗ ρ.asAlgebraHom (classElem c) := by
  have h1 : ρ.asAlgebraHom (classElem c * MonoidAlgebra.single g 1) =
      ρ.asAlgebraHom (MonoidAlgebra.single g 1 * classElem c) := by
    rw [classElem_mul_comm c hc]
  rw [map_mul, map_mul] at h1
  rw [show (ρ.asAlgebraHom (MonoidAlgebra.single g 1) :
      V →ₗ[ℂ] V) = (ρ g : V →ₗ[ℂ] V) from by
    rw [Representation.asAlgebraHom_single, one_smul]] at h1
  exact h1

/-- **Scalar action**: a class-function element acts as a scalar
on every irreducible representation. -/
theorem asAlgebraHom_classElem_scalar
    [Group G] [Fintype G] [DecidableEq G] [AddCommGroup V] [Module ℂ V]
    [FiniteDimensional ℂ V]
    {ρ : Representation ℂ G V}
    (hirr : IsIrredRep ρ) (c : G → ℂ)
    (hc : ∀ g h : G, c (h * g * h⁻¹) = c g) :
    ∃ z : ℂ, ρ.asAlgebraHom (classElem c) = z • LinearMap.id :=
  commuting_scalar hirr _ (asAlgebraHom_classElem_comm ρ c hc)

end RS

-- From RS.Classical.SchurTheory.ScalarTrace
/-!
# Identifying the Schur scalar by its trace

The scalar through which a class-function element acts on an
irreducible representation is determined by the character pairing:
`z · dim V = ∑ g, c g · χ_ρ(g)`.
-/

namespace RS

open Finset LinearMap

variable {G V : Type*}

/-- The trace of the action of a class element is the character
pairing. -/
theorem trace_asAlgebraHom_classElem
    [Group G] [Fintype G] [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V)
    (c : G → ℂ) :
    LinearMap.trace ℂ V (ρ.asAlgebraHom (classElem c)) =
      ∑ g : G, c g * ρ.character g := by
  rw [classElem, map_sum]
  rw [show (LinearMap.trace ℂ V)
      (∑ g : G, ρ.asAlgebraHom (c g • MonoidAlgebra.single g 1)) =
    ∑ g : G, LinearMap.trace ℂ V
      (ρ.asAlgebraHom (c g • MonoidAlgebra.single g 1)) from
    map_sum _ _ _]
  refine Finset.sum_congr rfl fun g _ => ?_
  rw [map_smul, map_smul, smul_eq_mul]
  congr 1
  rw [show (ρ.asAlgebraHom (MonoidAlgebra.single g 1) :
      V →ₗ[ℂ] V) = (ρ g : V →ₗ[ℂ] V) from by
    rw [Representation.asAlgebraHom_single, one_smul]]
  rfl

/-- **The identified scalar action**: a class-function element
acts on an irreducible representation as the character-pairing
scalar divided by the dimension. -/
theorem classElem_scalar_eq
    [Group G] [Fintype G] [DecidableEq G] [AddCommGroup V] [Module ℂ V]
    [FiniteDimensional ℂ V]
    {ρ : Representation ℂ G V}
    (hirr : IsIrredRep ρ) (c : G → ℂ)
    (hc : ∀ g h : G, c (h * g * h⁻¹) = c g) :
    ρ.asAlgebraHom (classElem c) =
      ((∑ g : G, c g * ρ.character g) /
        (Module.finrank ℂ V : ℂ)) • LinearMap.id := by
  obtain ⟨z, hz⟩ := asAlgebraHom_classElem_scalar hirr c hc
  have htr := trace_asAlgebraHom_classElem ρ c
  rw [hz] at htr ⊢
  rw [map_smul, trace_id, smul_eq_mul] at htr
  have : Nontrivial V := hirr.1
  have hdim : (Module.finrank ℂ V : ℂ) ≠ 0 :=
    Nat.cast_ne_zero.mpr Module.finrank_pos.ne'
  congr 1
  rw [eq_div_iff hdim]
  linear_combination htr

end RS

-- From RS.Classical.SchurTheory.KillSimples
/-!
# The faithfulness trick

An element of the group algebra that kills every simple submodule
of the regular module is zero: by Maschke the regular module is a
supremum of simple submodules, so `1` decomposes as a finite sum
of elements of simples, and left multiplication kills each
summand.
-/

namespace RS

open Finset

variable {G : Type*}

/-- **The faithfulness trick**: killing every simple submodule of
the regular module forces vanishing. -/
theorem eq_zero_of_kills_simples [Group G] [Fintype G]
    (x : MonoidAlgebra ℂ G)
    (hx : ∀ S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G),
      IsSimpleModule (MonoidAlgebra ℂ G) S →
      ∀ s ∈ S, x * s = 0) :
    x = 0 := by
  classical
  have : NeZero ((Nat.card G : ℂ)) := ⟨by
    rw [Nat.card_eq_fintype_card]
    exact_mod_cast Fintype.card_ne_zero⟩
  have htop := IsSemisimpleModule.sSup_simples_eq_top
    (R := MonoidAlgebra ℂ G) (M := MonoidAlgebra ℂ G)
  have h1 : (1 : MonoidAlgebra ℂ G) ∈
      sSup {m : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G) |
        IsSimpleModule (MonoidAlgebra ℂ G) m} := by
    rw [htop]
    trivial
  rw [sSup_eq_iSup'] at h1
  rw [Submodule.mem_iSup_iff_exists_finsupp] at h1
  obtain ⟨f, hf, hsum⟩ := h1
  have hx1 : x * 1 = 0 := by
    rw [← hsum]
    rw [Finsupp.sum, Finset.mul_sum]
    refine Finset.sum_eq_zero fun S _ => ?_
    exact hx S.1 S.2 (f S) (hf S)
  rw [mul_one] at hx1
  exact hx1

end RS

-- From RS.Classical.SchurTheory.BlockKill
/-!
# Kill criteria for the block development

Vanishing of the `ofModule` action is elementwise annihilation;
intertwiners commute with the whole algebra action, so
annihilation transports along equivalences of representations.
-/

namespace RS

open Finset LinearMap

variable {G : Type*}

/-- An intertwiner commutes with the algebra action. -/
theorem intertwiner_comp_asAlgebraHom [Group G]
    {V W : Type*} [AddCommGroup V] [Module ℂ V]
    [AddCommGroup W] [Module ℂ W]
    {ρ : Representation ℂ G V} {σ : Representation ℂ G W}
    (f : V →ₗ[ℂ] W) (hf : ∀ g : G, f ∘ₗ (ρ g : V →ₗ[ℂ] V) =
      (σ g : W →ₗ[ℂ] W) ∘ₗ f) (y : MonoidAlgebra ℂ G) :
    f ∘ₗ ρ.asAlgebraHom y = σ.asAlgebraHom y ∘ₗ f := by
  induction y using MonoidAlgebra.induction_on with
  | «of» g =>
    rw [show MonoidAlgebra.of ℂ G g =
      MonoidAlgebra.single g (1 : ℂ) from rfl]
    rw [show (ρ.asAlgebraHom (MonoidAlgebra.single g 1) :
        V →ₗ[ℂ] V) = (ρ g : V →ₗ[ℂ] V) from by
      rw [Representation.asAlgebraHom_single, one_smul]]
    rw [show (σ.asAlgebraHom (MonoidAlgebra.single g 1) :
        W →ₗ[ℂ] W) = (σ g : W →ₗ[ℂ] W) from by
      rw [Representation.asAlgebraHom_single, one_smul]]
    exact hf g
  | add a b ha hb =>
    rw [map_add, map_add, LinearMap.comp_add, LinearMap.add_comp,
      ha, hb]
  | smul r a ha =>
    rw [map_smul, map_smul, LinearMap.comp_smul,
      LinearMap.smul_comp, ha]

end RS

-- From RS.Classical.SchurTheory.EndSum
/-!
# Constructive simplicity of endomorphism algebras

Every nonzero endomorphism of a finite-dimensional complex vector space
generates the full endomorphism algebra in the sense that it can be
"sandwiched" to produce the identity: there exist endomorphisms
`U i`, `W i` such that `∑ i, U i * A * W i = 1`.
-/

namespace RS

open Module in
/-- **The sandwich identity**: a nonzero endomorphism generates the
identity as a finite sum of two-sided products. -/
theorem exists_sum_conj_eq_one {V : Type*} [AddCommGroup V]
    [Module ℂ V] [FiniteDimensional ℂ V]
    (A : Module.End ℂ V) (hA : A ≠ 0) :
    ∃ (n : ℕ) (U W : Fin n → Module.End ℂ V),
      ∑ i, U i * A * W i = 1 := by
  -- Since A ≠ 0, pick v with A v ≠ 0
  have hAne : ∃ v, A v ≠ 0 := by
    by_contra h
    push Not at h
    exact hA (LinearMap.ext h)
  obtain ⟨v, hv⟩ := hAne
  -- Get a dual functional φ with φ (A v) = 1
  obtain ⟨φ, hφ⟩ := Projective.exists_dual_eq_one ℂ hv
  -- Get a finite basis
  set d := finrank ℂ V
  set b := Module.finBasis ℂ V
  -- Define W j : y ↦ (b.coord j y) • v  and  U j : y ↦ φ y • b j
  refine ⟨d, fun j => φ.smulRight (b j), fun j => (b.coord j).smulRight v, ?_⟩
  -- Show ∑ j, U j * A * W j = 1
  ext y
  simp only [LinearMap.sum_apply, Module.End.mul_apply,
    LinearMap.smulRight_apply,
    Basis.coord_apply, Module.End.one_apply, map_smul, hφ, smul_smul, mul_one]
  exact b.sum_repr y

end RS

-- From RS.Classical.SchurTheory.NativeAction
/-!
# The native simple-submodule representation

The representation of a simple submodule of the regular module,
carried on the canonically-instanced restricted-scalars subtype
via `Representation.ofModule'`: the algebra action is
definitionally scalar multiplication, so no transparency options
and no equivalence transport are needed.
-/

namespace RS

open Finset LinearMap

variable {G : Type*}

/-- The canonically-instanced carrier. -/
abbrev subCarrier
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) :
    Type _ :=
  ↥(S.restrictScalars ℂ)

/-- The submodule carries the group-algebra action, definitionally
by scalar multiplication. -/
noncomputable instance
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) :
    Module (MonoidAlgebra ℂ G)
    (subCarrier S) :=
  inferInstanceAs (Module (MonoidAlgebra ℂ G) ↥S)

/-- The complex and group-algebra actions agree on scalars. -/
instance [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) :
    IsScalarTower ℂ (MonoidAlgebra ℂ G) (subCarrier S) where
  smul_assoc z y m := by
    apply Subtype.ext
    show ((z • y) • (m : MonoidAlgebra ℂ G)) =
      z • (y • (m : MonoidAlgebra ℂ G))
    rw [smul_assoc]

/-- The native representation of a submodule of the regular
module. -/
noncomputable def rhoS
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) :
    Representation ℂ G (subCarrier S) :=
  Representation.ofModule' (k := ℂ) (G := G) (subCarrier S)

/-- The algebra action of the native representation is scalar
multiplication. -/
theorem rhoS_asAlgebraHom_apply
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (y : MonoidAlgebra ℂ G)
    (m : subCarrier S) :
    (rhoS S).asAlgebraHom y m = y • m := by
  rw [rhoS, Representation.asAlgebraHom_def,
    Representation.ofModule']
  rw [Equiv.apply_symm_apply]
  rfl

/-- Its group action is scalar multiplication by the group
element. -/
theorem rhoS_apply
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (g : G) (m : subCarrier S) :
    rhoS S g m = (MonoidAlgebra.single g (1 : ℂ)) • m := by
  have h := rhoS_asAlgebraHom_apply S
    (MonoidAlgebra.single g 1) m
  rw [show ((rhoS S).asAlgebraHom (MonoidAlgebra.single g 1)) m =
    rhoS S g m from by
    rw [Representation.asAlgebraHom_single, one_smul]] at h
  exact h

/-- The native representation of a simple submodule satisfies the
invariant-submodule irreducibility. -/
theorem isIrredRep_rhoS
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (hS : IsSimpleModule (MonoidAlgebra ℂ G) S) :
    IsIrredRep (rhoS S) := by
  constructor
  · -- Nontrivial
    have := IsSimpleModule.nontrivial (MonoidAlgebra ℂ G) S
    exact inferInstanceAs (Nontrivial ↥S)
  · intro p hp
    -- The invariant ℂ-subspace is a `ℂ[G]`-submodule.
    have hclosed : ∀ (y : MonoidAlgebra ℂ G) (m : subCarrier S),
        m ∈ p → y • m ∈ p := by
      intro y
      induction y using MonoidAlgebra.induction_on with
      | «of» g =>
        intro m hm
        have := hp g m hm
        rw [rhoS_apply] at this
        rw [show MonoidAlgebra.of ℂ G g =
          MonoidAlgebra.single g (1 : ℂ) from rfl]
        exact this
      | add a b ha hb =>
        intro m hm
        rw [add_smul]
        exact p.add_mem (ha m hm) (hb m hm)
      | smul r a ha =>
        intro m hm
        rw [smul_assoc]
        exact p.smul_mem r (ha m hm)
    -- Transfer to the simple lattice.
    set q : Submodule (MonoidAlgebra ℂ G) ↥S :=
      { carrier := (p : Set (subCarrier S))
        add_mem' := fun ha hb => p.add_mem ha hb
        zero_mem' := p.zero_mem
        smul_mem' := fun y {m} hm => hclosed y m hm } with hq
    rcases hS.eq_bot_or_eq_top q with hb | ht
    · left
      apply (Submodule.eq_bot_iff _).mpr
      intro m hm
      have : m ∈ q := hm
      rw [hb] at this
      exact this
    · right
      apply Submodule.eq_top_iff'.mpr
      intro m
      have : m ∈ q := by rw [ht]; trivial
      exact this

end RS

-- From RS.Classical.SchurTheory.NativeTable
/-!
# The native projector and its action table

Character, dimension, and normalized projector of a simple
submodule on the native carrier; the scalar action, the
orthogonality-evaluated action table, idempotency, centrality,
and the block rank.
-/

namespace RS

open Finset LinearMap

variable {G : Type*}

/-- The character of a submodule of the regular module. -/
noncomputable def nChar
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (g : G) : ℂ :=
  (rhoS S).character g

/-- The dimension of a submodule of the regular module. -/
noncomputable def nDim
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) : ℕ :=
  Module.finrank ℂ (subCarrier S)

/-- The normalized projector coefficient. -/
noncomputable def nCoeff [Group G] [Fintype G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) : G → ℂ :=
  fun g => ((nDim S : ℂ) / (Fintype.card G : ℂ)) * nChar S g⁻¹

/-- The normalized projector. -/
noncomputable def nProjector [Group G] [Fintype G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) :
    MonoidAlgebra ℂ G :=
  classElem (nCoeff S)

/-- The native projector's coefficient is a class function. -/
theorem nCoeff_classFun [Group G] [Fintype G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (g h : G) :
    nCoeff S (h * g * h⁻¹) = nCoeff S g := by
  rw [nCoeff, nCoeff]
  congr 1
  rw [show (h * g * h⁻¹)⁻¹ = h * g⁻¹ * h⁻¹ from by group]
  exact (rhoS S).char_conj g⁻¹ h

/-- Membership transfer to the restricted-scalars form. -/
theorem mem_subCarrier
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    {t : MonoidAlgebra ℂ G} (ht : t ∈ S) :
    t ∈ S.restrictScalars ℂ := ht

/-- **The native scalar action**: a class element multiplies each
element of a simple submodule by the character-pairing scalar. -/
theorem classElem_mul_mem_native [Group G] [Fintype G] [DecidableEq G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (hS : IsSimpleModule (MonoidAlgebra ℂ G) S)
    (c : G → ℂ) (hc : ∀ g h : G, c (h * g * h⁻¹) = c g)
    (t : MonoidAlgebra ℂ G) (ht : t ∈ S) :
    classElem c * t =
      ((∑ g : G, c g * nChar S g) / (nDim S : ℂ)) • t := by
  have hsc := classElem_scalar_eq (ρ := rhoS S)
    (isIrredRep_rhoS S hS) c hc
  have happ := congrFun (congrArg (fun (f : Module.End ℂ
      (subCarrier S)) => (f : subCarrier S → subCarrier S)) hsc)
    ⟨t, mem_subCarrier S ht⟩
  simp only [LinearMap.smul_apply, LinearMap.id_apply] at happ
  rw [rhoS_asAlgebraHom_apply] at happ
  have h2 := congrArg
    (fun v : subCarrier S => (v : MonoidAlgebra ℂ G)) happ
  rw [show ((classElem c • (⟨t, mem_subCarrier S ht⟩ :
      subCarrier S) : subCarrier S) : MonoidAlgebra ℂ G) =
    classElem c * t from rfl] at h2
  rw [h2]
  rfl

/-- The native representation of a simple submodule is
irreducible in the subrepresentation-lattice sense. -/
theorem rhoS_isIrreducible
    [Group G] (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (hS : IsSimpleModule (MonoidAlgebra ℂ G) S) :
    (rhoS S).IsIrreducible := by
  have hirr := isIrredRep_rhoS S hS
  have hnt : Nontrivial (Subrepresentation (rhoS S)) := by
    refine ⟨⟨⊥, ⊤, ?_⟩⟩
    have : Nontrivial (subCarrier S) := hirr.1
    intro hbt
    have h1 := congrArg Subrepresentation.toSubmodule hbt
    have h2 : (⊥ : Submodule ℂ (subCarrier S)) =
        (⊤ : Submodule ℂ (subCarrier S)) := h1
    obtain ⟨x, y, hxy⟩ := exists_pair_ne (subCarrier S)
    apply hxy
    have hx : x ∈ (⊥ : Submodule ℂ (subCarrier S)) := by
      rw [h2]; trivial
    have hy : y ∈ (⊥ : Submodule ℂ (subCarrier S)) := by
      rw [h2]; trivial
    rw [Submodule.mem_bot] at hx hy
    rw [hx, hy]
  refine ⟨?_⟩
  intro σ
  rcases hirr.2 σ.toSubmodule
    (fun g v hv => σ.apply_mem_toSubmodule g hv) with hb | ht
  · left
    apply Subrepresentation.toSubmodule_injective
    exact hb
  · right
    apply Subrepresentation.toSubmodule_injective
    exact ht

open scoped Classical in
/-- **The native action table**: the projector of a simple
submodule acts on each simple submodule as `1` or `0` by
equivalence. -/
theorem nProjector_mul_mem [Group G] [Fintype G] [DecidableEq G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (T : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (hS : IsSimpleModule (MonoidAlgebra ℂ G) S)
    (hT : IsSimpleModule (MonoidAlgebra ℂ G) T)
    (t : MonoidAlgebra ℂ G) (ht : t ∈ T) :
    nProjector S * t =
      (if Nonempty ((rhoS S).Equiv (rhoS T)) then (1 : ℂ) else 0)
        • t := by
  have := rhoS_isIrreducible S hS
  have := rhoS_isIrreducible T hT
  rw [nProjector, classElem_mul_mem_native T hT _
    (nCoeff_classFun S) t ht]
  congr 1
  have hcard0 : ((Nat.card G : ℂ)) ≠ 0 := by
    rw [Nat.card_eq_fintype_card]
    exact_mod_cast Fintype.card_ne_zero
  have : Invertible ((Nat.card G : ℂ)) := invertibleOfNonzero hcard0
  have horth := Representation.char_orthonormal (rhoS T) (rhoS S)
  have hcard : ((Nat.card G : ℂ)) ≠ 0 := by
    rw [Nat.card_eq_fintype_card]
    exact_mod_cast Fintype.card_ne_zero
  have hsum : (∑ g : G, nCoeff S g * nChar T g) =
      ((nDim S : ℂ) / (Fintype.card G : ℂ)) *
        ∑ g : G, (rhoS T).character g *
          (rhoS S).character g⁻¹ := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun g _ => ?_
    rw [nCoeff, nChar, nChar]
    ring
  have h2 : (∑ g : G, (rhoS T).character g *
      (rhoS S).character g⁻¹) =
      (Nat.card G : ℂ) *
        (if Nonempty ((rhoS S).Equiv (rhoS T)) then 1 else 0) := by
    rw [← horth, ← mul_assoc, mul_inv_cancel₀ hcard, one_mul]
  rw [hsum, h2]
  by_cases heq : Nonempty ((rhoS S).Equiv (rhoS T))
  · rw [if_pos heq]
    have hdim : nDim S = nDim T := by
      obtain ⟨e⟩ := heq
      exact e.toLinearEquiv.finrank_eq
    rw [hdim, Nat.card_eq_fintype_card, mul_one]
    have hd : ((nDim T : ℂ)) ≠ 0 := by
      have : Nontrivial (subCarrier T) :=
        (isIrredRep_rhoS T hT).1
      have h1 := Module.finrank_pos
        (R := ℂ) (M := subCarrier T)
      exact_mod_cast Nat.cast_ne_zero.mpr h1.ne'
    have hc : ((Fintype.card G : ℂ)) ≠ 0 := by
      exact_mod_cast Fintype.card_ne_zero
    field_simp
  · rw [if_neg heq]
    simp

open scoped Classical in
/-- **Idempotency of the native projector.** -/
theorem nProjector_idem [Group G] [Fintype G] [DecidableEq G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (hS : IsSimpleModule (MonoidAlgebra ℂ G) S) :
    nProjector S * nProjector S = nProjector S := by
  have hkill : ∀ T : Submodule (MonoidAlgebra ℂ G)
      (MonoidAlgebra ℂ G),
      IsSimpleModule (MonoidAlgebra ℂ G) T →
      ∀ t ∈ T, (nProjector S * nProjector S -
        nProjector S) * t = 0 := by
    intro T hT t ht
    rw [sub_mul, mul_assoc]
    rw [nProjector_mul_mem S T hS hT t ht]
    rw [mul_smul_comm, nProjector_mul_mem S T hS hT t ht]
    by_cases heq : Nonempty ((rhoS S).Equiv (rhoS T))
    · rw [if_pos heq, one_smul, one_smul, sub_self]
    · rw [if_neg heq]
      simp
  have h0 := eq_zero_of_kills_simples _ hkill
  exact sub_eq_zero.mp h0

/-- Centrality of the native projector. -/
theorem nProjector_central [Group G] [Fintype G] [DecidableEq G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (y : MonoidAlgebra ℂ G) :
    nProjector S * y = y * nProjector S :=
  classElem_mul_comm (nCoeff S) (nCoeff_classFun S) y

/-- The projector's coefficient at the identity. -/
theorem nProjector_coeff_one [Group G] [Fintype G] [DecidableEq G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)) :
    (nProjector S).coeff 1 =
      ((nDim S : ℂ) ^ 2) / (Fintype.card G : ℂ) := by
  rw [nProjector, classElem_coeff, nCoeff, inv_one]
  rw [nChar, Representation.char_one]
  rw [show Module.finrank ℂ (subCarrier S) = nDim S from rfl]
  ring

/-- **The native block rank.** -/
theorem nProjector_block_rank [Group G] [Fintype G] [DecidableEq G]
    (S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G))
    (hS : IsSimpleModule (MonoidAlgebra ℂ G) S) :
    Module.finrank ℂ
      (LinearMap.range (mulLeft ℂ (nProjector S))) =
      nDim S ^ 2 := by
  have h := finrank_range_mulLeft (nProjector S)
    (nProjector_idem S hS)
  rw [nProjector_coeff_one] at h
  have hc : ((Fintype.card G : ℂ)) ≠ 0 := by
    exact_mod_cast Fintype.card_ne_zero
  rw [mul_div_cancel₀ _ hc] at h
  exact_mod_cast h

end RS

-- From RS.Classical.SchurTheory.CharEquiv
/-!
# Character invariance under representation equivalence

The character of a representation is invariant under equivalence:
two equivalent representations have the same character at every
group element.  The corollary specialises this to the native
submodule representations `rhoS`.
-/

namespace RS

open Finset LinearMap

variable {G : Type*}

/-- Equivalent representations have the same character. -/
theorem character_of_equiv [Group G]
    {V W : Type*}
    [AddCommGroup V] [Module ℂ V] [AddCommGroup W] [Module ℂ W]
    [FiniteDimensional ℂ V] [FiniteDimensional ℂ W]
    {ρ : Representation ℂ G V} {σ : Representation ℂ G W}
    (e : ρ.Equiv σ) (g : G) :
    ρ.character g = σ.character g :=
  congr_fun (Representation.char_iso e) g

/-- Equivalent native representations have the same native
character. -/
theorem nChar_of_equiv [Group G] [Fintype G]
    {S T : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)}
    (e : (rhoS S).Equiv (rhoS T)) (g : G) :
    nChar S g = nChar T g := by
  unfold nChar
  exact character_of_equiv e g

end RS

-- From RS.Classical.SchurTheory.SimpleEmbed
/-!
# Every simple module embeds in the regular module

Every simple `ℂ[G]`-module is isomorphic (as a module) to a simple
submodule of the regular module `MonoidAlgebra ℂ G`.
-/

namespace RS

open LinearMap

variable {G : Type*}

/-- Every simple `ℂ[G]`-module is isomorphic to a simple submodule
of the regular module. -/
theorem exists_simple_submodule_linearEquiv [Group G] [Fintype G]
    (M : Type*) [AddCommGroup M] [Module (MonoidAlgebra ℂ G) M]
    (hM : IsSimpleModule (MonoidAlgebra ℂ G) M) :
    ∃ S : Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G),
      IsSimpleModule (MonoidAlgebra ℂ G) S ∧
      Nonempty (S ≃ₗ[MonoidAlgebra ℂ G] M) := by
  -- Pick a nonzero element m : M.
  have := IsSimpleModule.nontrivial (MonoidAlgebra ℂ G) M
  obtain ⟨m, hm⟩ := exists_ne (0 : M)
  -- The map φ : MonoidAlgebra ℂ G →ₗ[MonoidAlgebra ℂ G] M, x ↦ x • m.
  let φ : MonoidAlgebra ℂ G →ₗ[MonoidAlgebra ℂ G] M :=
    LinearMap.toSpanSingleton (MonoidAlgebra ℂ G) M m
  -- φ is surjective: its range is a nonzero submodule of the simple M, hence ⊤.
  have hφ_surj : Function.Surjective φ := by
    rw [← range_eq_top]
    have hne : range φ ≠ ⊥ := by
      rw [ne_eq, eq_bot_iff]
      intro h
      have h1 : φ 1 ∈ range φ := mem_range_self φ 1
      have h1bot := h h1
      rw [Submodule.mem_bot] at h1bot
      simp [φ, toSpanSingleton, LinearMap.smulRight] at h1bot
      exact hm h1bot
    rcases hM.eq_bot_or_eq_top (range φ) with h | h
    · exact absurd h hne
    · exact h
  -- The kernel K := ker φ.
  let K := ker φ
  -- By Maschke / semisimplicity, K has a complement S.
  have : NeZero ((Nat.card G : ℂ)) := ⟨by
    rw [Nat.card_eq_fintype_card]
    exact_mod_cast Fintype.card_ne_zero⟩
  have : IsSemisimpleModule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)
    := inferInstance
  obtain ⟨S, hcompl⟩ := exists_isCompl K
  -- Build the linear equivalence S ≃ₗ M.
  let e₁ : (MonoidAlgebra ℂ G ⧸ K) ≃ₗ[MonoidAlgebra ℂ G] M :=
    φ.quotKerEquivOfSurjective hφ_surj
  let e₂ : (MonoidAlgebra ℂ G ⧸ K) ≃ₗ[MonoidAlgebra ℂ G] S :=
    Submodule.quotientEquivOfIsCompl K S hcompl
  let e : S ≃ₗ[MonoidAlgebra ℂ G] M := e₂.symm.trans e₁
  -- S is simple because it is linearly equivalent to the simple module M.
  have hS : IsSimpleModule (MonoidAlgebra ℂ G) S :=
    IsSimpleModule.congr e
  exact ⟨S, hS, ⟨e⟩⟩

end RS

-- From RS.Classical.SchurTheory.CharDecomp
/-!
# Character decomposition into native characters

Every character of a finite-dimensional representation over ℂ
decomposes as a sum of native characters `nChar S g` for simple
submodules `S` of the regular module.
-/

namespace RS

open Finset LinearMap DirectSum

variable {G : Type*}

section Aux

/-- `ρ g` preserves every `MonoidAlgebra ℂ G`-submodule of `ρ.asModule`. -/
private theorem rho_mem_of_mem
    [Group G] {V : Type*} [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V)
    (U : Submodule (MonoidAlgebra ℂ G) ρ.asModule) (g : G)
    {v : ρ.asModule} (hv : v ∈ U) : ρ g v ∈ U := by
  have key : (MonoidAlgebra.single g (1 : ℂ)) • v ∈ U := U.smul_mem _ hv
  have heq : MonoidAlgebra.single g (1 : ℂ) • v = ρ g v := by
    rw [Representation.single_smul, one_smul]; rfl
  rw [← heq]; exact key

/-- The representation on a `MonoidAlgebra ℂ G`-submodule of `ρ.asModule`,
using the restrictScalars carrier. -/
private noncomputable def rhoSub
    [Group G] {V : Type*} [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V)
    (U : Submodule (MonoidAlgebra ℂ G) ρ.asModule) :
    Representation ℂ G ↥(U.restrictScalars ℂ) :=
  Representation.ofModule' (k := ℂ) (G := G) ↥(U.restrictScalars ℂ)

/-- The algebra action of `rhoSub` is scalar multiplication. -/
private theorem rhoSub_asAlgebraHom_apply
    [Group G] {V : Type*} [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V)
    (U : Submodule (MonoidAlgebra ℂ G) ρ.asModule)
    (y : MonoidAlgebra ℂ G) (m : ↥(U.restrictScalars ℂ)) :
    (rhoSub ρ U).asAlgebraHom y m = y • m := by
  rw [rhoSub, Representation.asAlgebraHom_def, Representation.ofModule']
  rw [Equiv.apply_symm_apply]
  rfl

/-- The `rhoSub` action at `g` coerces to `ρ g` on the ambient module. -/
private theorem rhoSub_val_eq
    [Group G] {V : Type*} [AddCommGroup V] [Module ℂ V]
    (ρ : Representation ℂ G V)
    (U : Submodule (MonoidAlgebra ℂ G) ρ.asModule)
    (g : G) (m : ↥(U.restrictScalars ℂ)) :
    (rhoSub ρ U g m : ρ.asModule) = ρ g (m : ρ.asModule) := by
  have h1 : rhoSub ρ U g m = (MonoidAlgebra.single g (1 : ℂ)) • m := by
    have h := rhoSub_asAlgebraHom_apply ρ U (MonoidAlgebra.single g 1) m
    rw [Representation.asAlgebraHom_single, one_smul] at h
    exact h
  rw [h1]
  show (MonoidAlgebra.single g (1 : ℂ)) • (m : ρ.asModule) = ρ g (m :
    ρ.asModule)
  rw [Representation.single_smul, one_smul]; rfl

end Aux

section Main

private theorem character_zero_of_finrank_zero {G : Type*} [Group G]
    {V : Type*} [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
    (ρ : Representation ℂ G V) (hd : Module.finrank ℂ V = 0) (g : G) :
    ρ.character g = 0 := by
  have hall : ∀ x : V, x = 0 := finrank_zero_iff_forall_zero.mp hd
  show (trace ℂ V) (ρ g) = 0
  rw [show (ρ g : V →ₗ[ℂ] V) = 0 from by ext v; exact hall _]
  exact map_zero _

set_option backward.isDefEq.respectTransparency false in
private theorem character_eq_sum_nChar_aux {G : Type*} [Group G] [Fintype G] :
    ∀ (n : ℕ) {V : Type*} [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V]
      (ρ : Representation ℂ G V),
      Module.finrank ℂ V ≤ n →
      ∃ (m : ℕ) (S : Fin m → Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)),
        (∀ i, IsSimpleModule (MonoidAlgebra ℂ G) (S i)) ∧
        ∀ g : G, ρ.character g = ∑ i, nChar (S i) g := by
  intro n
  induction n with
  | zero =>
    intro V _ _ _ ρ hn
    exact ⟨0, Fin.elim0, fun i => i.elim0, fun g => by
      rw [character_zero_of_finrank_zero ρ (Nat.le_zero.mp hn) g]; simp⟩
  | succ n ih =>
    intro V inst1 inst2 inst3 ρ hn
    by_cases htriv : Module.finrank ℂ V = 0
    · exact ⟨0, Fin.elim0, fun i => i.elim0, fun g => by
        rw [character_zero_of_finrank_zero ρ htriv g]; simp⟩
    · have hfpos : 0 < Module.finrank ℂ V := Nat.pos_of_ne_zero htriv
      have hnt : Nontrivial V := Module.nontrivial_of_finrank_pos hfpos
      have : Nontrivial ρ.asModule := hnt
      have : NeZero ((Nat.card G : ℂ)) := ⟨by
        rw [Nat.card_eq_fintype_card]
        exact_mod_cast Fintype.card_ne_zero⟩
      have : IsSemisimpleRing (MonoidAlgebra ℂ G) := inferInstance
      have : IsSemisimpleModule (MonoidAlgebra ℂ G) ρ.asModule :=
        IsSemisimpleRing.isSemisimpleModule
      obtain ⟨T, hTsimp⟩ :=
        IsSemisimpleModule.exists_simple_submodule (MonoidAlgebra ℂ G)
          ρ.asModule
      obtain ⟨W, hTW⟩ := exists_isCompl T
      have : Nontrivial (↥T) := IsSimpleModule.nontrivial (MonoidAlgebra ℂ G) T
      have hTpos : 0 < Module.finrank ℂ ↥(T.restrictScalars ℂ) := by
        have : Nontrivial ↥(T.restrictScalars ℂ) := inferInstanceAs
          (Nontrivial ↥T)
        exact Module.finrank_pos
      have hTW_C : IsCompl (T.restrictScalars ℂ : Submodule ℂ ρ.asModule)
          (W.restrictScalars ℂ) :=
        (Submodule.isCompl_restrictScalars_iff ℂ).mpr hTW
      have hWfin : Module.finrank ℂ ↥(W.restrictScalars ℂ) ≤ n := by
        have h1 := Submodule.finrank_add_eq_of_isCompl hTW_C
        change Module.finrank ℂ ↥(T.restrictScalars ℂ) +
          Module.finrank ℂ ↥(W.restrictScalars ℂ) =
          Module.finrank ℂ V at h1
        omega
      let ρW := rhoSub ρ W
      obtain ⟨m', S', hS'simp, hS'char⟩ := @ih ↥(W.restrictScalars ℂ) _ _ _ ρW
        hWfin
      let ρT := rhoSub ρ T
      obtain ⟨S₀, hS₀simp, ⟨eTS⟩⟩ :=
        exists_simple_submodule_linearEquiv (↥T) hTsimp
      -- Character of ρT = nChar S₀
      have hcharT : ∀ g : G, ρT.character g = nChar S₀ g := by
        intro g
        apply character_of_equiv
        refine Representation.Equiv.mk (eTS.symm.restrictScalars ℂ) (fun g
          => ?_)
        apply LinearMap.ext; intro ⟨v, hv⟩
        -- Both ρT and rhoS act by single g 1 •, and eTS.symm is
        --   MonoidAlgebra-linear
        change eTS.symm (ρT g ⟨v, hv⟩) = rhoS S₀ g (eTS.symm ⟨v, hv⟩)
        have h1 : ρT g ⟨v, hv⟩ = (MonoidAlgebra.single g (1 : ℂ)) •
            (⟨v, hv⟩ : ↥(T.restrictScalars ℂ)) := by
          show (rhoSub ρ T) g ⟨v, hv⟩ = _
          have h := rhoSub_asAlgebraHom_apply ρ T (MonoidAlgebra.single g 1)
            ⟨v, hv⟩
          rw [Representation.asAlgebraHom_single, one_smul] at h
          exact h
        have h2 : rhoS S₀ g (eTS.symm ⟨v, hv⟩) =
            (MonoidAlgebra.single g (1 : ℂ)) • eTS.symm ⟨v, hv⟩ :=
          rhoS_apply S₀ g _
        rw [h1, map_smul, h2]
      -- Character additivity via trace decomposition
      have hchar_split : ∀ g : G,
          ρ.character g = ρT.character g + ρW.character g := by
        intro g
        -- Cast ρ g to an endomorphism of ρ.asModule for type compatibility
        let f : ρ.asModule →ₗ[ℂ] ρ.asModule := ρ g
        -- Bool-indexed decomposition: true ↦ T, false ↦ W
        let N : Bool → Submodule ℂ ρ.asModule := fun b =>
          bif b then T.restrictScalars ℂ else W.restrictScalars ℂ
        have hInt : IsInternal N :=
          (isInternal_submodule_iff_isCompl N (i := true) (j := false)
            (by decide)
            (by ext x; cases x <;> simp [Set.mem_insert_iff])).mpr hTW_C
        have hMaps : ∀ i, Set.MapsTo f ↑(N i) ↑(N i) := by
          intro i; cases i <;> dsimp only [N, f, cond]
          · exact fun _ hv => rho_mem_of_mem ρ W g hv
          · exact fun _ hv => rho_mem_of_mem ρ T g hv
        have htrace := trace_eq_sum_trace_restrict hInt hMaps
        -- ρ.character g = trace ℂ V (ρ g) = trace ℂ ρ.asModule f
        show (trace ℂ V) (ρ g) = (trace ℂ _) (ρT g) + (trace ℂ _) (ρW g)
        change (trace ℂ ρ.asModule) f = _
        rw [htrace, Fintype.sum_bool]
        -- After sum_bool: trace on N true + trace on N false = ρT + ρW
        -- N true = T.restrictScalars ℂ, N false = W.restrictScalars ℂ
        congr 1
        · -- trace on N true (= T) = ρT.character g
          change (trace ℂ ↥(T.restrictScalars ℂ)) (f.restrict (hMaps true)) =
            (trace ℂ _) (ρT g)
          congr 1
          ext ⟨v, hv⟩ : 1
          apply Subtype.ext
          simp only [restrict_apply]
          exact (rhoSub_val_eq ρ T g ⟨v, hv⟩).symm
        · -- trace on N false (= W) = ρW.character g
          change (trace ℂ ↥(W.restrictScalars ℂ)) (f.restrict (hMaps false)) =
            (trace ℂ _) (ρW g)
          congr 1
          ext ⟨v, hv⟩ : 1
          apply Subtype.ext
          simp only [restrict_apply]
          exact (rhoSub_val_eq ρ W g ⟨v, hv⟩).symm
      -- Assemble final result
      refine ⟨m' + 1, Fin.cons S₀ S', ?_, ?_⟩
      · intro ⟨i, hi⟩
        cases i with
        | zero => exact hS₀simp
        | succ j => exact hS'simp ⟨j, Nat.lt_of_succ_lt_succ hi⟩
      · intro g
        rw [hchar_split g, hcharT g, hS'char g, Fin.sum_univ_succ]
        simp [Fin.cons_zero, Fin.cons_succ]

/-- **Every character decomposes** into native characters of simple
submodules of the regular module. -/
theorem character_eq_sum_nChar {G : Type*} [Group G] [Fintype G]
    {V : Type*} [AddCommGroup V] [Module ℂ V]
    [FiniteDimensional ℂ V] (ρ : Representation ℂ G V) :
    ∃ (m : ℕ) (S : Fin m → Submodule (MonoidAlgebra ℂ G) (MonoidAlgebra ℂ G)),
      (∀ i, IsSimpleModule (MonoidAlgebra ℂ G) (S i)) ∧
      ∀ g : G, ρ.character g = ∑ i, nChar (S i) g :=
  character_eq_sum_nChar_aux (Module.finrank ℂ V) ρ le_rfl

end Main

end RS

-- From RS.Classical.SchurTheory.PermModule
/-!
# The permutation module on a colour class

The symmetric group `Equiv.Perm (Fin n)` acts on the colour class
`{g : Fin n → Fin N // ∀ j, fibreCard g j = α j}` by precomposition
with the inverse.  The resulting `ofMulAction` representation has
character equal to `colourChar α`.
-/

namespace RS

open Finset Equiv MonoidAlgebra

open scoped Classical

/-- The colour class: colourings with prescribed fibre sizes. -/
def colourClass (n : ℕ) {N : ℕ} (α : Fin N → ℕ) : Type :=
  {g : Fin n → Fin N // ∀ j, fibreCard g j = α j}

/-- A colour class is finite. -/
noncomputable instance colourClass.fintype (n : ℕ) {N : ℕ}
    (α : Fin N → ℕ) : Fintype (colourClass n α) :=
  Subtype.fintype _

/-- And its members can be compared. -/
noncomputable instance colourClass.decidableEq (n : ℕ) {N : ℕ}
    (α : Fin N → ℕ) : DecidableEq (colourClass n α) :=
  Classical.decEq _

/-- The symmetric group acts on the colour class by precomposition
with the inverse permutation. -/
instance colourClass.mulAction {n N : ℕ} (α : Fin N → ℕ) :
    MulAction (Equiv.Perm (Fin n)) (colourClass n α) where
  smul π g := ⟨g.1 ∘ ⇑π⁻¹, fun j => by
    rw [fibreCard_comp_perm]; exact g.2 j⟩
  one_smul g := by
    apply Subtype.ext
    show g.1 ∘ ⇑(1 : Equiv.Perm (Fin n))⁻¹ = g.1
    simp
  mul_smul π ρ g := by
    apply Subtype.ext
    show g.1 ∘ ⇑(π * ρ)⁻¹ = (⟨(g.1 ∘ ⇑ρ⁻¹) ∘ ⇑π⁻¹, _⟩ : colourClass n α).1
    rw [_root_.mul_inv_rev]
    rfl

/-- The permutation representation on the colour class. -/
noncomputable def colourRep {n N : ℕ} (α : Fin N → ℕ) :
    Representation ℂ (Equiv.Perm (Fin n)) ℂ[colourClass n α] :=
  Representation.ofMulAction ℂ _ _

private theorem fixed_iff_comp_eq {n N : ℕ} (α : Fin N → ℕ)
    (π : Equiv.Perm (Fin n)) (g : colourClass n α) :
    π • g = g ↔ g.1 ∘ ⇑π = g.1 := by
  constructor
  · intro h
    have hv := congrArg Subtype.val h
    -- hv : g.1 ∘ π⁻¹ = g.1
    funext i
    have := congrFun hv (π i)
    change g.1 (π⁻¹ (π i)) = g.1 (π i) at this
    simp at this
    exact this.symm
  · intro h
    apply Subtype.ext
    -- need: g.1 ∘ π⁻¹ = g.1
    funext i
    have := congrFun h (π⁻¹ i)
    change g.1 (π (π⁻¹ i)) = g.1 (π⁻¹ i) at this
    simp at this
    exact this.symm

private theorem fixedPoints_card_eq_colourChar {n N : ℕ}
    (α : Fin N → ℕ) (π : Equiv.Perm (Fin n)) :
    (Finset.univ.filter
      (fun g : colourClass n α => π • g = g)).card =
    colourChar α π := by
  rw [colourChar]
  -- Both sides are cardinalities of filters on Finset.univ
  -- LHS: filter over colourClass n α
  -- RHS: filter over Fin n → Fin N
  -- We show they are equal by an explicit bijection
  apply Finset.card_bij (fun (g : colourClass n α) _ => g.1)
  · -- Maps to: g in LHS filter implies g.1 in RHS filter
    intro g hg
    rw [Finset.mem_filter] at hg ⊢
    exact ⟨Finset.mem_univ _, ⟨g.2, (fixed_iff_comp_eq α π g).mp hg.2⟩⟩
  · -- Injective
    intro g₁ _ g₂ _ heq
    exact Subtype.ext heq
  · -- Surjective
    intro f hf
    rw [Finset.mem_filter] at hf
    obtain ⟨_, hcls, hfix⟩ := hf
    exact ⟨⟨f, hcls⟩,
      Finset.mem_filter.mpr ⟨Finset.mem_univ _,
        (fixed_iff_comp_eq α π ⟨f, hcls⟩).mpr hfix⟩, rfl⟩

/-- The character of the colour-class permutation representation
equals the combinatorial colour character. -/
theorem colourRep_character {n N : ℕ} (α : Fin N → ℕ)
    (π : Equiv.Perm (Fin n)) :
    (colourRep α).character π = (colourChar α π : ℂ) := by
  -- character = trace of the linear map
  show LinearMap.trace ℂ _ ((colourRep α) π) = _
  -- express trace via MonoidAlgebra basis
  set b := MonoidAlgebra.basis (colourClass n α) ℂ with hb_def
  rw [LinearMap.trace_eq_matrix_trace ℂ b]
  -- Matrix.trace = ∑ g, diagonal entry
  show ∑ g : colourClass n α,
    LinearMap.toMatrix b b ((colourRep α) π) g g = _
  -- compute each diagonal entry
  have hdiag : ∀ g : colourClass n α,
      LinearMap.toMatrix b b ((colourRep α) π) g g =
        if π • g = g then 1 else 0 := by
    intro g
    rw [LinearMap.toMatrix_apply]
    -- b g = MonoidAlgebra.single g 1
    change (b.repr ((colourRep α) π (MonoidAlgebra.single g 1))) g =
      if π • g = g then 1 else 0
    -- (colourRep α) π acts by ofMulAction
    rw [show (colourRep α) π (MonoidAlgebra.single g 1) =
      MonoidAlgebra.single (π • g) 1 from
      Representation.ofMulAction_single π g 1]
    -- b.repr = coeffLinearEquiv
    show ((coeffLinearEquiv ℂ)
      (MonoidAlgebra.single (π • g) (1 : ℂ))) g =
        if π • g = g then 1 else 0
    rw [coeffLinearEquiv_apply]
    simp [Finsupp.single_apply, eq_comm]
  -- rewrite using the diagonal formula
  rw [Finset.sum_congr rfl (fun g _ => hdiag g)]
  -- ∑ g, if π • g = g then 1 else 0 = card of fixed points
  have hsum : ∑ g : colourClass n α,
      (if π • g = g then (1 : ℂ) else 0) =
      ((Finset.univ.filter
        (fun g : colourClass n α => π • g = g)).card : ℂ) := by
    rw [← Finset.sum_filter]
    simp
  rw [hsum, fixedPoints_card_eq_colourChar]

/-- The number of orbits equals `cycleType.card + (n - cycleType.sum)`. -/
theorem card_orbitSpace (n : ℕ) (π : Equiv.Perm (Fin n)) :
    Fintype.card (OrbitSpace π) =
      π.cycleType.card + (n - π.cycleType.sum) := by
  have h := orbCard_multiset π
  have h1 : Fintype.card (OrbitSpace π) =
    ((Finset.univ : Finset (OrbitSpace π)).val.map
      (orbCard π)).card := by
    rw [Multiset.card_map]; rfl
  rw [h1, h, Multiset.card_add, Multiset.card_replicate]

end RS

-- From RS.Classical.SchurTheory.JTIntChar
/-!
# The Jacobi–Trudi virtual character as a signed sum of native characters

Every summand in the Jacobi–Trudi character formula is a colour-class
representation character, hence decomposes into native characters of
simple submodules.  Assembling these decompositions over the Leibniz
sum yields `jtChar μ` as a signed combination of native characters
with signs in `{±1}`.
-/

namespace RS

open Finset Equiv

open scoped Classical in
/-- **The Jacobi–Trudi character is a signed sum of native
characters**: each summand of the formula is a colour-class
character, which decomposes into simples. -/
theorem jtChar_eq_sum_sign_nChar (μ : YoungDiagram) :
    ∃ (J : Type) (_ : Fintype J) (ε : J → ℤ)
      (T : J → Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
        (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))),
      (∀ j, IsSimpleModule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))) (T j)) ∧
      (∀ j, ε j = 1 ∨ ε j = -1) ∧
      ∀ π : Equiv.Perm (Fin μ.card),
        jtChar μ π = ∑ j, ((ε j : ℤ) : ℂ) * nChar (T j) π := by
  classical
  -- Step 1: For each σ, produce a decomposition of the jtChar summand
  -- into a sum of signed native characters.
  have hdecomp : ∀ σ : Equiv.Perm (Fin μ.rowLens.length),
      ∃ (m : ℕ) (S : Fin m → Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin
        μ.card)))
          (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))),
        (∀ i, IsSimpleModule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))) (S i))
          ∧
        ∀ π, ((Equiv.Perm.sign σ : ℤ) : ℂ) *
          (if ∀ i, 0 ≤ jtSigned μ σ i
            then (colourChar (jtComp μ σ) π : ℂ) else 0) =
          ∑ i : Fin m, ((Equiv.Perm.sign σ : ℤ) : ℂ) * nChar (S i) π := by
    intro σ
    by_cases hp : ∀ i, 0 ≤ jtSigned μ σ i
    · -- Guard true: decompose the colour representation character
      obtain ⟨m, S, hSimp, hChar⟩ :=
        character_eq_sum_nChar (G := Equiv.Perm (Fin μ.card)) (colourRep
          (jtComp μ σ))
      refine ⟨m, S, hSimp, fun π => ?_⟩
      rw [if_pos hp]
      -- colourRep_character converts representation character to colourChar
      have hconv : (colourChar (jtComp μ σ) π : ℂ) =
          ∑ i : Fin m, nChar (S i) π := by
        rw [← colourRep_character (jtComp μ σ) π]
        exact hChar π
      rw [hconv, Finset.mul_sum]
    · -- Guard false: empty family, both sides are zero
      exact ⟨0, Fin.elim0, fun i => i.elim0, fun π => by
        rw [if_neg hp, mul_zero]; simp⟩
  -- Step 2: Extract the families via Classical.choose
  let dm : Equiv.Perm (Fin μ.rowLens.length) → ℕ :=
    fun σ => (hdecomp σ).choose
  let dS : (σ : Equiv.Perm (Fin μ.rowLens.length)) →
      Fin (dm σ) → Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
        (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))) :=
    fun σ => (hdecomp σ).choose_spec.choose
  have hdS_simp : ∀ σ i,
      IsSimpleModule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))) (dS σ i) :=
    fun σ => (hdecomp σ).choose_spec.choose_spec.1
  have hdS_char : ∀ σ π,
      ((Equiv.Perm.sign σ : ℤ) : ℂ) *
        (if ∀ i, 0 ≤ jtSigned μ σ i
          then (colourChar (jtComp μ σ) π : ℂ) else 0) =
        ∑ i : Fin (dm σ), ((Equiv.Perm.sign σ : ℤ) : ℂ) * nChar (dS σ i) π :=
    fun σ => (hdecomp σ).choose_spec.choose_spec.2
  -- Step 3: Build the sigma type J and the witnesses
  let J := Σ σ : Equiv.Perm (Fin μ.rowLens.length), Fin (dm σ)
  let ε : J → ℤ := fun j => (Equiv.Perm.sign j.1 : ℤ)
  let T : J → Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
      (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))) :=
    fun j => dS j.1 j.2
  refine ⟨J, inferInstance, ε, T, ?_, ?_, ?_⟩
  · -- Simplicity
    intro ⟨σ, i⟩
    exact hdS_simp σ i
  · -- Sign values: (Perm.sign σ : ℤ) ∈ {1, -1}
    intro ⟨σ, _⟩
    show (Equiv.Perm.sign σ : ℤ) = 1 ∨ (Equiv.Perm.sign σ : ℤ) = -1
    rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h | h
    · left; exact congrArg Units.val h
    · right; exact congrArg Units.val h
  · -- Character identity
    intro π
    -- Unfold jtChar to the outer sum
    show jtChar μ π = ∑ j : J, ((ε j : ℤ) : ℂ) * nChar (T j) π
    -- Step 3a: rewrite each summand of jtChar using hdS_char
    have h1 : jtChar μ π =
        ∑ σ : Equiv.Perm (Fin μ.rowLens.length),
          ∑ i : Fin (dm σ),
            ((Equiv.Perm.sign σ : ℤ) : ℂ) * nChar (dS σ i) π := by
      unfold jtChar
      refine Finset.sum_congr rfl fun σ _ => ?_
      exact hdS_char σ π
    -- Step 3b: convert double sum to sigma sum
    rw [h1]
    rw [← Fintype.sum_sigma']

end RS

-- From RS.Classical.SchurTheory.PairChar
/-!
# The colour character of a pair

The colour character is multiplicative in the colour vector: the
character of a pair of colourings is the product of the two
characters at the same permutation.
-/

namespace RS

open Finset

open scoped Classical in
/-- **The colour character is multiplicative**: a product of two
characters counts the fixed pair-colourings with the two prescribed
margins. -/
theorem colourChar_mul {n k : ℕ} (α β : Fin k → ℕ) (π : Equiv.Perm (Fin n)) :
    colourChar α π * colourChar β π =
      (Finset.univ.filter (fun p : Fin n → Fin k × Fin k =>
        (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b) ∧
        p ∘ π = p)).card := by
  unfold colourChar
  rw [← card_product]
  apply card_bij (fun (gh : (Fin n → Fin k) × (Fin n → Fin k)) _ =>
    fun i => (gh.1 i, gh.2 i))
  · -- forward membership
    intro ⟨g, h⟩ hmem
    simp only [mem_filter, mem_univ, true_and, mem_product] at hmem ⊢
    refine ⟨hmem.1.1, hmem.2.1, funext fun i => ?_⟩
    exact Prod.ext (congrFun hmem.1.2 i) (congrFun hmem.2.2 i)
  · -- injectivity
    intro ⟨g₁, h₁⟩ _ ⟨g₂, h₂⟩ _ heq
    exact Prod.ext
      (funext fun i => congrArg Prod.fst (congrFun heq i))
      (funext fun i => congrArg Prod.snd (congrFun heq i))
  · -- surjectivity
    intro p hmem
    refine ⟨(fun i => (p i).1, fun i => (p i).2), ?_, funext fun i
      => Prod.mk.eta⟩
    simp only [mem_filter, mem_univ, true_and, mem_product] at hmem ⊢
    exact ⟨⟨hmem.1, funext fun i => congrArg Prod.fst (congrFun hmem.2.2 i)⟩,
           ⟨hmem.2.1, funext fun i => congrArg Prod.snd (congrFun hmem.2.2 i)⟩⟩

end RS

-- From RS.Classical.SchurTheory.PairStab
/-!
# Stabilizer counts for pair colourings

The stabilizer count for colourings by pairs, transported along
`finProdFinEquiv` from the `Fin`-codomain machinery.
-/

namespace RS

open Finset Equiv

variable {n k : ℕ}

open scoped Classical in
/-- The fibre size of a pair colouring over a pair colour. -/
noncomputable def pairFibre (p : Fin n → Fin k × Fin k)
    (c : Fin k × Fin k) : ℕ :=
  (Finset.univ.filter (fun i => p i = c)).card

open scoped Classical in
/-- **The pair stabilizer count**: permutations fixing a pair
colouring number the product of its fibre factorials. -/
theorem card_fixing_pairs (p : Fin n → Fin k × Fin k) :
    (Finset.univ.filter
        (fun π : Equiv.Perm (Fin n) => p ∘ π = p)).card =
      ∏ c : Fin k × Fin k, (pairFibre p c).factorial := by
  classical
  have hcond : ∀ π : Equiv.Perm (Fin n),
      ((finProdFinEquiv ∘ p) ∘ π = finProdFinEquiv ∘ p) ↔
      (p ∘ π = p) := by
    intro π
    constructor
    · intro h
      funext i
      have h1 := congrFun h i
      exact finProdFinEquiv.injective h1
    · intro h
      funext i
      have h1 := congrFun h i
      show finProdFinEquiv (p (π i)) = finProdFinEquiv (p i)
      rw [show p (π i) = p i from h1]
  have h1 : (Finset.univ.filter
      (fun π : Equiv.Perm (Fin n) => p ∘ π = p)).card =
      (Finset.univ.filter
        (fun π : Equiv.Perm (Fin n) =>
          (finProdFinEquiv ∘ p) ∘ π = finProdFinEquiv ∘ p)).card := by
    congr 1
    exact Finset.filter_congr fun π _ => (hcond π).symm
  rw [h1, card_fixing_perms (finProdFinEquiv ∘ p)]
  have h2 : ∀ j : Fin (k * k),
      fibreCard (finProdFinEquiv ∘ p) j =
        pairFibre p (finProdFinEquiv.symm j) := by
    intro j
    rw [fibreCard, pairFibre]
    congr 1
    refine Finset.filter_congr fun i _ => ?_
    show finProdFinEquiv (p i) = j ↔ p i = finProdFinEquiv.symm j
    exact (Equiv.eq_symm_apply finProdFinEquiv).symm
  rw [Finset.prod_congr rfl (fun j _ => by rw [h2 j])]
  exact Equiv.prod_comp finProdFinEquiv.symm
    (fun c => (pairFibre p c).factorial)

end RS

-- From RS.Classical.SchurTheory.PairOrbit
/-!
# Orbit–stabilizer for pair colourings

Pair contents, the orbit–stabilizer identity for pair-colouring
classes (transported along `finProdFinEquiv`), and the
fibre-margin partition.
-/

namespace RS

open Finset Equiv

variable {n k : ℕ}

/-- The content multiset of a pair colouring. -/
def pairContent (p : Fin n → Fin k × Fin k) :
    Multiset (Fin k × Fin k) :=
  Finset.univ.val.map p

/-- A pair-colouring's fibre size is the pair's multiplicity in its
content. -/
theorem pairFibre_eq_count (p : Fin n → Fin k × Fin k)
    (c : Fin k × Fin k) :
    pairFibre p c = (pairContent p).count c := by
  classical
  rw [pairFibre, pairContent, Multiset.count_map]
  rw [Multiset.filter_congr
    (fun x _ => (eq_comm : c = p x ↔ p x = c))]
  rfl

/-- Content of the transported colouring. -/
theorem content_comp_equiv (p : Fin n → Fin k × Fin k) :
    (content (finProdFinEquiv ∘ p)).1 =
      (pairContent p).map finProdFinEquiv := by
  rw [content, pairContent]
  show Finset.univ.val.map (finProdFinEquiv ∘ p) = _
  rw [← Multiset.map_map]

open scoped Classical in
/-- **Orbit–stabilizer for pair classes**: the class size times the
content factorial product is `n!`. -/
theorem pair_orbit_stab (p₀ : Fin n → Fin k × Fin k) :
    Fintype.card {p : Fin n → Fin k × Fin k //
        pairContent p = pairContent p₀} *
      ∏ c : Fin k × Fin k,
        ((pairContent p₀).count c).factorial = n.factorial := by
  classical
  have h := orbit_stab (finProdFinEquiv ∘ p₀)
    (card_fixing_perms (finProdFinEquiv ∘ p₀))
  have hkey : ∀ g : Fin n → Fin (k * k),
      (content g).1 =
        (pairContent (fun i => finProdFinEquiv.symm (g i))).map
          finProdFinEquiv := by
    intro g
    have h1 := content_comp_equiv
      (fun i => finProdFinEquiv.symm (g i))
    rw [show (finProdFinEquiv ∘ fun i =>
        finProdFinEquiv.symm (g i)) = g from
      funext fun i => Equiv.apply_symm_apply _ _] at h1
    exact h1
  have hcardeq :
      Fintype.card {g : Fin n → Fin (k * k) //
        content g = content (finProdFinEquiv ∘ p₀)} =
      Fintype.card {p : Fin n → Fin k × Fin k //
        pairContent p = pairContent p₀} := by
    apply Fintype.card_congr
    refine Equiv.subtypeEquiv
      (Equiv.arrowCongr (Equiv.refl (Fin n))
        finProdFinEquiv).symm (fun g => ?_)
    rw [show ((Equiv.arrowCongr (Equiv.refl (Fin n))
        finProdFinEquiv).symm g : Fin n → Fin k × Fin k) =
      fun i => finProdFinEquiv.symm (g i) from rfl]
    constructor
    · intro hc
      apply Multiset.map_injective finProdFinEquiv.injective
      rw [← hkey g, ← content_comp_equiv p₀]
      exact congrArg Subtype.val hc
    · intro hc
      apply Subtype.ext
      rw [hkey g, content_comp_equiv p₀, hc]
  have hcnt : ∀ j : Fin (k * k),
      ((pairContent p₀).map finProdFinEquiv).count j =
        (pairContent p₀).count (finProdFinEquiv.symm j) := by
    intro j
    conv_lhs => rw [show j =
      finProdFinEquiv (finProdFinEquiv.symm j) from
      (Equiv.apply_symm_apply _ _).symm]
    exact Multiset.count_map_eq_count' _ _
      finProdFinEquiv.injective _
  have hprodeq :
      (∏ j : Fin (k * k),
        ((content (finProdFinEquiv ∘ p₀)).1.count j).factorial) =
      ∏ c : Fin k × Fin k,
        ((pairContent p₀).count c).factorial := by
    rw [show (∏ j : Fin (k * k),
        ((content (finProdFinEquiv ∘ p₀)).1.count j).factorial) =
      ∏ j : Fin (k * k),
        (((pairContent p₀).map finProdFinEquiv).count
          j).factorial from by rw [content_comp_equiv]]
    rw [Finset.prod_congr rfl
      (fun j (_ : j ∈ Finset.univ) => by rw [hcnt j])]
    exact Equiv.prod_comp finProdFinEquiv.symm
      (fun c => ((pairContent p₀).count c).factorial)
  rw [hcardeq, hprodeq] at h
  exact h

open scoped Classical in
/-- **The fibre-margin partition**: a first-coordinate fibre size
is the row sum of the pair fibres. -/
theorem fibreCard_fst_eq_sum (p : Fin n → Fin k × Fin k)
    (a : Fin k) :
    fibreCard (fun i => (p i).1) a =
      ∑ b : Fin k, pairFibre p (a, b) := by
  classical
  rw [fibreCard]
  rw [Finset.card_eq_sum_card_fiberwise
    (f := fun i => (p i).2) (t := Finset.univ)
    (fun i _ => Finset.mem_univ _)]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [pairFibre, Finset.filter_filter]
  congr 1
  refine Finset.filter_congr fun i _ => ?_
  constructor
  · intro hi
    exact Prod.ext hi.1 hi.2
  · intro hi
    exact ⟨congrArg Prod.fst hi, congrArg Prod.snd hi⟩

open scoped Classical in
/-- The second-coordinate analogue. -/
theorem fibreCard_snd_eq_sum (p : Fin n → Fin k × Fin k)
    (b : Fin k) :
    fibreCard (fun i => (p i).2) b =
      ∑ a : Fin k, pairFibre p (a, b) := by
  classical
  rw [fibreCard]
  rw [Finset.card_eq_sum_card_fiberwise
    (f := fun i => (p i).1) (t := Finset.univ)
    (fun i _ => Finset.mem_univ _)]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [pairFibre, Finset.filter_filter]
  congr 1
  refine Finset.filter_congr fun i _ => ?_
  constructor
  · intro hi
    exact Prod.ext hi.2 hi.1
  · intro hi
    exact ⟨congrArg Prod.snd hi, congrArg Prod.fst hi⟩

end RS

-- From RS.Classical.SchurTheory.PairInner
/-!
# The pair-colouring count with margins

Summed over all permutations, the number of fixed pair colourings
with prescribed row and column margins is `n!` times the number of
pair contents with those margins: Fubini, the pair stabilizer
count, content grouping, and orbit–stabilizer.
-/

namespace RS

open Finset Equiv

variable {n k : ℕ}

/-- The pair content as a symmetric power. -/
def pairContentSym (p : Fin n → Fin k × Fin k) :
    Sym (Fin k × Fin k) n :=
  ⟨pairContent p, by
    rw [pairContent, Multiset.card_map]
    simp⟩

/-- Every pair content is realized. -/
theorem pair_exists_content (s : Sym (Fin k × Fin k) n) :
    ∃ p : Fin n → Fin k × Fin k, pairContentSym p = s := by
  classical
  have hlen : s.1.toList.length = n := by
    rw [Multiset.length_toList]
    exact s.2
  refine ⟨fun i => s.1.toList.get ⟨i.1, by omega⟩,
    Subtype.ext ?_⟩
  rw [show (pairContentSym (fun i : Fin n =>
      s.1.toList.get ⟨i.1, by omega⟩)).1 =
    Finset.univ.val.map (fun i : Fin n =>
      s.1.toList.get ⟨i.1, by omega⟩) from rfl]
  rw [Fin.univ_val_map]
  rw [show (List.ofFn fun i : Fin n =>
      s.1.toList.get ⟨↑i, by omega⟩) = s.1.toList from by
    apply List.ext_get
    · simp
    · intro i hi₁ hi₂
      simp]
  exact Multiset.coe_toList s.1

/-- Margins are determined by the content. -/
theorem margin_fst_of_content (p : Fin n → Fin k × Fin k)
    (a : Fin k) :
    fibreCard (fun i => (p i).1) a =
      ∑ b : Fin k, (pairContentSym p).1.count (a, b) := by
  classical
  rw [fibreCard_fst_eq_sum]
  exact Finset.sum_congr rfl fun b _ => pairFibre_eq_count p (a, b)

/-- The second-coordinate analogue. -/
theorem margin_snd_of_content (p : Fin n → Fin k × Fin k)
    (b : Fin k) :
    fibreCard (fun i => (p i).2) b =
      ∑ a : Fin k, (pairContentSym p).1.count (a, b) := by
  classical
  rw [fibreCard_snd_eq_sum]
  exact Finset.sum_congr rfl fun a _ => pairFibre_eq_count p (a, b)

open scoped Classical in
/-- **The pair-colouring count with margins.** -/
theorem pair_count_sum (α β : Fin k → ℕ) :
    (∑ π : Equiv.Perm (Fin n),
      (Finset.univ.filter (fun p : Fin n → Fin k × Fin k =>
        (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b) ∧
        p ∘ π = p)).card) =
      n.factorial * Fintype.card {s : Sym (Fin k × Fin k) n //
        (∀ a, (∑ b : Fin k, s.1.count (a, b)) = α a) ∧
        (∀ b, (∑ a : Fin k, s.1.count (a, b)) = β b)} := by
  classical
  -- ═══════ STAGE 1: FUBINI ON THE TWO SUMS ═══════
  have h1 : (∑ π : Equiv.Perm (Fin n),
      (Finset.univ.filter (fun p : Fin n → Fin k × Fin k =>
        (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b) ∧
        p ∘ π = p)).card) =
      ∑ p ∈ Finset.univ.filter (fun p : Fin n → Fin k × Fin k =>
        (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b)),
        (Finset.univ.filter
          (fun π : Equiv.Perm (Fin n) => p ∘ π = p)).card := by
    calc (∑ π : Equiv.Perm (Fin n),
        (Finset.univ.filter (fun p : Fin n → Fin k × Fin k =>
          (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
          (∀ b, fibreCard (fun i => (p i).2) b = β b) ∧
          p ∘ π = p)).card)
        = ∑ π : Equiv.Perm (Fin n),
            ∑ p : Fin n → Fin k × Fin k,
              (if ((∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
                  (∀ b, fibreCard (fun i => (p i).2) b = β b)) ∧
                  p ∘ π = p
                then 1 else 0) := by
          refine Finset.sum_congr rfl fun π _ => ?_
          rw [Finset.card_filter]
          refine Finset.sum_congr rfl fun p _ => ?_
          by_cases hm : (∀ a, fibreCard (fun i => (p i).1) a =
              α a) ∧ (∀ b, fibreCard (fun i => (p i).2) b = β b)
          · by_cases hf : p ∘ π = p
            · rw [if_pos ⟨hm.1, hm.2, hf⟩, if_pos ⟨hm, hf⟩]
            · rw [if_neg (fun hc => hf hc.2.2),
                if_neg (fun hc => hf hc.2)]
          · rw [if_neg (fun hc => hm ⟨hc.1, hc.2.1⟩),
              if_neg (fun hc => hm hc.1)]
      _ = ∑ p : Fin n → Fin k × Fin k,
            ∑ π : Equiv.Perm (Fin n),
              (if ((∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
                  (∀ b, fibreCard (fun i => (p i).2) b = β b)) ∧
                  p ∘ π = p
                then 1 else 0) := Finset.sum_comm
      _ = ∑ p ∈ Finset.univ.filter
            (fun p : Fin n → Fin k × Fin k =>
              (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
              (∀ b, fibreCard (fun i => (p i).2) b = β b)),
            (Finset.univ.filter
              (fun π : Equiv.Perm (Fin n) => p ∘ π = p)).card := by
          rw [Finset.sum_filter]
          refine Finset.sum_congr rfl fun p _ => ?_
          by_cases hm : (∀ a, fibreCard (fun i => (p i).1) a =
              α a) ∧ (∀ b, fibreCard (fun i => (p i).2) b = β b)
          · rw [if_pos hm, Finset.card_filter]
            refine Finset.sum_congr rfl fun π _ => ?_
            by_cases hf : p ∘ π = p
            · rw [if_pos ⟨hm, hf⟩, if_pos hf]
            · rw [if_neg (fun hc => hf hc.2), if_neg hf]
          · rw [if_neg hm]
            rw [Finset.sum_eq_zero fun π _ =>
              if_neg (fun hc => hm hc.1)]
  rw [h1]
  -- ═══════ STAGE 2: THE STABILIZER COUNT PER COLOURING ═══════
  rw [Finset.sum_congr rfl (fun p _ => card_fixing_pairs p)]
  -- ═══════ STAGE 3: GROUP THE COLOURINGS BY CONTENT ═══════
  rw [show (∑ p ∈ Finset.univ.filter
      (fun p : Fin n → Fin k × Fin k =>
        (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b)),
      ∏ c : Fin k × Fin k, (pairFibre p c).factorial) =
    ∑ p : Fin n → Fin k × Fin k,
      (if (∀ a, (∑ b : Fin k,
            (pairContentSym p).1.count (a, b)) = α a) ∧
          (∀ b, (∑ a : Fin k,
            (pairContentSym p).1.count (a, b)) = β b)
        then ∏ c : Fin k × Fin k,
          ((pairContentSym p).1.count c).factorial
        else 0) from by
    rw [Finset.sum_filter]
    refine Finset.sum_congr rfl fun p _ => ?_
    have hiff : ((∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b)) ↔
        ((∀ a, (∑ b : Fin k,
            (pairContentSym p).1.count (a, b)) = α a) ∧
          (∀ b, (∑ a : Fin k,
            (pairContentSym p).1.count (a, b)) = β b)) := by
      constructor
      · intro hm
        exact ⟨fun a => by
            rw [← margin_fst_of_content]; exact hm.1 a,
          fun b => by
            rw [← margin_snd_of_content]; exact hm.2 b⟩
      · intro hm
        exact ⟨fun a => by
            rw [margin_fst_of_content]; exact hm.1 a,
          fun b => by
            rw [margin_snd_of_content]; exact hm.2 b⟩
    by_cases hm : (∀ a, fibreCard (fun i => (p i).1) a = α a) ∧
        (∀ b, fibreCard (fun i => (p i).2) b = β b)
    · rw [if_pos hm, if_pos (hiff.mp hm)]
      refine Finset.prod_congr rfl fun c _ => ?_
      rw [pairFibre_eq_count]
      rfl
    · rw [if_neg hm, if_neg (fun hc => hm (hiff.mpr hc))]]
  rw [← Fintype.sum_fiberwise pairContentSym
    (fun p => (if (∀ a, (∑ b : Fin k,
          (pairContentSym p).1.count (a, b)) = α a) ∧
        (∀ b, (∑ a : Fin k,
          (pairContentSym p).1.count (a, b)) = β b)
      then ∏ c : Fin k × Fin k,
        ((pairContentSym p).1.count c).factorial
      else 0))]
  -- ═══════ STAGE 4: EVALUATE ONE CONTENT CLASS ═══════
  have hclass : ∀ s : Sym (Fin k × Fin k) n,
      (∑ p : {p : Fin n → Fin k × Fin k // pairContentSym p = s},
        (if (∀ a, (∑ b : Fin k,
              (pairContentSym p.1).1.count (a, b)) = α a) ∧
            (∀ b, (∑ a : Fin k,
              (pairContentSym p.1).1.count (a, b)) = β b)
          then ∏ c : Fin k × Fin k,
            ((pairContentSym p.1).1.count c).factorial
          else 0)) =
      if (∀ a, (∑ b : Fin k, s.1.count (a, b)) = α a) ∧
          (∀ b, (∑ a : Fin k, s.1.count (a, b)) = β b)
        then n.factorial else 0 := by
    intro s
    obtain ⟨p₀, hp₀⟩ := pair_exists_content s
    rw [Finset.sum_congr rfl
      (fun (p : {p : Fin n → Fin k × Fin k //
          pairContentSym p = s}) (_ : p ∈ Finset.univ) => by
        rw [p.2])]
    rw [Finset.sum_const, Finset.card_univ, smul_eq_mul]
    by_cases hm : (∀ a, (∑ b : Fin k, s.1.count (a, b)) = α a) ∧
        (∀ b, (∑ a : Fin k, s.1.count (a, b)) = β b)
    · rw [if_pos hm, if_pos hm]
      have h := pair_orbit_stab p₀
      have hv : pairContent p₀ = s.1 := congrArg Subtype.val hp₀
      rw [hv] at h
      have hc : Fintype.card
          {p : Fin n → Fin k × Fin k // pairContentSym p = s} =
          Fintype.card
            {p : Fin n → Fin k × Fin k // pairContent p = s.1} :=
        Fintype.card_congr (Equiv.subtypeEquivRight fun p =>
          ⟨fun h' => congrArg Subtype.val h',
            fun h' => Subtype.ext h'⟩)
      rw [hc]
      exact h
    · rw [if_neg hm, if_neg hm, mul_zero]
  rw [Finset.sum_congr rfl
    (fun (s : Sym (Fin k × Fin k) n) (_ : s ∈ Finset.univ) =>
      hclass s)]
  -- ═══════ ASSEMBLY: TOTAL OVER THE MARGIN CLASSES ═══════
  rw [Finset.sum_ite, Finset.sum_const_zero, add_zero,
    Finset.sum_const, smul_eq_mul, mul_comm,
    Fintype.card_subtype]

end RS

-- From RS.Classical.SchurTheory.PairTuple
/-!
# Pair-content to tuple equivalence

The set of pair-contents with prescribed row and column margins bijects
with the set of row-wise multisets with matching column margins.
-/

namespace RS

open Finset

section Helpers

variable {k : ℕ}

/-- Sum of counts over a full Fintype equals card. -/
private theorem sum_count_univ_gen {γ : Type*} [Fintype γ] [DecidableEq γ]
    (m : Multiset γ) : ∑ j : γ, m.count j = Multiset.card m := by
  rw [← Multiset.toFinset_sum_count_eq m]
  exact (Finset.sum_subset (Finset.subset_univ _)
    (fun a _ ha => Multiset.count_eq_zero.mpr
      (fun hmem => ha (Multiset.mem_toFinset.mpr hmem)))).symm

/-- Filtering by first component and mapping to second preserves count. -/
private theorem filter_fst_map_snd_count
    (m : Multiset (Fin k × Fin k)) (a b : Fin k) :
    ((m.filter (fun c => c.1 = a)).map Prod.snd).count b = m.count (a, b) := by
  rw [Multiset.count_map, Multiset.filter_filter]
  rw [show Multiset.filter (fun c => b = Prod.snd c ∧ Prod.fst c = a) m =
    Multiset.filter (fun c => (a, b) = c) m from
    Multiset.filter_congr fun c _ =>
      ⟨fun ⟨hb, ha⟩ => Prod.ext ha.symm hb,
       fun h => ⟨congr_arg Prod.snd h, (congr_arg Prod.fst h).symm⟩⟩]
  exact (Multiset.count_eq_card_filter_eq m (a, b)).symm

/-- Card of filter by first component equals row-margin sum. -/
private theorem filter_fst_card
    (m : Multiset (Fin k × Fin k)) (a : Fin k) :
    (m.filter (fun c => c.1 = a)).card = ∑ b : Fin k, m.count (a, b) := by
  rw [← Multiset.card_map Prod.snd (m.filter (fun c => c.1 = a))]
  rw [← sum_count_univ_gen]
  exact Finset.sum_congr rfl fun b _ => filter_fst_map_snd_count m a b

/-- `Prod.mk a` is injective in the second argument. -/
private theorem prod_mk_injective (a : Fin k) :
    Function.Injective (Prod.mk a : Fin k → Fin k × Fin k) :=
  fun _ _ h => (Prod.mk.inj h).2

/-- Count of `(a₀, b₀)` in the fintype-sum of mapped multisets. -/
private theorem count_sum_map_mk [DecidableEq (Fin k × Fin k)]
    (f : Fin k → Multiset (Fin k)) (a₀ b₀ : Fin k) :
    Multiset.count (a₀, b₀)
      (∑ a : Fin k, (f a).map (Prod.mk a)) = (f a₀).count b₀ := by
  rw [Multiset.count_sum']
  rw [Fintype.sum_eq_single a₀]
  · exact Multiset.count_map_eq_count' (Prod.mk a₀) (f a₀)
      (prod_mk_injective a₀) b₀
  · intro a ha
    rw [Multiset.count_eq_zero.mpr]
    intro hmem
    rw [Multiset.mem_map] at hmem
    obtain ⟨b, _, hab⟩ := hmem
    exact ha (congr_arg Prod.fst hab)

end Helpers

open scoped Classical in
/-- Pair-contents with prescribed margins biject with row-wise
multisets matching the column margins. -/
theorem pair_tuple_card {n k : ℕ} (α β : Fin k → ℕ)
    (hα : ∑ a : Fin k, α a = n) :
    Fintype.card {s : Sym (Fin k × Fin k) n //
      (∀ a, (∑ b : Fin k, s.1.count (a, b)) = α a) ∧
      (∀ b, (∑ a : Fin k, s.1.count (a, b)) = β b)} =
    Fintype.card {W : ∀ a : Fin k, Sym (Fin k) (α a) //
      ∀ b : Fin k, (∑ a : Fin k, (W a).1.count b) = β b} := by
  apply Fintype.card_congr
  -- Forward map: s ↦ (W, proof)
  -- W a = ⟨(s.1.filter (·.1 = a)).map Prod.snd, card_proof⟩
  -- Backward map: W ↦ (s, proof)
  -- s = ⟨∑ a, (W a).1.map (Prod.mk a), card_proof⟩
  refine {
    toFun := fun ⟨s, hs₁, hs₂⟩ => ?_
    invFun := fun ⟨W, hW⟩ => ?_
    left_inv := fun ⟨s, hs₁, hs₂⟩ => ?_
    right_inv := fun ⟨W, hW⟩ => ?_
  }
  · -- Forward map
    refine ⟨fun a => ⟨(s.1.filter (fun c => c.1 = a)).map Prod.snd, ?_⟩, fun b
      => ?_⟩
    · -- card proof: card = α a
      rw [Multiset.card_map, filter_fst_card]
      exact hs₁ a
    · -- column margin
      rw [Finset.sum_congr rfl (fun a _ => filter_fst_map_snd_count s.1 a b)]
      exact hs₂ b
  · -- Backward map
    refine ⟨⟨∑ a : Fin k, (W a).1.map (Prod.mk a), ?_⟩, fun a₀ => ?_, fun b₀
      => ?_⟩
    · -- card proof: card = n
      rw [Multiset.card_sum]
      rw [Finset.sum_congr rfl (fun a _ => Multiset.card_map (Prod.mk a) (W
        a).1)]
      conv_rhs => rw [← hα]
      exact Finset.sum_congr rfl fun a _ => (W a).2
    · -- row margin
      rw [Finset.sum_congr rfl (fun b _ => count_sum_map_mk (fun a => (W a).1)
        a₀ b)]
      exact sum_count_univ_gen (W a₀).1 |>.trans (W a₀).2
    · -- column margin
      rw [Finset.sum_congr rfl (fun a _ => count_sum_map_mk (fun a => (W a).1) a
        b₀)]
      exact hW b₀
  · -- Left inverse: backward (forward s) = s
    apply Subtype.ext
    apply Subtype.ext
    apply Multiset.ext'
    intro ⟨a₀, b₀⟩
    -- count (a₀, b₀) in backward (forward s) = count (a₀, b₀) in s
    simp only
    rw [count_sum_map_mk]
    exact filter_fst_map_snd_count s.1 a₀ b₀
  · -- Right inverse: forward (backward W) = W
    apply Subtype.ext
    funext a₀
    apply Subtype.ext
    apply Multiset.ext'
    intro b₀
    -- count b₀ in forward (backward W) a₀ = count b₀ in W a₀
    simp only
    rw [filter_fst_map_snd_count]
    exact count_sum_map_mk (fun a => (W a).1) a₀ b₀

end RS

-- From RS.Classical.SymFun.SubsetEH
/-!
# Subset-indexed elementary and complete homogeneous polynomials

For a subset `A` of the variables of `MvPolynomial (Fin k) ℂ`, the
elementary symmetric polynomial `eSub A r` in the variables of `A`
and the complete homogeneous polynomial `hSub A m` supported in
`A`, with the add-one-variable recurrence for `eSub` — the engine
of the e–h convolution and the bialternant Jacobi–Trudi identity.
The `hSub` recurrence is proven in `HInsert.lean`.
-/

namespace RS

open Finset MvPolynomial

variable {k : ℕ}

/-- The elementary symmetric polynomial in a subset of the
variables. -/
noncomputable def eSub (A : Finset (Fin k)) (r : ℕ) :
    MvPolynomial (Fin k) ℂ :=
  (A.val.map X).esymm r

open scoped Classical in
/-- The complete homogeneous polynomial supported in a subset of
the variables. -/
noncomputable def hSub (A : Finset (Fin k)) (m : ℕ) :
    MvPolynomial (Fin k) ℂ :=
  ∑ w ∈ Finset.univ.filter
    (fun w : Sym (Fin k) m => ∀ i ∈ w.1, i ∈ A),
    (w.1.map X).prod

/-- The empty elementary symmetric polynomial is `1`. -/
theorem eSub_zero (A : Finset (Fin k)) : eSub A 0 = 1 := by
  rw [eSub, Multiset.esymm, Multiset.powersetCard_zero_left,
    Multiset.map_singleton, Multiset.prod_zero,
    Multiset.sum_singleton]

/-- And so is the degree-zero complete homogeneous one. -/
theorem hSub_zero (A : Finset (Fin k)) : hSub A 0 = 1 := by
  classical
  rw [hSub, Finset.filter_true_of_mem (fun w _ => fun i hi =>
    absurd ((Multiset.card_eq_zero.mp w.2) ▸ hi)
      (Multiset.notMem_zero i))]
  let : Unique (Sym (Fin k) 0) :=
    ⟨⟨Sym.nil⟩, fun s => Sym.eq_nil_of_card_zero s⟩
  rw [Fintype.sum_unique]
  rw [show ((default : Sym (Fin k) 0)).1 = 0 from rfl]
  rw [Multiset.map_zero, Multiset.prod_zero]

/-- Vanishing of `eSub` beyond the subset size. -/
theorem eSub_eq_zero_of_lt (A : Finset (Fin k)) (r : ℕ)
    (hr : A.card < r) : eSub A r = 0 := by
  rw [eSub, Multiset.esymm]
  rw [show Multiset.powersetCard r (A.val.map X) = 0 from
    Multiset.powersetCard_eq_empty _ (by
      rw [Multiset.card_map]
      exact hr)]
  rw [Multiset.map_zero, Multiset.sum_zero]

/-- **The add-one-variable recurrence for `eSub`.** -/
theorem eSub_insert {A : Finset (Fin k)} {j : Fin k} (hj : j ∉ A)
    (r : ℕ) :
    eSub (insert j A) (r + 1) =
      eSub A (r + 1) + X j * eSub A r := by
  rw [eSub, eSub, eSub]
  rw [show (insert j A).val = j ::ₘ A.val from
    Finset.insert_val_of_notMem hj]
  rw [Multiset.map_cons]
  rw [Multiset.esymm, Multiset.esymm, Multiset.esymm]
  rw [Multiset.powersetCard_cons,
    Multiset.map_add, Multiset.sum_add]
  congr 1
  rw [Multiset.map_map]
  rw [show ((Multiset.powersetCard r (A.val.map X)).map
      (Multiset.prod ∘ Multiset.cons (X j))) =
    (Multiset.powersetCard r (A.val.map X)).map
      (fun t => X j * t.prod) from
    Multiset.map_congr rfl (fun t _ => by
      show (X j ::ₘ t).prod = X j * t.prod
      rw [Multiset.prod_cons])]
  exact Multiset.sum_map_mul_left

end RS

-- From RS.Classical.SymFun.HInsert
/-!
# The add-one-variable recurrence for `hSub`

`hSub (insert j A) (m+1) = hSub A (m+1) + X j * hSub (insert j A) m`
-/

namespace RS

open Finset MvPolynomial

open scoped Classical in
/-- The add-one-variable recurrence: terms either avoid the new
variable or use it at least once. -/
theorem hSub_insert {k : ℕ} {A : Finset (Fin k)} {j : Fin k}
    (hj : j ∉ A) (m : ℕ) :
    hSub (insert j A) (m + 1) = hSub A (m + 1) + X j * hSub (insert j A) m := by
  classical
  -- Rewrite all three hSub into explicit filtered sums over Sym, keeping
  -- the Sym type explicit to prevent Sym/Subtype transparency issues.
  show ∑ w ∈ Finset.univ.filter
      (fun w : Sym (Fin k) (m + 1) => ∀ i ∈ w.1, i ∈ insert j A),
      (w.1.map (X : Fin k → MvPolynomial (Fin k) ℂ)).prod =
    ∑ w ∈ Finset.univ.filter
      (fun w : Sym (Fin k) (m + 1) => ∀ i ∈ w.1, i ∈ A),
      (w.1.map X).prod +
    X j * ∑ w ∈ Finset.univ.filter
      (fun w : Sym (Fin k) m => ∀ i ∈ w.1, i ∈ insert j A),
      (w.1.map X).prod
  -- Split LHS by predicate j ∈ w.1
  conv_lhs =>
    rw [← Finset.sum_filter_add_sum_filter_not
      (Finset.univ.filter
        (fun w : Sym (Fin k) (m + 1) => ∀ i ∈ w.1, i ∈ insert j A))
      (fun w : Sym (Fin k) (m + 1) => j ∈ w.1)
      (fun w : Sym (Fin k) (m + 1) =>
        (w.1.map (X : Fin k → MvPolynomial (Fin k) ℂ)).prod)]
  -- Now LHS = ∑(j∈w) + ∑(j∉w); swap to match RHS order
  rw [add_comm]
  congr 1
  -- Part 1: ∑(j∉w, supp ⊆ insert j A) = ∑(supp ⊆ A)
  · apply Finset.sum_congr
    · rw [Finset.filter_filter]
      apply Finset.filter_congr
      intro w _
      constructor
      · rintro ⟨hsup, hjnot⟩ i hi
        rcases Finset.mem_insert.mp (hsup i hi) with rfl | hmem
        · exact absurd hi hjnot
        · exact hmem
      · intro hsup
        exact ⟨fun i hi => Finset.mem_insert.mpr (Or.inr (hsup i hi)),
               fun hjw => hj (hsup j hjw)⟩
    · intros; rfl
  -- Part 2: ∑(j∈w, supp ⊆ insert j A) = X j * ∑(supp ⊆ insert j A, degree m)
  · rw [Finset.mul_sum]
    -- Save j under a let-alias; Finset.sum_bij' has a parameter also named j
    -- which would shadow the theorem's j inside by-blocks.
    let jj := j
    exact Finset.sum_bij'
      -- forward: w ↦ ⟨w.1.erase j, card_proof⟩
      (fun (w : Sym (Fin k) (m + 1)) (hw) =>
        (⟨w.1.erase jj, by
          have hmem : jj ∈ w.1 := (Finset.mem_filter.mp hw).2
          rw [Multiset.card_erase_of_mem hmem, w.2, Nat.pred_succ]⟩
        : Sym (Fin k) m))
      -- backward: w' ↦ ⟨j ::ₘ w'.1, card_proof⟩
      (fun (w' : Sym (Fin k) m) (_hw') =>
        (⟨jj ::ₘ w'.1, by rw [Multiset.card_cons, w'.2]⟩
        : Sym (Fin k) (m + 1)))
      -- forward membership: erase preserves support ⊆ insert j A
      (fun w hw => by
        have hmf := Finset.mem_filter.mp hw
        have hsup := (Finset.mem_filter.mp hmf.1).2
        exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i hi =>
          hsup i (Multiset.mem_of_mem_erase hi)⟩)
      -- backward membership: cons j preserves support and adds j ∈ w.1
      (fun w' hw' => by
        have hsup' := (Finset.mem_filter.mp hw').2
        refine Finset.mem_filter.mpr
          ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i hi => ?_⟩,
           Multiset.mem_cons_self jj w'.1⟩
        rcases Multiset.mem_cons.mp hi with rfl | hmem
        · exact Finset.mem_insert_self jj A
        · exact hsup' i hmem)
      -- left inverse: j ::ₘ (w.1.erase j) = w.1
      (fun w hw => by
        ext1
        exact Multiset.cons_erase (Finset.mem_filter.mp hw).2)
      -- right inverse: (j ::ₘ w'.1).erase j = w'.1
      (fun w' _ => by
        ext1
        exact Multiset.erase_cons_head jj w'.1)
      -- weight: (w.1.map X).prod = X j * ((w.1.erase j).map X).prod
      (fun w hw => by
        have hmem : jj ∈ w.1 := (Finset.mem_filter.mp hw).2
        show (w.1.map X).prod = X jj * ((w.1.erase jj).map X).prod
        conv_lhs => rw [(Multiset.cons_erase hmem).symm]
        rw [Multiset.map_cons, Multiset.prod_cons])

end RS

-- From RS.Classical.SymFun.EHConv
/-!
# The e–h convolution and the single-variable resolvent

Over any variable subset `A`, the alternating e–h convolution
vanishes in positive degree, and the mixed convolution with one
extra variable `j` telescopes to `X j ^ m` — the entrywise content
of the bialternant matrix factorization.  The `hSub`
add-one-variable recurrence enters as the hypothesis `HSubRec`,
discharged in `HInsert.lean`.
-/

namespace RS

open Finset MvPolynomial

variable {k : ℕ}

/-- The `hSub` add-one-variable recurrence, as a hypothesis. -/
abbrev HSubRec (k : ℕ) : Prop :=
  ∀ {A : Finset (Fin k)} {j : Fin k}, j ∉ A → ∀ m : ℕ,
    hSub (insert j A) (m + 1) =
      hSub A (m + 1) + X j * hSub (insert j A) m

/-- Positive-degree `hSub` of the empty subset vanishes. -/
theorem hSub_empty (m : ℕ) :
    hSub (∅ : Finset (Fin k)) (m + 1) = 0 := by
  classical
  rw [hSub, Finset.filter_false_of_mem, Finset.sum_empty]
  intro w _ hall
  obtain ⟨i, hi⟩ := Multiset.card_pos_iff_exists_mem.mp
    (by rw [w.2]; omega)
  exact absurd (hall i hi) (Finset.notMem_empty i)

/-- The mixed e–h convolution with one extra variable. -/
noncomputable def fmix (A : Finset (Fin k)) (j : Fin k) (M : ℕ) :
    MvPolynomial (Fin k) ℂ :=
  ∑ r ∈ Finset.range (M + 1),
    (-1 : MvPolynomial (Fin k) ℂ) ^ r *
      (eSub A r * hSub (insert j A) (M - r))

private theorem conv_insert_eq {A : Finset (Fin k)} {j : Fin k}
    (hj : j ∉ A) (m : ℕ) :
    (∑ r ∈ Finset.range (m + 2),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub (insert j A) r * hSub (insert j A) (m + 1 - r))) =
    fmix A j (m + 1) - X j * fmix A j m := by
  have e1 : (∑ r ∈ Finset.range (m + 2),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub (insert j A) r * hSub (insert j A) (m + 1 - r))) =
      (∑ r ∈ Finset.range (m + 1),
        ((-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
          (eSub A (r + 1) * hSub (insert j A) (m - r)) +
        (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
          (X j * (eSub A r * hSub (insert j A) (m - r))))) +
      hSub (insert j A) (m + 1) := by
    rw [Finset.sum_range_succ']
    rw [Finset.sum_congr rfl
      (fun r (_ : r ∈ Finset.range (m + 1)) =>
        show (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
            (eSub (insert j A) (r + 1) *
              hSub (insert j A) (m + 1 - (r + 1))) =
          (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
            (eSub A (r + 1) * hSub (insert j A) (m - r)) +
          (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
            (X j * (eSub A r * hSub (insert j A) (m - r)))
          from by
        rw [eSub_insert hj r, Nat.succ_sub_succ]
        ring)]
    rw [pow_zero, eSub_zero, Nat.sub_zero, one_mul, one_mul]
  have e2 : fmix A j (m + 1) =
      (∑ r ∈ Finset.range (m + 1),
        (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
          (eSub A (r + 1) * hSub (insert j A) (m - r))) +
      hSub (insert j A) (m + 1) := by
    rw [fmix, Finset.sum_range_succ']
    rw [Finset.sum_congr rfl
      (fun r (_ : r ∈ Finset.range (m + 1)) =>
        show (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
            (eSub A (r + 1) * hSub (insert j A) (m + 1 - (r + 1))) =
          (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
            (eSub A (r + 1) * hSub (insert j A) (m - r))
          from by rw [Nat.succ_sub_succ])]
    rw [pow_zero, eSub_zero, Nat.sub_zero, one_mul, one_mul]
  have e3 : (∑ r ∈ Finset.range (m + 1),
      (-1 : MvPolynomial (Fin k) ℂ) ^ (r + 1) *
        (X j * (eSub A r * hSub (insert j A) (m - r)))) =
      -(X j * fmix A j m) := by
    rw [fmix, Finset.mul_sum, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun r _ => ?_
    ring
  rw [e1, Finset.sum_add_distrib, e3, e2]
  ring

private theorem fmix_sub (hrec : HSubRec k) {A : Finset (Fin k)}
    {j : Fin k} (hj : j ∉ A) (m : ℕ) :
    fmix A j (m + 1) - X j * fmix A j m =
      ∑ r ∈ Finset.range (m + 2),
        (-1 : MvPolynomial (Fin k) ℂ) ^ r *
          (eSub A r * hSub A (m + 1 - r)) := by
  have e1 : fmix A j (m + 1) =
      (∑ r ∈ Finset.range (m + 1),
        (-1 : MvPolynomial (Fin k) ℂ) ^ r *
          (eSub A r * hSub (insert j A) (m + 1 - r))) +
      (-1 : MvPolynomial (Fin k) ℂ) ^ (m + 1) *
        (eSub A (m + 1) * 1) := by
    rw [fmix, Finset.sum_range_succ, Nat.sub_self, hSub_zero]
  have e2 : (∑ r ∈ Finset.range (m + 2),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSub A (m + 1 - r))) =
      (∑ r ∈ Finset.range (m + 1),
        (-1 : MvPolynomial (Fin k) ℂ) ^ r *
          (eSub A r * hSub A (m + 1 - r))) +
      (-1 : MvPolynomial (Fin k) ℂ) ^ (m + 1) *
        (eSub A (m + 1) * 1) := by
    rw [Finset.sum_range_succ, Nat.sub_self, hSub_zero]
  have e4 : ∀ r ∈ Finset.range (m + 1),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSub (insert j A) (m + 1 - r)) -
      X j * ((-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSub (insert j A) (m - r))) =
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSub A (m + 1 - r)) := by
    intro r hr
    rw [Finset.mem_range] at hr
    have hd : m + 1 - r = (m - r) + 1 := by omega
    rw [hd, hrec hj (m - r)]
    ring
  rw [e1, e2, fmix, Finset.mul_sum, add_sub_right_comm,
    ← Finset.sum_sub_distrib]
  rw [Finset.sum_congr rfl e4]

/-- **The e–h convolution vanishes in positive degree.** -/
theorem conv_eq_zero (hrec : HSubRec k) (A : Finset (Fin k))
    (m : ℕ) :
    ∑ r ∈ Finset.range (m + 2),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSub A (m + 1 - r)) = 0 := by
  classical
  induction A using Finset.induction_on with
  | empty =>
    refine Finset.sum_eq_zero fun r _ => ?_
    match r with
    | 0 =>
      rw [pow_zero, one_mul, eSub_zero, one_mul, Nat.sub_zero,
        hSub_empty]
    | r + 1 =>
      rw [eSub_eq_zero_of_lt _ _ (by
        rw [Finset.card_empty]; omega)]
      ring
  | insert j A hj ih =>
    rw [conv_insert_eq hj m, fmix_sub hrec hj m, ih]

/-- **The single-variable resolvent**: the mixed convolution
telescopes to a power of the extra variable. -/
theorem fmix_eq_pow (hrec : HSubRec k) {A : Finset (Fin k)}
    {j : Fin k} (hj : j ∉ A) (m : ℕ) :
    fmix A j m = X j ^ m := by
  induction m with
  | zero =>
    rw [fmix, Finset.sum_range_one, pow_zero,
      eSub_zero, hSub_zero]
    ring
  | succ m ih =>
    have h1 := fmix_sub hrec hj m
    rw [conv_eq_zero hrec A m] at h1
    have h2 : fmix A j (m + 1) = X j * fmix A j m :=
      sub_eq_zero.mp h1
    rw [h2, ih, pow_succ]
    ring

end RS

-- From RS.Classical.SymFun.HSubZ
/-!
# Integer-indexed complete homogeneous polynomials

The `ℤ`-indexed extension of `hSub`, vanishing in negative
degrees, and the guarded range-`k` form of the resolvent — the
entry form of the bialternant matrices.
-/

namespace RS

open Finset MvPolynomial

variable {k : ℕ}

/-- The `ℤ`-indexed extension of `hSub`, vanishing in negative
degrees. -/
noncomputable def hSubZ (A : Finset (Fin k)) (d : ℤ) :
    MvPolynomial (Fin k) ℂ :=
  if 0 ≤ d then hSub A d.toNat else 0

/-- The integer extension agrees in non-negative degrees. -/
@[simp]
theorem hSubZ_natCast (A : Finset (Fin k)) (m : ℕ) :
    hSubZ A (m : ℤ) = hSub A m := by
  rw [hSubZ, if_pos (Int.natCast_nonneg m), Int.toNat_natCast]

/-- And vanishes in negative ones. -/
@[simp]
theorem hSubZ_neg (A : Finset (Fin k)) (d : ℤ) (hd : d < 0) :
    hSubZ A d = 0 := by
  rw [hSubZ, if_neg (not_le.mpr hd)]

/-- The resolvent in guarded range-`k` form: for `j ∉ A` with
`insert j A` filling all `k` variables, the `r`-sum over `Fin k`
computes `X j ^ m` for every `m`. -/
theorem sum_fin_resolvent (hrec : HSubRec k)
    {A : Finset (Fin k)} {j : Fin k} (hj : j ∉ A)
    (hcard : A.card + 1 = k) (m : ℕ) :
    ∑ r : Fin k,
      (-1 : MvPolynomial (Fin k) ℂ) ^ (r : ℕ) *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - (r : ℕ))) =
      X j ^ m := by
  classical
  have h1 : (∑ r : Fin k,
      (-1 : MvPolynomial (Fin k) ℂ) ^ (r : ℕ) *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - (r : ℕ)))) =
      ∑ r ∈ Finset.range k,
        (-1 : MvPolynomial (Fin k) ℂ) ^ r *
          (eSub A r * hSubZ (insert j A) ((m : ℤ) - r)) :=
    Fin.sum_univ_eq_sum_range
      (fun r : ℕ => (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - r))) k
  have h2 : (∑ r ∈ Finset.range k,
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - r))) =
      ∑ r ∈ Finset.range (k + (m + 1)),
        (-1 : MvPolynomial (Fin k) ℂ) ^ r *
          (eSub A r * hSubZ (insert j A) ((m : ℤ) - r)) := by
    refine Finset.sum_subset
      (fun x hx => ?_) fun r _ hnr => ?_
    · rw [Finset.mem_range] at hx ⊢
      omega
    have hr : k ≤ r := by
      rw [Finset.mem_range] at hnr
      omega
    rw [eSub_eq_zero_of_lt A r (by omega)]
    ring
  have h3 : (∑ r ∈ Finset.range (m + 1),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - r))) =
      ∑ r ∈ Finset.range (k + (m + 1)),
        (-1 : MvPolynomial (Fin k) ℂ) ^ r *
          (eSub A r * hSubZ (insert j A) ((m : ℤ) - r)) := by
    refine Finset.sum_subset
      (fun x hx => ?_) fun r _ hnr => ?_
    · rw [Finset.mem_range] at hx ⊢
      omega
    have hr : m + 1 ≤ r := by
      rw [Finset.mem_range] at hnr
      omega
    rw [hSubZ_neg _ _ (by omega)]
    ring
  have h4 : (∑ r ∈ Finset.range (m + 1),
      (-1 : MvPolynomial (Fin k) ℂ) ^ r *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - r))) =
      fmix A j m := by
    rw [fmix]
    refine Finset.sum_congr rfl fun r hr => ?_
    have hrm : r ≤ m := by
      rw [Finset.mem_range] at hr
      omega
    have hc : ((m - r : ℕ) : ℤ) = (m : ℤ) - r := by omega
    rw [← hc, hSubZ_natCast]
  rw [h1, h2, ← h3, h4]
  exact fmix_eq_pow hrec hj m

end RS

-- From RS.Classical.SymFun.EHDischarge
/-!
# Discharge of the `hSub` recurrence hypothesis

The bialternant development is stated over a recurrence for the
guarded complete-homogeneous polynomials; `HInsert.lean` proves it,
so the resolvent identity and the shifted forms hold
unconditionally.
-/

namespace RS

/-- The add-one-variable recurrence, discharging the hypothesis the
bialternant development is stated over. -/
theorem hSubRec (k : ℕ) : HSubRec k :=
  fun hj m => hSub_insert hj m

/-- The guarded resolvent, unconditionally. -/
theorem sum_fin_resolvent' {k : ℕ} {A : Finset (Fin k)}
    {j : Fin k} (hj : j ∉ A) (hcard : A.card + 1 = k) (m : ℕ) :
    ∑ r : Fin k,
      (-1 : MvPolynomial (Fin k) ℂ) ^ (r : ℕ) *
        (eSub A r * hSubZ (insert j A) ((m : ℤ) - (r : ℕ))) =
      MvPolynomial.X j ^ m :=
  sum_fin_resolvent (hSubRec k) hj hcard m

end RS

-- From RS.Classical.SymFun.Bialternant
/-!
# The bialternant Jacobi–Trudi identity

The matrix of variable powers `x_j^{v i + (k−1−i)}` factors as the
column-reversed Jacobi–Trudi matrix of complete homogeneous
polynomials times the signed elementary matrix in the
complementary variables — entrywise this is the resolvent.  Taking
determinants and anchoring at `v = 0` gives the bialternant form:

    `det (powMat v) = det (jtMat v) * det (powMat 0)`,

the polynomial Jacobi–Trudi identity `a_{v+δ} = s_v · a_δ`.
-/

namespace RS

open Finset MvPolynomial Equiv

variable {k : ℕ}

/-- The alternant matrix of variable powers. -/
noncomputable def powMat (v : Fin k → ℕ) :
    Matrix (Fin k) (Fin k) (MvPolynomial (Fin k) ℂ) :=
  Matrix.of fun i j => X j ^ (v i + ((k - 1) - (i : ℕ)))

/-- The column-reversed complete homogeneous matrix. -/
noncomputable def hMat (v : Fin k → ℕ) :
    Matrix (Fin k) (Fin k) (MvPolynomial (Fin k) ℂ) :=
  Matrix.of fun i r => hSubZ Finset.univ
    ((v i : ℤ) + ((k : ℤ) - 1 - (r : ℕ)) - (i : ℕ))

/-- The Jacobi–Trudi matrix of complete homogeneous
polynomials. -/
noncomputable def jtMat (v : Fin k → ℕ) :
    Matrix (Fin k) (Fin k) (MvPolynomial (Fin k) ℂ) :=
  Matrix.of fun i j => hSubZ Finset.univ
    ((v i : ℤ) + (j : ℕ) - (i : ℕ))

/-- The signed elementary matrix in complementary variables. -/
noncomputable def eMat (k : ℕ) :
    Matrix (Fin k) (Fin k) (MvPolynomial (Fin k) ℂ) :=
  Matrix.of fun r j =>
    (-1) ^ (r : ℕ) * eSub (Finset.univ.erase j) r

/-- **The entrywise factorization** via the resolvent. -/
theorem powMat_eq_mul (v : Fin k → ℕ) :
    powMat v = hMat v * eMat k := by
  refine Matrix.ext fun i j => ?_
  rw [Matrix.mul_apply]
  have hj : j ∉ Finset.univ.erase j := Finset.notMem_erase j _
  have hcard : (Finset.univ.erase j).card + 1 = k := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ j),
      Finset.card_univ, Fintype.card_fin]
    have hk := j.pos
    omega
  have hres := sum_fin_resolvent' hj hcard (v i + ((k - 1) - (i : ℕ)))
  rw [Finset.insert_erase (Finset.mem_univ j)] at hres
  rw [show powMat v i j = X j ^ (v i + ((k - 1) - (i : ℕ)))
    from rfl]
  rw [← hres]
  refine Finset.sum_congr rfl fun r _ => ?_
  rw [show hMat v i r = hSubZ Finset.univ
      ((v i : ℤ) + ((k : ℤ) - 1 - (r : ℕ)) - (i : ℕ)) from rfl]
  rw [show eMat k r j =
      (-1) ^ (r : ℕ) * eSub (Finset.univ.erase j) r from rfl]
  rw [show ((v i + ((k - 1) - (i : ℕ)) : ℕ) : ℤ) - (r : ℕ) =
      (v i : ℤ) + ((k : ℤ) - 1 - (r : ℕ)) - (i : ℕ) from by
    have hi := i.isLt
    omega]
  ring

/-- The reversed columns of `hMat` give the Jacobi–Trudi
matrix. -/
theorem hMat_eq_submatrix (v : Fin k → ℕ) :
    hMat v = (jtMat v).submatrix id Fin.revPerm := by
  refine Matrix.ext fun i r => ?_
  show hSubZ Finset.univ
      ((v i : ℤ) + ((k : ℤ) - 1 - (r : ℕ)) - (i : ℕ)) =
    hSubZ Finset.univ
      ((v i : ℤ) + ((Fin.revPerm r : Fin k) : ℕ) - (i : ℕ))
  congr 1
  have hr := r.isLt
  have hrev : ((Fin.revPerm r : Fin k) : ℕ) = k - ((r : ℕ) + 1) :=
    Fin.val_rev r
  rw [hrev]
  omega

/-- The power matrix's determinant is the Jacobi–Trudi matrix's, up
to the column-reversal sign. -/
theorem det_hMat (v : Fin k → ℕ) :
    (hMat v).det =
      ((Equiv.Perm.sign (Fin.revPerm : Equiv.Perm (Fin k)) : ℤ) :
        MvPolynomial (Fin k) ℂ) * (jtMat v).det := by
  rw [hMat_eq_submatrix, Matrix.det_permute']

/-- The zero-shape Jacobi–Trudi matrix is upper triangular with
unit diagonal. -/
theorem det_jtMat_zero :
    (jtMat (fun _ : Fin k => 0)).det = 1 := by
  rw [Matrix.det_of_isUpperTriangular]
  · refine Finset.prod_eq_one fun i _ => ?_
    show hSubZ Finset.univ
      (((0 : ℕ) : ℤ) + (i : ℕ) - (i : ℕ)) = 1
    rw [show (((0 : ℕ) : ℤ) + (i : ℕ) - (i : ℕ)) =
      ((0 : ℕ) : ℤ) from by omega]
    rw [hSubZ_natCast, hSub_zero]
  · intro i j hij
    show hSubZ Finset.univ
      (((0 : ℕ) : ℤ) + (j : ℕ) - (i : ℕ)) = 0
    have hlt : (j : ℕ) < (i : ℕ) := hij
    exact hSubZ_neg _ _ (by omega)

/-- **The bialternant Jacobi–Trudi identity**:
`a_{v+δ} = s_v · a_δ` over the polynomial ring. -/
theorem bialternant (v : Fin k → ℕ) :
    (powMat v).det =
      (jtMat v).det * (powMat (fun _ : Fin k => 0)).det := by
  have h1 : (powMat v).det = (hMat v).det * (eMat k).det := by
    rw [powMat_eq_mul, Matrix.det_mul]
  have h0 : (powMat (fun _ : Fin k => 0)).det =
      (hMat (fun _ : Fin k => 0)).det * (eMat k).det := by
    rw [powMat_eq_mul, Matrix.det_mul]
  rw [h1, det_hMat, h0, det_hMat, det_jtMat_zero]
  ring

end RS

-- From RS.Classical.SymFun.CoeffExtract
/-!
# Coefficient extraction from alternants

The coefficient of the diagonal monomial in a power alternant with
injective exponents is `1`: distinct permutations contribute
distinct monomials, and only the identity hits the diagonal.
-/

namespace RS

open Finset MvPolynomial Equiv

variable {k : ℕ}

/-- Evaluation of a sum of single-point Finsupps. -/
theorem sum_single_apply (c : Fin k → ℕ) (j : Fin k) :
    (∑ i, Finsupp.single i (c i)) j = c j := by
  classical
  rw [Finsupp.finsetSum_apply]
  have h := Finset.sum_eq_single (s := Finset.univ)
    (f := fun i : Fin k => (Finsupp.single i (c i)) j) j
    (fun b _ hb => Finsupp.single_eq_of_ne (Ne.symm hb))
    (fun h => absurd (Finset.mem_univ j) h)
  rw [h, Finsupp.single_eq_same]

/-- Products of variable powers are monomials. -/
theorem prod_pow_eq_monomial (c : Fin k → ℕ) :
    (∏ i, (X i : MvPolynomial (Fin k) ℂ) ^ (c i)) =
      monomial (∑ i, Finsupp.single i (c i)) (1 : ℂ) := by
  rw [Finset.prod_congr rfl (fun i (_ : i ∈ Finset.univ) =>
    X_pow_eq_monomial (n := i) (e := c i))]
  rw [← monomial_sum_prod]
  rw [Finset.prod_const_one]

/-- **The diagonal coefficient of a power alternant** with
injective exponents is `1`. -/
theorem alternant_coeff (e : Fin k → ℕ)
    (hinj : Function.Injective e) :
    MvPolynomial.coeff (∑ i, Finsupp.single i (e i))
      ((Matrix.of fun i j : Fin k =>
        (X j : MvPolynomial (Fin k) ℂ) ^ (e i)).det) = 1 := by
  classical
  rw [Matrix.det_apply']
  rw [Finset.sum_congr rfl
    (fun (τ : Equiv.Perm (Fin k)) (_ : τ ∈ Finset.univ) =>
      show ((Equiv.Perm.sign τ : ℤ) : MvPolynomial (Fin k) ℂ) *
          ∏ i, (Matrix.of fun i j : Fin k =>
            (X j : MvPolynomial (Fin k) ℂ) ^ (e i)) (τ i) i =
        ((Equiv.Perm.sign τ : ℤ) : MvPolynomial (Fin k) ℂ) *
          monomial (∑ i, Finsupp.single i (e (τ i))) (1 : ℂ)
        from by
      rw [show (∏ i, (Matrix.of fun i j : Fin k =>
          (X j : MvPolynomial (Fin k) ℂ) ^ (e i)) (τ i) i) =
        ∏ i, (X i : MvPolynomial (Fin k) ℂ) ^ (e (τ i))
        from rfl]
      rw [prod_pow_eq_monomial])]
  rw [MvPolynomial.coeff_sum]
  rw [Finset.sum_eq_single (1 : Equiv.Perm (Fin k))
    (fun τ _ hτ => ?_) (fun h => absurd (Finset.mem_univ _) h)]
  · rw [show ((Equiv.Perm.sign (1 : Equiv.Perm (Fin k)) : ℤ) :
        MvPolynomial (Fin k) ℂ) = 1 from by
      rw [map_one]
      exact Int.cast_one]
    rw [one_mul, MvPolynomial.coeff_monomial]
    rw [if_pos (Finset.sum_congr rfl fun i _ => by
      rw [Equiv.Perm.one_apply])]
  · have hne : (∑ i, Finsupp.single i (e (τ i))) ≠
        ∑ i, Finsupp.single i (e i) := by
      intro heq
      apply hτ
      refine Equiv.ext fun j => ?_
      have h1 := congrArg (fun w : Fin k →₀ ℕ => w j) heq
      rw [sum_single_apply, sum_single_apply] at h1
      exact hinj h1
    rw [show ((Equiv.Perm.sign τ : ℤ) : MvPolynomial (Fin k) ℂ) =
        MvPolynomial.C ((Equiv.Perm.sign τ : ℤ) : ℂ) from by simp,
      MvPolynomial.coeff_C_mul, MvPolynomial.coeff_monomial, if_neg hne,
      mul_zero]

end RS

-- From RS.Classical.SymFun.AlternantExpand
/-!
# Coefficients against the staircase alternant

Multiplying by the zero-shape alternant `det (powMat 0) = a_δ`
shifts coefficient extraction by the permuted staircase: the
coefficient of `w₀` in `P · a_δ` is the signed sum over
permutations of the guarded shifted coefficients of `P`.
-/

namespace RS

open Finset MvPolynomial Equiv

variable {k : ℕ}

/-- The permuted staircase exponent. -/
noncomputable def stairShift (τ : Equiv.Perm (Fin k)) :
    Fin k →₀ ℕ :=
  ∑ i, Finsupp.single i ((k - 1) - ((τ i : Fin k) : ℕ))

/-- The staircase shift at a row, under a permutation. -/
theorem stairShift_apply (τ : Equiv.Perm (Fin k)) (j : Fin k) :
    stairShift τ j = (k - 1) - ((τ j : Fin k) : ℕ) :=
  sum_single_apply (fun i => (k - 1) - ((τ i : Fin k) : ℕ)) j

/-- **Coefficient extraction against the staircase alternant.** -/
theorem coeff_mul_alternant (P : MvPolynomial (Fin k) ℂ)
    (w₀ : Fin k →₀ ℕ) :
    MvPolynomial.coeff w₀
        (P * (powMat (fun _ : Fin k => 0)).det) =
      ∑ τ : Equiv.Perm (Fin k),
        ((Equiv.Perm.sign τ : ℤ) : ℂ) *
          (if stairShift τ ≤ w₀
            then MvPolynomial.coeff (w₀ - stairShift τ) P
            else 0) := by
  classical
  rw [Matrix.det_apply']
  rw [Finset.sum_congr rfl
    (fun (τ : Equiv.Perm (Fin k)) (_ : τ ∈ Finset.univ) =>
      show ((Equiv.Perm.sign τ : ℤ) : MvPolynomial (Fin k) ℂ) *
          ∏ i, powMat (fun _ : Fin k => 0) (τ i) i =
        ((Equiv.Perm.sign τ : ℤ) : MvPolynomial (Fin k) ℂ) *
          monomial (stairShift τ) (1 : ℂ) from by
      rw [show (∏ i, powMat (fun _ : Fin k => 0) (τ i) i) =
        ∏ i, (X i : MvPolynomial (Fin k) ℂ) ^
          ((k - 1) - ((τ i : Fin k) : ℕ)) from
        Finset.prod_congr rfl fun i _ => by
          show (X i : MvPolynomial (Fin k) ℂ) ^
              (0 + ((k - 1) - ((τ i : Fin k) : ℕ))) = _
          rw [Nat.zero_add]]
      rw [prod_pow_eq_monomial, stairShift])]
  rw [Finset.mul_sum]
  rw [Finset.sum_congr rfl
    (fun (τ : Equiv.Perm (Fin k)) (_ : τ ∈ Finset.univ) =>
      show P * (((Equiv.Perm.sign τ : ℤ) :
          MvPolynomial (Fin k) ℂ) *
          monomial (stairShift τ) (1 : ℂ)) =
        MvPolynomial.C ((Equiv.Perm.sign τ : ℤ) : ℂ) *
          (P * monomial (stairShift τ) (1 : ℂ)) from by
      rw [show ((Equiv.Perm.sign τ : ℤ) : MvPolynomial (Fin k) ℂ) =
          MvPolynomial.C ((Equiv.Perm.sign τ : ℤ) : ℂ) from by simp]
      ring)]
  rw [MvPolynomial.coeff_sum]
  refine Finset.sum_congr rfl fun τ _ => ?_
  rw [MvPolynomial.coeff_C_mul, coeff_mul_monomial']
  by_cases hle : stairShift τ ≤ w₀
  · rw [if_pos hle, if_pos hle, mul_one]
  · rw [if_neg hle, if_neg hle]

end RS

-- From RS.Classical.SymFun.JTDetExpand
/-!
# Leibniz expansion of the Jacobi–Trudi determinant

The determinant of `jtMat v` in row-normal form: a signed sum over
permutations of complete homogeneous products, with terms
containing a negative degree vanishing.
-/

namespace RS

open Finset MvPolynomial Equiv

variable {k : ℕ}

/-- The Leibniz expansion of the Jacobi–Trudi determinant in
row-normal form. -/
theorem det_jtMat_expand (v : Fin k → ℕ) :
    (jtMat v).det =
      ∑ σ : Equiv.Perm (Fin k),
        ((Equiv.Perm.sign σ : ℤ) : MvPolynomial (Fin k) ℂ) *
          ∏ i, hSubZ (Finset.univ : Finset (Fin k))
            ((v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)) := by
  rw [← Matrix.det_transpose, Matrix.det_apply']
  refine Finset.sum_congr rfl fun σ _ => ?_
  congr 1

/-- Guarded form: a Leibniz term with all degrees nonnegative is a
complete homogeneous product; otherwise it vanishes. -/
theorem jt_term_guard (v : Fin k → ℕ) (σ : Equiv.Perm (Fin k)) :
    (∏ i, hSubZ (Finset.univ : Finset (Fin k))
        ((v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ))) =
      if ∀ i : Fin k, 0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)
        then ∏ i, hSub (Finset.univ : Finset (Fin k))
          (((v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)).toNat)
        else 0 := by
  classical
  by_cases hp : ∀ i : Fin k,
      0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)
  · rw [if_pos hp]
    refine Finset.prod_congr rfl fun i _ => ?_
    rw [show ((v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)) =
      ((((v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)).toNat : ℕ) :
        ℤ) from (Int.toNat_of_nonneg (hp i)).symm]
    rw [hSubZ_natCast, Int.toNat_natCast]
  · rw [if_neg hp]
    rw [not_forall] at hp
    obtain ⟨i0, hi0⟩ := hp
    exact Finset.prod_eq_zero (Finset.mem_univ i0)
      (hSubZ_neg _ _ (not_le.mp hi0))

/-- **Coefficient of the Jacobi–Trudi determinant**: signed
guarded sum of coefficients of complete homogeneous products. -/
theorem coeff_det_jtMat (v : Fin k → ℕ) (w : Fin k →₀ ℕ) :
    MvPolynomial.coeff w ((jtMat v).det) =
      ∑ σ : Equiv.Perm (Fin k),
        ((Equiv.Perm.sign σ : ℤ) : ℂ) *
          (if ∀ i : Fin k,
              0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)
            then MvPolynomial.coeff w (∏ i, hSub (Finset.univ : Finset (Fin k))
              (((v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)).toNat))
            else 0) := by
  classical
  rw [det_jtMat_expand]
  rw [Finset.sum_congr rfl
    (fun (σ : Equiv.Perm (Fin k)) (_ : σ ∈ Finset.univ) => by
      rw [jt_term_guard v σ])]
  rw [MvPolynomial.coeff_sum]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [show ((Equiv.Perm.sign σ : ℤ) : MvPolynomial (Fin k) ℂ) =
      MvPolynomial.C ((Equiv.Perm.sign σ : ℤ) : ℂ) from by simp,
    MvPolynomial.coeff_C_mul]
  by_cases hp : ∀ i : Fin k,
      0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)
  · rw [if_pos hp, if_pos hp]
  · rw [if_neg hp, if_neg hp, MvPolynomial.coeff_zero]

end RS

-- From RS.Classical.SymFun.TIdentity
/-!
# The signed double-sum identity

Combining the bialternant, the diagonal coefficient, the staircase
expansion, and the Jacobi–Trudi Leibniz expansion: the signed
double sum of guarded coefficients of complete homogeneous
products equals `1`.  This is the polynomial form of the
orthonormality `⟨χ_μ, χ_μ⟩ = 1`.
-/

namespace RS

open Finset MvPolynomial Equiv

variable {k : ℕ}

/-- The diagonal staircase exponent of a shape. -/
noncomputable def diagExp (v : Fin k → ℕ) : Fin k →₀ ℕ :=
  ∑ i, Finsupp.single i (v i + ((k - 1) - (i : ℕ)))

/-- **The signed double-sum identity.** -/
theorem t_identity (v : Fin k → ℕ)
    (hinj : Function.Injective
      (fun i : Fin k => v i + ((k - 1) - (i : ℕ)))) :
    (∑ τ : Equiv.Perm (Fin k),
      ((Equiv.Perm.sign τ : ℤ) : ℂ) *
        (if stairShift τ ≤ diagExp v
          then ∑ σ : Equiv.Perm (Fin k),
            ((Equiv.Perm.sign σ : ℤ) : ℂ) *
              (if ∀ i : Fin k,
                  0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)
                then MvPolynomial.coeff (diagExp v - stairShift τ)
                  (∏ i, hSub (Finset.univ : Finset (Fin k))
                    (((v i : ℤ) + ((σ i : Fin k) : ℕ) -
                      (i : ℕ)).toNat))
                else 0)
          else 0)) = 1 := by
  classical
  have h1 : MvPolynomial.coeff (diagExp v) ((powMat v).det) = 1 :=
    alternant_coeff (fun i : Fin k => v i + ((k - 1) - (i : ℕ)))
      hinj
  have h2 : MvPolynomial.coeff (diagExp v)
      ((jtMat v).det * (powMat (fun _ : Fin k => 0)).det) = 1 := by
    rw [← bialternant]
    exact h1
  rw [coeff_mul_alternant] at h2
  rw [← h2]
  refine Finset.sum_congr rfl fun τ _ => ?_
  by_cases hle : stairShift τ ≤ diagExp v
  · rw [if_pos hle, if_pos hle, coeff_det_jtMat]
  · rw [if_neg hle, if_neg hle]

end RS

-- From RS.Classical.SymFun.JTGuard
/-!
# Guard and margin bridges for the double-sum identity

The staircase guard of the double-sum identity matches the signed
nonnegativity guard of the Jacobi–Trudi character, the shifted
margins match the shifted compositions, and sorted shapes have
injective staircase exponents.
-/

namespace RS

open Finset Equiv

variable {k : ℕ}

/-- The staircase-shifted exponent at a row. -/
theorem diagExp_apply (v : Fin k → ℕ) (j : Fin k) :
    diagExp v j = v j + ((k - 1) - (j : ℕ)) :=
  sum_single_apply (fun i => v i + ((k - 1) - (i : ℕ))) j

/-- The staircase guard is the signed nonnegativity guard. -/
theorem stair_guard_iff (v : Fin k → ℕ) (τ : Equiv.Perm (Fin k)) :
    stairShift τ ≤ diagExp v ↔
      ∀ i : Fin k, 0 ≤ (v i : ℤ) + ((τ i : Fin k) : ℕ) - (i : ℕ) := by
  rw [Finsupp.le_def]
  constructor
  · intro h i
    have h1 := h i
    rw [stairShift_apply, diagExp_apply] at h1
    have hi := i.isLt
    have hti := (τ i).isLt
    omega
  · intro h i
    rw [stairShift_apply, diagExp_apply]
    have h1 := h i
    have hi := i.isLt
    have hti := (τ i).isLt
    omega

/-- The shifted margin is the shifted composition. -/
theorem stair_margin_eq (v : Fin k → ℕ) (τ : Equiv.Perm (Fin k))
    (h : stairShift τ ≤ diagExp v) (j : Fin k) :
    (diagExp v - stairShift τ) j =
      ((v j : ℤ) + ((τ j : Fin k) : ℕ) - (j : ℕ)).toNat := by
  rw [Finsupp.tsub_apply, stairShift_apply, diagExp_apply]
  have h1 := (stair_guard_iff v τ).mp h j
  have hj := j.isLt
  have htj := (τ j).isLt
  omega

/-- Sorted shapes have injective staircase exponents. -/
theorem staircase_injective (v : Fin k → ℕ)
    (hsort : ∀ i j : Fin k, i ≤ j → v j ≤ v i) :
    Function.Injective
      (fun i : Fin k => v i + ((k - 1) - (i : ℕ))) := by
  intro i j hij
  by_contra hne
  rcases lt_or_gt_of_ne hne with hlt | hlt
  · have h1 := hsort i j (le_of_lt hlt)
    have hi := i.isLt
    have hj := j.isLt
    have hij' : (i : ℕ) < (j : ℕ) := hlt
    simp only at hij
    omega
  · have h1 := hsort j i (le_of_lt hlt)
    have hi := i.isLt
    have hj := j.isLt
    have hij' : (j : ℕ) < (i : ℕ) := hlt
    simp only at hij
    omega

end RS

-- From RS.Classical.SymFun.HProdCoeff
/-!
# Coefficient of a product of complete homogeneous polynomials

The coefficient of a monomial `w` in the product
`∏ i, hSub univ (c i)` counts the number of tuples of
symmetric-function indices whose combined weight equals `w`.
-/

namespace RS

open Finset MvPolynomial

variable {k : ℕ}

/-- The product of a multiset mapped through `X` equals the monomial
whose exponent is the multiset's `toFinsupp`. -/
private theorem map_X_prod_eq_monomial (s : Multiset (Fin k)) :
    (s.map X).prod = monomial (Multiset.toFinsupp s) (1 : ℂ) := by
  classical
  induction s using Multiset.induction_on with
  | empty =>
    rw [Multiset.map_zero, Multiset.prod_zero,
        Multiset.toFinsupp_zero, monomial_zero', MvPolynomial.C_1]
  | cons a t ih =>
    rw [Multiset.map_cons, Multiset.prod_cons, ih]
    rw [show (X a : MvPolynomial (Fin k) ℂ) =
      monomial (Finsupp.single a 1) 1 from rfl]
    rw [monomial_mul, one_mul]
    congr 1
    rw [← Multiset.singleton_add]
    rw [Multiset.toFinsupp_add, Multiset.toFinsupp_singleton]

open scoped Classical in
/-- A coefficient of a product of complete homogeneous polynomials
counts the tuples of multisets with the prescribed column sums. -/
theorem coeff_hSub_prod {k : ℕ} (c : Fin k → ℕ) (w : Fin k →₀ ℕ) :
    MvPolynomial.coeff w (∏ i, hSub (Finset.univ : Finset (Fin k)) (c i)) =
      (Fintype.card {W : ∀ i : Fin k, Sym (Fin k) (c i) //
        ∀ j : Fin k, (∑ i, (W i).1.count j) = w j} : ℂ) := by
  -- Step 1: Remove the trivially-true filter in hSub univ
  -- and rewrite each summand as a monomial
  rw [Finset.prod_congr rfl (fun i (_ : i ∈ Finset.univ) =>
    show hSub Finset.univ (c i) =
      ∑ s : Sym (Fin k) (c i),
        monomial (Multiset.toFinsupp s.1) (1 : ℂ) from by
    rw [hSub, Finset.filter_true_of_mem
      (fun _ _ => fun j _ => Finset.mem_univ j)]
    rw [Finset.sum_congr rfl (fun s (_ : s ∈ Finset.univ) =>
      map_X_prod_eq_monomial s.1)])]
  -- Step 2: Expand the product of sums via Fintype.prod_sum
  rw [Fintype.prod_sum]
  -- Step 3: Each term is a product of monomials = a single monomial
  rw [Finset.sum_congr rfl
    (fun (W : ∀ i : Fin k, Sym (Fin k) (c i)) (_ : W ∈ Finset.univ) =>
      show (∏ i, monomial (Multiset.toFinsupp (W i).1) (1 : ℂ)) =
        monomial (∑ i, Multiset.toFinsupp (W i).1) (1 : ℂ) from by
      rw [← monomial_sum_prod, Finset.prod_const_one])]
  -- Step 4: Extract coefficient, rewrite each term
  rw [MvPolynomial.coeff_sum]
  simp only [MvPolynomial.coeff_monomial]
  -- Step 5: Rewrite the condition from Finsupp equality to pointwise
  have cond_iff : ∀ W : (∀ i : Fin k, Sym (Fin k) (c i)),
      ((∑ i, Multiset.toFinsupp (W i).1) = w) ↔
      (∀ j : Fin k, (∑ i, (W i).1.count j) = w j) := by
    intro W
    rw [DFunLike.ext_iff]
    constructor
    · intro h j
      specialize h j
      rw [Finsupp.finsetSum_apply] at h
      simpa [Multiset.toFinsupp_apply] using h
    · intro h j
      rw [Finsupp.finsetSum_apply]
      simp only [Multiset.toFinsupp_apply]
      exact h j
  rw [Finset.sum_congr rfl
    (fun (W : ∀ i : Fin k, Sym (Fin k) (c i)) (_ : W ∈ Finset.univ) =>
      show (if (∑ i, Multiset.toFinsupp (W i).1) = w then (1 : ℂ) else 0) =
        (if (∀ j : Fin k, (∑ i, (W i).1.count j) = w j) then (1 : ℂ)
          else 0) from
      if_congr (cond_iff W) rfl rfl)]
  -- Step 6: Sum of indicators = cardinality
  rw [Finset.sum_boole]
  congr 1
  rw [Fintype.card_subtype]

end RS

-- From RS.Classical.SymFun.TCount
/-!
# The counting form of the double-sum identity

Substituting the tuple-count coefficients and the guard/margin
bridges into the signed double-sum identity: the signed count of
margin-constrained Sym-tuples over shifted compositions is `1`.
-/

namespace RS

open Finset Equiv

variable {k : ℕ}

open scoped Classical in
/-- **The counting form of the double-sum identity.** -/
theorem t_count (v : Fin k → ℕ)
    (hsort : ∀ i j : Fin k, i ≤ j → v j ≤ v i) :
    (∑ τ : Equiv.Perm (Fin k), ∑ σ : Equiv.Perm (Fin k),
      ((Equiv.Perm.sign τ : ℤ) : ℂ) *
        ((Equiv.Perm.sign σ : ℤ) : ℂ) *
        (if (∀ i : Fin k,
              0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)) ∧
            (∀ i : Fin k,
              0 ≤ (v i : ℤ) + ((τ i : Fin k) : ℕ) - (i : ℕ))
          then (Fintype.card {W : ∀ i : Fin k,
              Sym (Fin k)
                (((v i : ℤ) + ((σ i : Fin k) : ℕ) -
                  (i : ℕ)).toNat) //
              ∀ j : Fin k, (∑ i, (W i).1.count j) =
                ((v j : ℤ) + ((τ j : Fin k) : ℕ) -
                  (j : ℕ)).toNat} : ℂ)
          else 0)) = 1 := by
  rw [← t_identity v (staircase_injective v hsort)]
  refine Finset.sum_congr rfl fun τ _ => ?_
  by_cases hτ : stairShift τ ≤ diagExp v
  · have hτ' := (stair_guard_iff v τ).mp hτ
    rw [if_pos hτ, Finset.mul_sum]
    refine Finset.sum_congr rfl fun σ _ => ?_
    by_cases hσ : ∀ i : Fin k,
        0 ≤ (v i : ℤ) + ((σ i : Fin k) : ℕ) - (i : ℕ)
    · rw [if_pos ⟨hσ, hτ'⟩, if_pos hσ, coeff_hSub_prod]
      rw [show (Fintype.card {W : ∀ i : Fin k,
          Sym (Fin k)
            (((v i : ℤ) + ((σ i : Fin k) : ℕ) -
              (i : ℕ)).toNat) //
          ∀ j : Fin k, (∑ i, (W i).1.count j) =
            (diagExp v - stairShift τ) j}) =
        Fintype.card {W : ∀ i : Fin k,
          Sym (Fin k)
            (((v i : ℤ) + ((σ i : Fin k) : ℕ) -
              (i : ℕ)).toNat) //
          ∀ j : Fin k, (∑ i, (W i).1.count j) =
            ((v j : ℤ) + ((τ j : Fin k) : ℕ) -
              (j : ℕ)).toNat} from
        Fintype.card_congr (Equiv.subtypeEquivRight fun W =>
          forall_congr' fun j => by
            rw [stair_margin_eq v τ hτ j])]
      ring
    · rw [if_neg (fun hc => hσ hc.1), if_neg hσ]
      ring
  · rw [if_neg hτ, mul_zero]
    rw [Finset.sum_eq_zero fun σ _ => by
      rw [if_neg (fun hc =>
        hτ ((stair_guard_iff v τ).mpr hc.2)), mul_zero]]

end RS

-- From RS.Classical.SchurTheory.JTOrtho
/-!
# Orthonormality of the Jacobi–Trudi characters

The Jacobi–Trudi characters are orthonormal for the class inner
product of the symmetric group, which is what makes them the
irreducible characters.
-/

namespace RS

open Finset Equiv

open scoped Classical in
/-- **The Jacobi–Trudi characters are of unit norm** for the class
inner product — which is what makes them irreducible characters. -/
theorem jtChar_orthonormal (μ : YoungDiagram) :
    ((μ.card.factorial : ℂ))⁻¹ *
      ∑ π : Equiv.Perm (Fin μ.card), jtChar μ π * jtChar μ π = 1 := by
  set n := μ.card with hn_def
  -- ═══════ SETUP: THE SORT HYPOTHESIS FOR `t_count` ═══════
  have hsort : ∀ i j : Fin μ.rowLens.length, i ≤ j →
      (fun i : Fin μ.rowLens.length => μ.rowLens.get i) j ≤
      (fun i : Fin μ.rowLens.length => μ.rowLens.get i) i :=
    μ.rowLens_sorted.antitone_get
  suffices hsum : (∑ π : Equiv.Perm (Fin n),
      jtChar μ π * jtChar μ π : ℂ) = (n.factorial : ℂ) by
    rw [hsum, inv_mul_cancel₀
      (by exact_mod_cast Nat.factorial_ne_zero n)]
  -- ═══════ STAGE 1: EXPAND `jtChar` AND EXCHANGE THE SUMS ═══════
  -- to ∑ σ ∑ τ ... (∑ π colourChar * colourChar)
  have hstep1 : (∑ π : Equiv.Perm (Fin n),
      jtChar μ π * jtChar μ π : ℂ) =
    ∑ σ : Equiv.Perm (Fin μ.rowLens.length), ∑ τ : Equiv.Perm (Fin
      μ.rowLens.length),
      ((Equiv.Perm.sign σ : ℤ) : ℂ) * ((Equiv.Perm.sign τ : ℤ) : ℂ) *
        (if (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
          then ∑ π : Equiv.Perm (Fin n),
            (colourChar (jtComp μ σ) π : ℂ) * (colourChar (jtComp μ τ) π : ℂ)
          else 0) := by
    -- Expand jtChar * jtChar as a double sum
    rw [Finset.sum_congr rfl (fun (π : Equiv.Perm (Fin n)) (_ : π ∈ Finset.univ)
      =>
      show jtChar μ π * jtChar μ π =
        ∑ σ : Equiv.Perm (Fin μ.rowLens.length), ∑ τ : Equiv.Perm (Fin
          μ.rowLens.length),
          (((Equiv.Perm.sign σ : ℤ) : ℂ) *
            (if ∀ i, 0 ≤ jtSigned μ σ i
              then (colourChar (jtComp μ σ) π : ℂ) else 0)) *
          (((Equiv.Perm.sign τ : ℤ) : ℂ) *
            (if ∀ i, 0 ≤ jtSigned μ τ i
              then (colourChar (jtComp μ τ) π : ℂ) else 0))
      from by rw [jtChar, Finset.sum_mul_sum])]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun σ _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun τ _ => ?_
    by_cases hσ : ∀ i, 0 ≤ jtSigned μ σ i
    · by_cases hτ : ∀ i, 0 ≤ jtSigned μ τ i
      · rw [if_pos ⟨hσ, hτ⟩, Finset.mul_sum]
        refine Finset.sum_congr rfl fun π _ => ?_
        rw [if_pos hσ, if_pos hτ]; ring
      · rw [if_neg (fun hc => hτ hc.2)]
        rw [Finset.sum_eq_zero fun π _ => by
          rw [if_neg hτ, mul_zero, mul_zero]]
        rw [mul_zero]
    · rw [if_neg (fun hc => hσ hc.1)]
      rw [show (∑ π : Equiv.Perm (Fin n),
        ((Equiv.Perm.sign σ : ℤ) : ℂ) *
          (if ∀ i, 0 ≤ jtSigned μ σ i
            then (colourChar (jtComp μ σ) π : ℂ) else 0) *
          (((Equiv.Perm.sign τ : ℤ) : ℂ) *
            (if ∀ i, 0 ≤ jtSigned μ τ i
              then (colourChar (jtComp μ τ) π : ℂ) else 0))) = 0
        from Finset.sum_eq_zero fun π _ => by
          rw [if_neg hσ, mul_zero, zero_mul]]
      rw [mul_zero]
  -- ═══════ STAGE 2: PRODUCTS OF CHARACTERS AS FILTER CARDS ═══════
  -- colourChar values are ℕ, so colourChar * colourChar is ℕ too
  have hstep2 : ∀ (σ τ : Equiv.Perm (Fin μ.rowLens.length)),
      (∀ i, 0 ≤ jtSigned μ σ i) → (∀ i, 0 ≤ jtSigned μ τ i) →
      (∑ π : Equiv.Perm (Fin n),
        (colourChar (jtComp μ σ) π : ℂ) *
        (colourChar (jtComp μ τ) π : ℂ)) =
      ((∑ π : Equiv.Perm (Fin n),
        colourChar (jtComp μ σ) π * colourChar (jtComp μ τ) π : ℕ) : ℂ) := by
    intro σ τ _ _
    push_cast
    rfl
  -- ═══════ STAGE 3: THE COUNT IS `n!` TIMES A PAIR COUNT ═══════
  have hstep3 : ∀ (σ τ : Equiv.Perm (Fin μ.rowLens.length)),
      (∀ i, 0 ≤ jtSigned μ σ i) → (∀ i, 0 ≤ jtSigned μ τ i) →
      (∑ π : Equiv.Perm (Fin n),
        colourChar (jtComp μ σ) π * colourChar (jtComp μ τ) π : ℕ) =
      n.factorial * Fintype.card {s : Sym (Fin μ.rowLens.length × Fin
        μ.rowLens.length) n //
        (∀ a, (∑ b : Fin μ.rowLens.length, s.1.count (a, b)) = jtComp μ σ a) ∧
        (∀ b, (∑ a : Fin μ.rowLens.length, s.1.count (a, b)) = jtComp μ τ b)}
          := by
    intro σ τ _ _
    rw [Finset.sum_congr rfl (fun (π : Equiv.Perm (Fin n)) (_ : π ∈ Finset.univ)
      =>
      colourChar_mul (jtComp μ σ) (jtComp μ τ) π)]
    exact pair_count_sum (jtComp μ σ) (jtComp μ τ)
  -- ═══════ STAGE 4: PAIR COUNT AS TUPLE COUNT ═══════
  have hstep4 : ∀ (σ τ : Equiv.Perm (Fin μ.rowLens.length)),
      (hσ : ∀ i, 0 ≤ jtSigned μ σ i) → (hτ : ∀ i, 0 ≤ jtSigned μ τ i) →
      Fintype.card {s : Sym (Fin μ.rowLens.length × Fin μ.rowLens.length) n //
        (∀ a, (∑ b : Fin μ.rowLens.length, s.1.count (a, b)) = jtComp μ σ a) ∧
        (∀ b, (∑ a : Fin μ.rowLens.length, s.1.count (a, b)) = jtComp μ τ b)} =
      Fintype.card {W : ∀ a : Fin μ.rowLens.length, Sym (Fin μ.rowLens.length)
        (jtComp μ σ a) //
        ∀ b : Fin μ.rowLens.length, (∑ a : Fin μ.rowLens.length, (W a).1.count
          b) = jtComp μ τ b} := by
    intro σ τ hσ _
    exact pair_tuple_card (jtComp μ σ) (jtComp μ τ) (sum_jtComp μ σ hσ)
  -- ═══════ ASSEMBLY: CHAIN THE FOUR STAGES INTO `t_count` ═══════
  rw [hstep1]
  -- Rewrite each (σ, τ) term
  have hterm : ∀ (σ τ : Equiv.Perm (Fin μ.rowLens.length)),
      ((Equiv.Perm.sign σ : ℤ) : ℂ) * ((Equiv.Perm.sign τ : ℤ) : ℂ) *
        (if (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
          then ∑ π : Equiv.Perm (Fin n),
            (colourChar (jtComp μ σ) π : ℂ) * (colourChar (jtComp μ τ) π : ℂ)
          else 0) =
      (n.factorial : ℂ) *
        (((Equiv.Perm.sign σ : ℤ) : ℂ) * ((Equiv.Perm.sign τ : ℤ) : ℂ) *
          (if (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
            then (Fintype.card {W : ∀ a : Fin μ.rowLens.length,
                Sym (Fin μ.rowLens.length) (jtComp μ σ a) //
              ∀ b : Fin μ.rowLens.length, (∑ a : Fin μ.rowLens.length, (W
                a).1.count b) =
                jtComp μ τ b} : ℂ)
            else 0)) := by
    intro σ τ
    by_cases hboth : (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
    · rw [if_pos hboth, if_pos hboth]
      rw [hstep2 σ τ hboth.1 hboth.2, hstep3 σ τ hboth.1 hboth.2,
        hstep4 σ τ hboth.1 hboth.2]
      push_cast; ring
    · rw [if_neg hboth, if_neg hboth, mul_zero, mul_zero]
  rw [Finset.sum_congr rfl (fun (σ : Equiv.Perm (Fin μ.rowLens.length)) (_ : σ ∈
    Finset.univ) =>
    Finset.sum_congr rfl (fun (τ : Equiv.Perm (Fin μ.rowLens.length)) (_ : τ ∈
      Finset.univ) =>
      hterm σ τ))]
  simp only [← Finset.mul_sum]
  -- Now need: n.factorial * (∑ σ ∑ τ ...) = n.factorial
  -- Suffices: the double sum = 1
  suffices hdbl : (∑ σ : Equiv.Perm (Fin μ.rowLens.length), ∑ τ : Equiv.Perm
    (Fin μ.rowLens.length),
      ((Equiv.Perm.sign σ : ℤ) : ℂ) * ((Equiv.Perm.sign τ : ℤ) : ℂ) *
        (if (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
          then (Fintype.card {W : ∀ a : Fin μ.rowLens.length,
              Sym (Fin μ.rowLens.length) (jtComp μ σ a) //
            ∀ b : Fin μ.rowLens.length, (∑ a : Fin μ.rowLens.length, (W
              a).1.count b) =
              jtComp μ τ b} : ℂ)
          else 0)) = 1 by
    rw [hdbl, mul_one]
  -- Swap sum order to match t_count (which has τ outer, σ inner)
  rw [Finset.sum_comm]
  -- Now: ∑ τ ∑ σ, sign σ * sign τ * if ... then card{W...} else 0
  -- Swap sign σ and sign τ to match t_count
  rw [Finset.sum_congr rfl (fun (τ : Equiv.Perm (Fin μ.rowLens.length)) (_ : τ ∈
    Finset.univ) =>
    Finset.sum_congr rfl (fun (σ : Equiv.Perm (Fin μ.rowLens.length)) (_ : σ ∈
      Finset.univ) =>
      show ((Equiv.Perm.sign σ : ℤ) : ℂ) * ((Equiv.Perm.sign τ : ℤ) : ℂ) *
        (if (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
          then (Fintype.card {W : ∀ a : Fin μ.rowLens.length,
              Sym (Fin μ.rowLens.length) (jtComp μ σ a) //
            ∀ b : Fin μ.rowLens.length, (∑ a : Fin μ.rowLens.length, (W
              a).1.count b) =
              jtComp μ τ b} : ℂ)
          else 0) =
        ((Equiv.Perm.sign τ : ℤ) : ℂ) * ((Equiv.Perm.sign σ : ℤ) : ℂ) *
        (if (∀ i, 0 ≤ jtSigned μ σ i) ∧ (∀ i, 0 ≤ jtSigned μ τ i)
          then (Fintype.card {W : ∀ a : Fin μ.rowLens.length,
              Sym (Fin μ.rowLens.length) (jtComp μ σ a) //
            ∀ b : Fin μ.rowLens.length, (∑ a : Fin μ.rowLens.length, (W
              a).1.count b) =
              jtComp μ τ b} : ℂ)
          else 0) from by ring_nf))]
  -- Now match with t_count
  -- t_count uses v = μ.rowLens.get; jtSigned/jtComp are defined in terms of
  --   this
  -- Need to show-retype to align definitional forms
  convert t_count (fun i : Fin μ.rowLens.length => μ.rowLens.get i) hsort
    using 2
  exact rfl

end RS

-- From RS.Classical.SchurTheory.JTIrreducible
/-!
# Norm one forces a single simple

A `±1`-signed combination of native characters with norm one is
`±` a single native character: group the index set by equivalence
of the underlying simples, express the norm as a sum of integer
squares over the classes, and conclude a unique class with
coefficient `±1`.
-/

namespace RS

open Finset Equiv

/-- A finite sum of integer squares equal to one has exactly one
nonzero term, of value `±1`. -/
theorem sum_sq_eq_one {Q : Type*} [Fintype Q] (Z : Q → ℤ)
    (h : ∑ q : Q, Z q * Z q = 1) :
    ∃ q₀ : Q, (Z q₀ = 1 ∨ Z q₀ = -1) ∧
      ∀ q : Q, q ≠ q₀ → Z q = 0 := by
  classical
  have hnn : ∀ q : Q, 0 ≤ Z q * Z q := fun q => mul_self_nonneg _
  have hex : ∃ q₀ : Q, Z q₀ ≠ 0 := by
    by_contra hc
    rw [not_exists] at hc
    have h0 : (∑ q : Q, Z q * Z q) = 0 :=
      Finset.sum_eq_zero fun q _ => by
        rw [not_not.mp (hc q), mul_zero]
    omega
  obtain ⟨q₀, hq₀⟩ := hex
  have h1 : 1 ≤ Z q₀ * Z q₀ := by
    rcases lt_trichotomy (Z q₀) 0 with hlt | heq | hgt
    · nlinarith
    · exact absurd heq hq₀
    · nlinarith
  have hsplit : (∑ q : Q, Z q * Z q) =
      Z q₀ * Z q₀ + ∑ q ∈ Finset.univ.erase q₀, Z q * Z q := by
    rw [add_comm, Finset.sum_erase_add _ _ (Finset.mem_univ q₀)]
  have hrest : (∑ q ∈ Finset.univ.erase q₀, Z q * Z q) = 0 := by
    have hnn2 : 0 ≤ ∑ q ∈ Finset.univ.erase q₀, Z q * Z q :=
      Finset.sum_nonneg fun q _ => hnn q
    omega
  have hz : ∀ q : Q, q ≠ q₀ → Z q = 0 := by
    intro q hq
    have h2 := (Finset.sum_eq_zero_iff_of_nonneg
      (fun q _ => hnn q)).mp hrest q
      (Finset.mem_erase.mpr ⟨hq, Finset.mem_univ q⟩)
    nlinarith [mul_self_nonneg (Z q)]
  have hsq : Z q₀ * Z q₀ = 1 := by omega
  exact ⟨q₀, mul_self_eq_one_iff.mp hsq, hz⟩

open scoped Classical in
/-- **Norm one forces a single simple.** -/
theorem jt_pm_nChar (μ : YoungDiagram) {J : Type} [Fintype J]
    (ε : J → ℤ)
    (T : J → Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
      (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))))
    (hT : ∀ j, IsSimpleModule
      (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))) (T j))
    (hchar : ∀ π : Equiv.Perm (Fin μ.card),
      jtChar μ π = ∑ j, ((ε j : ℤ) : ℂ) * nChar (T j) π) :
    ∃ S₀ : Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
      (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))),
      IsSimpleModule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
        S₀ ∧
      ((∀ π, jtChar μ π = nChar S₀ π) ∨
        (∀ π, jtChar μ π = - nChar S₀ π)) := by
  classical
  -- ═══════ SETUP: THE CLASSES OF EQUAL CHARACTERS ═══════
  -- Irreducible constituents with equal characters are identified,
  -- and `Z` records the common multiplicity of a class.
  have hip : ∀ j j' : J,
      ((μ.card.factorial : ℂ))⁻¹ *
        ∑ π : Equiv.Perm (Fin μ.card),
          nChar (T j) π * nChar (T j') π⁻¹ =
      (if Nonempty ((rhoS (T j')).Equiv (rhoS (T j)))
        then (1 : ℂ) else 0) := by
    intro j j'
    have := rhoS_isIrreducible (T j) (hT j)
    have := rhoS_isIrreducible (T j') (hT j')
    have : Invertible ((Nat.card (Equiv.Perm (Fin μ.card)) : ℂ)) :=
      invertibleOfNonzero (by
        rw [Nat.card_eq_fintype_card]
        exact_mod_cast Fintype.card_ne_zero)
    have horth := Representation.char_orthonormal
      (rhoS (T j)) (rhoS (T j'))
    rw [show (Nat.card (Equiv.Perm (Fin μ.card)) : ℂ) =
        (μ.card.factorial : ℂ) from by
      rw [Nat.card_eq_fintype_card, Fintype.card_perm,
        Fintype.card_fin]] at horth
    exact horth
  let sd : Setoid J :=
    ⟨fun j j' => Nonempty ((rhoS (T j)).Equiv (rhoS (T j'))),
      fun _ => ⟨Representation.Equiv.refl _⟩,
      fun ⟨e⟩ => ⟨e.symm⟩,
      fun ⟨e⟩ ⟨f⟩ => ⟨e.trans f⟩⟩
  let g : J → Quotient sd := Quotient.mk sd
  have hgr : ∀ j j' : J, g j = g j' ↔
      Nonempty ((rhoS (T j)).Equiv (rhoS (T j'))) := by
    intro j j'
    exact ⟨fun h => Quotient.exact h, fun h => Quotient.sound h⟩
  let Z : Quotient sd → ℤ := fun q =>
    ∑ j ∈ Finset.univ.filter (fun j => g j = q), ε j
  have hZc : ∀ q : Quotient sd, ((Z q : ℤ) : ℂ) =
      ∑ j ∈ Finset.univ.filter (fun j => g j = q),
        ((ε j : ℤ) : ℂ) := by
    intro q
    rw [show Z q = ∑ j ∈ Finset.univ.filter
      (fun j => g j = q), ε j from rfl]
    push_cast
    rfl
  -- ═══════ STAGE 1: THE NORM AS A SUM OF SQUARES ═══════
  have hkey : ((μ.card.factorial : ℂ))⁻¹ *
      (∑ π : Equiv.Perm (Fin μ.card), jtChar μ π * jtChar μ π) =
      ∑ j : J, ∑ j' : J, ((ε j : ℤ) : ℂ) * ((ε j' : ℤ) : ℂ) *
        (if g j = g j' then (1 : ℂ) else 0) := by
    rw [Finset.sum_congr rfl (fun π (_ : π ∈ Finset.univ) => show
      jtChar μ π * jtChar μ π =
        ∑ j : J, ∑ j' : J,
          (((ε j : ℤ) : ℂ) * nChar (T j) π) *
            (((ε j' : ℤ) : ℂ) * nChar (T j') π⁻¹) from by
      rw [show jtChar μ π * jtChar μ π =
        jtChar μ π * jtChar μ π⁻¹ from by rw [jtChar_inv]]
      rw [hchar π, hchar π⁻¹, Finset.sum_mul_sum])]
    rw [Finset.sum_comm]
    rw [Finset.sum_congr rfl
      (fun j (_ : j ∈ Finset.univ) => Finset.sum_comm)]
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j' _ => ?_
    rw [show (if g j = g j' then (1 : ℂ) else 0) =
      (if Nonempty ((rhoS (T j')).Equiv (rhoS (T j)))
        then (1 : ℂ) else 0) from by
      by_cases hc : Nonempty ((rhoS (T j')).Equiv (rhoS (T j)))
      · rw [if_pos hc, if_pos ((hgr j j').mpr ⟨hc.some.symm⟩)]
      · rw [if_neg hc, if_neg (fun hgj => hc
          ⟨((hgr j j').mp hgj).some.symm⟩)]]
    rw [← hip j j']
    rw [Finset.mul_sum, Finset.mul_sum]
    refine Eq.trans ?_ (Finset.mul_sum _ _ _).symm
    refine Finset.sum_congr rfl fun π _ => ?_
    ring
  have hnorm : (∑ q : Quotient sd,
      ((Z q : ℤ) : ℂ) * ((Z q : ℤ) : ℂ)) = 1 := by
    have h0 := jtChar_orthonormal μ
    rw [hkey] at h0
    rw [← h0]
    rw [Finset.sum_congr rfl (fun j (_ : j ∈ Finset.univ) => show
      (∑ j' : J, ((ε j : ℤ) : ℂ) * ((ε j' : ℤ) : ℂ) *
        (if g j = g j' then (1 : ℂ) else 0)) =
      ((ε j : ℤ) : ℂ) * ((Z (g j) : ℤ) : ℂ) from by
      rw [Finset.sum_congr rfl (fun j' (_ : j' ∈ Finset.univ) =>
        show ((ε j : ℤ) : ℂ) * ((ε j' : ℤ) : ℂ) *
            (if g j = g j' then (1 : ℂ) else 0) =
          (if g j' = g j
            then ((ε j : ℤ) : ℂ) * ((ε j' : ℤ) : ℂ) else 0)
        from by
        by_cases hc : g j = g j'
        · rw [if_pos hc, if_pos hc.symm, mul_one]
        · rw [if_neg hc, if_neg (fun h => hc h.symm), mul_zero])]
      rw [← Finset.sum_filter, hZc, Finset.mul_sum])]
    rw [← Fintype.sum_fiberwise g
      (fun j => ((ε j : ℤ) : ℂ) * ((Z (g j) : ℤ) : ℂ))]
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [show (∑ j : {j : J // g j = q},
        ((ε j.1 : ℤ) : ℂ) * ((Z (g j.1) : ℤ) : ℂ)) =
      ∑ j : {j : J // g j = q},
        ((ε j.1 : ℤ) : ℂ) * ((Z q : ℤ) : ℂ) from
      Finset.sum_congr rfl fun j _ => by rw [j.2]]
    rw [← Finset.sum_mul]
    congr 1
    rw [hZc]
    exact Finset.sum_subtype _ (fun j =>
      ⟨fun h => (Finset.mem_filter.mp h).2,
        fun h => Finset.mem_filter.mpr ⟨Finset.mem_univ j, h⟩⟩)
      (fun j => ((ε j : ℤ) : ℂ))
  have hnormZ : (∑ q : Quotient sd, Z q * Z q) = 1 := by
    have h2 : (((∑ q : Quotient sd, Z q * Z q : ℤ)) : ℂ) =
        ((1 : ℤ) : ℂ) := by
      push_cast
      exact_mod_cast hnorm
    exact_mod_cast h2
  -- ═══════ STAGE 2: ONE CLASS CARRIES MULTIPLICITY ±1 ═══════
  obtain ⟨q₀, hpm, hzero⟩ := sum_sq_eq_one Z hnormZ
  refine ⟨T q₀.out, hT q₀.out, ?_⟩
  -- ═══════ STAGE 3: COLLAPSE THE SUM TO THAT CLASS ═══════
  have hcollapse : ∀ π : Equiv.Perm (Fin μ.card),
      jtChar μ π = ((Z q₀ : ℤ) : ℂ) * nChar (T q₀.out) π := by
    intro π
    rw [hchar π]
    rw [← Fintype.sum_fiberwise g
      (fun j => ((ε j : ℤ) : ℂ) * nChar (T j) π)]
    rw [Finset.sum_congr rfl (fun q (_ : q ∈ Finset.univ) => show
      (∑ j : {j : J // g j = q},
        ((ε j.1 : ℤ) : ℂ) * nChar (T j.1) π) =
      ((Z q : ℤ) : ℂ) * nChar (T q.out) π from by
      rw [show (∑ j : {j : J // g j = q},
          ((ε j.1 : ℤ) : ℂ) * nChar (T j.1) π) =
        ∑ j : {j : J // g j = q},
          ((ε j.1 : ℤ) : ℂ) * nChar (T q.out) π from
        Finset.sum_congr rfl fun j _ => by
          rw [nChar_of_equiv (((hgr j.1 q.out).mp
            (by rw [j.2]; exact (Quotient.out_eq q).symm)).some)
            π]]
      rw [← Finset.sum_mul, hZc]
      congr 1
      exact (Finset.sum_subtype _ (fun j =>
        ⟨fun h => (Finset.mem_filter.mp h).2,
          fun h => Finset.mem_filter.mpr ⟨Finset.mem_univ j, h⟩⟩)
        (fun j => ((ε j : ℤ) : ℂ))).symm)]
    rw [Finset.sum_eq_single q₀
      (fun q _ hq => by rw [hzero q hq]; push_cast; ring)
      (fun h => absurd (Finset.mem_univ q₀) h)]
  rcases hpm with h1 | h1
  · left
    intro π
    rw [hcollapse π, h1]
    push_cast
    ring
  · right
    intro π
    rw [hcollapse π, h1]
    push_cast
    ring

end RS

-- From RS.Classical.SchurTheory.JTSimple
/-!
# The Jacobi–Trudi character is plus-or-minus a native character
-/

namespace RS

open scoped Classical in
/-- **The Jacobi–Trudi character is `±` a single native
character.** -/
theorem jtChar_pm_simple (μ : YoungDiagram) :
    ∃ S₀ : Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
      (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))),
      IsSimpleModule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
        S₀ ∧
      ((∀ π, jtChar μ π = nChar S₀ π) ∨
        (∀ π, jtChar μ π = - nChar S₀ π)) := by
  obtain ⟨J, hJ, ε, T, hT, hε, hchar⟩ := jtChar_eq_sum_sign_nChar μ
  let := hJ
  exact jt_pm_nChar μ ε T hT hchar

end RS

-- From RS.Classical.SchurTheory.SignResolve
/-!
# The sign resolution

The Jacobi–Trudi character degree is a ratio of positive naturals,
so in the `±`-dichotomy of `jtChar_pm_simple` only the positive
sign survives: the Jacobi–Trudi character IS a native character.
-/

namespace RS

open Finset

/-- The staircase exponents strictly decrease. -/
theorem eStair_strictAnti (μ : YoungDiagram)
    {i j : Fin μ.rowLens.length} (hij : i < j) :
    eStair μ j < eStair μ i := by
  have hmono : μ.rowLens.get j ≤ μ.rowLens.get i :=
    (List.sortedGE_iff_antitone_get.mp μ.rowLens_sorted)
      (le_of_lt hij)
  have hi := i.isLt
  have hj := j.isLt
  have hij' : (i : ℕ) < (j : ℕ) := hij
  rw [eStair, eStair]
  omega

/-- **Positivity of the degree**: a positive natural multiple of
`jtChar μ 1` is a positive natural. -/
theorem jtChar_one_pos_identity (μ : YoungDiagram) :
    ∃ N D : ℕ, 0 < N ∧ 0 < D ∧
      (D : ℂ) * jtChar μ 1 = (N : ℂ) := by
  classical
  refine ⟨μ.card.factorial *
      ∏ i : Fin μ.rowLens.length, ∏ j ∈ Finset.Ioi i,
        (eStair μ (Fin.revPerm j) - eStair μ (Fin.revPerm i)),
    ∏ i : Fin μ.rowLens.length, (eStair μ i).factorial,
    ?_, ?_, ?_⟩
  · refine Nat.mul_pos (Nat.factorial_pos _)
      (Finset.prod_pos fun i _ => Finset.prod_pos fun j hj => ?_)
    have hij : i < j := Finset.mem_Ioi.mp hj
    have hrev : Fin.revPerm j < Fin.revPerm i := by
      have hi := i.isLt
      have hj' := j.isLt
      have h1 : ((Fin.revPerm j : Fin _) : ℕ) =
          _ - ((j : ℕ) + 1) := Fin.val_rev j
      have h2 : ((Fin.revPerm i : Fin _) : ℕ) =
          _ - ((i : ℕ) + 1) := Fin.val_rev i
      have hij' : (i : ℕ) < (j : ℕ) := hij
      rw [Fin.lt_def, h1, h2]
      omega
    exact Nat.sub_pos_of_lt (eStair_strictAnti μ hrev)
  · exact Finset.prod_pos fun i _ => Nat.factorial_pos _
  · rw [jtChar_one_eq]
    have h2 := diagramSchur_delta_mul μ
    push_cast
    rw [show ((∏ i : Fin μ.rowLens.length,
        ((eStair μ i).factorial : ℂ))) *
        ((μ.card.factorial : ℂ) * diagramSchur μ deltaSeq) =
      (μ.card.factorial : ℂ) *
        (diagramSchur μ deltaSeq *
          ∏ i : Fin μ.rowLens.length,
            ((eStair μ i).factorial : ℂ)) from by ring]
    rw [h2]
    congr 1
    refine Finset.prod_congr rfl fun i _ => ?_
    refine Finset.prod_congr rfl fun j hj => ?_
    have hij : i < j := Finset.mem_Ioi.mp hj
    have hrev : Fin.revPerm j < Fin.revPerm i := by
      have hi := i.isLt
      have hj' := j.isLt
      have h1 : ((Fin.revPerm j : Fin _) : ℕ) =
          _ - ((j : ℕ) + 1) := Fin.val_rev j
      have h2 : ((Fin.revPerm i : Fin _) : ℕ) =
          _ - ((i : ℕ) + 1) := Fin.val_rev i
      have hij' : (i : ℕ) < (j : ℕ) := hij
      rw [Fin.lt_def, h1, h2]
      omega
    rw [Nat.cast_sub (le_of_lt (eStair_strictAnti μ hrev))]

open scoped Classical in
/-- **The Jacobi–Trudi character is a native character.** -/
theorem jtChar_eq_nChar (μ : YoungDiagram) :
    ∃ S₀ : Submodule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
      (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card))),
      IsSimpleModule (MonoidAlgebra ℂ (Equiv.Perm (Fin μ.card)))
        S₀ ∧
      ∀ π, jtChar μ π = nChar S₀ π := by
  obtain ⟨S₀, hS₀, hpm⟩ := jtChar_pm_simple μ
  refine ⟨S₀, hS₀, ?_⟩
  rcases hpm with hpos | hneg
  · exact hpos
  · exfalso
    obtain ⟨N, D, hN, hD, hid⟩ := jtChar_one_pos_identity μ
    rw [hneg 1] at hid
    rw [show nChar S₀ 1 =
        ((Module.finrank ℂ (subCarrier S₀) : ℕ) : ℂ) from by
      rw [nChar, Representation.char_one]] at hid
    have hcast : ((D * Module.finrank ℂ (subCarrier S₀) + N :
        ℕ) : ℂ) = 0 := by
      push_cast
      linear_combination -hid
    have h0 : D * Module.finrank ℂ (subCarrier S₀) + N = 0 := by
      exact_mod_cast hcast
    omega

end RS
