import MeanderSchur

---- Combinations ----

/-!
# Character weights and positive combinations

This section converts characters to signed rational vectors with an exact
auto-correlation identity. It applies both to immanants and products.
-/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341
open MvPolynomial (C X)

variable {n : ℕ}

theorem scaled_positive {p : PowRing} (r : ℚ) (hr : 0 ≤ r)
    (h : SchurPositive p) : SchurPositive (C r * p) := by
  obtain ⟨l, hl, he⟩ := h
  refine ⟨l.map (fun t => (r * t.1, t.2)), ?_, ?_⟩
  · intro t ht
    obtain ⟨u, hu, rfl⟩ := List.mem_map.mp ht
    exact ⟨mul_nonneg hr (hl u hu).1, (hl u hu).2⟩
  · rw [he, List.map_map, ← List.sum_map_mul_left]
    simp only [Function.comp_def, map_mul, mul_assoc]

theorem add_positive {p q : PowRing} (hp : SchurPositive p)
    (hq : SchurPositive q) : SchurPositive (p+q) := by
  obtain ⟨l, hl, rfl⟩ := hp
  obtain ⟨m, hm, rfl⟩ := hq
  refine ⟨l++m, ?_, by rw [List.map_append, List.sum_append]⟩
  exact fun t ht => (List.mem_append.mp ht).elim (hl _) (hm _)

theorem zero_positive : SchurPositive 0 :=
  ⟨[], by simp, by simp⟩

theorem positive_induction {P : PowRing → Prop}
    (hzero : P 0) (hadd : ∀ a b, P a → P b → P (a+b))
    (hmul : ∀ r : ℚ, 0 ≤ r → ∀ a, P a → P (C r * a))
    (hbase : ∀ μ : YoungDiagram, P (schur μ.rowLens)) (f : PowRing)
    (hf : SchurPositive f) : P f := by
  obtain ⟨l, hl, rfl⟩ := hf
  induction l with
  | nil => exact hzero
  | cons u l ih =>
    rw [List.map_cons, List.sum_cons]
    obtain ⟨hr, hdesc, hpos⟩ := hl u List.mem_cons_self
    apply hadd
    · apply hmul _ hr
      have hw : u.2.SortedGE := List.sortedGE_iff_pairwise.mpr hdesc
      simpa only [YoungDiagram.rowLens_ofRowLens_eq_self (hw := hw) hpos] using
        hbase (YoungDiagram.ofRowLens u.2 hw)
    · exact ih (fun x hx => hl _ (List.mem_cons_of_mem _ hx))

theorem class_contract (p : Class n) : ∃ c : ℚ, 0 < c ∧
    ∀ g : GroupN n, (∑ k, charQ p (g * k) * charQ p k) = c * charQ p g := by
  obtain ⟨c, hc, h⟩ := gram_kernel p
  refine ⟨c⁻¹, inv_pos.mpr hc, fun g => ?_⟩
  have he := h g 1
  rw [inv_one, mul_one, ← Equiv.sum_comp (Equiv.inv (GroupN n))] at he
  simp only [Equiv.inv_apply, inv_inv, one_mul] at he
  rw [he, inv_mul_cancel_left₀ hc.ne']

theorem contract_sum (p : Class n) (c : ℚ)
    (he : ∀ g : GroupN n, (∑ k, charQ p (g*k) * charQ p k) = c * charQ p g)
    (F : GroupN n → PowRing) :
    (∑ g, ∑ k, C (charQ p g * charQ p k) * F (g*k⁻¹)) =
      C c * ∑ g, C (charQ p g) * F g := by
  rw [sum_comm]
  have hr (k : GroupN n) :
      (∑ g, C (charQ p g * charQ p k) * F (g*k⁻¹)) =
      ∑ g, C (charQ p (g*k) * charQ p k) * F g := by
    rw [← Equiv.sum_comp (Equiv.mulRight k)]
    exact sum_congr rfl fun g _ => by simp
  rw [sum_congr rfl fun k _ => hr k, sum_comm, mul_sum]
  exact sum_congr rfl fun g _ => by
    rw [← sum_mul, ← map_sum, he, map_mul, mul_assoc]

theorem schur_as_square (p : Class n) :
    ∃ b : ℚ, 0 < b ∧
    (∑ g, ∑ k, C (charQ p g * charQ p k) * cycleSym (g*k⁻¹)) =
      C b * schur (rows p) := by
  obtain ⟨c, hc, he⟩ := class_contract p
  refine ⟨c * n.factorial, by positivity, ?_⟩
  rw [contract_sum p c he cycleSym, map_mul, mul_assoc]
  congr 1
  apply MvPolynomial.funext
  intro x
  apply Rat.cast_injective (α := ℂ)
  change valHom x _ = valHom x _
  rw [map_sum, map_mul, val_C, Rat.cast_natCast, ← diagram_rows, val_schur,
      ← charAt_frob _ (diagram_size p), mul_inv_cancel_left₀ (by exact_mod_cast Nat.factorial_ne_zero n)]
  refine sum_congr rfl fun g _ => ?_
  rw [map_mul, val_C, charQ_cast, cycleSym, val_prod]
  rfl

theorem diagram_surj (μ : YoungDiagram) :
    ∃ p : Class μ.card, rows p = μ.rowLens := by
  let p : Class μ.card :=
    ⟨(↑μ.rowLens : Multiset ℕ), fun {i} hi => μ.pos_of_mem_rowLens i (by simpa using hi),
      by rw [Multiset.sum_coe, Fintype.card_fin]; exact (card_eq_sum_rowLens μ).symm⟩
  refine ⟨p, List.Perm.eq_of_pairwise' (rows_sorted p).pairwise μ.rowLens_sorted.pairwise ?_⟩
  exact Multiset.coe_eq_coe.mp (Multiset.sort_eq p.parts (· ≥ ·))

end
end MeanderSchur

---- Products ----

/-!
# Schur positivity is multiplicative

A character autocorrelation realizes each Schur function as a positive
rational multiple of a square. Products of such squares are squares on
the disjoint union. This proves positivity without a tableaux rule.
-/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341
open MvPolynomial (C X)

variable {n m : ℕ}

def joinPerm (n m : ℕ) : (GroupN n × GroupN m) →* GroupN (n+m) :=
  (finSumFinEquiv : Fin n ⊕ Fin m ≃ Fin (n+m)).permCongrHom.toMonoidHom.comp
    (Perm.sumCongrHom (Fin n) (Fin m))

theorem cycleSym_join (f : GroupN n) (g : GroupN m) :
    cycleSym (joinPerm n m (f,g)) = cycleSym f * cycleSym g := by
  have ht : (joinPerm n m (f,g)).cycleType = f.cycleType + g.cycleType := by
    change (finSumFinEquiv.permCongr (Equiv.sumCongr f g)).cycleType = _
    rw [cycleType_permCongr, cycleType_sumCongr]
  have he : (joinPerm n m (f,g)).partition.parts = f.partition.parts + g.partition.parts := by
    have hf : f.cycleType.sum ≤ n := by simpa using f.sum_cycleType_le
    have hg : g.cycleType.sum ≤ m := by simpa using g.sum_cycleType_le
    simp only [Perm.parts_partition, Fintype.card_fin, ← Perm.sum_cycleType, ht, Multiset.sum_add]
    rw [show (n+m - (f.cycleType.sum + g.cycleType.sum)) =
          n - f.cycleType.sum + (m - g.cycleType.sum) by omega,
      Multiset.replicate_add]
    ac_rfl
  simp only [cycleSym_parts, he, Multiset.map_add, Multiset.prod_add]

def form (a : GroupN n → ℚ) : PowRing :=
  ∑ g, ∑ k, C (a g * a k) * cycleSym (g*k⁻¹)

theorem form_mul (a : GroupN n → ℚ) (b : GroupN m → ℚ) :
    SchurPositive (form a * form b) := by
  let c (u : GroupN n × GroupN m) := a u.1 * b u.2
  have he : form a * form b =
      ∑ u, ∑ v, C (c u * c v) * cycleSym (joinPerm n m u * (joinPerm n m v)⁻¹) := by
    simp_rw [form, Finset.sum_mul, Finset.mul_sum, Fintype.sum_prod_type]
    refine sum_congr rfl fun g _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun h _ => sum_congr rfl fun k _ => sum_congr rfl fun l _ => ?_
    rw [← map_inv, ← map_mul]
    change _ = C ((a g * b h) * (a k * b l)) *
      cycleSym (joinPerm n m (g * k⁻¹, h * l⁻¹))
    simp only [cycleSym_join, map_mul]
    ring
  rw [he]
  exact square_positive (joinPerm n m) c

theorem schur_mul (μ ν : YoungDiagram) :
    SchurPositive (schur μ.rowLens * schur ν.rowLens) := by
  obtain ⟨p, hp⟩ := diagram_surj μ
  obtain ⟨q, hq⟩ := diagram_surj ν
  obtain ⟨a, ha, he⟩ := schur_as_square p
  obtain ⟨b, hb, hf⟩ := schur_as_square q
  have h := form_mul (charQ p) (charQ q)
  unfold form at h
  rw [he, hf, hp, hq, mul_mul_mul_comm, ← map_mul] at h
  exact cancel_positive _ (mul_pos ha hb) h

theorem product_positive {f g : PowRing} (hf : SchurPositive f) (hg : SchurPositive g) :
    SchurPositive (f*g) := by
  refine positive_induction (P := fun a => SchurPositive (a*g)) ?_ ?_ ?_ ?_ f hf
  · rw [zero_mul]; exact zero_positive
  · intro a b ha hb
    rw [add_mul]
    exact add_positive ha hb
  · intro r hr a ha
    rw [mul_assoc]
    exact scaled_positive r hr ha
  · intro μ
    refine positive_induction (P := fun b => SchurPositive (schur μ.rowLens * b))
      ?_ ?_ ?_ (schur_mul μ) g hg
    · rw [mul_zero]; exact zero_positive
    · intro a b ha hb
      rw [mul_add]
      exact add_positive ha hb
    · intro r hr b hb
      rw [mul_left_comm]
      exact scaled_positive r hr hb

end
end MeanderSchur

---- Immanants ----

/-!
# Every character immanant of a rational compression

The signed permutations in the determinant argument may be replaced
by arbitrary rational weights on the permutations. The diagonal
autocorrelation then recovers each irreducible character.
-/

namespace MeanderSchur
noncomputable section

open Finset Equiv RS OMA.S_mo_479341
open MvPolynomial (C X)

variable {n m : ℕ} {J : Type} [Fintype J]

def permProduct (M : Matrix (Fin m) (Fin m) PowRing) (σ : GroupN m) :=
  ∏ i, M (σ i) i

def immanant (p : Class m) (M : Matrix (Fin m) (Fin m) PowRing) :=
  ∑ σ, C (charQ p σ) * permProduct M σ

theorem compress_imm {H : Matrix J J PowRing} (f : J → GroupN n)
    (hf : ∀ u v, H u v = cycleSym (f u * (f v)⁻¹)) (a : Fin m → J → ℚ) (p : Class m) :
    SchurPositive (immanant p (compress a H)) := by
  classical
  let w (z : GroupN m × (Fin m → J)) := charQ p z.1 * ∏ i, a (z.1 i) (z.2 i)
  have hh (σ τ : GroupN m) :
      (∑ u : Fin m → J, ∑ v : Fin m → J,
        C (w (σ,u) * w (τ,v)) *
          cycleSym (signedBlock f (σ,u) * (signedBlock f (τ,v))⁻¹)) =
      C (charQ p σ * charQ p τ) * permProduct (compress a H) (σ * τ⁻¹) := by
    have hu : permProduct (compress a H) (σ * τ⁻¹) =
        ∏ i, compress a H (σ i) (τ i) := by
      rw [permProduct, ← Equiv.prod_comp τ]
      simp only [Perm.mul_apply, Perm.inv_def, Equiv.symm_apply_apply]
    rw [hu]
    unfold compress
    simp only [Matrix.of_apply]
    rw [Fintype.prod_sum, mul_sum]
    refine sum_congr rfl fun u _ => ?_
    rw [Fintype.prod_sum, mul_sum]
    refine sum_congr rfl fun v _ => ?_
    simp only [signedBlock, w, cycleSym_blocks_pair, prod_mul_distrib, hf, ← map_prod, map_mul]
    ring
  obtain ⟨c, hc, h⟩ := class_contract p
  have ha := square_positive (signedBlock (I := Fin m) f) w
  have he : (∑ z, ∑ y, C (w z * w y) *
      cycleSym (signedBlock f z * (signedBlock f y)⁻¹)) =
      C c * immanant p (compress a H) := by
    simp_rw [Fintype.sum_prod_type]
    rw [sum_congr rfl fun σ _ => Finset.sum_comm]
    simp_rw [hh]
    exact contract_sum p c h _
  rw [he] at ha
  exact cancel_positive _ hc ha

theorem meander_immanant (n m : ℕ) (a : Fin m → Matching n → ℚ) (p : Class m) :
    SchurPositive (immanant p (compress a (meander n))) := by
  obtain ⟨f, hf⟩ := arch_decomposition n
  exact compress_imm f hf a p

end
end MeanderSchur
