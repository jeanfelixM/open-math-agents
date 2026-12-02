import Mathlib.Algebra.Order.Ring.Nat
import Mathlib.Tactic.Ring

/-! A degree certificate for the exact natural-number expression in Factory's
rare-distance cutoff. Subtraction only increases our bound when dropped. -/
namespace RareDistanceRate

inductive Expr
  | input
  | lit (n : ℕ)
  | add (x y : Expr)
  | mul (x y : Expr)
  | sup (x y : Expr)
  | sub (x y : Expr)
  | pow (x : Expr) (n : ℕ)
  | roundEven (x : Expr)

instance (n : ℕ) : OfNat Expr n := ⟨.lit n⟩
instance : Add Expr := ⟨.add⟩
instance : Mul Expr := ⟨.mul⟩
instance : Sub Expr := ⟨.sub⟩
instance : HPow Expr ℕ Expr := ⟨.pow⟩

def Expr.eval : Expr → ℕ → ℕ
  | .input, k => k
  | .lit n, _ => n
  | .add x y, k => x.eval k + y.eval k
  | .mul x y, k => x.eval k * y.eval k
  | .sup x y, k => max (x.eval k) (y.eval k)
  | .sub x y, k => x.eval k - y.eval k
  | .pow x n, k => (x.eval k)^n
  | .roundEven x, k => x.eval k + 2 - x.eval k % 2

def Expr.degree : Expr → ℕ
  | .input => 1
  | .lit _ => 0
  | .add x y | .sup x y => max x.degree y.degree
  | .mul x y => x.degree + y.degree
  | .sub x _ | .roundEven x => x.degree
  | .pow x n => x.degree * n

def Expr.coeff : Expr → ℕ
  | .input => 1
  | .lit n => n
  | .add x y | .sup x y => x.coeff + y.coeff
  | .mul x y => x.coeff * y.coeff
  | .sub x _ => x.coeff
  | .pow x n => x.coeff^n
  | .roundEven x => x.coeff + 2

private theorem sum_bound {a b c d i j k : ℕ}
    (ha : a ≤ c * (k+1)^i) (hb : b ≤ d * (k+1)^j) :
    a+b ≤ (c+d) * (k+1)^(max i j) := by
  rw [Nat.add_mul]
  apply Nat.add_le_add (ha.trans ?_) (hb.trans ?_)
  · exact Nat.mul_le_mul_left c (Nat.pow_le_pow_right (by omega) (le_max_left i j))
  · exact Nat.mul_le_mul_left d (Nat.pow_le_pow_right (by omega) (le_max_right i j))

theorem Expr.bound (x : Expr) (k : ℕ) : x.eval k ≤ x.coeff * (k+1)^x.degree := by
  induction x with
  | input => simp [eval, coeff, degree]
  | lit n => simp [eval, coeff, degree]
  | add x y hx hy => exact sum_bound hx hy
  | sup x y hx hy =>
    exact (max_le (Nat.le_add_right _ _) (Nat.le_add_left _ _)).trans (sum_bound hx hy)
  | mul x y hx hy =>
    simp only [eval, coeff, degree, pow_add]
    exact (Nat.mul_le_mul hx hy).trans_eq (by ring)
  | sub x y hx _ => exact (Nat.sub_le _ _).trans hx
  | pow x n hx =>
    simp only [eval, coeff, degree, pow_mul]
    exact (Nat.pow_le_pow_left hx n).trans_eq (mul_pow ..)
  | roundEven x hx =>
    apply (Nat.sub_le _ _).trans
    change x.eval k + 2 ≤ (x.coeff + 2) * (k+1)^x.degree
    simpa using sum_bound (j := 0) hx (show 2 ≤ 2*(k+1)^0 by simp)

/-- This expression is matched definitionally to the geometric theorem's
cutoff in the companion module. The input is the desired rare label count. -/
def threshold : Expr :=
  let t := Expr.input
  let k : Expr := 2 * (t + 1)
  let α : Expr := 4*k*(2*k-1)
  let κ : Expr := .lit (10^7) * α^2
  let j : Expr := 2*κ+2
  let q : Expr := (κ*j)^2
  let g : Expr := 4*q^2*j
  let β : Expr := 6*α*g
  let cap : Expr := .lit (10^6) * β
  let m : Expr := 1600*cap^2+1
  let h : Expr := .lit (6000^3*2^68) * cap^24*m^34
  let c₁ := Expr.lit (16*758^3)
  let c₂ := Expr.lit (96^3)
  let base := Expr.sup (2*j^2) (.sup (4096*q^19*j) (.sup (c₂*κ^3*g^4) (100*h*β)))
  let s := base.roundEven
  let f : Expr := 2*s^6
  let ξ := Expr.sup (.lit (10^5)*α*s*f) (.lit (8*10^8)*cap*β)
  let u : Expr := ξ+1
  let big := Expr.sup (2*(k-1)^2+3) (.sup (.lit (3840^3)*u^10+4*u*(k-1))
    (.sup (c₁*ξ^4) (.sup (4*ξ+1) (.lit (3*10^6)*α*s*f^4+1))))
  big + (3+2*t^2)

theorem threshold_degree : threshold.degree = 247400 := by rfl

theorem threshold_bound (t : ℕ) :
    threshold.eval t ≤ threshold.coeff * (t+1)^247400 := by
  rw [← threshold_degree]
  exact threshold.bound t

#print axioms threshold_bound

end RareDistanceRate
