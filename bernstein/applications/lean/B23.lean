import Mathlib

/-!
# A negative principal minor of the bivariate Bernstein collocation matrix of degree 23

`bern d p q` is the Bernstein basis polynomial of degree `d` with index `q`, evaluated at the
domain point `p / d` of the triangle in barycentric coordinates. The theorem `not_P_23` exhibits
131 distinct domain points of degree 23 whose principal submatrix of the collocation matrix has
negative determinant. The proof factors the matrix as `L * U` over the rationals, with `L` unit
lower triangular and `U` upper triangular, and evaluates the factors by `native_decide`. Everything else is checked by the kernel.
-/

open Matrix BigOperators

-- The numerical facts below are established by evaluating code (`native_decide`).
-- This option records that the Lean compiler is trusted for them, in addition to the kernel.
set_option trustEvalAsAxioms true

namespace Bernstein23

/-- Bernstein basis polynomial with index `q` at the barycentric point `p / d`. -/
def bern (d : ℕ) (p q : Fin 3 → ℕ) : ℚ :=
  (d.factorial : ℚ) / (∏ i, ((q i).factorial : ℚ)) * ∏ i, ((p i : ℚ) / d) ^ (q i)

/-- Row `i` (from 1) selects `(i, j, 23 - i - j)` when bit `j - 1` of the `i`-th entry is set. -/
def masks : Array ℕ :=
  #[1040704, 520436, 259840, 115320, 57340, 61050, 14330, 722, 3933, 764,
    1396, 112, 182, 127, 23, 23, 15, 7, 1, 0, 0]

def ptsArr : Array (ℕ × ℕ × ℕ) := Id.run do
  let mut a : Array (ℕ × ℕ × ℕ) := #[]
  for i in [1:22] do
    for j in [1:23 - i] do
      if (masks[i - 1]!).testBit (j - 1) then
        a := a.push (i, j, 23 - i - j)
  return a

/-- The 131 selected domain points. -/
def pt (k : Fin 131) : Fin 3 → ℕ :=
  let t := ptsArr[k.val]!
  ![t.1, t.2.1, t.2.2]

/-- The principal submatrix of the degree-23 collocation matrix on the selected points. -/
def A : Matrix (Fin 131) (Fin 131) ℚ := Matrix.of fun a b => bern 23 (pt a) (pt b)

/-- Elimination without pivoting over the rationals. Returns `(L, U)`. -/
def luData : Array (Array ℚ) × Array (Array ℚ) := Id.run do
  let n := 131
  let mut U : Array (Array ℚ) :=
    (Array.range n).map fun i => (Array.range n).map fun j =>
      if h : i < 131 ∧ j < 131 then A ⟨i, h.1⟩ ⟨j, h.2⟩ else 0
  let mut L : Array (Array ℚ) :=
    (Array.range n).map fun i => (Array.range n).map fun j => if i = j then 1 else 0
  for k in [0:n] do
    let rk := U[k]!
    let piv := rk[k]!
    for i in [k + 1:n] do
      let ri := U[i]!
      let f := ri[k]! / piv
      L := L.set! i ((L[i]!).set! k f)
      U := U.set! i ((Array.range n).map fun j => ri[j]! - f * rk[j]!)
  return (L, U)

def Lm : Matrix (Fin 131) (Fin 131) ℚ := fun i j => (luData.1[i.val]!)[j.val]!
def Um : Matrix (Fin 131) (Fin 131) ℚ := fun i j => (luData.2[i.val]!)[j.val]!

/-- The numerical facts, evaluated together so that the factorization is computed once. -/
theorem facts :
    (∀ ij : Fin 131 × Fin 131, A ij.1 ij.2 = ∑ k : Fin 131, Lm ij.1 k * Um k ij.2) ∧
    (∀ ij : Fin 131 × Fin 131, ij.1 < ij.2 → Lm ij.1 ij.2 = 0) ∧
    (∀ i : Fin 131, Lm i i = 1) ∧
    (∀ ij : Fin 131 × Fin 131, ij.2 < ij.1 → Um ij.1 ij.2 = 0) ∧
    (∏ i : Fin 131, Um i i < 0) := by
  native_decide

theorem det_A_neg : A.det < 0 := by
  obtain ⟨hmul, hlow, hdiag, hupp, hprod⟩ := facts
  have hA : A = Lm * Um := by
    ext i j
    rw [Matrix.mul_apply]
    exact hmul (i, j)
  have hLt : Lm.IsLowerTriangular :=
    fun i j hij => hlow (i, j) (OrderDual.toDual_lt_toDual.mp hij)
  have hUt : Um.IsUpperTriangular := fun i j hij => hupp (i, j) hij
  have hL : Lm.det = 1 := by
    rw [Matrix.det_of_isLowerTriangular Lm hLt]
    exact Finset.prod_eq_one fun i _ => hdiag i
  have hU : Um.det = ∏ i : Fin 131, Um i i := Matrix.det_of_isUpperTriangular hUt
  rw [hA, Matrix.det_mul, hL, hU, one_mul]
  exact hprod

theorem pt_injective : Function.Injective pt := by native_decide
theorem pt_sum : ∀ k : Fin 131, ∑ i, pt k i = 23 := by native_decide
theorem pt_pos : ∀ k : Fin 131, ∀ i, 0 < pt k i := by native_decide

/-- The bivariate Bernstein collocation matrix of degree 23 is not a `P`-matrix: there are
distinct interior domain points whose principal submatrix has negative determinant. -/
theorem not_P_23 : ∃ (n : ℕ) (p : Fin n → Fin 3 → ℕ),
    Function.Injective p ∧ (∀ k, ∑ i, p k i = 23) ∧ (∀ k i, 0 < p k i) ∧
    (Matrix.of fun a b => bern 23 (p a) (p b)).det < 0 :=
  ⟨131, pt, pt_injective, pt_sum, pt_pos, det_A_neg⟩

end Bernstein23

#print axioms Bernstein23.not_P_23
