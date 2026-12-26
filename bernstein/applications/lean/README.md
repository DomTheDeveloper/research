# Formal check of the degree-23 counterexample

`B23.lean` proves in Lean 4 with Mathlib that the bivariate Bernstein collocation matrix of degree 23 is not a P-matrix:

```lean
theorem Bernstein23.not_P_23 : ∃ (n : ℕ) (p : Fin n → Fin 3 → ℕ),
    Function.Injective p ∧ (∀ k, ∑ i, p k i = 23) ∧ (∀ k i, 0 < p k i) ∧
    (Matrix.of fun a b => bern 23 (p a) (p b)).det < 0
```

Here `bern d p q` is the Bernstein basis polynomial of degree `d` with index `q` evaluated at the domain point `p / d`, as a rational number, and `Matrix.det` is Mathlib's determinant. The witness is the set of 131 interior points of Section 2.1 of `threshold22.pdf`.

## How the proof works

The matrix is factored over the rationals as `L * U` with `L` unit lower triangular and `U` upper triangular, by elimination without pivoting carried out inside Lean. Mathlib's theorems on determinants of products and of triangular matrices reduce the claim to five facts: the product `L * U` equals the matrix entry by entry, `L` is lower triangular with unit diagonal, `U` is upper triangular, and the product of the diagonal of `U` is negative.

## What is trusted

The reduction is checked by the Lean kernel. The five facts, and three facts about the list of points, are established by `native_decide`, which evaluates code and records the result as an axiom. They therefore rest on the Lean compiler and runtime in addition to the kernel. The file sets `trustEvalAsAxioms` to say so, and `#print axioms` reports exactly these:

```
'Bernstein23.not_P_23' depends on axioms: [propext,
 Classical.choice,
 Quot.sound,
 Bernstein23.facts._native.native_decide.ax_1_1,
 Bernstein23.pt_injective._native.native_decide.ax_1_1,
 Bernstein23.pt_pos._native.native_decide.ax_1_1,
 Bernstein23.pt_sum._native.native_decide.ax_1_1]
```

There is no `sorry`. A control in which the sign of the last fact is reversed is rejected.

## How to run it

Lean toolchain `leanprover/lean4:v4.38.0-rc2`, Mathlib at the commit pinned in `lakefile.toml` and `lake-manifest.json`.

```sh
lake exe cache get
lake env lean B23.lean
```

The second command takes about five and a half minutes on one core and about 6 GB of memory. It prints the axiom list above and nothing else.

## What this does not cover

Only the statement above. The negative minors for degrees 24 and higher and the positivity results for degrees up to 22 are not formalized. Positivity in degrees 21 and 22 rests on a large search and would need a verified implementation of that search.
