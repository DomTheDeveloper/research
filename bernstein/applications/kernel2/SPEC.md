**Historical document from 25 December 2026.** Statements about file locations and unfinished work describe that earlier draft. The subsequent symmetry check of word 63 is documented in Section 7 of threshold22.pdf and the current VERIFY22.md. Historical scratch paths and original line numbers are for provenance only.

# What kernel2 has to check, restated

Source: threshold22.tex, Section 5 (Theorem `thm:cert`, the search principle, Section 5.3
"Evaluating the projection test", the twenty classes) and degrees.tex Appendix I (Lemma
`tightlemma`, Theorem `centre`). Restated in my own words; every step below is what my code
implements. Numbers of statements are those of threshold22.tex unless said otherwise.

## 1. Objects

* `P` = the 210 interior domain points of degree 22 (all coordinates >= 1).
  `A` = 22^22 M_22 restricted to P, an integer matrix: `A[p][q] = binom(22; q) p^q`.
  Rows are evaluation points p, columns are basis indices q. `A_j` is column j.
* `C'` = K2 = the 153 points with minimum coordinate >= 2, in a fixed order whose first six
  entries are a3, a2, a1 (permutations of (5,5,12), 12 in position 3, 2, 1) and b3, b2, b1
  (permutations of (6,6,10)). The other 57 points (a coordinate equal to 1) are "outer".
* A **cube** Q is a pair of disjoint sets Z (absent) and I (present) inside C'; written as a
  153-character string over {0,1,*}. A selection T (any subset of P) **lies in** Q if I ⊆ T and
  Z ∩ T = ∅. Nothing is prescribed for outer labels.

## 2. Reductions (outside the kernel)

1. Face factorisation: det M_d[Γ] = positive × det M_d[Γ ∩ interior]. So only interior T matter.
2. On C' alone all principal minors are positive: with the 153 positive integers ω of
   forge22.json, A[C'] diag(ω) + diag(ω) A[C']ᵀ is positive definite (checked by my own exact
   congruence test, data2.check_omega), and a real matrix whose product with a positive diagonal
   has positive definite symmetric part has positive principal minors.
3. Symmetry: coordinate permutations of the triangle permute P and C' and preserve every
   principal minor. The six-bit word of T (bits a3,a2,a1,b3,b2,b1, least significant first) is
   moved to the smallest word of its orbit; there are 20 orbit representatives
   (recomputed in data2.representatives: 0,1,3,7,8,9,10,11,14,15,24,25,27,28,29,31,56,57,59,63).
   So it suffices to show: for each representative w, every T lying in the **root cube** of w
   (the six labels fixed by w, everything else free) has det A[T] > 0.

## 3. Certificates for a cube (Theorem cert = CENTRE.md Claims 1, 2)

Data for a cube Q = (Z, I): integers d_j (all 210 labels, d_j >= 0 for outer j), r_j >= 0 for
j in Z ∪ I, s > 0, and

    H = A diag(d) + diag(d) Aᵀ + Σ_{j∈Z} r_j e_j e_jᵀ + Σ_{j∈I} r_j A_j A_jᵀ,     K = H + s U Uᵀ.

**Why a failure gives a vector.** Let T lie in Q with det A[T] <= 0. det A[T ∩ C'] > 0 by 2.2.
Add the outer points of T one at a time; let l be the first at which the determinant becomes
<= 0 and T' the set at that moment. det(A[T'] + t e_l e_lᵀ) = det A[T'] + t det A[T' \ l] has
a root t >= 0, and a left kernel vector, extended by zero, is x != 0 with
x_j = 0 off T', (xᵀA)_j = 0 on T' \ {l}, (xᵀA)_l = -t x_l. Then
xᵀHx = -2 t d_l x_l² <= 0 (absent labels are off T', present labels are in T' \ {l}).

**Claim 1.** H > 0 ⇒ no T lying in Q fails.

**Claim 2.** Let K > 0 and use ⟨y,z⟩ = yᵀK⁻¹z. Let Q' ⊆ Q be a cube (more fixed labels), and V
the span of any subset of its constraint vectors {e_j : j absent in Q'} ∪ {A_j : j present in
Q'}. If the Gram matrix P_V of the three projected targets Π_V⊥(√s u_k / 4) satisfies
(1/16) I₃ − P_V > 0, then no T lying in Q' fails.
Proof: for a failing T in Q', x above is Euclidean-orthogonal to every constraint vector of Q',
so Kx ⟂ V in ⟨,⟩. With α = Uᵀx: (√s/4)|α|² = ⟨Π Σ α_k τ_k, Kx⟩ <= |α| |Kx| /4 · strict (if α≠0),
so s|α|² < xᵀKx; but s|α|² = xᵀKx − xᵀHx >= xᵀKx > 0. Contradiction (α = 0 is immediate).
The data (d, r, s) of Q are admissible for **every** sub-cube Q' ⊆ Q. The standard data
d = 10^21 w, r = 0, s = 22^22 are admissible for every cube.

## 4. What "a cube is exhausted" means

A finite binary tree whose root is the cube, whose internal nodes split on a label free at that
node into the two cubes "absent" and "present", and whose leaves are each certified by:

* (Claim 1) H > 0 for data admissible at the leaf, checked exactly; or
* (Claim 2) data admissible at the leaf with K > 0 checked exactly, a Gram enclosure G of
  that K, a set S of constraint vectors of the leaf, and a floating-point computation whose
  rounding analysis (NOTES.md "Kernel arithmetic") proves B ⪰ P_V for a computed 3×3 matrix B,
  together with a rigorous proof that (1/16) I − B > 0.

By the search principle (every split partitions the selections lying in a cube), if every leaf is
certified then every T lying in the root has positive determinant. A cube with all 153 labels
fixed that is not certified leaves the question open (my kernel reports status 2; never seen).

### The Gram enclosure (data2.gram)

Θ = exact Gram matrix, in ⟨,⟩ = K⁻¹ inner product, of the 306 constraint vectors
22^22 e_j, A_j (j ∈ C', normalised to length 1) and the 3 targets √s u_k / 4. My code computes
2^48 Θ in arb ball arithmetic (200 to 384 bits for re-centred K, 160 for the standard K),
rounds each entry to an integer h_ij and checks on the ball that |2^48 Θ_ij − h_ij| < 1, then
adds 320 units to every diagonal entry. G − Θ is then strictly diagonally dominant with positive
diagonal (319 > 308·1), so G ⪰ Θ (scale 2^48). It also checks |G_ij| < 1.01, constraint
diagonals < 1.01, target diagonals < 0.32 (used by the rounding analysis). Normalising the
constraint vectors does not change any span, so it does not matter that the normalisation
factors are themselves only enclosed.

### The kernel inequality

For the constraints S of a node imposed in path order c_0, …, c_{k−1} and the three targets,
the exact projected target block of G restricted to S ∪ T dominates P_V (it is a minimum of a
larger quadratic form over the same coefficients). kernel2 computes a Cholesky-type
elimination of G' = G/2^48 + η I (η = 2^-29, exactly representable) along the path and a 3×3
block B. NOTES.md proves L̃ᵀL̃ + diag(0, B) = G' + diag(e, 0) + E with e >= 0 and every
|E_ij| < 2^-39, hence (k + 3 <= 156) η I + E ⪰ 0 and the left side ⪰ G/2^48 ⪰ Θ; minimising over
the imposed coordinates gives B ⪰ P_V. The final 3×3 test proves (1/16) I − B > 0 with
explicit floating-point error bounds (NOTES.md "Final test").

## 5. What is run for each class

* Direct classes and 15, 27, 57: the root cube of the representative, standard data, kernel2
  with residual cubes re-queued until the queue is empty (driver2.py).
* 31, 59, 63: the root cube is split by my own decision tree (plan.py) into leaves; recorded
  cubes are only hints for the split labels. A leaf inside a recorded second-stage cube gets that
  record's integers (q, p, sq), rebuilt into H/K by my code (data2.record_dr, build_K) with all
  sign conditions checked; every other leaf gets the standard data. kernel2 must exhaust every
  leaf (run_class.py).

## 6. Gaps and remarks on the written proof (see also REPORT.md)

* Theorem cert requires s > 0. The record decoder of the reference accepts sq >= 0. No record
  has sq = 0 (checked), so this is not a gap in the proof as run, but the decoder could be
  tightened. (If sq = 0 occurred, K = H > 0 would close the cube by Claim 1 anyway.)
* The paper's final 3×3 test uses absolute thresholds (1e-15, 1e-16) and the margin 2^-37; the
  argument for the 1e-15 bound uses only |entries| < 0.34 and the argument for 0.15 uses that
  B is PSD, which holds because B is a Schur complement of a matrix ⪰ Θ ⪰ 0 (the paper cites
  "positive semidefiniteness of B" without saying why; it is true for that reason).
* Lemma roundB/tightlemma bounds partial sums using factor magnitude <= 1.1, which the kernel
  checks; the paper's statement "for each entry the recurrence starts below 2" relies on the
  driver's diagonal bounds |G| < 1.01, which the kernel itself does not check (CENTRE.md says so).
  kernel2 checks these bounds itself when loading every Gram.
* The prefix queues of 31, 59, 63 are defined operationally (batches of 1200 cubes, 5000 visits,
  queue order); their correctness rests on the reference kernel. kernel2 does not need them: the
  plan covers the root by construction.
