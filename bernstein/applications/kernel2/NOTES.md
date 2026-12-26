**Historical document from 25 December 2026.** Statements about file locations and unfinished work describe that earlier draft. The subsequent symmetry check of word 63 is documented in Section 7 of threshold22.pdf and the current VERIFY22.md. Historical scratch paths and original line numbers are for provenance only.

# kernel2 working notes

Repository root R = ../../applications (read only).
Work directory W = (scratch)/kernel2.

## Reading log (every repository file opened, with reason)

Specification (allowed, read in full or the stated parts):

* R/CENTRE.md, whole file. Statement of Claims 1-2, record format, status.
* R/NEXT.md, lines 1-30 and 138-194 ("Why a single rounding allowance works", verification status).
* R/VERIFY22.md, whole file.
* R/threshold22.tex, lines 1-400 (introduction, lemmas on face factorization, multiplier, congruence)
  and 516-1090 (Section 5 "Degree 22": Theorem cert, search principle, projection test, Lemmas
  roundA/roundB, final 3x3 test, twenty classes, verification section).
* R/degrees.tex, lines 10634-10900 (Appendix "Positivity in degree 22": Lemma tightlemma,
  Theorems tight27, centre, all22).

I/O only (allowed by the independence rule; no kernel or search function read):

* R/forge22.py lines 1-75. Read for: the label order C (= labels() + labels with minimum 2),
  the layout of forge22.json ([w, U, omega]), the integer matrix A
  (A[p][q] = p^q * multinomial(22; q), rows p, columns q, labels P in the order of joint22.P),
  the column order of the 309 Gram columns (22^22 e_j for j in C, then A_j for j in C, then the
  three columns of U) and how the kernel binary is launched (int64 matrix bytes on stdin).
  NOTE: lines 4-35 are the function `build`, which also contains the reference construction of the
  standard K and of the Gram enclosure (arb 160 bits, rsqrt normalisation, round, +320 on the
  diagonal, the 1.01 / 0.32 diagonal checks). This is the same construction as written in
  threshold22.tex section 5.3, so it adds nothing beyond the paper, but it means my Gram code was
  written after having seen theirs. My Gram code (gram2.py) is my own; it uses the same library
  (python-flint arb) because that is the natural rigorous tool here.
* R/forge22.py lines 188-190 (grep only): ORDER = C + labels with minimum coordinate 1.
* R/joint22.py lines 1-35 and 69-80: label list P, labels() (order of the 105 labels with minimum
  at least 3, with the six distinguished labels a3,a2,a1,b3,b2,b1 first), reps().
  (`positive` at lines 23-27 was in the same screen: the reference integer congruence test.)
* R/forge_centre.py lines 1-58: record decoding `unpack`: pattern string position i is label
  ORDER[i]; '0' absent, '1' present, '*' free; d_j = q_j*w_j*10^21, r_j = p_j*E_j for absent and
  p_j*F_j for present (E, F = the two lists of forge_centre_scales.json, indexed by label),
  p listed in pattern order of the fixed labels, s = sq*22^22. `form` builds H. Sign checks.
* R/forge_centre.py lines 93-103 (run_cube), 251-275 (centre, replay init), 303-480 (advance,
  recheck, prefix, replay, replay_second, rest, finish, split): record layout of the A, B, X
  lines of centre{k}.jsonl and how queues pass between stages and continuation directories.
  These are driver functions; the kernel is called through drain_batch, whose body I did not read.
* R/forge_centre-work/README.txt and the first records of tight31.json.gz and centre31.jsonl.gz.

Not opened: forge_tight.cpp, forge22.cpp, forge_optimize.cpp, the bodies of drain_batch, drain,
gram (forge_centre.py 64-92), propose, forge_centre_audit.py, forge_centre_control.py.

## Decisions and ambiguities
(see below, appended while working)

### D1. Label order and record decoding
Cube strings index C' in the order of joint22.labels() + (minimum-2 labels in P order). I rebuilt
this order myself in data2.label_order() from the definition and assert that the first six labels
are a3,a2,a1,b3,b2,b1. r_j uses the first list of forge_centre_scales.json for absent labels and the
second for present labels (from `unpack`); this only affects which admissible integers are used,
not soundness: any nonnegative r is admissible, so a mix-up here could only make certificates fail.

### D2. Order of imposed constraints
The paper imposes "in increasing label order and stops at the first passing point". Theorem cert
part 2 allows the span of ANY subset of the constraint vectors of the node, so the order is free.
kernel2 imposes the fixed labels of a starting cube in increasing string order, then each branched
label in the order of the path, and tests after every imposition.

### D3. Visits
A visit = one node of my search tree (the root of a task counts 1; children that are cut off by the
budget are returned unvisited and counted when they are run). Reference visit counts are not
expected to match because the branching rule differs.

### D4. Branching rule (running time only)
At a failing node let B be the computed 3x3 block with eigenpairs (λ_e, v_e) and weights
w_e = max(0, λ_e - 1/16) + 1e-7. For a free column j with reduced diagonal d_j and reduced target
entries t_j, gain_j = Σ_e w_e (v_e·t_j)² / d_j, and closes_j = (1/16 I - B + t_j t_jᵀ/d_j looks
positive definite in floating point). Label score: both children close: best; one closes: the
gain of the other; else sqrt(gain_abs) + sqrt(gain_pres). Chosen after trying eight variants on
classes 0, 1, 8, 10, 24 (visits 6,677 / 489,879 / 14,145 / 1,040,105 / 164,497 against reference
6,138 / 504,822 / 15,804 / 1,124,252 / 210,329). Fixed label order (variant 4) was hopeless.

## Kernel arithmetic (rigorous error bound for kernel2.cpp)

Notation: u = 2^-53. All operations binary64, round to nearest even; every multiply-subtract
is an explicit std::fma (one rounding), compiled with -ffp-contract=off (no other contraction,
no reassociation, no -ffast-math). For a correctly rounded operation with exact result x:
|fl(x) - x| <= u|x| + 2^-1075 (the second term only in the subnormal range).

Input. G is the integer enclosure at scale 2^48 with |G_ij| < 1.01·2^48, constraint diagonals
< 1.01·2^48, target diagonals < 0.32·2^48, symmetric — all checked by load_gram. G' = G/2^48 + ηI
with η = 2^-29 is formed exactly (|G| < 2^53 so the conversion is exact, the scaling is by a power
of two, and the addition of η to a diagonal is checked to be exact). g0 := max|G'_ij| <= 1.02.

Path: columns c_0..c_{k-1} (k <= 153 distinct labels) and targets t = 306, 307, 308.
Chains: for any two path/target columns i, j define s^(0)_ij = G'_ij and
s^(m+1)_ij = fma(-L_{m,i}, L_{m,j}, s^(m)_ij). The lazily computed row in impose() and the
maintained arrays DG, T0, T1, T2 compute exactly these chains (same operands, same order; impose()
also checks bitwise that the pivot from the lazy chain equals the maintained one).
Row r: w_r = s^(r)_{c_r c_r}, m_r = max(w_r, φ), φ = 2^-42; σ_r = fl(sqrt(m_r)); q_r = fl(1/σ_r);
L_{r,j} = fl(s^(r)_{c_r j} · q_r). Checked: w_r < 1.03 and |L_{r,j}| <= β = 1.1 for every column j
that may still be used (free labels' columns and the targets).
B_tt' = s^(k)_tt'.

Define the real upper-trapezoidal L̃ (k × (k+3)) with L̃_{r,c_r} = 1/q_r, L̃_{r,j} = L_{r,j} for
columns imposed after row r and for targets, and 0 for columns imposed before r. Let
M = L̃ᵀL̃ + diag(0, B). Entry by entry:
* (c_r, j), j later or target: M = Σ_{m<r} L_{m,c_r}L_{m,j} + (1/q_r) L_{r,j}; and
  (1/q_r)L_{r,j} = s^(r)(1+δ) + θ, |δ| <= u, |θ| <= 2^-1075/q_r. So
  M - G' = (s^(r) - G' + Σ_{m<r} L L) + δ s^(r) + θ = ε_chain + δ s^(r) + θ.
* (c_r, c_r): M = Σ_{m<r} L_{m,c_r}² + 1/q_r², and 1/q_r² = m_r(1+δ1)²/(1+δ2)² with |δi| <= u,
  so M - G' = (m_r - w_r) + m_r ϑ + ε_chain with |ϑ| <= 4.01u and e_r := m_r - w_r =
  max(0, φ - w_r) >= 0.
* (t, t'): M - G' = ε_chain (k fma steps).
Chain error: step m has exact result of modulus <= |s^(m)| + β² and |s^(m)| <= g0 + mβ² + 1e-11,
so |ε_chain| <= u Σ_{m=1..r} (g0 + mβ² + 1e-11) + r 2^-1075 <= u (153·1.02 + 1.21·153·154/2) + tiny
= u · 14411.1 < 1.601e-12.
|δ s^(r)| <= u(1.02 + 153·1.21) <= 2.1e-14; m_r|ϑ| <= 4.01u·1.03 < 5e-16; θ, subnormal terms < 1e-300.
Hence M = G' + diag(e, 0) + E, E symmetric (M and G' are; B is computed symmetric because the two
fma chains for (t,t') and (t',t) multiply the same two numbers), |E_ij| < 1.63e-12 < 2^-39.
Order n = k + 3 <= 156, so by Gershgorin ηI + E ⪰ (2^-29 - 156·2^-39) I ≻ 0, and
M = G/2^48 + diag(e,0) + (ηI + E) ⪰ G/2^48 ⪰ Θ (restricted to the path and targets).
The leading k×k block of L̃ is upper triangular with positive diagonal 1/q_r, so minimising the
quadratic form of M over the imposed coordinates gives exactly B (Schur complement of
L̃ᵀL̃ with respect to the imposed block is 0). For Θ the same minimum is the Gram matrix P_V of the
targets projected away from the span V of the imposed constraint vectors. Hence B ⪰ P_V.

Comparison with the paper's Lemma (tightlemma): same structure and constants (η = 2^-29, floor
2^-42, β = 1.1). My bound per entry (1.63e-12 < 2^-39) is a factor 4 tighter than the paper's
2^-37 because I bound partial sums term by term instead of by 190.

### Final test (Search::passes)
Input B (six computed numbers). Require |B_ij| <= 0.4 (also rejects NaN). With τ = 2^-50:
a = fl(fl(1/16 - B11) - τ) etc., d = -B12, e = -B13, f = -B23 (exact). Let X = I/16 - B (real) and
Ŷ the real symmetric matrix with diagonal a, b, c and off-diagonal d, e, f.
X_ii - a >= τ - |X_ii|(2u + u²) - τu > 0 because |X_ii| <= 0.4625, so X ⪰ Ŷ. Sylvester on Ŷ:
1. a > 0 (exact comparison).
2. p1 = fl(ab), p2 = fl(dd), m2 = fl(p1 - p2). |m2 - (ab - d²)| <= u(|p1| + |p2|) + u|m2| + 2^-1074
   <= 2.01u(|p1|+|p2|) + 2^-1074. Required: m2 > 4u(|p1| + p2) + 2^-1000.
3. m3 = a(bc - ff) - d(dc - fe) + e(df - be) evaluated as written: every term passes through at most
   5 roundings, so |m3 - det Ŷ| <= γ5 Σ|six products| + 2^-1070 with γ5 < 5.01u; the computed
   s3 = |a|(|bc| + ff) + |d|(|dc| + |fe|) + |e|(|df| + |be|) satisfies Σ|products| <= s3 (1 + 6u).
   Required: m3 > 12u·s3 + 2^-1000.
Then Ŷ ≻ 0, so X ≻ 0, i.e. (1/16) I - P_V ⪰ (1/16) I - B ≻ 0, which is the hypothesis of Claim 2.
This test is sharper than the paper's (absolute thresholds 1e-15, 1e-16 and margin 2^-37).
