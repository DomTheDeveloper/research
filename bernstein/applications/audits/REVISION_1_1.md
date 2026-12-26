# Revision checks for the degree-22 threshold, version 1.1.0

Dominic Dabish · San Diego State University · 26 December 2026

The 18-page preprint revises the [original article](https://doi.org/10.5281/zenodo.25660039). The mathematical certificates and reference kernels come from [v1.0.0](https://github.com/DomTheDeveloper/research/tree/v1.0.0/bernstein). The companion remains the earlier text. Use the current article for the corrected error estimates and implementation qualifications.

## Scope

These are author-side, AI-assisted checks. They do not provide an independent referee report or a formal verification of the complete theorem. The all-degree conclusion depends on the reference computations described in Section 7. The current revision did not recompute the full degree-22 search. Historical replays remain identified as such. In particular the full word-63 receipt count is never treated as a new numerical replay.

## Computations during revision

The [logs and additional scripts](v1_1/) include checks from two rounds of review on 26 December. The files lowhigh.log, d21.log and ledger.log record the earlier round on the original certificates and programs. The other five logs record the final revision checks. The source and all verification inputs for the original computations remain available at the version 1.0.0 link above.

- The integer checks through degree 20 and for degrees 23 and higher matched the archived outputs. All 5,043 leaves in degree 21 passed. A second calculation reconstructed the negative 2,669-digit signed integer for the scaled degree-23 minor using 172 primes. The sign and the digest match the fraction-free calculation.
- For degree 22 the 11 direct classes with at most 50 million recorded visits each closed again in 113,902,661 visits. Sign and structure checks covered all 27,506 second-stage records. All nine direct integer certificates passed two implementations sharing FLINT. The 15 sampled projections passed integer enclosure checks and a scalar replay covering 9,148,874 visits.
- For word 63 the partition collapsed to its root, with 945,433 of 1,334,288 starting cubes omitted by symmetry. All 9,628 numerical groups were accounted for. The visit total of 12,679,811,755 is read from the supplementary ledger. It is distinct from the reference tree in the paper.
- The printed masks agree with the Lean source. The Lean development was not rebuilt for this revision.

## Argument checks

- Lemmas 3–5. Scaling the columns by positive factors preserves signs. Ordering by faces gives a block triangular restriction. Strictly increasing positive edge nodes give positive generalized Vandermonde determinants. Restricting a positive diagonal Lyapunov inequality to a principal block preserves it. Strict diagonal dominance with positive diagonal implies positivity for the symmetric congruence and forces its congruence factor to have full rank.
- Theorem 6 and Lemmas 7–8. A negative real eigenvalue of an orbit restriction gives a positive zero of the shifted determinant, forcing a negative principal minor by its expansion. For the triangular arrays the normalization of the cardinal polynomial at (a,b) is the product of the three factorials times the indicated power of d. Both sign changes cancel in a principal determinant. Positive row scaling applies for d at least m+3. The deletion lists have degree bounds 243 and 122. The two ranges meet at 55 and 56. The forward differences have the correct sign including order zero.
- Theorems 9 and 11 and Proposition 10. Positive diagonal weights cover degrees through 20. The two-column obstruction in 21 and 22 gives a complex diagonal perturbation with positive real part, contradicting the positive Hermitian part that a single multiplier would imply. For degree 21 each first missing orbit has an omitted member carried to the chosen label. Inclusion uses a strictly positive pivot. The four derivative bounds of the Schur update give the displayed entrywise bound. At a leaf the diagonal allowance covers flooring and uncertainty in every entry.
- Theorems 12–13. The first failure of positivity after starting with the selected central labels occurs outside the core. The previous principal determinant is positive, so a nonnegative increase in the new diagonal produces a left null vector. Its products with all the other included columns vanish. This is why a sign is required only outside the core. The projection acts on Kx in the inverse-K inner product. Minimizing over imposed coordinates preserves domination even for dependent constraints.
- Lemmas 14–15. Checked the induction and the triangular backward-error identity separately. The first perturbation bound includes at most 309 entries per row. The second uses at most 156, with 153 products each of magnitude below 1.211, including the representation error of 1.1. The terminal test subtracts a diagonal allowance before testing the leading minors. Rational arithmetic checks both threshold margins. This reasoning assumes the floating-point environment and operation order in the paper.
- Application. On an interior block with negative determinant the positive root of the shifted determinant exists by continuity. On the positive support of z, Ax is strictly smaller than Ay. The reverse holds on the negative support. The componentwise minimum is therefore the common obstacle data. The pointwise minimum of the polynomials realizes those data and is globally feasible. Neither this construction nor a negative minor gives a singular principal submatrix.

## Citation checks

Checked the identities and stated roles of all 19 references against bibliographic records, accessible texts and the original release. This includes preprint identifiers and proceedings page references. It is not a replication of all the results cited.

| No. | Reference | What the article uses |
|---|---|---|
| 1 | [Allen and Kirby](https://arxiv.org/abs/2104.11819) | Bounds on Bernstein coefficients imply polynomial bounds. |
| 2 | [Bareiss](https://doi.org/10.1090/S0025-5718-1968-0226829-0) | Integer-preserving elimination. |
| 3 | [Barker, Berman and Plemmons](https://doi.org/10.1080/03081087808817203) | Positive diagonal Lyapunov inequality and sign convention. |
| 4 | [Cooper and Waldron](https://doi.org/10.1006/jath.2002.3683) | Spectrum of the full multivariate Bernstein operator. |
| 5 | Cottle, Pang and Stone, The Linear Complementarity Problem, Academic Press, 1992, Thm. 3.3.7 | Unique solution for every right-hand side characterizes P-matrices. |
| 6 | [Dabish, companion](https://github.com/DomTheDeveloper/research/blob/v1.0.0/bernstein/applications/degrees.pdf) | Overlapping threshold proof and obstacle construction. |
| 7 | [Dabish, verification archive](https://github.com/DomTheDeveloper/research/tree/9d36a6b9a615c162d0fe9d9d362d705f5fb82222/bernstein) | Exact original revision, source and data provenance. |
| 8 | [Floater](https://doi.org/10.1016/j.jat.2023.105920) | Positivity for triples. |
| 9 | [Foucart, 2015](https://doi.org/10.4171/OWR/2015/21) | Pages 1152–1155, distinction between weak and strong versions and complementary formulation. |
| 10 | [Foucart, 2026](https://arxiv.org/abs/2611.31314) | Proposition 5 and Section 3, degree 20 and families of selections. |
| 11 | [Grošelj](https://arxiv.org/abs/2612.17718) | Degree 24, order 106 and the open threshold questions. |
| 12 | [Griffin and Tsatsomeros](https://doi.org/10.1016/j.laa.2006.04.008) | Recursion by submatrices and Schur complements. |
| 13 | [IEEE 754-2019](https://standards.ieee.org/ieee/754/6210/) | Arithmetic model. Compiler and runtime settings are separate assumptions. |
| 14 | [Jaklič and Kanduč](https://doi.org/10.1016/j.amc.2013.11.034) | Degree 17. |
| 15 | [Johansson](https://doi.org/10.1109/TC.2017.2690633) | Arb ball arithmetic. |
| 16 | [Kirby and Shapero](https://arxiv.org/abs/2311.05880) | Bounds in finite element variational inequalities. |
| 17 | [Lai and Schumaker](https://doi.org/10.1017/CBO9780511721588) | Conjecture 2.22 asks about nonsingularity. |
| 18 | [Schumaker](https://doi.org/10.4171/OWR/2022/7) | Page 413 dates the nonsingularity question to 2003. |
| 19 | [Wu and Deng](https://arxiv.org/abs/2612.06360) | Degree 41, order 758 and complementary minors. |

## Reproduction

Use a fresh copy. Start in the bernstein directory. See [VERIFY22.md](../VERIFY22.md) for build prerequisites and the full reference replay. For the additional checks use the commands below without Python optimization. The scripts in v1_1 use assertions.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash verify.sh tables
bash verify.sh exact
bash verify.sh ledger
cd applications
export PYTHONPATH=.
python3 -B audits/v1_1/crosscheck.py
python3 -B audits/v1_1/direct.py
python3 -B audits/v1_1/residual.py
(cd kernel2 && python3 -B ../audits/v1_1/lmi.py)
~~~

The seed for the 15 projection checks is 419623 plus the class number. The order of the printed records may vary. Each uses an integer residual bound for an approximate inverse, checks every Gram entry, then reruns a scalar search and compares the visits and remaining cubes. Direct classes above 50 million recorded visits are outside direct.py. The earlier kernel2.cpp raw-allocation issue is described in Section 7. Do not use that executable as proof.
