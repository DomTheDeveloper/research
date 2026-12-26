# A guide for a human referee of threshold22.pdf

This guide accompanies [threshold22.pdf](threshold22.pdf). It says what the proof rests on, which steps are short and which carry the weight, and where an error, if there is one, is most likely to be. The commands are in [VERIFY22.md](VERIFY22.md). Theorem numbers are those of threshold22.pdf.

## The logical skeleton

The Main Theorem (M_d is a P-matrix iff d ≤ 22) is the conjunction of four statements.

| Part | Statement | Kind of proof | Reading time | Machine time |
|---|---|---|---|---|
| A | Theorem 6: a negative principal minor for every d ≥ 23 | exact integers, plus a Newton-series argument for d ≥ 56; degree 23 also in Lean | 1 hour | minutes |
| B | Theorem 9: d ≤ 20 by one diagonal multiplier; Proposition 10: none exists at 21, 22 | exact integers | 30 min | 1 min |
| C | Theorem 11: degree 21 | a tree of 5,043 leaves, integer inequalities with explicit error terms | 2 hours | hours |
| D | Theorem 12: degree 22 | branch and bound, binary64 with proved rounding bounds | 4–6 hours | about 15 hours on 4 cores |

Lemmas 3–5 (face factorization, diagonal multiplier, integer congruence test) are standard and short.

## Where to spend the time

1. **Theorem 13 (the certificate for a cube).** Everything in degree 22 reduces to it. Check (i) the construction of the kernel vector x in (kernel): a nonpositive minor on T is pushed to a singular matrix by raising one diagonal entry at a label l outside C', and the order in which the labels outside C' are appended matters only through d_l ≥ 0; (ii) that the sign of d_j is genuinely irrelevant on C'; (iii) part 2: the inner product of K^{-1}, the Cauchy–Schwarz step, and why the same H, K may be reused for every sub-cube.
2. **The search principle (Section 5.2)** and the symmetry reduction to 20 six-bit words (Section 5.4). The reflection argument for words 15 and 57 uses intersections Q_i ∩ σQ_j with i ≤ j; check that no symmetry of T is assumed.
3. **Lemma 15 (second kernel), the backward error bound (backward).** This is the one place where a floating-point computation enters the proof. Check the constants: factor magnitudes ≤ 1.1, 153 products, partial sums < 190, per-step error < 2^-45, entrywise |E| < 2^-37, order ≤ 156, so ‖E‖ ≤ 156·2^-37 < η = 2^-29. Then check that the program `forge_tight.cpp` does what the lemma assumes (order of operations, fused multiply-subtract, the pivot floor 2^-42, the magnitude check on factors). Lemma 14 is the analogous bound for the first kernel.
4. **The Gram enclosure (Section 5.3).** 2^48 Θ enclosed in ball arithmetic, rounded within one unit, plus 320 units on the diagonal; G ⪰ Θ by diagonal dominance with 308 off-diagonal entries per row.
5. **The final 3×3 test.** Short, but the thresholds 10^-15 and 10^-16 should be rechecked.
6. **Theorem 11 (degree 21).** The interval update of the Schur complement and the leaf test with W. The error recursion e' is the only delicate formula.

## What has been checked, and by what

* Every search record was replayed from its root on a machine other than the one that produced it (VERIFY22.md, forge_centre.txt).
* 85 of 27,506 second-stage records were audited by a separate program in exact arithmetic; planted-failure controls were never discharged.
* Four automated reviews by AI agents that did not take part in the work found omissions in the written proofs (corrected) and no error. They are automated and share their origin with the tools used to produce the work.
* A second implementation (`applications/kernel2/`), written by an AI agent from the paper without opening the reference kernels, exhausted 19 of the 20 classes (every class except 63) with its own kernel, driver, Gram enclosures and, for 31 and 59, its own covering of the root; no discrepancy. The modified word-63 check subsequently exhausted all retained groups. Check the fixed lexicographic order, every permutation witness, containment and the proof of prefix reuse. The original direct word-63 computation is a separate run. It shares the data files, the recorded second-stage integers (rebuilt and checked exactly) and Python-FLINT. It also made four remarks on the written proof, none an error; see `kernel2/REPORT.md` section 6.
* Degree 23 is formalized in Lean 4 (lean/B23.lean), trusting `native_decide`.

What has **not** been done: a person has not checked Theorems 11–15 or the programs. The reference programs share some arithmetic and much of their design. The new orbit check used an AMD EPYC with GCC 14.2.0. The second implementation shares the input data and arithmetic library with the reference.

## Questions a referee might ask

* *Why is binary64 acceptable?* Only through Lemmas 14 and 15; every floating-point conclusion is a domination G ⪰ Θ or B ⪰ exact block, with a margin added before the comparison. No sign is read from an unverified floating-point value.
* *What if the optimizer that proposes λ, r, s is wrong?* It is not trusted: any integers with the stated signs are admissible, and acceptance is by the integer congruence test and the kernel.
* *Is the list of 20 representatives complete?* It is the set of orbit minima of 6-bit words under S_3 acting on the index i simultaneously; a referee can recompute it in one line.
* *Does the result depend on unpublished certificates from the literature?* No. Degrees ≤ 20 are certified here (Theorem 9).
