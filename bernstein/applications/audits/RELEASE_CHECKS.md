# Verification record for the threshold paper

**26 December 2026.** This is a record of automated checks and mathematical review by an AI assistant. The result is computer-assisted. Independent review by a person remains outstanding. The [original claim audit](threshold22_AUDIT.md) predates the symmetry check of word 63.

## 1. Proof review

The proof has four degree ranges. A negative determinant disproves positivity. Whether any principal determinant vanishes above degree 22 is a separate question. The threshold theorem concerns strict positivity.

- **Reduction.** Simultaneously ordering rows and columns by their supporting faces preserves principal determinants. The boundary blocks contribute positive factors by the generalized Vandermonde argument. Positive column scaling gives the integer forms used by the programs.
- **Degrees through 20.** The Schur complement of the first scaled diagonal block differs from the second positive block by a matrix tending to zero with the scale. This permits the separate vertex, edge and interior multipliers to be combined. At degrees 21 and 22 the negative row products in Proposition 10 exclude a common positive diagonal multiplier by a complex diagonal perturbation. They do not imply a nonpositive principal minor.
- **Degree 21.** The first incomplete permutation orbit and the case where all twelve are present cover every selection. The twelve listed orbits are disjoint and contain 58 labels. The inclusion branches require a pivot exceeding the error bound. The sum of the four absolute derivative bounds for the Schur update gives the stated factor (p+u)(p+v)/(p−e)². The integer truncation and floor require the extra ceiling and unit. The leaf test subtracts a diagonal allowance before the Schur steps. The dimension factor dominates the row sum of the entrywise errors. The signed 128-bit products use two signed 64-bit factors and the code bounds every narrowing step.
- **Degree 22.** At the first nonpositive determinant, deleting the last appended label yields a positive cofactor. Raising that diagonal gives a left null vector. The constraints kill the two penalty sums and only the outer multiplier at the appended label needs its sign. Projection in the inverse-K inner product then gives the strict inequality contradicting the null vector. The zero-target case follows separately from positive definiteness of K. Only the supplied integer and interval checks can accept proposed multipliers.
- **Numerical bounds.** At the Gram enclosure scale the diagonal slack exceeds 319 units against 308 off-diagonal errors below one. For the first kernel the perturbation bound is 309 × 8 × 10⁻¹¹ < 2⁻²⁵. For the second it is 156 × 2⁻³⁷ < 2⁻²⁹. The final reference test uses the projected block's positive semidefiniteness to bound the off-diagonal terms. The variant has its own final test and [rounding analysis](../kernel2/NOTES.md). The rational inequalities in [audit_tables.py](../audit_tables.py) check constants, while the induction and backward-error arguments remain mathematical reasoning.
- **Negative minors.** The degree-23 witness gives a direct negative determinant. The orbit determinants for 24–39 force a negative principal minor because the empty-set term $t^{|\Gamma|}$ in the shifted determinant expansion is strictly positive at the positive root. For 40–55 the complement identity has a positive denominator. Beyond 55 the degree bound 122 makes Newton interpolation exact. The first term is strictly negative and every subsequent term is nonpositive for each nonnegative integer argument. This proves the infinite range without extrapolating a finite sample.

## 2. Recomputed results

The checks used a Linux AMD EPYC 9V74 host with GCC 14.2.0, NumPy 2.3.5 and python-flint 0.9.0. The original records retain the environment descriptions for earlier runs.

| Check | Result and evidence |
|---|---|
| Diagonal and obstruction tests | Matched [diagonal.txt](../diagonal.txt) for degrees 2–22 |
| Degree 21 | All 13 cases and 5,043 leaves passed. Output matched [degree21.txt](../degree21.txt) |
| Degree 23 | The order-131 signed integer determinant is negative, has 2,669 digits in absolute value and residue 100396939 modulo 1000000007. Both [deletions23.py](../deletions23.py) and [bareiss23.py](../bareiss23.py) passed. The direct deletion check also covered 131 single and 8,515 double deletions |
| Degrees 24–39 | The printed masks, residues and determinant bit lengths matched. The orbit checks reproduced [orbits.txt](../orbits.txt) |
| Degrees 40 onward | [degrees.py](../degrees.py) matched [checks.txt](../checks.txt). The binomial-inversion implementation matched [second.txt](../second.txt) for the bridge and the infinite tail |
| Degree 22 | All 64 words reduce to 20 representatives. The 17 direct logs close without failures. All 3,979 and 3,366 second-verifier records for words 31 and 59 respectively report exhaustion. See [the table check](tables.txt) |

The degree-22 stage counts were recomputed from the stored logs, including all 27,506 second-stage records. A projection may close while fixed constraints are imposed and therefore contribute zero branch visits in the reference program. All projection records have a strictly positive scale. Nine LMI records require no projection. These reference counts are separate from the symmetry run.

## 3. Word 63

The standard-library [independent cover checker](../kernel2/crosscheck_cover.py) reconstructed the 210 × 210 matrix from factorials, checked all five permutations, read the ordered JSON leaves and collapsed complementary strings. This gave one six-bit root with volume 2¹⁴⁷. Every one of the 945,433 proposed strict comparisons passed. The 388,855 retained cubes include two direct LMI checks and 388,853 projection cubes.

The production build reproduced its binary hashes. The [independent cover check](independent-cover.txt) and [production cover check](cover.log) agree. The final readback rechecked the standard data, owner assignments, both LMI certificates and the numerical ledger. It matched [status.txt](../kernel2/status.txt). The original orbit computation made 12,679,811,755 visits. Another completed ledger agreed in all 9,628 groups on every non-timing field, including available Gram hashes. The [comparison](../kernel2/compare_receipts.py) found [7,410 identical receipts](overlap.txt). The remaining 2,218 groups cover 6,953,871,818 repeated visits. This overlap matters when judging independence.

The exact rational checks used the standard Gram and the largest retained group by visits, r1866. Both [the standard matrix](standard.log) and [r1866](r1866.log) passed all 47,895 upper-triangle comparisons. The [fresh group check](../kernel2/sample63.py) rebuilt the record Gram and checked its hash. Both the accelerated and full-row variants exhausted the 12 retained starting cubes in 10,921,698 visits with identical task outputs. See [sample63.txt](sample63.txt).

## Limits

The additional checks did not rerun every historic degree-22 traversal or rebuild Mathlib. The archived degree-23 Lean source uses native evaluation. Its compiler and runtime remain in the trust base. The exact integer degree-23 computations above were rerun separately. The full direct word-63 replay of unmodified kernel2 is distinct from this orbit verification. Numerical receipts do not contain the search trees. Use [the replay instructions](../VERIFY22.md) to repeat the numerical decisions. No performance or optimality claim enters the proof.

