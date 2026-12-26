**Historical document from 25 December 2026.** Statements about file locations and unfinished work describe that earlier draft. The subsequent symmetry check of word 63 is documented in Section 7 of threshold22.pdf and the current VERIFY22.md. Historical scratch paths and original line numbers are for provenance only.

# Referee audit of threshold22.tex

The working copy and its predecessor referred to in this note were the 25 December drafts.
Build: xelatex, 3 runs. Result: 17 pages, 0 undefined references, 0 overfull boxes. The disclosure in that draft awaited the author’s review.
No numbered environment was added or removed, so the theorem numbers that VERIFY22.md cites are unchanged.

## 1. Claim classification (approximate counts)

| Class | Count | Contents |
|---|---|---|
| P, proved in the paper | 23 | Lemmas face, mult, congruence, orbit, inverse; Theorems negative, diag, 21, cert (parts 1 and 2), 22, main; Corollary; Prop. nodiag; the search-principle invariant; the floored-update domination; Lemmas roundA and roundB; the final 3x3 test; G dominates Theta; the reflection argument; the scaling invariance; the appendix sign argument; the fully-fixed-cube remark (now proved) |
| C, checked by a named program | 25 | deletions23.py; degrees.py (Table 1, (bridge), (tail)); independent.py; orbits.py; diagonal.py (d<=20, edges, nodiag vectors); degree21.py and d21_verify.cpp; forge22 (omega check, 14 classes, depth <=124); forge_optimize (15, 57); forge_tight (27); forge_centre (31, 59, 63; Table 3; 97/97/82 %); Gram-enclosure and kernel input checks; replays, audit, control (forge_centre.txt); Lean (lean/README.md) |
| R, cited | 12 | LS Conj. 2.22; JK through 17; Fou Prop. 5 through 20; Floater three points; Fou families; WD degree 41 order 758; Grosselj degree 24 order 106; Grosselj's three open questions; CPS (LCP characterization); "reduction appears in WD, Fou"; orbits as in G; complementary minors as in WD |
| U, unproved or unsupported as written | 16 | listed in Section 2 |

## 2. Every U and what was done

| # | Location | Problem | Action |
|---|---|---|---|
| 1 | Thm diag, proof | The step that joins the block multipliers was sketched as "take epsilon small" | Wrote out the block argument: D = diag(eps D1, D2) and the Schur complement S22 - eps M21 D1 S11^{-1} D1 M21^T. Now P |
| 2 | after Thm diag | "The method stops exactly here" was asserted without justification | Justified it: Prop. nodiag covers d = 21, 22, and Thm negative with Lemma mult covers d >= 23 |
| 3 | Sec. 2 intro | Novelty claim ("this step is new") | Softened to "as far as we know this step is new" |
| 4 | Degree 23 heuristic | Its role was unclear | Now states that the heuristic plays no part in the proof |
| 5 | Edge multipliers 1/(j(d-j)) | "as checked" named no program | Named diagonal.py. I read the code: it checks the leading minors for d = 2..20 |
| 6 | Sec. 5.3 | "The kernels impose the constraints ... in increasing label order and stop at the first point where this test passes" was false: the order is list order, then the branching order | Rewritten to describe the actual order, and says the order affects only the running time |
| 7 | Search principle | "A cube with all 153 labels fixed ... This never occurred" was an unproved claim about the records | Replaced by an argument: such a cube cannot be split, so it leaves the list only if discharged. An empty final list therefore implies the claim. Now P |
| 8 | Sec. 7 | "A fifth review compared this paper with the extended version" has no record in the archive | Deleted |
| 9 | Sec. 7 | The results of the automated reviews were stated as fact | Now "as reported by the agents", says the reviews were of the extended version [D], and points to forge_centre.txt, lines 231-276 |
| 10 | Sec. 7, Lean | Said only the five LU facts use native_decide. lean/README.md also says three facts about the point list do | Corrected. Notes that native_decide trusts the compiler and runtime |
| 11 | Sec. 7 | "about ten hours" for classes 31/59/63. Measured times are 77 + 58 + 395 min, about 8 h 50 | Changed to "about nine hours (measured times in VERIFY22.md)" |
| 12 | Sec. 7 and AI-use paragraph | "every floating-point step they take is covered by Lemmas roundA/roundB" was too broad: floating point also proposes Z, lambda/r/s and the branching labels, and the final 3x3 test has its own analysis | Restricted to the computations on which a conclusion rests, and added the final-test analysis. A sentence now lists the other uses of floating point as proposals only |
| 13 | Sec. 7 audit | "some chosen as the earliest of their kind" was vague | Now "in each sample the first (at most three) records closed by part 1 ...", matching lmi[:3] in the audit driver. Added that the audit and the control are not part of the proof |
| 14 | Sec. 7 drivers | Said all drivers use forge22.py/joint22.py for the Gram enclosure. forge_centre.py has its own per-cube enclosure routine | Corrected |
| 15 | Table 2, class 27 | 12,960,011,500 visits leaves out the 4 second-kernel visits that the text mentions | Changed to 12,960,011,504 and said so in the text. The caption now says visits are totals over all stages |
| 16 | Limits | Did not say that the kernels trust their callers for symmetry, the diagonal bounds and eta (review 1 noted this in forge_centre.txt). Also did not say that all replays use the same kernel source | Added both |

## 3. Proof gaps found and how they were resolved

- Thm diag, the epsilon step: written out (see U1).
- Thm cert part 2, the Cauchy–Schwarz step: made explicit with c = U^T x and y = sum c_k Pi(sqrt(s) u_k / 4). Checked: s|c|^2 = 4 sqrt(s) <y, Kx> < sqrt(s) |c| |Kx|.
- Lemma inverse:
  - Made explicit why the evaluation matrix is triangular: (X-1)...(Y-1)... vanishes at (a,b) unless a >= i and b >= j.
  - Made explicit why (d-X-Y)^{m+2-i-j} gives a triangular change with diagonal d^{m+2-i-j}.
  - Corrected the vanishing condition to a+b < i+j <= m+2.
  - Spelled out deg H_{ij,ab} <= i+j-2, which gives deg P <= K_E.
  - I checked the ratio identity (ratio) exactly for m = 3..6, including non-integer d.
- Thm negative proof: added "d >= m+3", named Lemma orbit with Table 1, and replaced "Newton's exact identity" by the exact forward-difference formula, valid because deg P_30 <= 122.
- Lemma orbit: said that the null vector is lifted as a vector constant on orbits.
- Prop. nodiag: completed the last step. M_d + L is block triangular with a singular interior block, which gives the contradiction.
- Lemma face: made the face-vanishing sentence precise ("columns indexed by points outside the closed face").
- Degree 21:
  - Error recursion: wrote out the mean-value bound. The sum of partial derivatives of b - xy/z on the box is (p+u)(p+v)/(p-e)^2.
  - Leaf test: wrote out the diagonal-dominance bounds.
  - I checked both against d21_verify.cpp. GMP `/` truncates and `>>` floors, and the formula for e' matches.
- Lemma roundA:
  - Added the explicit factor-product bound |p_j p_l - p~_j p~_l| <= (|p_j| + |p~_l|) 3e-11 < 6.1e-11.
  - Added the source of the bound |initial entry| <= 1.01 (positive semidefiniteness).
- Lemma roundB:
  - Renamed proof variables to avoid clashes: g_k, q_k, f_k instead of r, w, e.
  - Stated that the driver adds eta and that the kernel checks input entries are below 2.
  - Stated precisely what the lemmas use about G.
- Appendix: the decomposition argument was terse. Added that R^3 = I splits the space, that N_d[Gamma] preserves both summands, and how the three factors give the sign. This part is not needed for the theorem, and now says so.

### Arithmetic rechecked numerically (all pass)

- **Lemma roundA**
  - 153(2^-25 + 2^-47) = 4.6e-6 < 0.01
  - 153·2^-52 < 2^-43
  - 256·2^-43 + 2^-48 = 2.91e-11 < 3e-11
  - per entry about 6.1e-11 < 8e-11
  - 309·8e-11 = 2.47e-8 < 2^-25 = 2.98e-8
- **Lemma roundB**
  - partial sums: 2 + 153·1.21 = 187.1 < 190
  - 2^-53 + 2^-46 < 2^-45
  - 153·2^-45 + 2^-44 + 2^-48 = 4.4e-12 < 2^-37
  - 156·2^-37 = 1.14e-9 < 2^-29 = 1.86e-9
  - q lies in [0.7, 2^21]
- **Final 3x3 test**
  - 2(0.063)^2(0.34) + 4(0.063)(0.15)^2 = 0.0084 < 0.01
  - sqrt(0.0625·0.33) = 0.144 < 0.15
  - determinant error about 5.6e-18 < 2e-17
  - 2x2 error about 2e-17 < 1e-15
- **Gram enclosure:** 308 < 319.
- **Degree-21 recursion:** matches the code.
- **Independent recomputations**
  - Degree 23: 131 points; negative determinant, 2669 digits; residue 100396939.
  - Table 1 and all appendix residues.
  - |E37| = 26, K = 243, order 715; |E30| = 15, K = 122, order 481.
  - P_37(40..55) < 0. All 123 differences of P_30 are negative; the last has bit length 2195.
  - The 20 representatives and the bit order.
  - All sums in Tables 2 and 3, the 97.4 / 97.5 / 82.5 % figures, depth <= 124 against limits 65 to 135, and no exact outer steps in any record.

## 4. Unresolved doubts (most important first)

1. **No human review.** The degree-21 and degree-22 proofs and their programs have not been reviewed independently by a person. The four automated reviews are self-reported (forge_centre.txt). They were run on the extended version, and they share their origin with the tools that did the work.
2. **One kernel source, one machine family.** Every replay of each degree-22 class uses the same kernel source, compiler (g++ 13.3.0) and CPU family (Xeon, AVX-512). No independent implementation has run a whole class. The audit covers 85 of 27,506 second-stage records.
3. **The kernels trust their drivers.** They take symmetry, the diagonal bounds and the allowance eta from the driver and do not check them. I confirmed by reading the code that the drivers supply them. A proof of driver correctness is outside the paper.
4. **Which machines produced which records.** Only for classes 31, 59 and 63 does the archive show that the replay machine differed from the producing machine. The paper now claims "other machines" only for those three. The producing machines for 15, 27, 57 and the fourteen direct classes are not recorded.
5. **Citations not checked.** I had no web access, so I could not check the literature claims: LS Conjecture 2.22; JK through degree 17; Fou Prop. 5 through 20; Floater; the Fou families; WD degree 41 with order 758; Grosselj degree 24 with order 106 and the three questions; the arXiv IDs and DOIs. The author must check them before submission.
6. **Not rerun.** The Lean file was not rerun. The timings ("minutes", "half an hour", "three hours", "nine hours") are taken from VERIFY22.md and were not rerun. The long searches were not rerun in this audit, only their logs and records were checked.
7. **Proofs that are correct but terse.** Lemma roundA argues by induction in compressed form. Its inductive invariant (the stored matrix with added diagonals dominates the exact projected Gram matrix) is sound and matches forge22.cpp, but a referee may ask for more detail.
8. **AI-use statement.** The AI-use statement cannot be verified from the archive and still needs the author's completion. This point is recorded for the author.

## 5. Polish changes (short list)

- **Notation**
  - The multiplier vector d is renamed lambda, so it no longer clashes with the degree d.
  - Identity matrices in Section 5 are written Id, since I is the set of present labels.
  - Variables in the proof of roundB are renamed (g_k, q_k, f_k).
- **Abstract**
  - States precisely how each form is checked (integer arithmetic, ball arithmetic, floating point with a rounding bound).
  - Replay claim limited to what the records show.
  - Added that the computer-assisted proofs have not been reviewed by a person.
  - "branch-and-bound"; "other degrees above 24".
- **Introduction**
  - Part 2 now refers to M_d[I_d].
  - New paragraph on the status of each part.
  - "Thirteen binary trees with 5,043 leaves in total".
  - Reworded the sentence on the stronger statement.
- **Programs named where they were missing:** deletions23.py, degrees.py, independent.py (marked not needed for the proof), diagonal.py, degree21.py with output degree21.txt, forge22.txt, forge_centre.py.
- **Records**
  - Class-27 total corrected.
  - Exact closure counts (3,434/3,526; 2,844/2,916; 17,375/21,064) given next to the percentages.
  - "still growing" now points to Table 3.
- **Verification section**
  - Table entry for d >= 24 now marks orbits.py and independent.py as supplementary.
  - Pointer to forge_centre.txt for machines and versions.
  - Audit and control marked as not part of the proof.
- **Line breaks:** reflowed several over-long source lines (no visible change).
