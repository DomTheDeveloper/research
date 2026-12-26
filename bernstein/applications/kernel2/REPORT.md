**Historical document from 25 December 2026.** Statements about file locations and unfinished work describe that earlier draft. The subsequent symmetry check of word 63 is documented in Section 7 of threshold22.pdf and the current VERIFY22.md. Historical scratch paths and original line numbers are for provenance only.

# kernel2: an independent re-verification of the degree-22 branch and bound

Work directory W = (scratch)/kernel2. Repository: read only, not
modified. Nothing was sent anywhere; no web access was used.

## 1. What was built

| File | What it is |
|---|---|
| SPEC.md | What must be checked for a cube to count as exhausted, restated in my own words, with remarks on the written proof |
| NOTES.md | Reading log (every repository file and line range opened, and why), decisions D1-D4, rounding analysis of the kernel and of the final 3x3 test |
| kernel2.cpp (v2), kernel2_v1.cpp (v1) | The kernel: C++20, binary64, explicit fma, `-ffp-contract=off`, no fast-math. v1 was used for the fourteen direct classes; v2 is the same arithmetic, register-blocked and about 1.5x faster. Both give identical trees on the five benchmark classes. sha256 in logs/kernel_v1.sha256, logs/kernel_v2.sha256 |
| data2.py | Exact data: label order, A, multipliers, record decoding with every sign check, exact positive-definiteness test, Gram enclosure (arb balls) |
| exact_search.py | Slow pure-Python search: every verdict is an exact rational Schur-complement test on G. No rounding analysis is needed |
| check_exact.py | Exact rational re-check of traced kernel nodes |
| exact_gram_check.py | Exact rational re-check of a Gram enclosure. Uses no ball arithmetic: exact solve, then comparisons of squares |
| driver2.py | Queue driver with checkpoints for the root cube of a class |
| plan.py, run_class.py | My own covering of the roots of 31, 59, 63, and its execution with recorded certificates |
| controls.py, agree.py | Controls and agreement checks |
| reflect.py | Reflection reduction for 15 and 57. Prepared, but not needed: both classes were exhausted directly |
| summary.py | Table of all runs |

## 2. Independence

My own code, written from the mathematics (threshold22.tex Section 5, degrees.tex appendix,
CENTRE.md, NEXT.md, VERIFY22.md):
- the projection test, the elimination order, the leaf test, the branching rule, the safety margins and their proof;
- the final 3x3 test;
- the queue/driver;
- the covering of the re-centred classes;
- the construction of K, H and the Gram enclosure;
- the exact pd test.

Not opened: forge_tight.cpp, forge22.cpp, forge_optimize.cpp, and the kernel/search function
bodies (drain_batch, drain, gram, propose).

What is shared with the reference:
1. The data files: forge22.json (w, U, omega), forge_centre_scales.json, and the recorded
   integers (q, p, sq) in centre{k}.jsonl.gz and the continuation directories.
2. The library python-flint (arb, fmpz/fmpq matrices) and the C++ compiler and libm.
3. The I/O conventions, read from forge22.py 1-75, forge_centre.py 1-58 and the driver parts listed
   in NOTES.md.
   - Lines 4-35 of forge22.py are the reference `build`, which contains their Gram construction.
     I saw it before writing mine. It follows the paper's written description, so it adds
     nothing beyond the paper, but it is disclosed.
   - joint22.py `positive` (the reference congruence test) was on the same screen as `labels()`.
4. For 31/59/63, the recorded cubes and second-stage records are used:
   - as hints for my split labels, which cannot affect soundness;
   - as certificates (their integers, rebuilt into K by my code, with K > 0 checked exactly by me
     and every sign condition checked).
   The reference's prefix queue is NOT used as a starting queue. My plan covers the root by
   construction (a decision tree, so its leaves are a partition). An exact volume count gives
   2^147 for each class.

Gram enclosures, the standard K and every record K were built by my code. Two Grams were also
checked by a second, ball-free method (section 3).

## 3. Controls

Input validation (logs/controls.log). All of the following are rejected:
- negative d outside C';
- negative r;
- a record of the wrong shape;
- s = 0;
- an indefinite K;
- corrupted Grams: asymmetric, target diagonal 0.33, entry 1.02.

The exact pd test is sharp. With μ the smallest eigenvalue of the diagonally normalised K0
(9.49e-9), K0 - cμ diag(K0) is accepted for c = 0.90 and 0.99, and rejected for c = 1.01 and 1.10.

Exact Gram checks (logs/exact_gram.log). Three Grams were checked: the standard Gram and two
record Grams (class 31 record 0, class 63 record 100).
- For each, all 47,895 entries satisfy |2^48 Θ - h| < 1.
- This was checked in exact rational arithmetic without arb, taking 218 s, 506 s and 502 s.

Exact node checks:
- The class-1 search (v1), every 2501st test, 195 nodes: 0 unsound passes, 0 conservative fails,
  max |B_kernel - exact Schur(G + ηI)| = 9.5e-14.
- A class-31 record with its own Gram (v2), 400 traced nodes: 0 unsound passes, 0 conservative
  fails, max deviation 7.1e-14.
- The rounding analysis allows 2^-39 ≈ 1.8e-12 per entry before the η = 2^-29 shift.

Exact slow search. exact_search.py has no floating-point verdicts and no η. It exhausted:
- class 0 in 6,755 nodes;
- class 8 in 14,193 nodes.

Planted-vector control (controls.py planted). A vector x in the span of the constraint
vectors of a full word W was planted into the targets with factor f, so that the true projected
target Gram is f·(1/16) in one direction.
- Cases: two standard-data class-31 cubes, two class-31 records, one class-63 record.
- Each case was run with and without zeroing the other targets: 10 runs per factor.
- f = 1.000001, so W is a failing selection:
  - W was never discharged. In all 10 runs W is in the residual, and the word cube alone returns
    status 2.
  - 9 of the 10 runs end with between 12,506 and 8,451,305 full words left undischarged.
  - The 10th run (class-31 record 1, original targets) stopped at its 3e7-visit budget with 33
    residual cubes, one of which contains W.
- f = 0.99: W was discharged in all 10 runs, and the word cube alone has status 0.

Perturbed-matrix controls.
- A' = A - t e_l e_lᵀ for an outer label l, with t = σ(1 ± 10^-3), so that a chosen minor becomes
  negative or stays positive. Three labels and both signs were tried. A second family used
  A'_ll = -1 and d_l = 0 for five labels.
- Every K' built from the perturbed A was rejected by the exact pd test. So the perturbation was
  caught before the kernel ran.
- A local search (t_perturb2.py, t_perturb3.py; 9 outer labels by greedy search, 4 by multi-start
  local search) suggests why. For each label it found that the perturbation σ needed to make a
  principal minor containing l non-positive is at least 1.35 times the largest τ that K can
  absorb in that direction (τ = 1/(2 d_l (K⁻¹)_ll)).
- So, as far as found, with the standard multipliers a one-entry perturbation that breaks the
  theorem breaks K > 0 first.
- This is a sound outcome, but it means this control tests the pd gate rather than the kernel.
  The kernel's own rejection power is shown by the planted control.

Agreement with recorded cubes (logs/agree.log).
- First A block of class 31 (2000 cubes, budget 4e5 each): every cube the reference left open is
  also open for kernel2 (37 in both, 17 only in kernel2, 0 only in the reference).
- 24 random second-stage records (12 in class 31, 12 in class 63), each with its own K:
  - same outcome at the 4e6 budget in all 24;
  - the four that hit the budget (they have kids in the reference) were run to exhaustion:
    618,813,201 / 5,493,699 / 8,019,059 / 12,206,747 visits.

## 4. Per-class results

Classes 0-29 used kernel v1. Classes 57, 15, 27, 31, 59 and 63 used v2, which gives identical
trees. Direct classes start from the root cube of the representative word with the standard data.
Wall times are on 4 cores; from about 21:00 UTC other users' jobs shared the machine.

| class | status | visits (kernel2) | deepest | wall s (4 cores) | reference visits |
|---|---|---|---|---|---|
| 0 | EXHAUSTED | 6,677 | 56 | 1 | 6,138 |
| 8 | EXHAUSTED | 14,145 | 62 | 1 | 15,804 |
| 24 | EXHAUSTED | 164,497 | 67 | 1 | 210,329 |
| 1 | EXHAUSTED | 489,879 | 76 | 3 | 504,822 |
| 10 | EXHAUSTED | 1,040,105 | 78 | 8 | 1,124,252 |
| 28 | EXHAUSTED | 5,120,085 | 83 | 29 | 6,252,214 |
| 3 | EXHAUSTED | 8,120,425 | 85 | 40 | 10,266,226 |
| 9 | EXHAUSTED | 7,817,453 | 89 | 39 | 11,303,216 |
| 56 | EXHAUSTED | 16,268,597 | 89 | 80 | 17,046,129 |
| 14 | EXHAUSTED | 16,935,769 | 87 | 83 | 24,527,447 |
| 25 | EXHAUSTED | 28,317,401 | 97 | 95 | 42,646,084 |
| 7 | EXHAUSTED | 94,192,617 | 96 | 304 | 110,513,280 |
| 11 | EXHAUSTED | 120,556,635 | 99 | 234 | 201,030,414 |
| 29 | EXHAUSTED | 355,447,243 | 114 | 1617 | 598,821,208 |
| 57 | EXHAUSTED | 437,993,709 | 117 | 500 | 1,531,190,794 (first kernel, reflection) |
| 15 | EXHAUSTED | 1,230,272,919 | 115 | 2222 | 3,479,252,653 (first kernel, reflection) |
| 27 | EXHAUSTED | 2,640,023,041 | 106 | 2135 | 12,960,011,500 (first kernel) + tail with second kernel |
| 31 | 3979 groups finished, 0 not exhausted (see run log for the total) | 4,382,241,667 | 114 | 27889 (worker time) | 4,760,468,632 (three stages) |
| 59 | 3366 groups finished, 0 not exhausted (see run log for the total) | 3,911,935,925 | 107 | 30900 (worker time) | 4,229,598,379 (three stages) |
| 63 | 610 groups finished, 0 not exhausted (see run log for the total) | 3,525,232,486 | 114 | 14806 (worker time) | 33,855,623,017 (three stages) |

Class 31: wall 17:35 to 19:32 UTC.
- 3,526 record groups (4,484 leaves): 1,319,746,653 visits.
- 453 standard chunks (905,598 leaves): 3,062,495,014 visits.
- Gram construction: 9,591 s of worker time.
- FULLY RE-VERIFIED (every leaf of my covering exhausted).

Class 59: wall 20:08 to 22:17 UTC.
- 2,916 record groups (3,579 leaves): 1,045,632,243 visits.
- 450 standard chunks (898,110 leaves): 2,866,303,682 visits.
- FULLY RE-VERIFIED.

Class 63: NOT fully re-run. The plan has 1,334,288 leaves:
- 73,427 record leaves in 21,064 record groups;
- 1,260,861 standard leaves in 631 chunks.

At hand-back, 610 of 21,695 groups were finished (9348 leaves, 3,525,232,486 visits, 0 not exhausted). The
record groups run in decreasing order of the reference's visit count, so the hardest records go
first. The run continues in the background and can be resumed (runs/class63/results.jsonl).
Estimated remaining time: about 10 h.

## 5. Discrepancies

None found:
- no class or record where the reference closes something that kernel2 shows to be open;
- no undischarged full word in any real (unplanted) run;
- no bound check failed on any real Gram.
Visit counts differ, as expected, because the branching rule is different.

## 6. Remarks on the written proof

See SPEC.md section 6. Summary:
1. Theorem cert needs s > 0, but the reference decoder accepts sq >= 0. No record has sq = 0, so
   this is harmless as run.
2. The final 3x3 test uses "B is PSD" without saying why. It holds because B is a Schur
   complement of a matrix ⪰ Θ ⪰ 0.
3. The rounding lemma uses |G| < 1.01 and the diagonal bounds. These are checked by the driver,
   not by the reference kernel. kernel2 checks them when it loads each Gram.
4. The prefix queues of 31/59/63 are defined operationally, and their coverage rests on the
   reference kernel and driver bookkeeping. An independent covering exists (plan.py), so the
   proof could state the covering more simply: the leaves of an explicit decision tree, with the
   certificate of each leaf named.
