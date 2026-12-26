# Word 63 verification with symmetry

Run the [verification commands](../../VERIFY22.md) in a working copy. The 17 input hashes in inputs.sha256 cover the mathematical data and upstream code used for word 63. The production binding covers the fast binary, all Python files immediately under zen63, the input manifest, the partition digest and the mode. The hardware-specific performance experiments are outside this proof package. The build scripts generate C++ and executables in bin. The comparison scripts need generated sample data.

## Test inputs

After building the tools and generating the partition, run from kernel2 in a fresh copy.

~~~sh
python3 -B zen63/solve.py --output samples --mode direct --workers 2 --save-inputs --groups r10000 r7546
python3 -B zen63/tests.py
~~~

The archived control output is in evidence/controls-final.txt. The numerical record is ../snapshot.json.gz and its audited totals are in ../status.txt. The runner also supports an unsymmetrized direct mode. No claim is made that this direct mode has exhausted the class.

## Why the shortcuts are valid

**Symmetry.** A permutation of the three barycentric coordinates simultaneously permutes rows and columns of the exact interior matrix A. The first six flags and the set of outer labels are preserved as sets. Every selection in the class therefore has a representative with the least bit string in the order in orbits.py, with unchanged determinant. For each possible smaller image, compare bits in that order. Skip positions fixed by the permutation. An unknown bit on either side ends the comparison without a witness. A known 1 against a known 0 at the first difference proves strict decrease for every completion. Only these witnesses permit omission. No symmetry of Gram matrices or multiplier choices is assumed. The verifier checks each of the five nonidentity permutations on every entry of the 210 by 210 integer matrix. In evidence/orientations.txt.gz, each line holds a group name and hex bytes in plan order within the group. Zero marks a retained leaf. Codes 1 through 5 index the nonidentity permutations in lexicographic order. The original decision tree is independently checked by collapsing adjacent complementary siblings until only the six-bit root remains.

**Prefix reuse.** Each imposed row receives a new 64-bit version, with wraparound fatal. A cached row is keyed by column and by the version at the end of the exact prefix. That version can only be live below the same prefix. Every new task reimposes its fixed constraints. The zero-length base is always the currently loaded Gram. Each 12-row block preserves the original ordered fused multiply-subtract chain per entry. The last six or more rows are processed directly. Two panels of 160 columns keep twenty AVX-512 accumulators live per panel.

**Terminal test.** For a new pivot column c, the maintained diagonal and three target entries are the four dot products needed to update the target block. Symmetry of the loaded Gram and commutativity of the finite products give the same ordered FMA chains as materializing the row. All earlier rows checked c while it was free. The shortcut checks its pivot and the three target factors, then applies the unchanged margin test to the six updated entries. A successful child uses no other columns. Otherwise the full checked row is computed. See kernel2/SPEC.md and NOTES.md for the underlying rounding argument. The fast ordering is heuristic only. It uses a rank-one determinant estimate and a shifted adjugate to approximate the worst direction. Approximate vector reciprocal instructions influence order only. Both children must still be handled. No approximate score certifies any sign.

**Tests.** The unmodified kernel passed the class 0 test with 6,677 visits. The instrumented comparison source also constructs the search object correctly with new, since the original raw aligned allocation did not construct its vector. The same-order variant matched that comparison, and the fast variant matched a version with the same new ordering that computes every full row. Each comparison included 24,677 traced tests across three Gram loads and checked residuals byte for byte. Additional controls cover a full-word failure, target values around the margin and asymmetric input rejection. These differential checks do not constitute a formal proof or a third independent implementation.
