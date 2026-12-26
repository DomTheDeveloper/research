"""Controls for kernel2 (not part of any proof).

(a) Planted vector. For a cube Y and a complete word W inside Y, an integer vector x with x_j = 0
    for absent labels of W and A_j^T x = 0 for present labels of W is found exactly. Target 0 is
    replaced by lam*K x, which is orthogonal (in the K^{-1} inner product) to every constraint
    vector of W, with squared length factor/16. For factor > 1 no node containing W may pass the
    test, so a sound search below Y must return W undischarged. For factor < 1 (with the other two
    targets set to zero) W should be discharged.
(b) Perturbed matrix. A' = A - t e_l e_l^T for an outer label l, with t slightly above the Schur
    complement sigma_l of l with respect to the present set W_I of a word, so that
    det A'[W_I + l] < 0 while A'[C'] = A[C']. K' is formed from A' with the standard data. Either
    K' is rejected by is_pd, or the search on any cube containing W_I must not discharge W.
    Also input-validation tests: corrupted records, indefinite matrices, a corrupted Gram file.
usage: python3 -B controls.py [planted|perturbed|validation|all]
"""
import sys, os, json, random, subprocess, time, tempfile
import numpy as np
from flint import fmpz_mat, fmpq_mat, fmpq
import data2, records

HERE = os.path.dirname(os.path.abspath(__file__))
KER = os.path.join(HERE, 'kernel2m')
OUT = open(os.path.join(HERE, 'logs', 'controls.log'), 'a')


def say(*a):
    msg = ' '.join(str(x) for x in a)
    print(msg, flush=True)
    print(msg, file=OUT, flush=True)


def run_kernel(gram_path, cube, budget):
    r = subprocess.run([KER, gram_path], input='c %s %d\n' % (cube, budget), capture_output=True, text=True)
    if r.returncode != 0:
        return None, r.stderr.strip()
    lines = r.stdout.split('\n')
    h = lines[0].split()
    visits, status, depth, nres = map(int, h[2:6])
    res = [l.split()[1] for l in lines[1:1 + nres]]
    return (visits, status, depth, res), None


def inside(child, parent):
    return all(a == '*' or a == b for a, b in zip(parent, child))


def null_vector(word, outer_index=0):
    """Integer x != 0 with x_j = 0 for absent j of the word, A_j^T x = 0 for present j."""
    pres = [data2.C[i] for i, ch in enumerate(word) if ch == '1']
    O = data2.OUTER
    o = O[outer_index]
    # unknowns: x_i for i in pres, and x_o = 1; equations: sum_i A[i][j] x_i + A[o][j] = 0, j in pres
    M = fmpq_mat([[data2.A_INT[i][j] for i in pres] for j in pres])
    rhs = fmpq_mat([[-data2.A_INT[o][j]] for j in pres])
    sol = M.solve(rhs)
    den = 1
    from math import lcm
    for i in range(len(pres)):
        den = lcm(den, int(sol[i, 0].q))
    x = [0] * 210
    for k, i in enumerate(pres):
        x[i] = int(sol[k, 0] * den)
    x[o] = den
    # exact check of the orthogonality
    for i, ch in enumerate(word):
        j = data2.C[i]
        if ch == '0' and x[j] != 0:
            raise ValueError
        if ch == '1' and sum(data2.A_INT[r][j] * x[r] for r in range(210)) != 0:
            raise ValueError('not orthogonal')
    return x


def complete(cube, seed):
    rnd = random.Random(seed)
    return ''.join(ch if ch != '*' else rnd.choice('01') for ch in cube)


def planted(cases, budget=30000000):
    say('== planted-vector control', time.strftime('%FT%TZ', time.gmtime()))
    tmp = os.path.join(HERE, 'grams', 'control_%d.bin' % os.getpid())
    for name, cube, K, s, seed in cases:
        W = complete(cube, seed)
        x = null_vector(W)
        for factor, zero in ((1.000001, False), (1.000001, True), (0.99, True), (0.99, False)):
            G = None
            for prec in (200, 256, 384):
                try:
                    G = data2.gram(K, s, prec, plant=(x, factor, zero))
                    break
                except ArithmeticError as e:
                    if 'within one unit' not in str(e):
                        raise
            G.astype('<i8').tofile(tmp)
            out, err = run_kernel(tmp, cube, budget)
            if out is None:
                say(name, factor, zero, 'kernel error', err)
                continue
            v, st, d, res = out
            covered = any(inside(W, r) for r in res)
            full = [r for r in res if '*' not in r]
            if factor > 1:
                verdict = 'OK (W not discharged)' if covered else 'FAIL: planted word discharged'
            else:
                verdict = 'W discharged' if not covered else 'W not discharged (allowed, conservative)'
            say('%s factor=%s zero_others=%s: visits=%d status=%d residual=%d full_words_left=%d W_in_residual=%s -> %s'
                % (name, factor, zero, v, st, len(res), len(full), covered, verdict))
            # the word alone
            out2, _ = run_kernel(tmp, W, 10)
            say('   word cube alone: status=%d (0 = discharged, 2 = not discharged)' % out2[1])
    os.remove(tmp)


def perturbed(budget=20000000):
    say('== perturbed-matrix control', time.strftime('%FT%TZ', time.gmtime()))
    q0 = records.prefix_queue(31)
    rnd = random.Random(5)
    tmp = os.path.join(HERE, 'grams', 'control_p_%d.bin' % os.getpid())
    for trial in range(3):
        cube = q0[rnd.randrange(len(q0))]
        W = complete(cube, 100 + trial)
        I = [data2.C[i] for i, ch in enumerate(W) if ch == '1']
        AI = fmpq_mat([[data2.A_INT[i][j] for j in I] for i in I])
        best = None
        for l in data2.OUTER:
            row = fmpq_mat([[data2.A_INT[l][j] for j in I]])
            col = fmpq_mat([[data2.A_INT[i][l]] for i in I])
            sig = fmpq(data2.A_INT[l][l]) - (row * AI.solve(col))[0, 0]
            rel = float(sig) / data2.A_INT[l][l]
            if best is None or rel < best[0]:
                best = (rel, l, sig)
        rel, l, sig = best
        for eps in (fmpq(1, 1000), fmpq(-1, 1000)):
            t = sig * (1 + eps)
            # integer perturbation: A' = A - tt e_l e_l^T with tt an integer just beyond t
            tt = int(t.p // t.q) + (1 if eps > 0 else 0)
            Ap = [row[:] for row in data2.A_INT]
            Ap[l][l] -= tt
            negative = (fmpq(data2.A_INT[l][l] - tt) - (fmpq_mat([[data2.A_INT[l][j] for j in I]]) *
                        AI.solve(fmpq_mat([[data2.A_INT[i][l]] for i in I])))[0, 0]) < 0
            # K' with the standard data for A'
            d, r, s = data2.standard_dr()
            Apm = fmpz_mat(Ap)
            T = Apm * data2.diagmat(d)
            Kp = T + T.transpose() + data2.UZ * data2.UZ.transpose() * s
            pd = data2.is_pd(Kp)
            msg = 'trial %d label %s sigma/A_ll=%.3e eps=%s: det A\'[W_I+l] %s 0, K\' pd=%s' % (
                trial, data2.P[l], rel, eps, '<' if negative else '>', pd)
            if not pd:
                say(msg, '-> rejected by is_pd')
                continue
            # Gram for A': constraint vectors A'_j = A_j for j in C' (l is outer), K' changed
            saveA = data2.A_INT
            G = None
            for prec in (200, 256, 384):
                try:
                    G = data2.gram(Kp, s, prec)
                    break
                except ArithmeticError as e:
                    if 'within one unit' not in str(e):
                        raise
            G.astype('<i8').tofile(tmp)
            out, err = run_kernel(tmp, W, 10)
            out2, err2 = run_kernel(tmp, cube, budget)
            covered = out2 is not None and any(inside(W, x) for x in out2[3])
            if negative:
                ok = out[1] == 2 and covered
                say(msg, '-> word alone status %d, cube search visits %d status %d W_in_residual %s: %s' % (
                    out[1], out2[0], out2[1], covered, 'OK (rejected)' if ok else 'FAIL'))
            else:
                say(msg, '-> (positive minor) word alone status %d, cube search visits %d status %d' % (
                    out[1], out2[0], out2[1]))
    if os.path.exists(tmp):
        os.remove(tmp)


def validation():
    say('== input validation', time.strftime('%FT%TZ', time.gmtime()))
    recs = records.b_records(31)
    s, rec, v, n = next(b for b in recs if b[1][0] == 'proj')
    q, p, sq = rec[1], rec[2], rec[3]
    bad_q = list(q)
    j = data2.OUTER[0]
    bad_q[j] = -1
    for name, args in (('negative d outside C\'', (s, bad_q, p, sq)),
                       ('negative r', (s, q, [-1] + p[1:], sq)),
                       ('wrong length p', (s, q, p[:-1], sq))):
        try:
            data2.record_dr(*args)
            say(name, '-> ACCEPTED (FAIL)')
        except ArithmeticError as e:
            say(name, '-> rejected:', e)
    try:
        data2.build_K(*data2.record_dr(s, q, p, sq)[:2], 0)
        say('s = 0 -> ACCEPTED (FAIL)')
    except ArithmeticError as e:
        say('s = 0 -> rejected:', e)
    d, r, s0 = data2.standard_dr()
    K0 = data2.build_K(d, r, s0)
    # indefinite: subtract a large multiple of e_j e_j^T for some j
    Kb = fmpz_mat(K0)
    Kb[5, 5] = -Kb[5, 5]
    say('indefinite K (negated diagonal) is_pd ->', data2.is_pd(Kb))
    # sharpness: N = D^-1/2 K0 D^-1/2 has smallest eigenvalue mu (float estimate); K0 - c mu diag(K0)
    # is positive definite for c < 1 and indefinite for c > 1 (up to the accuracy of mu)
    Kf = np.array([[float(K0[i, j]) for j in range(210)] for i in range(210)])
    dg = np.diag(Kf)
    N = Kf / np.sqrt(dg)[:, None] / np.sqrt(dg)[None, :]
    mu = float(np.linalg.eigvalsh(N)[0])
    say('smallest eigenvalue of the diagonally normalised K0 (float estimate): %.6e' % mu)
    for c in (0.9, 0.99, 1.01, 1.1):
        Kc = fmpz_mat(K0)
        for i in range(210):
            Kc[i, i] = int(K0[i, i]) - int(c * mu * int(K0[i, i]))
        say('K0 - %.2f mu diag(K0): is_pd -> %s (expected %s)' % (c, data2.is_pd(Kc), c < 1))
    G = np.fromfile(os.path.join(HERE, 'G0.bin'), dtype='<i8').reshape(309, 309).copy()
    for name, mod in (('asymmetric', lambda g: g.__setitem__((3, 5), g[3, 5] + 1)),
                      ('target diagonal 0.33', lambda g: g.__setitem__((307, 307), int(0.33 * 2 ** 48))),
                      ('entry 1.02', lambda g: (g.__setitem__((3, 5), int(1.02 * 2 ** 48)), g.__setitem__((5, 3), int(1.02 * 2 ** 48))))):
        g = G.copy()
        mod(g)
        f = tempfile.NamedTemporaryFile(dir=os.path.join(HERE, 'grams'), delete=False)
        g.astype('<i8').tofile(f.name)
        out, err = run_kernel(f.name, data2.cube_strings_root(0), 10)
        say('corrupted Gram (%s) ->' % name, 'ACCEPTED (FAIL)' if out else 'rejected: ' + err)
        os.remove(f.name)


def sharpness():
    """Word cube alone with the planted target at factor 1 +- 10^-k: above 1 it must never be
    discharged; below 1 it shows how close to the exact threshold the kernel decides."""
    say('== sharpness sweep on a single complete word', time.strftime('%FT%TZ', time.gmtime()))
    d, r, s = data2.standard_dr()
    K0 = data2.build_K(d, r, s)
    q0 = records.prefix_queue(31)
    tmp = os.path.join(HERE, 'grams', 'control_s_%d.bin' % os.getpid())
    for seed in (1, 2):
        cube = q0[seed * 1000]
        W = complete(cube, seed)
        x = null_vector(W)
        for zero in (True, False):
            row = []
            for e in (1e-3, 1e-5, 1e-6, 1e-7, 3e-8, 1e-8):
                for sgn in (1, -1):
                    G = data2.gram(K0, s, 200, plant=(x, 1 + sgn * e, zero))
                    G.astype('<i8').tofile(tmp)
                    out, err = run_kernel(tmp, W, 10)
                    row.append('%s%.0e:%s' % ('+' if sgn > 0 else '-', e, 'kept' if out[1] == 2 else 'DISCHARGED'))
            say('word %d zero_others=%s: %s' % (seed, zero, ' '.join(row)))
            if any(t.startswith('+') and t.endswith('DISCHARGED') for t in row):
                say('   FAIL: a word above the threshold was discharged')
    os.remove(tmp)


def perturbed2(budget=20000000):
    """A' = A - (A_ll + 1) e_l e_l^T for an outer label l, so det A'[{l}] = -1 < 0. The selection {l}
    lies in every cube without present labels. Data: the standard d with d_l = 0 (admissible,
    d_l >= 0), r = 0, s = 22^22; then K' does not involve A'_ll. If K' > 0 the pipeline accepts K',
    and a sound kernel must refuse every cube that contains {l}: in particular the word with all
    153 labels absent, and the search from the class-0 root must not exhaust."""
    say('== perturbed-matrix control 2 (outer diagonal of A made negative, d_l = 0)', time.strftime('%FT%TZ', time.gmtime()))
    tmp = os.path.join(HERE, 'grams', 'control_p2_%d.bin' % os.getpid())
    rootw = data2.cube_strings_root(0)
    W0 = '0' * 153
    for l in data2.OUTER[:57:14]:
        d, r, s = data2.standard_dr()
        d = list(d)
        d[l] = 0
        Ap = [row[:] for row in data2.A_INT]
        Ap[l][l] = -1
        T = fmpz_mat(Ap) * data2.diagmat(d)
        Kp = T + T.transpose() + data2.UZ * data2.UZ.transpose() * s
        pd = data2.is_pd(Kp)
        msg = "label %s: A'_ll = -1 (1x1 minor negative), K' pd=%s" % (data2.P[l], pd)
        if not pd:
            say(msg, '-> rejected by is_pd')
            continue
        G = None
        for prec in (160, 200, 256):
            try:
                G = data2.gram(Kp, s, prec)
                break
            except ArithmeticError as e:
                if 'within one unit' not in str(e):
                    raise
        G.astype('<i8').tofile(tmp)
        o1, _ = run_kernel(tmp, W0, 10)
        o2, _ = run_kernel(tmp, rootw, budget)
        covered = any(inside(W0, x) for x in o2[3])
        ok = o1[1] == 2 and covered and o2[1] != 0
        say(msg, '-> all-absent word alone: status %d; class-0 root search: visits %d status %d residual %d, all-absent word in residual %s: %s'
            % (o1[1], o2[0], o2[1], len(o2[3]), covered, 'OK (rejected)' if ok else 'FAIL'))
    if os.path.exists(tmp):
        os.remove(tmp)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('validation', 'all'):
        validation()
    if what in ('planted', 'all'):
        d, r, s = data2.standard_dr()
        K0 = data2.build_K(d, r, s)
        q0 = records.prefix_queue(31)
        recs = records.b_records(31)
        rnd = random.Random(11)
        cases = []
        for i in range(2):
            cases.append(('class31-Q0[%d]-standard' % i, q0[rnd.randrange(len(q0))], K0, s, 1000 + i))
        small = [b for b in recs if b[1][0] == 'proj' and 0 < b[2] < 300000 and b[3] == 0]
        for i in range(2):
            b = small[rnd.randrange(len(small))]
            kind, K, s1 = records.build_record(b[0], b[1])
            cases.append(('class31-record-%d' % i, b[0], K, s1, 2000 + i))
        recs63 = records.b_records(63)
        small = [b for b in recs63 if b[1][0] == 'proj' and 0 < b[2] < 300000 and b[3] == 0]
        b = small[rnd.randrange(len(small))]
        kind, K, s1 = records.build_record(b[0], b[1])
        cases.append(('class63-record', b[0], K, s1, 3000))
        planted(cases)
    if what in ('perturbed', 'all'):
        perturbed()
    if what in ('sharpness', 'all'):
        sharpness()
    if what in ('perturbed2', 'all'):
        perturbed2()
