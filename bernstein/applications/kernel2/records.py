"""Reading the second-stage records of forge_centre-work (layout only) and building their Grams.

Record layout (see NOTES.md): centre{k}.jsonl.gz, one JSON array per line:
  ["A", budget, n, visits, n_keep, n_full, digest]           stage A batch (standard data)
  ["B", budget, [[cube, record, visits, n_kids, digest], ...]]   stage B batch
  ["X", word, n, digest]                                        exact outer step (never used)
record = ["proj", q(210), p(#fixed), sq] | ["lmi", q, p, 0] | ["base"].
tight{k}.json.gz = [[k, digest], batches, queue] : the prefix queue.
"""
import json, gzip, os, hashlib
import numpy as np
import data2

WORK = data2.R + 'forge_centre-work/'


def record_dirs(k):
    if k != 63:
        return [WORK]
    out = []

    def rec(p):
        out.append(p)
        i = 0
        while os.path.isdir(p + 'rest-%d/' % i):
            rec(p + 'rest-%d/' % i)
            i += 1
    for part in ('part63-0/', 'part63-1/', 'part63-2/'):
        rec(WORK + part)
    return out


def prefix_queue(k):
    return json.load(gzip.open(WORK + 'tight%d.json.gz' % k, 'rt'))[2]


def b_records(k):
    """All second-stage records of class k: list of (cube, record, visits, n_kids)."""
    out = []
    for d in record_dirs(k):
        for line in gzip.open(d + 'centre%d.jsonl.gz' % k, 'rt'):
            row = json.loads(line)
            if row[0] == 'B':
                for s, rec, v, n, sha in row[2]:
                    out.append((s, rec, v, n))
            elif row[0] == 'X':
                raise ValueError('exact outer step present')
    return out


def masks(cube):
    pres = absn = 0
    for i, ch in enumerate(cube):
        if ch == '1':
            pres |= 1 << i
        elif ch == '0':
            absn |= 1 << i
    return pres, absn


def contains(big, small):
    """cube big contains cube small (every flag of big is fixed equally in small)."""
    bp, ba = big
    sp, sa = small
    return (bp & ~sp) == 0 and (ba & ~sa) == 0


def compatible(x, y):
    return (x[0] & y[1]) == 0 and (x[1] & y[0]) == 0


def build_record(cube, rec):
    """Returns ('lmi', H_pd) or ('proj', K, s) after all sign checks (data2.record_dr)."""
    kind = rec[0]
    if kind == 'lmi':
        d, r, _ = data2.record_dr(cube, rec[1], rec[2], 1)
        H = data2.build_H(d, r)
        return 'lmi', data2.is_pd(H)
    if kind != 'proj':
        raise ValueError('unexpected record kind %r' % kind)
    if rec[3] <= 0:
        raise ValueError('sq must be positive')
    d, r, s = data2.record_dr(cube, rec[1], rec[2], rec[3])
    K = data2.build_K(d, r, s)
    return 'proj', K, s


def gram_file(cube, rec, path):
    """Build and write the Gram enclosure for a proj record. Returns sha256 of the file."""
    kind, K, s = build_record(cube, rec)
    if not data2.is_pd(K):
        raise ArithmeticError('K not positive definite')
    G = None
    for prec in (200, 256, 384):
        try:
            G = data2.gram(K, s, prec)
            break
        except ArithmeticError as e:
            if 'within one unit' not in str(e):
                raise
    if G is None:
        raise ArithmeticError('enclosure failed at 384 bits')
    G.astype('<i8').tofile(path)
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
