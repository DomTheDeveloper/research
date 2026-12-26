"""Own starting queue for the re-centred classes 31, 59, 63.

The six-bit root cube of the class is split recursively (a decision tree built here) using the
recorded cubes only as HINTS for which label to split on: the prefix-queue cubes of
tight{k}.json.gz and the cubes of all second-stage records. Every node of the tree is a cube,
the two children of a node partition it, so the leaves partition the root (checked again by
exact volume count). Each leaf gets a certificate:
  * the record of the most fixed recorded cube containing the leaf (Theorem cert part 2 with the
    integer data of that record is admissible for every sub-cube), or
  * the standard data, which is admissible for every cube.
Hints that do not contain a leaf play no role in its certificate. Nothing of the reference
search order, its digests or its queue bookkeeping enters the coverage argument.

usage: python3 -B plan.py K   -> plans/planK.json.gz
"""
import sys, json, gzip, time, os
import numpy as np
import records

sys.setrecursionlimit(10000)


def build(k):
    t = time.time()
    q0 = records.prefix_queue(k)
    recs = records.b_records(k)
    cubes = {}
    for s in q0:
        cubes.setdefault(s, {'q0': False, 'rec': None})['q0'] = True
    for i, (s, rec, v, n) in enumerate(recs):
        e = cubes.setdefault(s, {'q0': False, 'rec': None})
        if e['rec'] is not None:
            raise ValueError('two records for one cube')
        e['rec'] = i
    hs = list(cubes)
    n = len(hs)
    arr = np.frombuffer(''.join(hs).encode(), dtype=np.uint8).reshape(n, 153)
    pres = arr == ord('1')
    absn = arr == ord('0')
    fixed = pres | absn
    nfix = fixed.sum(1)
    root = ''.join('1' if (k >> i) & 1 else '0' for i in range(6)) + '*' * 147
    leaves = []
    stats = {'nodes': 0}

    def rec(yp, ya, L, owner):
        stats['nodes'] += 1
        if len(L):
            cont = L[~(pres[L] & ~yp).any(1) & ~(absn[L] & ~ya).any(1)]
            if len(cont):
                best = cont[np.argmax(nfix[cont])]
                if owner is None or nfix[best] > nfix[owner]:
                    owner = int(best)
                L = np.setdiff1d(L, cont, assume_unique=True)
        if len(L) == 0:
            leaves.append((yp.copy(), ya.copy(), owner))
            return
        free = ~(yp | ya)
        cnt = (fixed[L] & free).sum(0)
        lab = int(np.argmax(cnt))
        if cnt[lab] == 0:
            raise ValueError('hint compatible but not splittable')
        for h in (0, 1):
            cp, ca = yp.copy(), ya.copy()
            if h:
                cp[lab] = True
                keep = L[~absn[L, lab]]
            else:
                ca[lab] = True
                keep = L[~pres[L, lab]]
            rec(cp, ca, keep, owner)

    rp = np.array([c == '1' for c in root])
    ra = np.array([c == '0' for c in root])
    L0 = np.arange(n)
    comp = ~(pres & ra).any(1) & ~(absn & rp).any(1)
    if not comp.all():
        raise ValueError('a hint cube is not inside the root')
    rec(rp, ra, L0, None)
    out = []
    vol = 0
    for yp, ya, owner in leaves:
        s = ''.join('1' if p else ('0' if a else '*') for p, a in zip(yp, ya))
        vol += 1 << s.count('*')
        if owner is not None:
            o = hs[owner]
            if not all(x == '*' or x == y for x, y in zip(o, s)):
                raise ValueError('owner does not contain leaf')
            ri = cubes[o]['rec']
        else:
            ri = None
        out.append((s, ri))
    if vol != 1 << 147:
        raise ValueError('leaves do not have the volume of the root')
    nrec = sum(1 for s, r in out if r is not None)
    print('class', k, 'hints', n, 'nodes', stats['nodes'], 'leaves', len(out), 'record leaves', nrec,
          'standard leaves', len(out) - nrec, 'volume ok', round(time.time() - t, 1), 's', flush=True)
    return out, recs


if __name__ == '__main__':
    k = int(sys.argv[1])
    out, recs = build(k)
    os.makedirs('plans', exist_ok=True)
    with gzip.open('plans/plan%d.json.gz' % k, 'wt') as f:
        json.dump({'class': k, 'leaves': out,
                   'records': [[s, rec] for s, rec, v, n in recs],
                   'ref_visits': [v for s, rec, v, n in recs]}, f)
