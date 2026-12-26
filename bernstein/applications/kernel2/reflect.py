"""Reflection argument for words 15 and 57 (threshold22.tex, Section 5.5), own implementation.

sigma exchanges the first two barycentric coordinates. It permutes C', preserves every principal
minor and fixes words 15 and 57. Given a list L = (Q_1..Q_n) of cubes such that every failing
selection with the word lies in some Q_i, a failing T lies in Q_i and sigma T lies in Q_j, so T
lies in Q_i ∩ sigma(Q_j); if i > j then sigma T lies in Q_j ∩ sigma(Q_i). Hence it suffices to
exhaust the nonempty intersections Q_i ∩ sigma(Q_j) with i <= j.
usage: python3 -B reflect.py STATE_DIR OUT_CUBES   (STATE_DIR = a stopped driver2 run)
"""
import sys, json, gzip
import numpy as np
import data2


def sigma_perm():
    P, C = data2.P, data2.C
    pos = {lab: i for i, lab in enumerate(C)}
    return [pos[data2.IDX[(P[C[i]][1], P[C[i]][0], P[C[i]][2])]] for i in range(153)]


def reflect(cube, perm):
    out = ['*'] * 153
    for i, ch in enumerate(cube):
        out[perm[i]] = ch
    return ''.join(out)


def main():
    perm = sigma_perm()
    assert sorted(perm) == list(range(153)) and all(perm[perm[i]] == i for i in range(153))
    st = json.load(gzip.open(sys.argv[1] + '/checkpoint.json.gz', 'rt'))
    L = st['queue']
    word = L[0][:6]
    for q in L:
        assert q[:6] == word
    assert reflect(word + '*' * 147, perm)[:6] == word, 'sigma must fix the word'
    n = len(L)
    arr = np.frombuffer(''.join(L).encode(), dtype=np.uint8).reshape(n, 153)
    sarr = np.frombuffer(''.join(reflect(q, perm) for q in L).encode(), dtype=np.uint8).reshape(n, 153)
    P1, A1 = arr == ord('1'), arr == ord('0')
    P2, A2 = sarr == ord('1'), sarr == ord('0')
    out = []
    for i in range(n):
        js = np.arange(i, n)
        ok = ~((P1[i] & A2[js]).any(1) | (A1[i] & P2[js]).any(1))
        for j in js[ok]:
            a, b = L[i], reflect(L[j], perm)
            out.append(''.join(x if x != '*' else y for x, y in zip(a, b)))
    with open(sys.argv[2], 'w') as f:
        for c in out:
            f.write(c + '\n')
    print('list', n, 'pairs i<=j compatible', len(out))


if __name__ == '__main__':
    main()
