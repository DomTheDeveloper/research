"""Supplementary direct check of all finite witnesses. Requires python-flint."""
from itertools import permutations
import json
from pathlib import Path

from flint import fmpz_mat, nmod_mat

HEX = """\
dee9f7d1b203
fb31f8fb7cd40
f9dfcd8bd7601b
1bff7cf886c04402
1f666fb85f6e8c403
1f346df5d69f800000
35fc476839ee2532000
9ecef8e56d80da6e4b90
1f79c3ffdfe3ff97f6c9ef
6e6dd634005440120188010
6aea4ac610c1889018204010
d7cc5e422b351804ac0021601
e456d9f24ff9ff07fec006006c0
1eeaf76ab12c4f8540984104c01b1
d0e68388a30202504540f41c6e8205
2d596a25738208033080008080001000
""".split()
RESIDUES = [874549, 670492, 8517, 48958, 692889, 509667, 664674, 647766, 369243, 943597, 797353, 980462, 47851, 816149, 423077, 840810]
MOD = 1000003


def check(test):
    if not test:
        raise ArithmeticError("orbit check failed")


def alternating(p, q):
    x,y,z = p
    a,b,c = q
    return (x**a*(y**b*z**c-y**c*z**b) + x**b*(y**c*z**a-y**a*z**c)
            + x**c*(y**a*z**b-y**b*z**a))


def run():
    data = json.loads(Path(__file__).with_name("orbits.json").read_text())
    check(len(HEX) == len(RESIDUES) == 16)
    for d, word in enumerate(HEX, 24):
        all_reps = [(i,j,d-i-j) for i in range(1,d) for j in range(i,d) if j<=d-i-j]
        mask = int(word, 16)
        check(mask.bit_length() <= len(all_reps))
        P = [p for i,p in enumerate(all_reps) if (mask >> i) & 1]
        check([[a,b] for a,b,c in P] == data[str(d)])
        O = [sorted(set(permutations(p))) for p in P]
        U = [q for orbit in O for q in orbit]
        T = fmpz_mat([[sum(x**a*y**b*z**c for a,b,c in orbit) for orbit in O]
                      for x,y,z in P])
        J = [p for p in P if len(set(p)) == 3]
        E = fmpz_mat([[alternating(p,q) for q in J] for p in J])
        W = nmod_mat([[pow(x,i,MOD)*pow(y,j,MOD)*pow(z,k,MOD) % MOD
                       for i,j,k in U] for x,y,z in U], MOD)
        residue = int(W.det())
        check(T.det() < 0 and E.det() > 0 and residue == RESIDUES[d-24] != 0)
        print(d, len(U), "negative invariant, positive alternating, residue", residue)


if __name__ == "__main__":
    run()
