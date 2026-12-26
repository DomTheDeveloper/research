"""One and two deletions from the 131-point degree-23 example."""
from degree23 import grid
from degrees import check
from flint import fmpz_mat

MASKS=[1040704,520436,259840,115320,57340,61050,14330,722,3933,764,
       1396,112,182,127,23,23,15,7,1,0,0]


def points():
    check(len(MASKS)==21 and all(0<=r<2**(22-i) for i,r in enumerate(MASKS,1)))
    P=[p for p in grid() if MASKS[p[0]-1]>>(p[1]-1)&1]
    check(len(P)==131)
    return P


if __name__=='__main__':
    P=points()
    A=fmpz_mat([[x**i*y**j*z**k for i,j,k in P] for x,y,z in P])
    a=int(A.det())
    check(10**2668<=-a<10**2669 and a%1000000007==100396939)
    print('order 131 negative, 2669 digits, residue',a%1000000007,flush=True)
    V=A.inv()
    check(all(V[i,i]<0 for i in range(131)))
    check(all(V[i,i]*V[j,j]<V[i,j]*V[j,i] for i in range(131) for j in range(i)))
    print('All 131 single deletions and 8515 double deletions are positive.')
