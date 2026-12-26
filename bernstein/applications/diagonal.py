"""Exact diagonal weights and two-column obstruction certificates."""
from flint import fmpz_mat as Mat
from pathlib import Path
from math import comb, lcm
import gzip, json

def need(c):
    if not c:
        raise ValueError("bad diagonal certificate")

def main():
    data=json.loads(gzip.decompress(Path(__file__).with_name('diagonal.json.gz').read_bytes()))
    need(len(data)==20)
    for d in range(2,21):
        J=range(1,d)
        h=lcm(*(j*(d-j) for j in J))
        T=Mat([[comb(d,j)*i**j*(d-i)**(d-j)*(h//(j*(d-j))) for j in J] for i in J])
        H=T+T.transpose()
        for k in J:
            need(Mat([[H[i,j] for j in range(k)] for i in range(k)]).det()>0)
    print('Open edge multipliers verified through degree 20')
    for d,D in enumerate(data,3):
        P=[(i,j,d-i-j) for i in range(1,d-1) for j in range(1,d-i)]
        n=len(P)
        A=Mat([[x**i*y**j*z**k*comb(d,i)*comb(d-i,j)
                for i,j,k in P] for x,y,z in P])
        need(len(D)==n)
        if d<=20:
            need(all(type(w)==int and w>0 for w in D))
            H=Mat([[A[i,j]*D[j]+A[j,i]*D[i] for j in range(n)] for i in range(n)])
            R,L,B,U=H.fflu()
            need(R==Mat([[int(i==j) for j in range(n)] for i in range(n)]))
            need(L.transpose()==U and all(B[i,i]>0 and L[i,i]!=0 for i in range(n)))
            print('degree',d,'positive pivots',n)
        else:
            need(all(len(r)==2 and all(type(w)==int for w in r) for r in D))
            V=Mat(D)
            B=A.transpose()*V
            need(all(sum(B[i,j]*V[i,j] for j in range(2))<0 for i in range(n)))
            print('degree',d,'strictly negative row products',n)
if __name__=='__main__':
    main()
