"""Evaluate the degree-23 witness as printed, using signed Bareiss elimination."""
from pathlib import Path
import re, hashlib
from math import prod
def require(ok):
    if not ok:raise ArithmeticError('degree-23 check failed')
text=Path('threshold22.tex').read_text().split(r'(r_1,\ldots,r_{21})=\big(')[1].split(r'\big)')[0]
r=list(map(int,re.findall('[0-9]+',text)))
require(len(r)==21 and all(0<=w<2**(22-i) for i,w in enumerate(r,1)))
points=[(i,j,23-i-j) for i,w in enumerate(r,1) for j in range(1,23-i) if w>>(j-1)&1]
n=len(points)
require(n==131 and len(set(points))==n and all(min(x)>0 and sum(x)==23 for x in points))
matrix=[[prod(a**b for a,b in zip(p,q)) for q in points] for p in points]
previous=sgn=1
for k in range(n-1):
    if not matrix[k][k]:
        i=next(i for i in range(k+1,n) if matrix[i][k])
        matrix[i],matrix[k]=matrix[k],matrix[i]
        sgn=-sgn
    pivot=matrix[k][k]
    for i in range(k+1,n):
        x=matrix[i][k]
        for j in range(k+1,n):
            matrix[i][j],rem=divmod(pivot*matrix[i][j]-x*matrix[k][j],previous)
            require(rem==0)
        matrix[i][k]=0
    previous=pivot
det=sgn*matrix[-1][-1]
require(-10**2669<det<=-10**2668 and det%1000000007==100396939)
print('Order 131. Exact signed determinant negative. Digits 2669. Residue 100396939.')
print('SHA256 of signed decimal without newline',hashlib.sha256(str(det).encode('ascii')).hexdigest())
