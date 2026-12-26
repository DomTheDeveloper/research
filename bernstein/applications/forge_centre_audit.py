"""Second opinion on sampled second-stage records of forge_centre.py.

For each sampled record the script rebuilds the form K from the definition in
CENTRE.md using Python integers only, proves K positive definite from the signs
of its 210 leading principal minors (fraction-free elimination), finds integers
Adj and delta > 0 with K Adj = delta I (verified exactly), forms B^T Adj B, and checks by exact integer comparisons
that every entry of the matrix handed to the kernel lies within one unit of the
normalized exact value before the 320 diagonal ticks. It then reruns the cube
with the scalar uncached build of the kernel and compares visits and residual
cubes with the record. Nothing here uses positive(), form() or interval
arithmetic. A sample supports the record. Only the full replay checks every step.
"""
import os
for _v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[_v]='1'
import random
from math import factorial
import forge_centre
from forge_centre import *
from flint import fmpz,nmod_mat

_D=None
def data():
    global _D
    if _D is None:
        f=factorial
        A=[[f(22)//(f(i)*f(j)*f(k))*x**i*y**j*z**k for i,j,k in P] for x,y,z in P]
        need(A==exact_matrix() and len(P)==210 and len(set(P))==210)
        need(all(sum(t)==22 and min(t)>=1 for t in P))
        inner=ORDER[:153]
        need(sorted(ORDER)==list(range(210)) and all(min(P[j])>=2 for j in inner)
             and all(min(P[j])==1 for j in ORDER[153:]))
        w,U,_=json.load(open(base/'forge22.json'))
        E,F=json.load(open(SCALES))
        need(all(type(v)==int and v>0 for v in w+E+F) and len(U)==210 and all(len(u)==3 for u in U))
        _D=A,inner,w,U,E,F
    return _D

def quadratic(pattern,q,p,sq):
    """K of CENTRE.md from the stored small integers. Every sign condition is checked here."""
    A,inner,w,U,E,F=data()
    need(len(pattern)==153 and set(pattern)<=set('01*') and len(q)==210)
    need(all(type(v)==int for v in q+p) and type(sq)==int and sq>0)
    need(all(q[j]>=0 for j in range(210) if min(P[j])==1))
    d=[q[j]*w[j]*10**21 for j in range(210)]
    K=[[A[a][b]*d[b]+d[a]*A[b][a] for b in range(210)] for a in range(210)]
    fixed=[(inner[t],ch) for t,ch in enumerate(pattern) if ch!='*']
    need(len(p)==len(fixed) and min(p,default=0)>=0)
    for (j,ch),v in zip(fixed,p):
        if not v:continue
        if ch=='0':K[j][j]+=v*E[j]
        else:
            col=[A[a][j] for a in range(210)]
            r=v*F[j]
            for a in range(210):
                ra=r*col[a]
                row=K[a]
                for b in range(210):row[b]+=ra*col[b]
    s=sq*22**22
    for a in range(210):
        for b in range(210):K[a][b]+=s*sum(U[a][k]*U[b][k] for k in range(3))
    need(all(K[a][b]==K[b][a] for a in range(210) for b in range(a)))
    return K,s

def below(a,b,c):
    """a/sqrt(b) < c for integers with b > 0."""
    if c>0:return a<=0 or a*a<c*c*b
    return a<0 and a*a>c*c*b

def within_one(a,b,h):
    return below(a,b,h+1) and below(-a,b,1-h)

def leading_minors(K):
    """Fraction-free elimination on the upper triangle of a symmetric integer matrix.
    The pivot at step n is the leading principal minor of order n."""
    n=len(K)
    M=[[fmpz(x) for x in row] for row in K]
    prev=fmpz(1)
    out=[]
    for k in range(n):
        piv=M[k][k]
        out.append(int(piv))
        if piv<=0:return out
        Mk=M[k]
        for i in range(k+1,n):
            Mi=M[i]
            c=Mk[i]
            for j in range(i,n):
                t=Mi[j]*piv-c*Mk[j]
                u=t//prev
                Mi[j]=u
        prev=piv
    return out

def scaled_inverse(K):
    """Integers (Adj, delta) with K*Adj = delta*I, found modulo word primes and then checked exactly."""
    n=len(K)
    KZ=fmpz_mat(K)
    F=np.array([[float(x) for x in row] for row in K])
    bits=np.linalg.slogdet(F)[1]/np.log(2)+np.log2(np.max(np.abs(np.linalg.inv(F))))+200
    primes=[]
    p=fmpz(1<<62)
    while 61.99*len(primes)<bits:
        p-=1
        if p.is_prime():primes.append(int(p))
    upper=[i*n+j for i in range(n) for j in range(i,n)]
    size=len(upper)
    def merge(x,y):
        (X1,M1,d1),(X2,M2,d2)=x,y
        u=fmpz(pow(M1,-1,M2))
        m2=fmpz(M2)
        D=fmpz_mat(1,size,[(v*u)%m2 for v in (X2-X1).entries()])
        return X1+D*M1,M1*M2,d1+M1*int((fmpz(d2-d1)*u)%m2)
    stack=[]
    for p in primes:
        Kp=nmod_mat(KZ,p)
        d=int(Kp.det())
        need(d)
        e=Kp.inv().entries()
        item=(fmpz_mat(1,size,[int(e[t])*d%p for t in upper]),p,d)
        level=0
        while stack and stack[-1][0]==level:
            item=merge(stack.pop()[1],item)
            level+=1
        stack.append((level,item))
    item=stack.pop()[1]
    while stack:item=merge(stack.pop()[1],item)
    vec,M,delta=item
    half=fmpz(M//2)
    big=fmpz(M)
    vec=[(v+half)%big-half for v in vec.entries()]
    delta=(delta+M//2)%M-M//2
    full=[None]*(n*n)
    for t,v in zip(upper,vec):
        i,j=divmod(t,n)
        full[i*n+j]=full[j*n+i]=v
    Adj=fmpz_mat(n,n,full)
    eye=fmpz_mat(n,n,[delta*int(i==j) for i in range(n) for j in range(n)])
    need(delta>0 and KZ*Adj==eye)
    return Adj,delta

def exact_gram_check(pattern,q,p,sq,T):
    A,inner,w,U,E,F=data()
    K,s=quadratic(pattern,q,p,sq)
    minors=leading_minors(K)
    need(len(minors)==210 and min(minors)>0)
    Adj,den=scaled_inverse(K)
    B=fmpz_mat([[int(a==j)*22**22 for j in inner]+[A[a][j] for j in inner]+[U[a][k] for k in range(3)]
                for a in range(210)])
    N=(B.transpose()*Adj*B).tolist()
    den=fmpz(den)
    s=fmpz(s)
    m=306
    T=[[int(v) for v in row] for row in T.tolist()]
    need(len(T)==m+3 and all(len(row)==m+3 for row in T))
    for i in range(m+3):
        need(N[i][i]>0)
        for j in range(i+1):
            need(T[i][j]==T[j][i] and N[i][j]==N[j][i])
            h=T[i][j]-(320 if i==j else 0)
            if i<m:need(within_one(N[i][j]<<48,N[i][i]*N[j][j],h))
            elif j<m:need(within_one((N[i][j]<<46)*s,s*den*N[j][j],h))
            else:need(abs((N[i][j]<<44)*s-h*den)<den)
        need(0<T[i][i]<int((1.01 if i<m else .32)*2**48))
    return True

def audit(job):
    scalar,s,record,budget,v,n,sha=job
    kind,q,p,sq=record
    if kind=='base':
        T=build(base)
    elif kind=='lmi':
        K,_=quadratic(s,q,p,1)
        A,inner,w,U,E,F=data()
        H=[[K[a][b]-22**22*sum(U[a][k]*U[b][k] for k in range(3)) for b in range(210)] for a in range(210)]
        minors=leading_minors(H)
        need(len(minors)==210 and min(minors)>0)
        need(v==0 and n==0)
        return kind
    else:
        need(kind=='proj')
        T=gram(s,q,p,sq)
        exact_gram_check(s,q,p,sq,T)
    vv,parts=drain_batch(scalar,inflated(T),[s],1,budget)
    kids=[t if '*' in t else t+'*'*57 for t in parts[0]]
    need([vv,len(kids),digest(kids)]==[v,n,sha])
    return kind

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('--mask',type=int,choices=LIVE)
    parser.add_argument('--count',type=int,default=12,help='records sampled per class')
    parser.add_argument('--seed',type=int,default=22)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--limit',type=int,default=10**12,help='skip sampled records with more visits than this')
    parser.add_argument('--least',type=int,default=0,help='skip sampled records with fewer visits than this')
    args=parser.parse_args()
    data()
    with TemporaryDirectory() as d:
        scalar=engine(Path(d),105,True)
        for k in ([args.mask] if args.mask else LIVE):
            rows=[]
            folders=list(slices(args.folder,k))
            while folders:
                part=folders.pop(0)
                folders+=forge_centre.rest(part,k)
                for line in open_log(part,k):
                    row=json.loads(line)
                    if row[0]=='B':rows+=[(str(scalar),s,record,row[1],v,n,sha) for s,record,v,n,sha in row[2]]
            pool=[r for r in rows if args.least<=r[4]<=args.limit]
            lmi=[r for r in pool if r[2][0]=='lmi']
            rest=[r for r in pool if r[2][0]!='lmi']
            pick=lmi[:3]+random.Random(args.seed+k).sample(rest,min(args.count,len(rest)))
            with Pool(args.workers,forge_centre._pin) as workers:kinds=Counter(workers.map(audit,pick,chunksize=1))
            print('Class',k,'second-stage records',len(rows),'audited',len(pick),dict(kinds),
                  'recorded visits',sum(r[4] for r in pick),flush=True)
            print('  exact Gram entries and scalar kernel agree with every audited record')

if __name__=='__main__':main()
