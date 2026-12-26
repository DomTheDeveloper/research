"""Fresh Gram-check algorithm using integer residuals. Run from applications with PYTHONPATH=. ."""
from pathlib import Path
from flint import arb_mat,fmpz_mat,ctx
import sys,tempfile,random,hashlib,json
from concurrent.futures import ProcessPoolExecutor
import forge_centre_audit as a
import forge_centre as fc
from forge_tight import engine,inflated
from forge22 import drain_batch
assert __debug__
def maxrow(A):return max(sum(abs(int(x)) for x in r) for r in A.tolist())
def check_less(p,h,L,H):
    # p < h sqrt(d) throughout [L,H]. Test at the minimum right side.
    assert L>0 and L<=H
    if h>0:return p<0 or p*p<h*h*L
    if h==0:return p<0
    return p<0 and p*p>h*h*H
def task(item):
    k,path,rec,v,n,sha,scalar=item
    kind,q,p,sq=rec
    assert kind=='proj'
    T=fc.gram(path,q,p,sq)
    # Reconstruct from the definition using factorials. Positive definiteness is
    # checked by the reference integer congruence test, also on the rebuilt K.
    K,s=a.quadratic(path,q,p,sq)
    A,inner,w,U,E,F=a.data()
    K=fmpz_mat(K)
    assert fc.definite(K)
    B=fmpz_mat([[22**22*int(i==j) for j in inner]+[A[i][j] for j in inner]+U[i] for i in range(210)])
    Q=1<<512
    ctx.prec=640
    J0=arb_mat(K).inv()
    J=fmpz_mat([[(J0[i,j]*Q).mid().floor().unique_fmpz() for j in range(210)] for i in range(210)])
    # Approximate inverse used as a proposal only. For R=Q*I-KJ,
    # Q*K^-1 = J (I-R/Q)^-1, so ||Q*K^-1-J||_inf <= ||J||_inf ||R||_inf/(Q-||R||_inf).
    R=fmpz_mat([[Q*int(i==j) for i in range(210)] for j in range(210)])-K*J
    r=maxrow(R); assert 0<=r<Q
    BT=B.transpose()
    e=(maxrow(BT)*maxrow(J)*r*maxrow(B)+Q-r-1)//(Q-r)
    N=[[int(x) for x in row] for row in (BT*J*B).tolist()]
    assert min(N[i][i] for i in range(309))>e
    for i in range(309):
        for j in range(i+1):
            assert T[i,j]==T[j,i]
            h=int(T[i,j])-(320 if i==j else 0)
            if i<306:
                m=1<<48
                L=(N[i][i]-e)*(N[j][j]-e)
                H=(N[i][i]+e)*(N[j][j]+e)
            elif j<306:
                m=s<<46
                L=s*Q*(N[j][j]-e)
                H=s*Q*(N[j][j]+e)
            else:
                assert abs((s*N[i][j]<<44)-h*Q)+(s*e<<44)<Q
                continue
            assert check_less((N[i][j]+e)*m,h+1,L,H)
            assert check_less((-N[i][j]+e)*m,1-h,L,H)
    vv,parts=drain_batch(scalar,inflated(T),[path],1,4000000)
    left=[z if '*' in z else z+'*'*57 for z in parts[0]]
    assert (v,n,sha)==(vv,len(left),fc.digest(left))
    print(k,hashlib.sha256(path.encode()).hexdigest()[:16],v,'visits',n,'children. Integer enclosure and scalar replay passed.',flush=True)
    return v
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        scalar=str(engine(Path(d),105,True))
        jobs=[]
        for k in (31,59,63):
            rows=[];folders=list(fc.slices(Path('forge_centre-work'),k))
            while folders:
                part=folders.pop(0)
                folders+=fc.rest(part,k)
                for line in fc.open_log(part,k):
                    row=json.loads(line)
                    if row[0]=='B':
                        assert row[1]==4000000
                        rows.extend((k,*r,scalar) for r in row[2] if r[1][0]=='proj')
            jobs.append(random.Random(419623+k).sample(rows,5))
        with ProcessPoolExecutor(3) as pool:total=sum(pool.map(task,[r for t in zip(*jobs) for r in t]))
        print('15 projection records,',total,'visits. Every entry of the 15 Gram enclosures was checked.')

