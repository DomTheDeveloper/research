"""Threshold control for the projection search of forge_centre.py.

For a recorded cube with its recorded multiplier K, choose a complete K2 word inside the cube and
an integer vector x with x_j = 0 at its absent labels and x^T A_j = 0 at its present labels.
Then K x is orthogonal, in the inner product of K^-1, to every constraint of that word.
Replace the first target by gamma K x with gamma^2 x^T K x = ratio/16. The exact projected
target block along the path to the word then has first diagonal entry ratio/16. For ratio
slightly above one a sound enclosure and kernel must never discharge the word. For ratio 0.99
nothing is required. The outcome is printed to show how close the leaf test is to the threshold.

This is a control on the numerical pipeline. It is not part of the proof.

    python3 forge_centre_control.py 31 3 1"""
import sys,json,random
import forge_centre as fc
from forge_centre import *
from tempfile import TemporaryDirectory
from fractions import Fraction
from math import gcd
def contains(cube,word):return all(a=='*' or a==b for a,b in zip(cube,word))
def planted_gram(pattern,q,p,sq,x,ratio):
    AZ,w,UZ,U,_,_=fc.exact_data()
    s=sq*22**22
    K=form(pattern,q,p)+UZ*UZ.transpose()*s
    positive(K)
    xv=fmpz_mat(210,1,[int(v) for v in x])
    tau=K*xv
    norm=(xv.transpose()*tau)[0,0]
    need(norm>0)
    old=ctx.prec
    ctx.prec=260
    try:
        m=306
        B=arb_mat(fmpz_mat([[int(i==j)*22**22 for j in C]+[AZ[i,j] for j in C]+
                            [int(tau[i,0])]+[int(U[i][k]) for k in (1,2)] for i in range(210)]))
        Q=B.transpose()*arb_mat(K).inv()*B
        gamma=(arb(ratio.numerator)/arb(ratio.denominator)/16/arb(norm)).sqrt()
        Dg=[Q[i,i].rsqrt() for i in range(m)]+[gamma]+[arb(s).sqrt()/4]*2
        T=[]
        for i in range(m+3):
            row=[]
            for j in range(m+3):
                v=Q[i,j]*Dg[i]*Dg[j]*2**48
                h=round(float(v.mid()))
                need(abs(v-h)<1)
                row.append(h+(320 if i==j else 0))
            T.append(row)
    finally:ctx.prec=old
    need(all(T[i][j]==T[j][i] for i in range(m+3) for j in range(i)))
    need(all(0<row[i]<int((1.01 if i<m else .32)*2**48) for i,row in enumerate(T)))
    return np.array(T,dtype=np.int64)
def main(k,count,seed):
    work=base/'forge_centre-work'
    A=exact_matrix()
    AZ=fc.exact_data()[0]
    rows=[]
    for part in slices(work,k):
        for line in open_log(part,k):
            row=json.loads(line)
            if row[0]=='B':rows+=[(s,rec,v) for s,rec,v,n,_ in row[2] if rec[0]=='proj' and n==0 and v<400000]
    rng=random.Random(seed)
    with TemporaryDirectory() as d:
        exe=str(engine(Path(d),105))
        for s,rec,v in rng.sample(rows,count):
            _,q,p,sq=rec
            word=''.join(ch if ch!='*' else rng.choice('01') for ch in s)
            present=[ORDER[i] for i,ch in enumerate(word) if ch=='1']
            free=present+[j for j in range(210) if min(P[j])==1]
            # x supported on free labels with x^T A_j = 0 for present j
            M=fmpz_mat([[A[i][j] for i in free] for j in present])
            N,rank=M.nullspace()
            need(rank==len(free)-len(present))
            col=rng.randrange(rank)
            y=[N[i,col] for i in range(len(free))]
            g=0
            for v_ in y:g=gcd(g,int(v_))
            x=[0]*210
            for j,v_ in zip(free,y):x[j]=int(v_)//g
            need(all(sum(x[i]*A[i][j] for i in range(210))==0 for j in present) and any(x))
            out={}
            for name,ratio in (('above',Fraction(1000001,1000000)),('below',Fraction(99,100))):
                G=planted_gram(s,q,p,sq,x,ratio)
                v1,parts1=drain_batch(exe,inflated(G),[s],1,4000000)
                hit=[c for c in parts1[0] if contains(c,word)]
                v2,parts2=drain_batch(exe,inflated(G),[word],1,1000)
                out[name]=(v1,len(parts1[0]),len(hit),parts2[0]==[word])
            print('class',k,'cube fixed',153-s.count('*'),'recorded visits',v,'| ratio 1.000001: visits',out['above'][0],
                  'survivors',out['above'][1],'containing the planted word',out['above'][2],'leaf survives',out['above'][3],
                  '| ratio 0.99: survivors',out['below'][1],'leaf survives',out['below'][3],flush=True)
            if out['above'][2]!=1 or not out['above'][3]:
                raise SystemExit('FAILURE OF THE CONTROL: a vector above the threshold was discharged')
    print('Class',k,'threshold control passed for',count,'cubes')
if __name__=='__main__':
    need(len(sys.argv)==4)
    main(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
