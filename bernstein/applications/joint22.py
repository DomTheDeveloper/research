"""Count degree-22 core choices with the simultaneous three-column bound.

Default regenerates the full certificate. --summary audits the saved combinatorics.
--frontier MASK JOB prints remaining candidate cubes for one representative.
"""
from pathlib import Path
from fractions import Fraction
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
import sys, subprocess, gzip, argparse
import json
from math import comb
from flint import fmpz_mat,arb_mat,arb,ctx
import numpy as np
from itertools import permutations
P=[(i,j,22-i-j) for i in range(1,21) for j in range(1,22-i)]
base=Path(__file__).resolve().parent

def need(ok):
 if not ok:raise ArithmeticError('invalid joint count certificate')

def positive(H):
 # Only the final integer congruence determines the result.
 L=np.linalg.inv(np.linalg.cholesky(np.array(H.tolist(),float)))
 Z=fmpz_mat([[round(x) for x in row] for row in L*(2**48/np.max(abs(L)))])
 need(all(2*u[i]>sum(map(abs,u)) for i,u in enumerate((Z*H*Z.transpose()).tolist())))

def labels():
 C=[i for i,p in enumerate(P) if min(p)>=3]
 G=[(5,5,12),(6,6,10),(4,9,9),(7,7,8),(4,4,14)]
 lead=[P.index(t)for p in G for t in sorted(set(permutations(p)))]
 return lead+[j for j in C if j not in lead]

def inputs(base):
 w,u=json.load(open(base/'rotate22.json'))
 C=labels()
 need(len(C)==len(set(C))==105 and len(w)==len(u)==len(P)==210)
 need(all(type(z)==int for z in w+u) and min(w)>0)
 for i,p in enumerate(P):
  need(u[i]==u[P.index((p[1],p[0],p[2]))])
  need(w[i]==w[P.index(tuple(sorted(p)))])
 a=22**22
 A=fmpz_mat([[x**i*y**j*z**k*comb(22,i)*comb(22-i,j) for i,j,k in P] for x,y,z in P])
 T=fmpz_mat([[A[i,j]*w[j] for j in range(210)] for i in range(210)])
 H=T+T.transpose()
 U=fmpz_mat([[u[P.index(p[s:]+p[:s])] for s in range(3)] for p in P])
 K=H*10**36+U*U.transpose()*(a*max(w))
 positive(fmpz_mat([[H[i,j] for j in C]for i in C]))
 positive(K)
 ctx.prec=160
 B=arb_mat(fmpz_mat([[int(i==j)*a for j in C]+[A[i,j] for j in C]+[int(U[i,k]) for k in range(3)] for i in range(210)]))
 Q=B.transpose()*arb_mat(K).inv()*B
 m=2*len(C)
 D=[Q[i,i].rsqrt() for i in range(m)]+[arb(a*max(w)).sqrt()/4]*3
 T=[]
 for i in range(m+3):
  r=[]
  for j in range(m+3):
   v=Q[i,j]*D[i]*D[j]*2**48
   h=round(float(v))
   need(abs(v-h)<1)
   r.append(h+(256 if i==j else 0))
  T.append(r)
 need(all(T[i][j]==T[j][i] for i in range(213)for j in range(i)))
 need(all(0<row[i]<int((1.01 if i<210 else .32)*2**48) for i,row in enumerate(T)))
 return '\n'.join(' '.join(map(str,row))for row in T)

def reps():
 # Same coordinate permutation on the two initial triples.
 order=labels()[:6]
 moves=[[order.index(P.index(tuple(P[i][j]for j in p)))for i in order]
        for p in permutations(range(3))]
 need(all(g[3:]==[j+3 for j in g[:3]] for g in moves))
 result=Counter(min(sum(((mask>>i)&1)<<g[i] for i in range(6))for g in moves)
                for mask in range(64))
 need(len(result)==20 and sum(result.values())==64)
 return result

def jobs():
 for k in sorted(reps(),reverse=True):
  m=9 if k==63 else 7 if k in (59,31) else 6 if k in (27,29,57) else 4 if k in (15,25,11,56,28,14) else 2
  for i in range((1<<m)-1,-1,-1):yield k,m,i

def merge(results):
 weights=reps()
 count=Counter()
 nodes=raw=0
 for (k,m,j),text in zip(jobs(),results,strict=True):
  it=iter(text.splitlines())
  v=int(next(it))
  need(v>=0)
  nodes+=v
  h=0
  for row in it:
   a,b,x=map(int,row.split())
   need(51<=a<=105 and 0<=b<=a and x>0)
   raw+=x
   count[a,b]+=weights[k]*x
   h+=x<<(105-a)
  need(h<=1<<(105-6-m))
 return [nodes,raw,[[d,b,x]for (d,b),x in sorted(count.items())]]

def nonnegative_comb(n,k):
 return comb(n,k) if 0<=k<=n else 0

def report(pair):
 (nodes,raw,hist),(visited,done,sub)=pair
 print('Before diagonal certificates',raw,'representatives,',sum(x for d,b,x in hist),'after symmetry')
 print('Before diagonal certificates, untrimmed core choices',sum(x<<(105-d)for d,b,x in hist))
 print('Representative subcubes closed by diagonal certificates',done)
 print('Subcubes closed after symmetry',sum(x for d,b,x in sub))
 print('Core choices removed before size restrictions',sum(x<<(105-d)for d,b,x in sub))
 counts=Counter({(d,b):x for d,b,x in hist})
 for d,b,x in sub:
  counts[d,b]-=x
  need(counts[d,b]>=0)
 return summary([nodes,raw-done,[[d,b,x]for (d,b),x in sorted(counts.items())if x]])

def summary(data):
 nodes,raw,hist=data
 E=[0]*106
 cubes=mass=0
 for d,b,x in hist:
  need(51<=d<=105 and 0<=b<=d and x>0)
  cubes+=x
  mass+=x<<(105-d)
  for j in range(106-d):
   E[b+j]+=x*comb(105-d,j)
 need(sum(E)==mass and all(0<=e<=comb(105,i) for i,e in enumerate(E)))
 print('Internal visits including repeated prefixes',nodes)
 print("Representative unresolved subcubes",raw)
 print('Disjoint unresolved subcubes after restoring permutations',cubes)
 print('Core choices in those cubes',mass)
 print('Smallest number of fixed present flags',min(b for d,b,x in hist))
 print('Largest number of free core flags',max(105-d for d,b,x in hist))
 # Drop impossible sizes by the independent rank and omission theorems.
 for i in range(106):
  if not 23<=i<=101:E[i]=0
 N=sum(E)
 print('Core choices still counted after size restrictions',N)
 print('Upper fraction',Fraction(N,2**105))
 print('Per billion',float(Fraction(N*10**9,2**105)))
 print('Target maximum unresolved core choices',2**105//10**17)
 print('Factor above requested upper limit',float(Fraction(N*10**17,2**105)))
 print('Simultaneous free bits',next(i for i in range(106) if N*2**i>=2**105)-1)
 for i in (2,3,4):
  print('Upper fraction after changes up to',i,Fraction(N*sum(comb(105,j) for j in range(i+1)),2**105))
 B=[sum(E[s]*nonnegative_comb(105,j-s) for s in range(106))
    if 40<=j<=200 else 0 for j in range(211)]
 for r in [30,25,20,17,15,12,10,9,8,7,6,5,4,3,2,1]:
  for n,a in [(105,E),(210,B)]:
   k=next((i for i,x in enumerate(a)if x*10**r>=comb(n,i)),n+1)
   print('power',r,'population',n,'through',k-1,
         'next numerator',a[k] if k<=n else 0,'next denominator',nonnegative_comb(n,k))
 print('Maximum at fixed size',max((float(Fraction(x,comb(210,i))),i)for i,x in enumerate(B)))
 for r in (2,3,4):
  q=Fraction(sum(x*(r-1)**(105-i)for i,x in enumerate(E)),r**105)
  print('Retention 1/'+str(r),float(q))
  if r==4:need(q*10**17<1)
 need(all(5*b>=3*d for d,b,x in hist))
 need(N*10**12<201727*2**105)
 print('Guaranteed coverage in percent, rounded down to 12 decimals',str(100*10**12-(N*10**14+2**105-1)//2**105)[:-12]+'.'+str(100*10**12-(N*10**14+2**105-1)//2**105)[-12:])
 return N

def main():
 a=argparse.ArgumentParser(description=__doc__)
 g=a.add_mutually_exclusive_group()
 g.add_argument('--summary',action='store_true')
 g.add_argument('--frontier',nargs=2,type=int,metavar=('MASK','JOB'))
 a.add_argument('--jobs',type=int,default=8)
 a.add_argument('--limit',type=int,default=10)
 args=a.parse_args()
 data=json.loads(gzip.decompress((base/'joint22.json.gz').read_bytes()))
 if args.summary:
  report(data)
  return
 with TemporaryDirectory() as d:
  mat=inputs(base)
  exe=Path(d)/'joint'
  flags=['g++','-std=c++20','-march=native','-O3','-ffp-contract=off']
  if args.frontier:
   flags+=['-DEXPORT']
  subprocess.run(flags+[str(base/'joint22.cpp'),'-o',str(exe)],check=True)
  if args.frontier:
   k,j=args.frontier
   l=[t for t in jobs()if t[0]==k and t[2]==j]
   need(len(l)==1 and 1<=args.limit<=100000)
   print('Core labels in flag order',*[P[i]for i in labels()],flush=True)
   print('1 retained, 0 absent, * free. All 105 other interior labels are free.',flush=True)
   omit=[]
   for t,s,w in json.loads(gzip.decompress((base/'frontier22.json.gz').read_bytes())):
    if tuple(t)==l[0]:
     from frontier22 import certify
     certify(s,w)
     omit=[s]
   subprocess.run([str(exe),'51',*map(str,l[0]),str(args.limit),*omit],text=True,input=mat,check=True)
   return
  def run(t):
   return subprocess.check_output([str(exe),'51',*map(str,t)],input=mat,text=True)
  with ThreadPoolExecutor(max_workers=args.jobs) as pool:
   full=merge(pool.map(run,jobs()))
   from frontier22 import certify
   todo={}
   for t,s,w in json.loads(gzip.decompress((base/'frontier22.json.gz').read_bytes())):
    need(tuple(t) in set(jobs()) and tuple(t) not in todo)
    certify(s,w)
    todo[tuple(t)]=s
   def covered(t):
    if t not in todo:return '0'
    return subprocess.check_output([str(exe),'51',*map(str,t),todo[t]],input=mat,text=True)
   actual=[full,merge(pool.map(covered,jobs()))]
  if actual!=data:
   print('Search order differed from reference. Reporting regenerated counts.')
  report(actual)

if __name__=='__main__':main()
