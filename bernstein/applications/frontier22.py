"""Validate residual cubes on the original degree-22 grid, using rigorous Schur enclosures."""
from pathlib import Path
import numpy as np
from flint import arb_mat,fmpz_mat,ctx
from math import comb
from joint22 import P,labels,need,base
C=labels()
n=210
a=22**22
A=[[x**i*y**j*z**k*comb(22,i)*comb(22-i,j) for i,j,k in P]for x,y,z in P]
def subset(R,S):
 return arb_mat(fmpz_mat([[A[i][j] for j in S]for i in R]))
def decode(s):
 need(len(s)==105 and set(s)<=set('10*'))
 flag=dict(zip(C,s))
 return [i for i in range(n) if flag.get(i)=='1'],[i for i in range(n)if flag.get(i,'*')=='*']
def certify(s,w):
 ctx.prec=160
 I,F=decode(s)
 need(len(w)==len(F) and min(w)>0 and all(type(x)==int for x in w))
 H=subset(F,F)
 if I:H=H-subset(F,I)*subset(I,I).solve(subset(I,F))
 H=H*2**60/(a*max(w))
 m=len(w)
 Q=[[0]*m for i in range(m)]
 for i in range(m):
  for j in range(i+1):
   y=H[i,j]*w[j]+H[j,i]*w[i]
   t=int(y.mid().floor().unique_fmpz())
   need(abs(y-t)<2)
   Q[i][j]=Q[j][i]=t-(2*m if i==j else 0)
 Y=np.linalg.inv(np.linalg.cholesky(np.array(Q,float)))
 Z=fmpz_mat([[round(v)for v in row] for row in Y*(2**48/np.max(abs(Y)))])
 need(all(2*r[i]>sum(abs(t)for t in r)for i,r in enumerate((Z*fmpz_mat(Q)*Z.transpose()).tolist())))

def build(s,initial):
 # Numerical proposal for a new cube. A failed proposal is inconclusive.
 I,F=decode(s)
 T=np.array(A,float)/a
 H=T[F][:,F].copy()
 if I:H-=T[F][:,I]@np.linalg.solve(T[I][:,I],T[I][:,F])
 d=initial[F]
 B=H*d
 try:
  np.linalg.cholesky(B+B.T)
  return np.rint(d*1.e15).astype('int64').tolist()
 except np.linalg.LinAlgError:
  pass
 from scipy.optimize import minimize
 u,z,v=np.linalg.svd(B)
 g=np.linalg.inv(np.linalg.cholesky(((u*z)@u.T+(v.T*z)@v)*.5))
 X=g@B
 def cost(w):
  t=(X*w)@g.T
  e,V=np.linalg.eigh((t+t.T)*.5)
  q=np.minimum(e-1.e-5,0)
  return .5*(q@q),np.sum((V.T@X)*(V.T@g)*q[:,None],axis=0)
 r=minimize(cost,np.ones(len(F)),jac=True,method='L-BFGS-B',
            bounds=[(.05,10.)]*len(F),options={'maxiter':350,'ftol':1e-20,'gtol':1e-13})
 return np.rint(d*r.x*1.e15).astype('int64').tolist()

def main():
 import json,gzip,argparse,subprocess,tempfile
 from joint22 import inputs,jobs,reps
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--replay',action='store_true',help='compare each recorded cube with a fresh tree traversal')
 p.add_argument('--try-cube',help='attempt and verify a supplied 105-character flag string')
 args=p.parse_args()
 if args.try_cube is not None:
  # Positive determinant of the fixed present part follows from H[C] > 0.
  inputs(base)
  d=np.array(json.loads((base/'rotate22.json').read_text())[0],float)
  w=build(args.try_cube,d/d.max())
  try:certify(args.try_cube,w)
  except (ArithmeticError,np.linalg.LinAlgError,ValueError):
   raise SystemExit('No certificate from this proposal. The cube remains undecided.')
  print('Verified',json.dumps([args.try_cube,w]))
  return
 records=json.loads(gzip.decompress((base/'frontier22.json.gz').read_bytes()))
 with tempfile.TemporaryDirectory() as d:
  mat=inputs(base)
  if args.replay:
   exe=Path(d)/'export'
   subprocess.run(['g++','-std=c++20','-march=native','-O3','-ffp-contract=off','-DEXPORT',
                   str(base/'joint22.cpp'),'-o',str(exe)],check=True)
  names=set(jobs())
  unique=set()
  for t,s,w in records:
   need(tuple(t) in names and s not in unique)
   names.remove(tuple(t))
   unique.add(s)
  from concurrent.futures import ThreadPoolExecutor
  def verify(record):
   t,s,w=record
   if args.replay:
    r=subprocess.check_output([str(exe),'51',*map(str,t),'1'],input=mat,text=True).splitlines()
    need(len(r)==1 and all(a=='*' or a==b for a,b in zip(s,r[0],strict=True)))
   certify(s,w)
  with ThreadPoolExecutor(4)as pool:
   list(pool.map(verify,records))
  if args.replay:
   for t in sorted(names):
    r=subprocess.check_output([str(exe),'51',*map(str,t),'1'],input=mat,text=True).splitlines()
    need(not r)
  need({t[0] for t,s,w in records}==set(reps()))
  need(all(any(x!=y and x!='*' and y!='*' for x,y in zip(s,t)) for i,(_,s,_) in enumerate(records) for _,t,_ in records[:i]))
  print('Verified',len(records),'larger cubes containing residual cases with positive diagonal certificates.')
  print('Free core flags range from',min(s.count('*') for _,s,_ in records),'to',
        max(s.count('*') for _,s,_ in records))
  print('The other 105 interior and 66 boundary flags are arbitrary in each case.')
  print('Each certificate covers the entire stated cube. Uncovered cases remain open.')

if __name__=='__main__':main()
