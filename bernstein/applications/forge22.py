"""Forge 3.7 parallel solver for the remaining degree-22 triangular Bernstein problem."""
from joint22 import *
C=labels()+[i for i,p in enumerate(P)if min(p)==2]
def build(folder,outer=False):
 w,U,d=json.load(open(folder/'forge22.json'))
 a=22**22
 A=fmpz_mat([[x**i*y**j*z**k*comb(22,i)*comb(22-i,j) for i,j,k in P] for x,y,z in P])
 need(len(C)==153 and len(set(C))==153 and len(d)==153 and len(w)==len(U)==210)
 need(all(type(i)==int and i>0 for i in w+d))
 need(all(len(row)==3 and all(type(i)==int for i in row) for row in U))
 T=fmpz_mat([[A[i,j]*d[k] for k,j in enumerate(C)] for i in C])
 positive(T+T.transpose())
 T=fmpz_mat([[A[i,j]*w[j] for j in range(210)] for i in range(210)])
 U=fmpz_mat(U)
 K=(T+T.transpose())*10**21+U*U.transpose()*a
 positive(K)
 L=C+[i for i,p in enumerate(P) if min(p)==1] if outer else C
 m=len(L)*2
 ctx.prec=160
 B=arb_mat(fmpz_mat([[int(i==j)*a for j in L]+[A[i,j] for j in L]+[int(U[i,k]) for k in range(3)] for i in range(210)]))
 Q=B.transpose()*arb_mat(K).inv()*B
 D=[Q[i,i].rsqrt() for i in range(m)]+[arb(a).sqrt()/4]*3
 T=[]
 for i in range(m+3):
  r=[]
  for j in range(m+3):
   v=Q[i,j]*D[i]*D[j]*2**48
   h=round(float(v))
   need(abs(v-h)<1)
   r.append(h+((432 if outer else 320) if i==j else 0))
  T.append(r)
 need(all(T[i][j]==T[j][i] for i in range(m+3)for j in range(i)))
 need(all(0<row[i]<int((1.01 if i<m else .32)*2**48) for i,row in enumerate(T)))
 return np.array(T,dtype=np.int64)

import hashlib, time, os

def compile_solver(folder,scalar=False,outer=False,queue=False):
 exe=folder/('reference' if scalar else 'forge')
 flags=['-std=c++20','-march=native','-ffp-contract=off','-O3','-pthread']
 if outer:flags.append("-DOUTER")
 if queue:flags.append("-DQUEUE")
 if scalar:flags+=['-DSCALAR','-fno-tree-vectorize']
 else:flags+=['-mprefer-vector-width=512']
 subprocess.run(['g++',*flags,str(base/'forge22.cpp'),'-o',str(exe)],check=True)
 return exe

def inputs_for(mask,bits,part=0,parts=1):
 need(mask in reps() and 6<=bits<=25 and 0<=part<parts<=(1<<(bits-6)))
 return [(i<<6)+mask for i in range(part,1<<(bits-6),parts)][::-1]

def launch(exe,mat,keys,bits,depth,workers,cube=None):
 # Depth is a limit on tested flags. Only zero residual mass constitutes a proof.
 need(6<=bits<=depth<=152 and 1<=workers<=16 and len(keys)>0)
 data=mat.tobytes()+(' '.join(map(str,keys))+'\n').encode()
 r=subprocess.run([str(exe),str(workers),str(depth),str(bits)]+([cube] if cube else []),input=data,
                  check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
 jobs_out={};hist=Counter()
 for line in r.stdout.splitlines():
  p=line.split()
  if p[0]==b'j':
   key,v,left,peak,small=map(int,p[1:6])
   need(key not in jobs_out and 0<=left<=v and 0<=peak<=depth)
   jobs_out[key]=[v,left,peak,small]
  else:
   need(p[0]==b'h')
   d,b,v=map(int,p[1:])
   need(depth<=d<=153 and 0<=b<=d and v>0)
   hist[d,b]+=v
 need(list(jobs_out)==keys and sum(v[1] for v in jobs_out.values())==sum(hist.values()))
 need(sum(v<<(153-d)for (d,b),v in hist.items())<=len(keys)<<(153-(0 if cube else bits)))
 return jobs_out,hist

def signature(j):
 # Unvisited prefixes contribute zero. Omit them from the digest after checking coverage.
 raw=json.dumps(sorted((k,v)for k,v in j.items() if v[0]),separators=(',',':'))
 return [sum(v[0] for v in j.values()),max(v[2]for v in j.values()),hashlib.sha256(raw.encode()).hexdigest()]

def report(rows):
 w=reps()
 need(len(rows)==len(set(x[0] for x in rows)))
 n=r=c=mass=0
 for k,bits,depth,result,oldcount,oldmass in rows:
  need(k in w and 6<=bits<=depth<=152 and result[1]<=depth and oldcount>0 and oldmass>0)
  print('mask %2d  multiplicity %d  visits %10d  deepest %3d  old cubes %9d'%(k,w[k],*result[:2],oldcount))
  n+=w[k];r+=result[0];c+=oldcount;mass+=oldmass
 print('Verified masks',len(rows),'of',len(w),'six-bit patterns',n,'of 64')
 print('Subtree visits',r)
 print('Earlier representative cubes eliminated',c,'remaining',399588450-c)
 N=8182591991748567688605958-mass
 need(N>=0)
 print('Earlier core upper bound reduced by',mass)
 print('Unresolved core upper bound',N,'of',1<<105)
 print('Percentage floor to 12 decimals',format(Fraction((2**105-N)*10**14//2**105,10**12),'.12f'))
 print('Uncovered masks',sorted(set(w)-set(x[0]for x in rows)))
 print('No proof of unrestricted positivity unless every mask is closed.')

def prior(exe,mat,k,prefixes):
 # Regenerate the corresponding disjoint portion of Proposition 67 from scratch.
 def task(t):
  def get(opt):
   lines=subprocess.check_output([str(exe),'51',*map(str,t),*opt],input=mat,text=True).splitlines()
   counts=Counter()
   for row in lines[1:]:
    d,b,x=map(int,row.split());counts[d,b]+=x
   return counts
  h=get([])
  if t in prefixes:h.subtract(get([prefixes[t]]))
  need(all(x>=0 for x in h.values()))
  return h
 with ThreadPoolExecutor(max_workers=prior.workers) as pool:
  stats=list(pool.map(task,[t for t in jobs() if t[0]==k]))
 a=Counter()
 for h in stats:a.update(h)
 return [[d,b,x]for (d,b),x in sorted(a.items())if x]

def masks(L):
 q=5
 outer=[P[i]for i in C[105:]]+[p for p in P if min(p)==1]
 r=len(L[0])
 need(len(outer)==len(L)==105 and r in (7,8,9))
 need(all(len(row)==r and all(type(x)==int and 0<=x<q for x in row) for row in L))
 L=np.array(L,dtype=np.int32)
 # Enumerate every nonzero functional modulo multiplication by a nonzero scalar.
 D=[]
 for i in range(r):
  h=np.arange(q**i)[:,None]//q**np.arange(i)[None,:]%q
  D.append(np.column_stack([np.zeros((len(h),r-i-1),dtype=np.int32),np.ones(len(h),dtype=np.int32),h]))
 Q=np.vstack(D).astype(np.int32)
 need(len(Q)==(q**r-1)//(q-1))
 ids=q**np.arange(r)
 keep=np.ones(len(Q),bool)
 for p in permutations(range(3)):
  js=list(p)+[j+3 for j in p]+list(range(6,r))
  perm=[outer.index(tuple(u[j] for j in p)) for u in outer]
  need(np.array_equal(L[perm],L[:,js]))
  M=Q[:,js]
  inv=np.array([0,1,3,2,4])
  m=M[np.arange(len(Q)),(M!=0).argmax(1)]
  keep&=(M*inv[m,None]%q)@ids>=Q@ids
 F=(Q[keep]@L.T)%q==0
 return np.hstack([F.astype(np.uint8)+48,np.full((len(F),1),10,dtype=np.uint8)])

def hypercheck(folder,workers,scalar,info):
 L,expected=info
 patterns=masks(L)
 gram=build(base,True).tobytes()
 exe=compile_solver(folder,scalar,True)
 r=subprocess.run([str(exe),str(workers),'209','14'],input=gram+patterns.tobytes(),
                  stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
 return verify_hyper(patterns,r.stdout,expected)

def verify_hyper(patterns,raw,expected=None):
 lines=raw.splitlines()
 need(len(lines)==len(patterns))
 visits=peak=0
 for i,line in enumerate(lines):
  tag,k,a,b,c,s,m=line.split()
  need(tag==b'j' and int(k)==i and int(b)==0 and int(a)>=0)
  visits+=int(a);peak=max(peak,int(c))
 if expected:need(len(lines)==expected[0])
 print('Outer hyperplanes',len(lines),'visits',visits,'deepest',peak)
 return [len(lines),visits,peak]

def sizes(rows,groups,rank):
 (a,b,H),(_,_,S)=json.loads(gzip.decompress((base/'joint22.json.gz').read_bytes()))
 h=Counter({(d,b):x for d,b,x in H})
 for d,b,x in S:h[d,b]-=x
 need(len(groups)==len(rows))
 w=reps()
 for (k,_,_,_,c,m),sub in zip(rows,groups):
  need(sum(x for d,b,x in sub)==c)
  need(w[k]*sum(x*sum(comb(105-d,i)for i in range(106-d) if 23<=b+i<=101)for d,b,x in sub)==m)
  for d,b,x in sub:h[d,b]-=x*w[k]
 need(min(h.values())>=0)
 E=[sum(x*comb(105-d,j-b)for (d,b),x in h.items() if 0<=j-b<=105-d) if 23<=j<=101 else 0 for j in range(106)]
 need(sum(E)==8182591991748567688605958-sum(row[-1]for row in rows))
 low=next(i for i,e in enumerate(E) if e)
 print('Minimum necessary selected core',low,'outer',rank,'total',low+rank)
 B=[sum(E[i]*comb(105,j-i)for i in range(106) if rank<=j-i<=105) if j<=200 else 0 for j in range(211)]
 for n,vec in [(105,E),(210,B)]:
  j=next((k for k,x in enumerate(vec) if x*10**17>=comb(n,k)),n+1)
  print('Fraction below 1e-17 for population',n,'through size',j-1)
  if j<=n:print('Last passing bound',float(Fraction(vec[j-1],comb(n,j-1))),'next',float(Fraction(vec[j],comb(n,j))))

# Exact terminal solver. The branch set may contain any of the 210 interior labels.
# Use integers throughout the acceptance test. Floating point only suggests a congruence.
ORDER=C+[i for i,p in enumerate(P) if min(p)==1]
def exact_matrix():
 need(sorted(ORDER)==list(range(210)))
 return [[x**i*y**j*z**k*comb(22,i)*comb(22-i,j) for i,j,k in P]for x,y,z in P]

def sign_certificate(H):
 # Choose a size-independent scale before conversion to binary64.
 rows=H.tolist()
 shift=max(abs(int(x)).bit_length() for row in rows for x in row)-85
 try:
  S=np.array([[int(x)>>max(shift,0) for x in row]for row in rows],dtype=float)
  L=np.linalg.inv(np.linalg.cholesky(S))
  Z=fmpz_mat([[round(x) for x in row]for row in L*(2**48/np.max(abs(L)))])
 except (np.linalg.LinAlgError,ValueError,OverflowError,FloatingPointError):
  return False
 # Z H Z^T strictly diagonally dominant with positive diagonal implies H positive definite.
 return all(2*r[i]>sum(abs(x) for x in r) for i,r in enumerate((Z*H*Z.transpose()).tolist()))

def exact_step(pattern,A,w):
 need(len(pattern)==210 and set(pattern)<=set('01*'))
 I=[ORDER[i] for i,x in enumerate(pattern) if x=='1']
 F=[ORDER[i] for i,x in enumerate(pattern) if x=='*']
 def block(J,K):return fmpz_mat([[A[i][j] for j in K]for i in J])
 if I:
  B=block(I,I)
  det=B.det()
  if det<=0:
   raise ArithmeticError('Nonpositive principal determinant, 22^22 times each row: '+
                          str(det)+' on '+str([P[i] for i in I]))
 if not F:return []
 S=block(F,F)
 if I:
  X,d=B.solve(block(I,F)).numer_denom()
  need(d>0)
  S=S*d-block(F,I)*X
 need(all(type(w[j])==int and w[j]>0 for j in F))
 H=fmpz_mat([[S[i,j]*w[t] for j,t in enumerate(F)]for i in range(len(F))])
 if sign_certificate(H+H.transpose()):return []
 # Even when the diagonal test is inconclusive, fixing either value gives a smaller instance.
 i=pattern.index('*')
 return [pattern[:i]+b+pattern[i+1:] for b in '01']

def exact_run(pattern,limit):
 need(len(pattern) in (105,153,210) and set(pattern)<=set('01*') and limit>0)
 A=exact_matrix()
 w=json.loads((base/'forge22.json').read_text())[0]
 pending=[pattern.ljust(210,'*')]
 steps=0
 while pending and steps<limit:
  pending.extend(exact_step(pending.pop(),A,w))
  steps+=1
 print('Exact steps',steps,'pending',len(pending))
 for c in pending:print(c)
 print('OPEN' if pending else 'CLOSED')
 return pending

def drain_batch(exe,mat,patterns,workers,budget):
 need(1<=workers<=16 and 0<budget<=10**10 and len(patterns)>0)
 need(all(len(c)==153 and set(c)<=set('01*') for c in patterns))
 data=mat.tobytes()+('\n'.join(patterns)+'\n').encode('ascii')
 lines=subprocess.check_output([str(exe),str(workers),str(budget)],input=data,stderr=subprocess.PIPE).splitlines()
 results=[[] for _ in patterns]
 visits=0
 counts=[]
 for line in lines:
  a=line.decode('ascii').split()
  i=int(a[1])
  need(0<=i<len(patterns))
  if a[0]=='j':
   need(i==len(counts) and 0<=int(a[2])<=budget)
   visits+=int(a[2]);counts.append(int(a[3]))
  else:
   need(a[0]=='p' and len(a)==3)
   s=a[2]
   need(len(s)==153 and set(s)<=set('01*') and all(x=='*' or x==y for x,y in zip(patterns[i],s)))
   need(s!=patterns[i] or '*' not in s)
   results[i].append(s)
 need([len(r) for r in results]==counts)
 for c,r in zip(patterns,results):
  need(sum(1<<s.count('*') for s in r)<=1<<c.count('*'))
 return visits,results

def omitted(L):
 r=len(L[0])
 need(len(L)==153 and r in (11,12,13))
 need(all(len(row)==r and all(type(x)==int and 0<=x<3 for x in row) for row in L))
 L=np.array(L,dtype=np.int32)
 Q=np.vstack([np.column_stack([np.zeros((3**i,r-i-1),dtype=np.int32),np.ones(3**i,dtype=np.int32),
                 np.arange(3**i)[:,None]//3**np.arange(i)[None,:]%3])for i in range(r)]).astype(np.int32)
 need(len(Q)==(3**r-1)//2)
 ids=3**np.arange(r)
 keep=np.ones(len(Q),bool)
 for p in permutations(range(3)):
  js=[j+t for t in (0,3,6) for j in p]+list(range(9,r))
  perm=[C.index(P.index(tuple(P[i][j] for j in p)))for i in C]
  need(np.array_equal(L[perm],L[:,js]))
  M=Q[:,js]
  m=M[np.arange(len(Q)),(M!=0).argmax(1)]
  keep&=(M*m[:,None]%3)@ids>=Q@ids
 F=(Q[keep]@L.T)%3==0
 return [''.join(np.where(row,'*','1'))for row in F]

def verify_omissions(folder,workers,scalar,L,mat):
 cases=omitted(L)
 exe=compile_solver(folder,scalar,queue=True)
 if len(L[0])==13:
  # The outlying 93-free-flag hyperplane is partitioned explicitly.
  todo=[cases.pop(89843)]
  need(todo[0].count('*')==93)
  for _ in range(8):
   todo=[s.replace('*',b,1) for s in todo for b in '10']
  while todo:
   need(all('*' in s for s in todo))
   v,rest=drain_batch(exe,mat,todo,workers,500000)
   todo=[s for children in rest for s in children]
 for start in range(0,len(cases),512):
  v,rest=drain_batch(exe,mat,cases[start:start+512],workers,30000000)
  need(not any(rest))
 print('Omission hyperplanes',len(cases)+int(len(L[0])==13),'rank',len(L[0]))

def resume_search(exe,mat,mask,dbfile,workers,budget,rounds):
 # One process per local database. A crash before COMMIT leaves all parent cubes intact.
 import sqlite3
 need(mask in reps() and rounds>=0 and 1<=workers<=16 and 0<budget<=10**10)
 root=''.join(str((mask>>i)&1) for i in range(6))+'*'*204
 version=hashlib.sha256(mat.tobytes()+(base/'forge22.cpp').read_bytes()+
                         Path(__file__).read_bytes()).hexdigest()
 db=sqlite3.connect(str(dbfile),isolation_level=None)
 try:
  db.execute('BEGIN IMMEDIATE')
  if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='status'").fetchone():
   db.execute('CREATE TABLE status(root TEXT, version TEXT, visits INTEGER, batches INTEGER, mass TEXT)')
   db.execute('CREATE TABLE tasks(id INTEGER PRIMARY KEY AUTOINCREMENT, cube TEXT UNIQUE, free INTEGER)')
   db.execute('INSERT INTO status VALUES(?,?,0,0,?)',(root,version,str(1<<204)))
   db.execute('INSERT INTO tasks(cube,free) VALUES(?,204)',(root,))
  need(db.execute('SELECT root,version FROM status').fetchall()==[(root,version)])
  need(db.execute('PRAGMA integrity_check').fetchall()==[('ok',)])
  def audit():
   mass=sum(n<<f for f,n in db.execute('SELECT free,count(*) FROM tasks GROUP BY free'))
   need(0<=mass<=1<<204 and str(mass)==db.execute('SELECT mass FROM status').fetchone()[0])
   return mass
  audit()
  db.execute('COMMIT')
  A=exact_matrix()
  w=json.loads((base/'forge22.json').read_text())[0]
  for turn in range(rounds):
   db.execute('BEGIN IMMEDIATE')
   tasks=db.execute('SELECT id,cube FROM tasks WHERE free>57 ORDER BY id LIMIT ?',(workers*2,)).fetchall()
   if tasks:
    before=[s for _,s in tasks]
    need(all(s[153:]=='*'*57 and '*' in s[:153] for s in before))
    v,parts=drain_batch(exe,mat,[s[:153] for s in before],workers,min(budget,2048) if len(tasks)<workers else budget)
    after=[s+'*'*57 for part in parts for s in part]
   else:
    # At a complete K2 word, resolve the 57 remaining points by exact Schur tests.
    tasks=db.execute('SELECT id,cube FROM tasks ORDER BY id LIMIT 1').fetchall()
    if not tasks:
     db.execute('COMMIT');break
    before=[tasks[0][1]]
    need('*' not in before[0][:153])
    v=1
    after=exact_step(before[0],A,w)
   delta=sum(1<<c.count('*') for c in before)-sum(1<<s.count('*') for s in after)
   mass=int(db.execute('SELECT mass FROM status').fetchone()[0])-delta
   need(delta>=0 and mass>=0)
   db.executemany('DELETE FROM tasks WHERE id=?',[(i,) for i,_ in tasks])
   db.executemany('INSERT INTO tasks(cube,free) VALUES(?,?)',[(s,s.count('*'))for s in after])
   db.execute('UPDATE status SET visits=visits+?, batches=batches+1, mass=?',(v,str(mass)))
   db.execute('COMMIT')
   print('Batch',turn+1,'visits',v,'in',len(before),'out',len(after),'mass remaining',mass,flush=True)
  db.execute('BEGIN IMMEDIATE')
  mass=audit()
  hits,total=db.execute('SELECT visits,batches FROM status').fetchone()
  count,stuck=db.execute('SELECT count(*),count(CASE WHEN free<=57 THEN 1 END) FROM tasks').fetchone()
  db.execute('COMMIT')
  print('Mask',mask,'batches',total,'visits',hits,'pending',count,'awaiting exact test',stuck)
  print('OPEN' if mass else 'CLOSED')
  return mass
 finally:db.close()

def main():
 p=argparse.ArgumentParser(description=__doc__)
 mode=p.add_mutually_exclusive_group()
 mode.add_argument('--solve',type=Path,help='directory for resumable searches on all remaining classes')
 mode.add_argument('--summary',action='store_true',help='arithmetic on archived results only')
 mode.add_argument('--cube',help='direct test of a 105- or 153-flag string in joint22 order, followed by layer two in lexicographic order')
 mode.add_argument('--exact',help='exact fallback on 105, 153 or 210 flags, limited by --budget')
 mode.add_argument('--mask' ,type=int,help='solve one canonical mask, numbered as in joint22.py')
 mode.add_argument('--account',action='store_true',help='also regenerate the old cube counts')
 p.add_argument('--workers',type=int,default=8)
 p.add_argument('--scalar',action='store_true',help='use the scalar reference instead of AVX-512')
 p.add_argument('--depth',type=int,default=55)
 p.add_argument('--bits',type=int,default=22,help='number of initial decisions defining a task')
 p.add_argument('--shard',type=int,nargs=2,default=[0,1],metavar=('INDEX','COUNT'))
 p.add_argument('--checkpoint',type=Path,help='SQLite frontier for one complete --mask search')
 p.add_argument('--batches',type=int,default=10,help='maximum checkpoint batches this invocation')
 p.add_argument('--budget',type=int,default=50000,help='node budget per checkpoint task')
 p.add_argument('--exhaust',action='store_true',help='repeat --solve sweeps until all queues are empty or a witness is found')
 args=p.parse_args()
 if args.exhaust:need(args.solve is not None and args.batches>0)
 if args.solve is not None:need(args.shard==[0,1] and args.depth==55 and args.bits==22)
 if args.checkpoint is not None:
  need(args.mask is not None and args.shard==[0,1] and args.depth==55 and args.bits==22)
 rows,groups,info,*dual=json.loads(gzip.decompress((base/'forge22.json.gz').read_bytes()))
 if args.exact is not None:
  exact_run(args.exact,args.budget);return
 if args.summary:
  if dual:print('Omission hyperplanes',len(omitted(dual[0])),'rank',len(dual[0][0]))
  print('Archive arithmetic only. Replay required for proof.')
  report(rows);sizes(rows,groups,len(info[0][0]));return
 with TemporaryDirectory() as d:
  folder=Path(d)
  mat=build(base)
  if args.solve is not None:
   args.solve.mkdir(parents=True,exist_ok=True)
   exe=compile_solver(folder,args.scalar,queue=True)
   weights=reps()
   archive=set(r[0] for r in rows)
   need(len(archive)==len(rows) and archive<=set(weights))
   remaining=sorted(set(weights)-archive)
   while remaining:
    pending={}
    for k in remaining:
     n=resume_search(exe,mat,k,args.solve/('mask-%02d.sqlite'%k),args.workers,args.budget,args.batches)
     if n:pending[k]=n
    remaining=sorted(pending,key=lambda k:-weights[k]*pending[k])
    print('Unfinished classes',remaining,'interior upper count',sum(weights[k]*pending[k] for k in remaining),flush=True)
    if not args.exhaust:break
   print('OPEN' if remaining else 'All additional classes closed. Replay the archived proofs separately.')
   return
  if args.checkpoint is not None:
   exe=compile_solver(folder,args.scalar,queue=True)
   resume_search(exe,mat,args.mask,args.checkpoint,args.workers,args.budget,args.batches)
   return
  exe=compile_solver(folder,args.scalar)
  if args.cube is not None:
   need(len(args.cube) in (105,153) and set(args.cube)<=set('01*'))
   cube=args.cube.ljust(153,'*')
   fixed=153-cube.count('*')
   depth=max(min(fixed,152),args.depth)
   j,h=launch(exe,mat,[0],6,depth,1,cube)
   print('Fixed',fixed,'visits',j[0][0],'candidate families',sum(h.values()))
   print('OPEN' if h else 'CLOSED')
   return
  if args.mask is not None:
   keys=inputs_for(args.mask,args.bits,*args.shard)
   j,h=launch(exe,mat,keys,args.bits,args.depth,args.workers)
   print('Mask',args.mask,'shard',*args.shard,'jobs',len(keys),'visits, peak, digest',*signature(j))
   print('Residual cubes',sum(h.values()),'upper count on 153 flags',sum(x<<(153-i) for (i,b),x in h.items()))
   print('OPEN' if h else ('CLOSED' if args.shard[1]==1 else 'SHARD CLOSED'))
   return
  if args.account:
   old=folder/'joint'
   subprocess.run(['g++','-std=c++20','-march=native','-O3','-ffp-contract=off',str(base/'joint22.cpp'),'-o',str(old)],check=True)
   oldmat=inputs(base)
   prefixes={tuple(t):s for t,s,_ in json.loads(gzip.decompress((base/'frontier22.json.gz').read_bytes()))}
   prior.workers=args.workers
  for (k,bits,depth,result,c,mass),sub in zip(rows,groups,strict=True):
   j,h=launch(exe,mat,inputs_for(k,bits),bits,depth,args.workers)
   need(not h and not any(v[1] for v in j.values()))
   if signature(j)!=result:print('Traversal changed but all branches closed for mask',k,file=sys.stderr)
   if args.account:need(prior(old,oldmat,k,prefixes)==sub)
   print('closed',k,flush=True,file=sys.stderr)
  hypercheck(folder,args.workers,args.scalar,info)
  if dual:verify_omissions(folder,args.workers,args.scalar,dual[0],mat)
  report(rows);sizes(rows,groups,len(info[0][0]))
if __name__=='__main__':main()
