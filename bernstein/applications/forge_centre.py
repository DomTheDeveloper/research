"""Cube-specific diagonal multipliers for the open degree-22 classes.

A cube fixes some labels of K2 as absent or present. For integers d (nonnegative
outside K2), r >= 0 on the fixed labels and s > 0 put

    H = A D + D A^T + sum_absent r_j e_j e_j^T + sum_present r_j A_j A_j^T,
    K = H + s U U^T .

If H is positive definite the cube has no nonpositive selection. Otherwise, if K is
positive definite, the projection search of forge_tight.cpp applies to the Gram
enclosure built from K. Floating point only proposes d, r, s. Acceptance uses the
integer congruence test for H or K, the 200-bit enclosure, and the audited kernel.
"""
import os
for _v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[_v]='1'
from forge_tight import *
from multiprocessing import Pool

LOGNAME='centre{}.jsonl'
SNAP='centre{}.json.gz'
SCALES=base/'forge_centre_scales.json'
SHIFT=24

# ---------------------------------------------------------------- exact part
_AZ=None
def exact_data():
    global _AZ
    if _AZ is None:
        w,U,_=json.load(open(base/'forge22.json'))
        e,a=json.load(open(SCALES))
        need(len(e)==len(a)==210 and all(type(v)==int and v>0 for v in e+a))
        _AZ=(fmpz_mat(exact_matrix()),w,fmpz_mat(U),U,e,a)
    return _AZ

def unpack(pattern,q,p,sq):
    """Small integers to the integer data of the docstring. Checks every sign condition."""
    AZ,w,UZ,U,E,Aj=exact_data()
    need(len(pattern)==153 and set(pattern)<=set('01*'))
    fixed=[(ORDER[i],ch) for i,ch in enumerate(pattern) if ch!='*']
    need(len(q)==210 and len(p)==len(fixed) and all(type(v)==int for v in q+p+[sq]))
    need(all(q[j]>=0 for j in range(210) if min(P[j])==1) and min(p,default=0)>=0 and sq>=0)
    d=[q[j]*w[j]*10**21 for j in range(210)]
    return fixed,d,[v*(E[j] if ch=='0' else Aj[j]) for (j,ch),v in zip(fixed,p)],sq*22**22

def form(pattern,q,p):
    AZ=exact_data()[0]
    fixed,d,r,_=unpack(pattern,q,p,0)
    D=fmpz_mat(210,210)
    for j,v in enumerate(d):D[j,j]=v
    M=AZ*D
    M=M+M.transpose()
    Rd=fmpz_mat(210,210)
    Ra=fmpz_mat(210,210)
    for (j,ch),v in zip(fixed,r):
        if ch=='0':Rd[j,j]=v
        else:Ra[j,j]=v
    return M+Rd+AZ*Ra*AZ.transpose()

def definite(M):
    try:positive(M)
    except (ArithmeticError,np.linalg.LinAlgError,ValueError,OverflowError):return False
    return True

def gram(pattern,q,p,sq):
    """Integer upper enclosure of the normalized Gram matrix in the K^-1 inner product."""
    AZ,w,UZ,U,_,_=exact_data()
    need(sq>0)
    s=sq*22**22
    K=form(pattern,q,p)+UZ*UZ.transpose()*s
    positive(K)
    old=ctx.prec
    ctx.prec=200
    try:
        m=306
        B=arb_mat(fmpz_mat([[int(i==j)*22**22 for j in C]+[AZ[i,j] for j in C]+
                            [int(U[i][k]) for k in range(3)] for i in range(210)]))
        Q=B.transpose()*arb_mat(K).inv()*B
        Dg=[Q[i,i].rsqrt() for i in range(m)]+[arb(s).sqrt()/4]*3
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

def run_cube(exe,pattern,record,budget):
    """Check one recorded step. Returns visits and the residual cubes."""
    kind,q,p,sq=record
    if kind=='lmi':
        need(definite(form(pattern,q,p)))
        return 0,[]
    need(kind=='proj')
    v,parts=drain_batch(exe,inflated(gram(pattern,q,p,sq)),[pattern],1,budget)
    return v,parts[0]

# ------------------------------------------------- proposals in floating point
_Y=None
def coordinates(cache):
    """Coordinates y = L^T x with K0 = L L^T for the multiplier of Theorem 68. Used for proposals only."""
    global _Y
    if _Y is not None:return _Y
    f=cache/'ycoords.npz'
    if not f.exists():
        w,U0,_=json.load(open(base/'forge22.json'))
        A=exact_matrix()
        n=210
        a=22**22
        old=ctx.prec
        ctx.prec=1600
        K=[[(A[i][j]*w[j]+A[j][i]*w[i])*10**21+a*sum(U0[i][k]*U0[j][k] for k in range(3))
            for j in range(n)] for i in range(n)]
        L=[[arb(0)]*n for _ in range(n)]
        for j in range(n):
            s=arb(K[j][j])
            for k in range(j):s-=L[j][k]*L[j][k]
            need(s>0)
            L[j][j]=s.sqrt()
            inv=1/L[j][j]
            for i in range(j+1,n):
                s=arb(K[i][j])
                for k in range(j):s-=L[i][k]*L[j][k]
                L[i][j]=s*inv
        def solve(b):
            y=[]
            for i in range(n):
                s=b[i]
                for k in range(i):s-=L[i][k]*y[k]
                y.append(s/L[i][i])
            return [float(v.mid()) for v in y]
        Eh=np.array([solve([arb(a*int(i==j)) for i in range(n)]) for j in range(n)]).T
        Ah=np.array([solve([arb(A[i][j]) for i in range(n)]) for j in range(n)]).T
        Uh=np.array([solve([arb(U0[i][k])*arb(a).sqrt() for i in range(n)]) for k in range(3)]).T
        ctx.prec=old
        np.savez(f,Eh=Eh,Ah=Ah,Uh=Uh)
    z=np.load(f)
    w=np.array(json.load(open(base/'forge22.json'))[0],dtype=float)
    ne=np.linalg.norm(z['Eh'],axis=0)
    na=np.linalg.norm(z['Ah'],axis=0)
    outer=np.array([min(p)==1 for p in P])
    _Y=(z['Eh']/ne,z['Ah']/na,w*1e21/22**22*ne*na,z['Uh']/np.linalg.norm(z['Uh'],axis=0),outer,ne,na)
    return _Y

def write_scales(cache):
    a,c,beta,Un,outer,ne,na=coordinates(cache)
    E=[int(round((22**22/float(v))**2)) for v in ne]
    Aj=[max(1,int(round(1/float(v)**2))) for v in na]
    SCALES.write_text(json.dumps([E,Aj],separators=(',',':')))

def propose(cache,pattern,B=30.,Pm=1e3,eps=.005,maxit=400,frac=.3):
    """Barrier method for  min theta :  M(u,rho) + theta Un Un^T >= eps I,  trace of the u part fixed."""
    import scipy.linalg as sl
    a,c,beta,Un,outer,ne,na=coordinates(cache)
    n=210
    fix=[(ORDER[i],ch) for i,ch in enumerate(pattern) if ch!='*']
    Nm=np.stack([a[:,j] if ch=='0' else c[:,j] for j,ch in fix],axis=1)
    nr=len(fix)
    nv=n+nr
    at=a*beta
    av=2*np.einsum('ij,ij->j',at,c)
    lo=np.concatenate([np.where(outer,0.,-B),np.zeros(nr)])
    hi=np.concatenate([np.full(n,B),np.full(nr,Pm)])
    x=np.concatenate([np.ones(n)*n/av.sum(),np.full(nr,Pm/2)])
    UU=Un@Un.T
    def Mof(x):
        M=(at*x[:n])@c.T
        return M+M.T+(Nm*x[n:])@Nm.T
    th=6.*n/av.sum()+1.
    tau=1.
    def phi(x,th,tau):
        if np.any(x<=lo) or np.any(x>=hi):return None,None
        try:L=sl.cholesky(Mof(x)+th*UU-eps*np.eye(n),lower=True,check_finite=False)
        except sl.LinAlgError:return None,None
        return tau*th-2*np.log(np.diag(L)).sum()-np.log(x-lo).sum()-np.log(hi-x).sum(),L
    f,L=phi(x,th,tau)
    if f is None:return None
    aa=np.concatenate([av,np.zeros(nr+1)])
    for it in range(maxit):
        Li=sl.solve_triangular(L,np.eye(n),lower=True,check_finite=False)
        Xa=Li@at;Xc=Li@c;Xn=Li@Nm;Xu=Li@Un
        g=np.empty(nv+1)
        Hs=np.empty((nv+1,nv+1))
        g[:n]=-2*np.einsum('ij,ij->j',Xa,Xc)
        g[n:nv]=-np.einsum('ij,ij->j',Xn,Xn)
        g[:nv]+=-1/(x-lo)+1/(hi-x)
        Guu=Xu.T@Xu
        g[nv]=tau-np.trace(Guu)
        Gac=Xa.T@Xc
        Hs[:n,:n]=2*((Xa.T@Xa)*(Xc.T@Xc)+Gac*Gac.T)
        Hs[:n,n:nv]=2*(Xa.T@Xn)*(Xc.T@Xn)
        Hs[n:nv,:n]=Hs[:n,n:nv].T
        Hs[n:nv,n:nv]=(Xn.T@Xn)**2
        Hs[np.arange(nv),np.arange(nv)]+=1/(x-lo)**2+1/(hi-x)**2
        h=np.concatenate([2*((Xa.T@Xu)*(Xc.T@Xu)).sum(1),((Xn.T@Xu)**2).sum(1)])
        Hs[:nv,nv]=h
        Hs[nv,:nv]=h
        Hs[nv,nv]=(Guu*Guu).sum()
        try:
            cf=sl.cho_factor(Hs,check_finite=False)
            pp=sl.cho_solve(cf,g,check_finite=False)
            qq=sl.cho_solve(cf,aa,check_finite=False)
        except sl.LinAlgError:
            pp=np.linalg.lstsq(Hs,g,rcond=None)[0]
            qq=np.linalg.lstsq(Hs,aa,rcond=None)[0]
        dx=-pp+(aa@pp)/(aa@qq)*qq
        dec=-g@dx
        step=1.
        for _ in range(40):
            xn=x+step*dx[:nv]
            tn=th+step*dx[nv]
            fn,Ln=phi(xn,tn,tau)
            if fn is not None and fn<=f-1e-4*step*dec:break
            step*=.5
        else:break
        x,th,f,L=xn,tn,fn,Ln
        if th<-1e-3:break
        if dec<.5:
            gap=(n+2*nv)/tau
            if (th-gap>0 and gap<frac*th) or gap<1e-4:break
            tau*=4
            f,_=phi(x,th,tau)
    q=[int(round(float(v)*2**SHIFT)) for v in x[:n]]
    for j in range(n):
        if outer[j]:q[j]=max(q[j],0)
    p=[int(round(float(v)*2**SHIFT)) for v in x[n:]]
    return th,q,p

# ------------------------------------------------------------------ search
_ctx={}
def _pin():
    """The kernel pins its first thread to the first allowed CPU. Give each pool worker its own."""
    from multiprocessing import current_process
    cpus=sorted(os.sched_getaffinity(0))
    ident=current_process()._identity
    if ident and len(cpus)>1:os.sched_setaffinity(0,{cpus[(ident[0]-1)%len(cpus)]})

def _init(cache,exe):
    os.environ['OPENBLAS_NUM_THREADS']='1'
    _pin()
    _ctx['cache']=Path(cache)
    _ctx['exe']=Path(exe)
    exact_data()
    coordinates(_ctx['cache'])

def centre(job):
    """Stage B for one cube. Any failure of a proposal falls back to the standard multiplier."""
    pattern,budget=job
    record=None
    try:
        out=propose(_ctx['cache'],pattern)
        if out is not None:
            th,q,p=out
            if th<0 and definite(form(pattern,q,p)):
                return ['lmi',q,p,0],0,[]
            sq=max(1,int(round(2**SHIFT*max(th,.01)*1.25/5.00000025)))
            record=['proj',q,p,sq]
            mat=gram(pattern,q,p,sq)
            v,parts=drain_batch(_ctx['exe'],inflated(mat),[pattern],1,budget)
            return record,v,parts[0]
    except (ArithmeticError,np.linalg.LinAlgError,ValueError,ZeroDivisionError,OverflowError,
            subprocess.CalledProcessError):pass
    v,parts=drain_batch(_ctx['exe'],_ctx['base'],[pattern],1,budget)
    return ['base'],v,parts[0]

def _init_replay(exe):
    _pin()
    _ctx['exe']=Path(exe)
    _ctx['base']=inflated(build(base))
    exact_data()

def _init_search(cache,exe):
    _init(cache,exe)
    _ctx['base']=inflated(build(base))

class State:
    def __init__(self,folder,k,version):
        self.log=folder/LOGNAME.format(k)
        self.snap=folder/SNAP.format(k)
        self.k=k
        self.version=version
    def load(self,start):
        if self.snap.exists():
            tag,steps,qa,qb=load_state(self.snap)
            need(tag==[self.k,self.version])
            need(steps==sum(1 for _ in open(self.log)))
            return steps,deque(qa),deque(qb)
        need(not self.log.exists())
        return 0,deque(start),deque()
    def save(self,steps,qa,qb):
        store_state(self.snap,[[self.k,self.version],steps,list(qa),list(qb)])
    def append(self,row):
        with open(self.log,'a') as f:
            f.write(json.dumps(row,separators=(',',':'))+'\n')
            f.flush()
            os.fsync(f.fileno())

def advance(exe,mat,pool,state,start,workers,rounds,first,second,width=2000,chunk=64):
    """Stage A: standard multiplier with budget `first` for each cube. A cube still open goes whole to stage B."""
    steps,qa,qb=state.load(start)
    done=0
    visits=0
    while (qa or qb) and done<rounds:
        if qa and len(qa[0])==210:
            # A complete K2 word is resolved on the outer layer by exact Schur complements.
            s=qa.popleft()
            z=exact_step(s,exact_matrix(),json.load(open(base/'forge22.json'))[0])
            row=['X',s,len(z),digest(z)]
            qa.extend(z)
        elif qa:
            block=[]
            while qa and len(block)<width and len(qa[0])==153:block.append(qa.popleft())
            v,parts=drain_batch(exe,mat,block,workers,first)
            keep=[s for s,part in zip(block,parts) if part and '*' in s]
            full=[s+'*'*57 for s,part in zip(block,parts) if part and '*' not in s]
            row=['A',first,len(block),v,len(keep),len(full),digest(keep+full)]
            qb.extend(keep)
            qa.extend(full)
            visits+=v
        else:
            block=[qb.popleft() for _ in range(min(chunk,len(qb)))]
            results=pool.map(centre,[(s,second) for s in block],chunksize=1)
            z=[]
            rows=[]
            for s,(record,v,kids) in zip(block,results):
                kids=[t if '*' in t else t+'*'*57 for t in kids]
                rows.append([s,record,v,len(kids),digest(kids)])
                z.extend(kids)
                visits+=v
            row=['B',second,rows]
            qa.extend(z)
        state.append(row)
        steps+=1
        done+=1
        state.save(steps,qa,qb)
        if row[0]=='A':print('class',state.k,'step',steps,'A cubes',row[2],'visits',row[3],'open',row[4],'| queue',len(qa),'centre queue',len(qb),flush=True)
        elif row[0]=='B':
            kinds=Counter(r[1][0] for r in row[2])
            print('class',state.k,'step',steps,'B cubes',len(row[2]),dict(kinds),'visits',sum(r[2]for r in row[2]),'children',sum(r[3]for r in row[2]),'| queue',len(qa),'centre queue',len(qb),flush=True)
        else:print('class',state.k,'step',steps,'exact outer step, children',row[2],flush=True)
    return len(qa)+len(qb)

def recheck(job):
    """One recorded second-stage step, from its integers alone."""
    s,record,budget=job
    if record[0]=='base':
        v,parts=drain_batch(_ctx['exe'],_ctx['base'],[s],1,budget)
        return v,parts[0]
    return run_cube(_ctx['exe'],s,record,budget)

def prefix(exe,mat,k,log,workers):
    """Regenerate the queue of forge_tight.py --search from the six-bit word, checking each batch record."""
    queue=deque([root(k)])
    for row in log:
        if len(queue[0])==210:
            z=exact_step(queue.popleft(),exact_matrix(),json.load(open(base/'forge22.json'))[0])
            item=[1,1,len(z),digest(z)]
        else:
            block=[]
            while queue and len(block)<1200 and len(queue[0])==153:block.append(queue.popleft())
            v,parts=drain_batch(exe,mat,block,workers,5000)
            z=[s if '*' in s else s+'*'*57 for part in parts for s in part]
            item=[len(block),v,len(z),digest(z)]
        need(item==row)
        queue.extend(z)
    return list(queue)

def replay(exe,mat,k,start,folder,kids_from=None):
    """Recheck every recorded step in order from the stated starting cubes and return the final queue.

    kids_from maps a step number to the residual cubes of its second-stage records, as produced by
    replay_second on another machine. They are accepted only if their count and digest match the record."""
    qa=deque(start)
    qb=deque()
    exact_data()
    step=0
    for line in open_log(folder,k):
        row=json.loads(line)
        step+=1
        if row[0]=='X':
            s=qa.popleft()
            need(s==row[1] and len(s)==210)
            z=exact_step(s,exact_matrix(),json.load(open(base/'forge22.json'))[0])
            need([len(z),digest(z)]==row[2:])
            qa.extend(z)
        elif row[0]=='A':
            _,budget,n,v,nk,nf,sha=row
            block=[qa.popleft() for _ in range(n)]
            need(all(len(s)==153 for s in block))
            vv,parts=drain_batch(exe,mat,block,replay.workers,budget)
            keep=[s for s,part in zip(block,parts) if part and '*' in s]
            full=[s+'*'*57 for s,part in zip(block,parts) if part and '*' not in s]
            need([vv,len(keep),len(full),digest(keep+full)]==[v,nk,nf,sha])
            qb.extend(keep)
            qa.extend(full)
        else:
            _,budget,rows=row
            for s,_,_,_,_ in rows:need(qb.popleft()==s)
            if kids_from is not None:
                given=kids_from[step]
                need(len(given)==len(rows))
                for (s,record,v,n,sha),kids in zip(rows,given):
                    need([len(kids),digest(kids)]==[n,sha])
                    need(all(len(t) in (153,210) and set(t)<=set('01*') and
                             all(x=='*' or x==y for x,y in zip(s,t)) for t in kids))
                    qa.extend(kids)
                continue
            jobs=[(s,record,budget) for s,record,_,_,_ in rows]
            results=replay.pool.map(recheck,jobs,chunksize=1) if replay.pool else list(map(recheck,jobs))
            for (s,record,v,n,sha),(vv,kids) in zip(rows,results):
                kids=[t if '*' in t else t+'*'*57 for t in kids]
                need([vv,len(kids),digest(kids)]==[v,n,sha])
                qa.extend(kids)
    return list(qa)+list(qb)
replay.workers=4
replay.pool=None

def replay_second(k,folder,first,last):
    """Recheck the second-stage records of steps first..last alone. Each record is self-contained."""
    out={}
    count=0
    step=0
    for line in open_log(folder,k):
        row=json.loads(line)
        step+=1
        if row[0]!='B' or not first<=step<=last:continue
        _,budget,rows=row
        results=replay.pool.map(recheck,[(s,record,budget) for s,record,_,_,_ in rows],chunksize=1)
        out[step]=[]
        for (s,record,v,n,sha),(vv,kids) in zip(rows,results):
            kids=[t if '*' in t else t+'*'*57 for t in kids]
            need([vv,len(kids),digest(kids)]==[v,n,sha])
            out[step].append(kids)
            count+=1
        print('class',k,folder.name,'step',step,'second-stage records rechecked',len(rows),flush=True)
    need(step>=last or last>=10**9)
    return out,count,step

def rest(folder,k):
    """Sub-directories that continue a record whose own steps leave cubes."""
    parts=sorted(folder.glob('rest-*'),key=lambda p:int(p.name.split('-')[1]))
    need([p.name for p in parts]==[f'rest-{i}' for i in range(len(parts))])
    return parts

def finish(exe,mat,k,folder,kids_from=None,shallow=False):
    """Replay one directory. Cubes it leaves must be exactly the starting cubes of its rest-* directories."""
    left=replay(exe,mat,k,load_state(folder/f'tight{k}.json.gz')[2],folder,kids_from)
    parts=rest(folder,k)
    need(sum((load_state(p/f'tight{k}.json.gz')[2] for p in parts),[])==left)
    if not parts:
        print('Class',k,folder.name,'replayed. No cube remains.',flush=True)
        return
    print('Class',k,folder.name,'replayed. Its',len(left),'remaining cubes are the starting cubes of',
          len(parts),'continuation directories.',flush=True)
    if shallow:
        print('Continuation directories were not replayed in this run.',flush=True)
        return
    for p in parts:finish(exe,mat,k,p)

def split(folder,k,count):
    """Hand the saved queue of a stopped run to continuation directories."""
    tag,steps,qa,qb=load_state(folder/SNAP.format(k))
    need(steps==sum(1 for _ in open_log(folder,k)) and not rest(folder,k) and count>=1)
    left=qa+qb
    need(left and len(left)==len(set(left)))
    size=-(-len(left)//count)
    for i in range(count):
        piece=left[i*size:(i+1)*size]
        need(piece)
        p=folder/f'rest-{i}'
        p.mkdir()
        store_state(p/f'tight{k}.json.gz',[['rest',k,steps],[],piece])
        print(p,len(piece),'cubes')

def open_log(folder,k):
    f=folder/LOGNAME.format(k)
    return open(f) if f.exists() else gzip.open(str(f)+'.gz','rt')

def summary(folder,k):
    """Arithmetic on a recorded run. The replay, not this count, is the proof."""
    tag,log,start=load_state(folder/f'tight{k}.json.gz')
    try:lines=open_log(folder,k)
    except FileNotFoundError:
        print('Class',k,'in',folder.name,'has no record here. Starting cubes',len(start))
        return len(start)
    qa=len(start)
    qb=0
    kinds=Counter()
    visits=Counter()
    steps=0
    for line in lines:
        row=json.loads(line)
        steps+=1
        if row[0]=='A':
            _,budget,n,v,nk,nf,_=row
            need(0<n<=qa and 0<=v<=n*budget and 0<=nk+nf<=n)
            qa+=nf-n
            qb+=nk
            visits['A']+=v
            kinds['A cubes']+=n
        elif row[0]=='B':
            for s,record,v,n,_ in row[2]:
                need(record[0] in ('lmi','proj','base') and 0<=v<=row[1] and n>=0 and (record[0]!='lmi' or n==v==0))
                qb-=1
                qa+=n
                kinds[record[0]]+=1
                visits['B']+=v
        else:
            need(row[0]=='X')
            qa+=row[2]-1
            kinds['exact outer steps']+=1
        need(qa>=0 and qb>=0)
    print('Class',k,folder.name,'prefix batches',len(log),'visits',sum(r[1]for r in log),'starting cubes',len(start))
    print('  steps',steps,'first stage cubes',kinds['A cubes'],'visits',visits['A'])
    print('  second stage: definite multiplier',kinds['lmi'],'re-centred projection',kinds['proj'],
          'standard fallback',kinds['base'],'visits',visits['B'],'exact outer steps',kinds['exact outer steps'])
    parts=rest(folder,k)
    if parts:
        need(sum(len(load_state(p/f'tight{k}.json.gz')[2]) for p in parts)==qa+qb)
        print('  its',qa+qb,'remaining cubes continue in',len(parts),'directories')
        return sum(summary(p,k) for p in parts)
    print('  remaining cubes',qa+qb,'CLOSED in the record' if qa+qb==0 else 'OPEN')
    return qa+qb

def slices(folder,k):
    """Directories holding the record of class k. Consecutive slices must reassemble the saved queue exactly."""
    parts=sorted(folder.glob(f'part{k}-*'),key=lambda p:int(p.name.split('-')[1]))
    if not parts:return [folder]
    need([p.name for p in parts]==[f'part{k}-{i}' for i in range(len(parts))])
    whole=load_state(folder/f'tight{k}.json.gz')[2]
    need(sum((load_state(p/f'tight{k}.json.gz')[2] for p in parts),[])==whole)
    return parts

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--search',type=Path,help='work directory with tight{k}.json.gz from forge_tight.py --search')
    mode.add_argument('--scales',type=Path,help='regenerate the fixed integer scale table using this cache directory')
    mode.add_argument('--replay',type=Path)
    mode.add_argument('--summary',type=Path,help='count the recorded steps in a work directory')
    mode.add_argument('--split',type=Path,help='hand the saved queue of a stopped run to --parts continuation directories')
    parser.add_argument('--parts',type=int,default=2)
    parser.add_argument('--second-only',metavar='A:B',help='with --replay on one directory, recheck only the second-stage records of steps A..B')
    parser.add_argument('--kids-out',type=Path,help='with --second-only, store the residual cubes for a later --kids replay')
    parser.add_argument('--kids',type=Path,nargs='+',help='with --replay on one directory, take second-stage residual cubes from these files')
    parser.add_argument('--shallow',action='store_true',help='with --replay on one directory, do not descend into rest-* directories')
    parser.add_argument('--prefix',action='store_true',help='with --replay, also regenerate the starting queue from the six-bit word')
    parser.add_argument('--only-prefix',action='store_true',help='with --replay --prefix, stop after the starting queue and its slices are confirmed')
    parser.add_argument('--mask',type=int,choices=LIVE)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--rounds',type=int,default=10**9)
    parser.add_argument('--first',type=int,default=400000)
    parser.add_argument('--second',type=int,default=4000000)
    args=parser.parse_args()
    if args.scales:
        args.scales.mkdir(parents=True,exist_ok=True)
        return write_scales(args.scales)
    if args.split:
        need(args.mask)
        return split(args.split,args.mask,args.parts)
    if args.summary:
        print('Recorded arithmetic only. Use --replay --prefix for the proof.')
        for k in ([args.mask] if args.mask else LIVE):
            left=sum(summary(p,k) for p in slices(args.summary,k))
            print('Class',k,'total remaining',left,'CLOSED in the record' if not left else 'OPEN')
        return
    folder=args.search or args.replay
    with TemporaryDirectory() as d:
        exe=engine(Path(d),105)
        mat=inflated(build(base))
        version=hashlib.sha256(SOURCE.read_bytes()+SCALES.read_bytes()+
                               bytes.fromhex(fingerprint(mat))).hexdigest()
        todo=[args.mask] if args.mask else list(LIVE)
        if args.replay:
            replay.workers=args.workers
            replay.pool=Pool(args.workers,_init_replay,(str(exe),))
            if args.second_only:
                need(args.mask and not args.prefix)
                a,b=map(int,args.second_only.split(':'))
                out,count,steps=replay_second(args.mask,folder,a,b)
                if args.kids_out:store_state(args.kids_out,[args.mask,folder.name,a,min(b,steps),{str(t):v for t,v in out.items()}])
                print('Class',args.mask,folder.name,'steps',a,'to',min(b,steps),':',count,'second-stage records rechecked',flush=True)
                return
            if args.kids or args.shallow:
                need(args.mask and not args.prefix)
                given=None
                if args.kids:
                    given={}
                    for file in args.kids:
                        kk,name,a,b,rows=load_state(file)
                        need(kk==args.mask and name==folder.name)
                        for t,v in rows.items():
                            need(int(t) not in given)
                            given[int(t)]=v
                    steps=[i+1 for i,line in enumerate(open_log(folder,args.mask)) if line.startswith('["B"')]
                    need(sorted(given)==steps)
                finish(exe,mat,args.mask,folder,given,args.shallow)
                return
            for k in todo:
                tag,log,start=load_state(folder/f'tight{k}.json.gz')
                if args.prefix:
                    need(prefix(exe,mat,k,log,args.workers)==start)
                    print('Class',k,'prefix regenerated from its six-bit word',flush=True)
                parts=slices(folder,k)
                if args.only_prefix:
                    need(args.prefix)
                    print('Class',k,'starting queue of',len(start),'cubes confirmed in',len(parts),'part(s)',flush=True)
                    continue
                for p in parts:finish(exe,mat,k,p)
            return
        with Pool(args.workers,_init_search,(str(folder),str(exe))) as pool:
            for k in todo:
                tag,log,start=load_state(folder/f'tight{k}.json.gz')
                left=advance(exe,mat,pool,State(folder,k,version),start,args.workers,args.rounds,args.first,args.second)
                print('Class',k,'CLOSED from the saved queue' if not left else 'open cubes %d'%left,flush=True)

if __name__=='__main__':main()
