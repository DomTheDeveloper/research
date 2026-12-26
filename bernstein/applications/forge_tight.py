"""Backward error certificate for triangular Bernstein principal minors in degree 22."""
from forge_optimize import *
from itertools import combinations
import zipfile

CERT=base/'forge_tight.json.gz'
SOURCE=base/'forge_tight.cpp'
LIVE=(31,59,63)

def engine(folder,cap=105,scalar=False):
    need(6<=cap<=105)
    exe=folder/('scalar' if scalar else 'packed')
    flags=['-DSCALAR','-DUNCACHED','-fno-tree-vectorize'] if scalar else ['-mprefer-vector-width=512']
    subprocess.run(['g++','-std=c++20','-O3','-march=native','-ffp-contract=off',
                    '-pthread',f'-DCORE_LIMIT={cap}',*flags,str(SOURCE),'-o',str(exe)],check=True)
    return exe

def inflated(mat):
    need(mat.shape==(309,309) and mat.dtype==np.int64)
    result=mat.copy()
    result[np.diag_indices(309)]+=1<<19
    return result

def drain(exe,mat,pending,workers,*,expected=None,restricted=False,state=None,rounds=None):
    """Reconstruct every branch from flags. Only empty queues discharge proof obligations."""
    queue=deque(pending)
    log=[]
    width,budget=(1800,15000) if restricted else (1200,5000)
    if state:
        tag,file=state
        if file.exists():
            saved,log,items=load_state(file)
            need(saved==tag and expected is None and len(items)==len(set(items)))
            need(all(len(s) in (153,210) and set(s)<=set('01*') and s[:6]==pending[0][:6] for s in items))
            queue=deque(items)
    before=len(log)
    visits=sum(r[1]for r in log)
    exact=None
    while queue and (rounds is None or len(log)-before<rounds):
        if len(queue[0])==210:
            if exact is None:exact=exact_matrix(),json.load(open(base/'forge22.json'))[0]
            n=1
            z=exact_step(queue.popleft(),*exact)
            v=1
        else:
            block=[]
            while queue and len(block)<width and len(queue[0])==153:block.append(queue.popleft())
            n=len(block)
            v,parts=drain_batch(exe,mat,block,workers,budget)
            z=[s if '*' in s else s+'*'*57 for part in parts for s in part]
        item=[n,v,len(z),digest(z)]
        if expected is not None:need(len(log)<len(expected) and item==expected[len(log)])
        log.append(item)
        queue.extend(z)
        visits+=v
        if len(log)%50==0 or not queue or len(log)-before==rounds:
            if state:store_state(file,[tag,log,list(queue)])
            print('Batches',len(log),'visits',visits,'pending',len(queue),flush=True)
    if expected is not None:need(log==expected and not queue)
    return log,list(queue)

def check_rows(log,n,cap):
    for j,v,o,h in log:
        need(0<j<=n and 0<=v<=j*cap and o>=0 and len(h)==64)
        n+=o-j
    need(n==0)

def summary(a,prev):
    prefix=a['prefix']
    hist=prev['partial27'][1]
    need(prev['partial27'][0]==prefix[:1000] and len(prefix)==2550)
    n=balance(1,prefix)
    check_rows(a['finish'],n,5000)
    print('Class 27 prefix visits',sum(t[2]for t in prefix),'pending',n)
    print('Rechecked',sum(r[0]for r in a['finish']),'tasks in',len(a['finish']),'batches')
    print('Additional split visits',sum(r[1]for r in a['finish']),'remaining 0')
    words=[i for i in range(64)if i.bit_count()>=5]
    orbit=lambda k:min(sum(((k>>(i+j))&1)<<(p[i]+j)for i in range(3)for j in (0,3))for p in permutations(range(3)))
    need(set(LIVE)==set(ROOTS)-{27}-set(map(int,prev['closed'])))
    need(words==[k for k in range(64)if orbit(k) in LIVE])
    need(all(k&((1<<i)|(1<<j))for i,j in combinations(range(6),2)for k in words))
    print('Remaining classes',*LIVE,'closed words',64-len(words),'of 64')
    print('All 15 deletions verified. Six-coordinate distance at least 5.')
    print('Prior families removed',sum(r[2]for r in hist),'left',360168780-sum(r[2]for r in hist))
    print('Alternative families left',sum(prev['frontier'][str(k)][1]for k in LIVE))
    rows,g,_,_=load_state(base/'forge22.json.gz')
    (_,_,main),(_,_,removed)=load_state(base/'joint22.json.gz')
    h=Counter({(i,j):x for i,j,x in main})
    for i,j,x in removed:h[i,j]-=x
    weights=reps()
    for k,s in ([(r[0],v)for r,v in zip(rows,g,strict=True)]+
                [(int(k),v)for k,v in prev['subtract'].items()]+[(27,hist)]):
        for d,b,m in s:h[d,b]-=m*weights[k]
    need(min(h.values())>=0)
    E=[sum(m*comb(105-d,i-b)for (d,b),m in h.items() if 0<=i-b<=105-d)
       if (44 if 'limited' in a else 42)<=i<=101 else 0 for i in range(106)]
    count=sum(E)
    print('Core upper bound',count,'of',2**105)
    print('Coverage %d.%012d percent rounded down'%divmod((2**105-count)*10**14//2**105,10**12))
    low=51
    if 'limited' in a:
        check_rows(a['limited'],3,15000)
        print('K3 ceiling 43 visits',sum(r[1]for r in a['limited']),'pending 0')
        low=53
    sizes=[sum(E[i]*comb(105,k-i)for i in range(106)if 9<=k-i<=105)
           if low<=k<=197 else 0 for k in range(211)]
    print('Possible interior sizes',low,'through 197. Unique radius',(low-1)//2)
    print('Below one in 10^17 through',next(i for i,v in enumerate(sizes)if v*10**17>=comb(210,i))-1)

def verify(a,prev,folder,workers,scalar,state=None):
    raw=build(base)
    prefix=a['prefix']
    if state is None:
        _,p=search(compile_engine(folder,105),raw,[27],105,workers,expected=prefix,rounds=len(prefix))
    else:
        with zipfile.ZipFile(state)as z:
            tag,log,p=json.loads(gzip.decompress(z.read('ongoing/class27-limit105.json.gz')))
        need(tag==[[27],105,fingerprint(raw)] and log==prefix)
        print('Checking tail only. Prefix taken from checkpoint.')
    need(len(p)==balance(1,prefix) and digest(p)==a['pending_sha'])
    mat=inflated(raw)
    drain(engine(folder,105,scalar),mat,p,workers,expected=a['finish'])
    if state is None and 'limited' in a:
        drain(engine(folder,43,scalar),mat,[root(k)for k in LIVE],workers,restricted=True,expected=a['limited'])
    print('All requested batch checks passed.')

def stress(folder,workers,scalar):
    # Heuristic only. Never use a floating pivot to certify a determinant.
    exe=folder/'stress'
    subprocess.run(['g++','-O3','-march=native','-std=c++20','-ffp-contract=fast',
                    '-mprefer-vector-width=512',str(base/'forge_stress.cpp'),'-o',str(exe)],check=True)
    M=exact_matrix()
    data=np.array(M,dtype=float)[np.ix_(ORDER,ORDER)]/float(22**22)
    data=np.pad(data,((0,0),(0,6))).tobytes()
    kernel=engine(folder,105,scalar)
    mat=inflated(build(base))
    for k in LIVE:
        lines=subprocess.check_output([str(exe),'1200',str(k),str(k)],input=data).decode().splitlines()
        trials=[s.split()for s in lines]
        need(len(trials)==1200)
        for i,(j,mask,anchor,value,_,_,s)in enumerate(trials):
            need(i==int(j) and int(mask)==k and len(s)==210 and set(s)<=set('01') and
                 s[:6]==root(k)[:6] and 0<=int(anchor)<6 and s[int(anchor)]=='1')
            need(np.isfinite(float(value)))
        v,r=drain_batch(kernel,mat,[s[-1][:105]+'*'*48 for s in trials],workers,2000)
        print('Word',k,'starts',len(trials),'uncertified core extensions',sum(bool(x)for x in r),
              'split visits',v,flush=True)
        for row in sorted(trials,key=lambda x:float(x[3])):
            _,_,anchor,score,_,_,s=row
            if row!=min(trials,key=lambda x:float(x[3])) and float(score)>0:break
            t=ORDER[int(anchor)]
            I=[ORDER[i]for i,x in enumerate(s)if x=='1']
            def det(J):return int(fmpz_mat([[M[i][j]for j in J]for i in J]).det())
            num=det(I)
            den=det([i for i in I if i!=t])*M[t][t]
            if min(num,den)<=0:raise ArithmeticError('Inspect '+s+' anchor '+anchor)
            print('Exact signs + +, order',len(I),'anchor',P[t],'normalized pivot',num/den)
        need(not any(r))

def schur(output):
    """Form integer multiples of all three Schur complements and test the determinant identity."""
    M=exact_matrix()
    def block(I,J):return fmpz_mat([[M[i][j]for j in J]for i in I])
    F=ORDER[6:]
    need(len(F)==204 and sorted(ORDER)==list(range(210)))
    output.mkdir(parents=True,exist_ok=False)
    for k in LIVE:
        I=[ORDER[i]for i in range(6)if k>>i&1]
        B=block(I,I)
        det=B.det()
        R=block(I,F)
        X,d=B.solve(R).numer_denom()
        need(det>0 and d>0 and B*X==R*d)
        S=block(F,F)*d-block(F,I)*X
        need(all(S[i,i]>0 for i in range(204)))
        for j in ([0],[203],range(10),range(0,204,7),range(0,204,2),range(204)):
            J=I+[F[t]for t in j]
            a=block(J,J).det()
            b=fmpz_mat([[S[h,l]for l in j]for h in j]).det()
            need(a*d**len(j)==det*b)
            if a<=0:raise ArithmeticError('Nonpositive on '+str([P[i]for i in J]))
        obj=dict(fixed=[P[i]for i in I],free=[P[i]for i in F],scale=int(d)*22**22,
                 matrix=[[int(v)for v in row]for row in S.tolist()])
        f=output/f'word{k}.json.gz'
        store_state(f,obj)
        need(load_state(f)['matrix']==obj['matrix'])
        print('Word',k,'order 204, positive multiplier, six exact identities passed.')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--stress',action='store_true')
    mode.add_argument('--schur',type=Path)
    mode.add_argument('--summary',action='store_true')
    mode.add_argument('--replay',action='store_true')
    mode.add_argument('--tail',type=Path,help='Check just the finish from the specified archived ZIP')
    mode.add_argument('--search',type=Path)
    parser.add_argument('--mask',type=int,choices=LIVE)
    parser.add_argument('--scalar',action='store_true')
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--batches',type=int,default=10)
    parser.add_argument('--exhaust',action='store_true')
    args=parser.parse_args()
    need(1<=args.workers<=16 and args.batches>0)
    need(args.search or (not args.mask and not args.exhaust))
    prev=read_archive()
    a=load_state(CERT)
    if args.summary:
        print('Archived arithmetic only. Use --replay to reconstruct the trees.')
        summary(a,prev)
        return
    with TemporaryDirectory() as d:
        folder=Path(d)
        if args.schur:return schur(args.schur)
        if args.stress:return stress(folder,args.workers,args.scalar)
        if args.search is None:
            verify(a,prev,folder,args.workers,args.scalar,args.tail)
            summary(a,prev)
            return
        exe=engine(folder,105,args.scalar)
        mat=inflated(build(base))
        version=hashlib.sha256((base/'forge_tight.py').read_bytes()+SOURCE.read_bytes()+
                               bytes.fromhex(fingerprint(mat))).hexdigest()
        args.search.mkdir(parents=True,exist_ok=True)
        pending=[args.mask] if args.mask else list(LIVE)
        while pending:
            live=[]
            for k in pending:
                f=args.search/f'tight{k}.json.gz'
                print('Class',k,flush=True)
                _,p=drain(exe,mat,[root(k)],args.workers,state=([k,version],f),rounds=args.batches)
                if p:live.append(k)
            print('Open in this run',live,flush=True)
            if not args.exhaust:break
            pending=live

if __name__=='__main__':main()
