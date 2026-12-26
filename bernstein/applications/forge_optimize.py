"""Degree-22 search from six-bit roots, with a separate cardinality mode."""
from collections import deque
from forge22 import *
from functools import cache

ROOTS=(15,27,31,57,59,63)
SRC=base/'forge_optimize.cpp'
DATA=base/'forge_optimize.json.gz'

def compile_engine(folder,limit,flags=(),name='engine'):
    need(1<=limit<=105)
    exe=folder/name
    args=['g++','-O3','-march=native','-std=c++20','-pthread',
          '-mprefer-vector-width=512','-ffp-contract=off',f'-DCORE_LIMIT={limit}']
    subprocess.run([*args,*flags,str(SRC),'-o',str(exe)],check=True)
    return exe

@cache
def root(k):
    need(k in reps())
    return ''.join(str((k>>i)&1) for i in range(6))+'*'*147

def digest(children):
    return hashlib.sha256(''.join(children).encode('ascii')).hexdigest()

def store_state(path,value):
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_bytes(gzip.compress(json.dumps(value,separators=(',',':')).encode(),compresslevel=1,mtime=0))
    tmp.replace(path)

def load_state(path):
    return json.loads(gzip.decompress(path.read_bytes()))

def fingerprint(mat):
    return hashlib.sha256(mat.tobytes()+SRC.read_bytes()+(base/'forge22.py').read_bytes()
                          +Path(__file__).read_bytes()).hexdigest()

def search(exe,mat,keys,limit,workers,*,state=None,rounds=None,expected=None,save_every=10):
    """Use complete buckets. An unfinished budgeted child goes back into the queue."""
    need(len(keys)==len(set(keys))>0 and 1<=workers<=16 and 1<=limit<=105)
    need(rounds is None or rounds>=0)
    tag=[list(keys),limit,fingerprint(mat)]
    a=deque(map(root,keys))
    ledger=[]
    if state and state.exists():
        need(expected is None)
        ident,ledger,pending=load_state(state)
        need(ident==tag and len(pending)==len(set(pending)))
        need(all(len(s) in (153,210) and set(s)<=set('01*') and
                 any(s.startswith(root(k)[:6])for k in keys)for s in pending))
        a=deque(pending)
    n=sum(t[2]for t in ledger)
    count=0
    exact=None
    while a and (rounds is None or count<rounds):
        if expected is not None:need(len(ledger)<len(expected))
        if len(a[0])==210:
            if exact is None:
                exact=exact_matrix(),json.loads((base/'forge22.json').read_text())[0]
            z=exact_step(a.popleft(),*exact)
            v=amount=1
            budget=0
        else:
            amount=2000 if limit<105 else 800
            batch=[]
            while a and len(batch)<amount and len(a[0])==153:batch.append(a.popleft())
            amount=len(batch)
            if limit<105:budget=12000 if amount>40 else 2500
            else:budget=30000 if amount>60 else (4000 if n<500000 else 16000)
            v,parts=drain_batch(exe,mat,batch,workers,budget)
            z=[s if '*' in s else s+'*'*57 for part in parts for s in part]
            need(all(s[:105].count('1')<=limit for s in z))
        item=[budget,amount,v,len(z),digest(z)]
        if expected is not None:
            need(item==expected[len(ledger)])
        ledger.append(item)
        a.extend(z)
        n+=v
        count+=1
        if count%save_every==0 or not a or count==rounds:
            if state:store_state(state,[tag,ledger,list(a)])
            print('classes',*keys,'ceiling',limit,'batches',len(ledger),
                  'visits',n,'pending',len(a),flush=True)
    if expected is not None:need(ledger==expected and (rounds is not None or not a))
    return ledger,list(a)

def reduced_frontier(exe,mat,k,workers,*,records=None):
    """Stop a returned task as soon as it fixes at least 31 positions."""
    need(k in ROOTS)
    a=deque([root(k)])
    out=[]
    log=[]
    while a:
        batch=[a.popleft()for _ in range(min(len(a),4096))]
        v,r=drain_batch(exe,mat,batch,workers,128)
        children=[s for c in r for s in c]
        row=[len(batch),v,len(children),digest(children)]
        if records is not None:need(len(log)<len(records) and row==records[len(log)])
        log.append(row)
        for child in children:
            if child.count('*')<=122:out.append(child)
            else:a.append(child)
    need(records is None or records==log)
    need(len(out)==len(set(out)))
    return out,log

def export_frontier(a,folder,mat,workers,dest=None):
    exe=compile_engine(folder,105)
    if dest is not None:dest.mkdir(parents=True,exist_ok=True)
    total=0
    for key,(log,count,sha) in a['frontier'].items():
        out,_=reduced_frontier(exe,mat,int(key),workers,records=log)
        need(len(out)==count and digest(out)==sha)
        if dest is not None:
            # Each row represents one independent principal-minor problem.
            with gzip.open(dest/f'frontier-{key}.txt.gz','xt') as f:
                for cube in out:print(cube,file=f)
        print('class',key,'families',count,'visits',sum(r[1]for r in log),flush=True)
        total+=count
    print('Total representative families',total,'maximum free interior positions',179)


@cache
def mirror(k):
    for flip in ((1,0,2),(0,2,1),(2,1,0)):
        perm=[C.index(P.index(tuple(P[j][i]for i in flip)))for j in C]
        if root(k)==''.join(root(k)[i]for i in perm):
            need(all(perm[perm[i]]==i for i in range(153)))
            return perm
    raise ArithmeticError('No nontrivial reflection fixes this word')

def reflected_pairs(src,k):
    """One representative of each compatible pair in a full root frontier."""
    perm=mirror(k)
    need(all(len(s)==153 and s.startswith(root(k)[:6])for s in src))
    forbidden=[[0,0]for _ in C]
    for i,s in enumerate(src):
        bit=1<<i
        for j,c in enumerate(s):
            if c!='*':forbidden[j][1-int(c)]|=bit
    # Pair i,j is interchanged with j,i under reflection.
    for i,s in enumerate(src):
        live=(1<<len(src))-(1<<i)
        for j,c in enumerate(s):
            if c!='*':live&=~forbidden[perm[j]][int(c)]
            if not live:break
        while live:
            bit=live&-live
            live-=bit
            t=src[bit.bit_length()-1]
            yield ''.join(c if c!='*'else t[perm[j]] for j,c in enumerate(s))


def finish_pairs(exe,mat,src,k,workers,expected):
    pairs=list(reflected_pairs(src,k))
    count,sha,log=expected
    need(len(pairs)==len(set(pairs))==count and digest(pairs)==sha)
    print('Reflected pairs',count,'for',k,flush=True)
    a=deque(pairs)
    for row in log:
        need(a)
        batch=[a.popleft() for _ in range(min(1000,len(a)))]
        visits,children=drain_batch(exe,mat,batch,workers,6000)
        z=[s for t in children for s in t]
        need(all('*'in s for s in z) and row==[6000,len(batch),visits,len(z),digest(z)])
        a.extend(z)
    need(not a)
    print('Reflected visits',sum(t[2]for t in log),'pending',len(a),flush=True)

def balance(count,log):
    for budget,amount,visits,out,sha in log:
        need(0<amount<=count and 0<=visits<=budget*amount and out>=0 and len(sha)==64)
        count+=out-amount
    return count

def read_archive():
    archive=load_state(DATA)
    rows,_,_,_=load_state(base/'forge22.json.gz')
    need(set(ROOTS)==set(reps())-{r[0]for r in rows})
    need(1<=archive['ceiling']<105 and set(map(int,archive['closed']))<=set(ROOTS))
    need(set(archive['closed'])==set(archive['subtract']))
    need(set(map(int,archive['frontier']))==set(ROOTS)-set(map(int,archive['closed'])))
    need(set(archive['reflection'])==set(archive['closed']))
    need(balance(len(ROOTS),archive['low'])==0)
    for k,prefix in archive['closed'].items():
        n,sha,log=archive['reflection'][k]
        need(balance(1,prefix)>0 and len(sha)==64 and balance(n,log)==0)
    return archive

def pair_audit(pending):
    """Compare two independent descriptions of the unresolved words and all two-point deletions."""
    from itertools import combinations
    def orbit(k):
        return min(sum(((k>>(i+j))&1)<<(p[i]+j)for i in range(3)for j in (0,3))
                   for p in permutations(range(3)))
    words=[k for k in range(64) if orbit(k) in pending]
    need(len(words)==10)
    need(words==[k for k in range(64) if ((k>>3)&k).bit_count()>=2])
    deletions=[]
    for i,j in combinations(range(6),2):
        hit=all(k & ((1<<i)|(1<<j)) for k in words)
        need(hit==(i%3!=j%3))
        if hit:deletions.append((i,j))
    need(len(deletions)==12 and min(k.bit_count()for k in words)==4)
    print('All 64 words checked, 12 sufficient two-point deletions, minimum six-position distance 4')

def projected(src):
    need(all(len(t)==153 and t[:6]==root(27)[:6]for t in src))
    # Each distinct projection is a cube on K3. Count overlaps conservatively.
    cubes={t[:105]for t in src}
    h=Counter((s.count('1'),s.count('*')) for s in cubes)
    return [len(src),digest(src),len(cubes),[[b,f,n]for (b,f),n in sorted(h.items())]]

def refine27(archive,h,E):
    prefix,old,(before,sha,count,hist)=archive['partial27']
    need(balance(1,prefix)==before and sum(n for _,_,n in hist)==count<=before)
    need(all(0<=b<=105-f<=105 and n>0 for b,f,n in hist))
    need(len(sha)==64 and reps()[27]==3)
    need(len({(d,b)for d,b,_ in old})==len(old))
    need(all(0<=b<=d<=105 and 0<3*n<=h[d,b]for d,b,n in old))
    for i in range(23,102):
        prior=sum(n*comb(105-d,i-b) for d,b,n in old if 0<=i-b<=105-d)
        upper=sum(n*comb(f,i-b) for b,f,n in hist if 0<=i-b<=f)
        E[i]-=3*max(0,prior-upper)
        need(E[i]>=0)
    print('Class 27 remains open after',sum(t[2]for t in prefix),'visits and',len(prefix),'batches')
    print('Class 27 pending',before,'distinct projected cubes',count)
    print('Class 27 per-word upper count before size cuts',sum(n<<f for b,f,n in hist),'of',2**99)

def account(archive):
    rows,g,outer,dual=load_state(base/'forge22.json.gz')
    (_,_,main),(_,_,removed)=load_state(base/'joint22.json.gz')
    h=Counter({(i,j):x for i,j,x in main})
    for i,j,x in removed:h[i,j]-=x
    w=reps()
    cubes=379860186
    for new,groups in [(False,[(row[0],sub) for row,sub in zip(rows,g,strict=True)]),
                       (True,[(int(k),s) for k,s in archive['subtract'].items()])]:
        for k,sub in groups:
            for d,b,n in sub:
                need(0<=b<=d<=105 and n>0)
                h[d,b]-=n*w[k]
                if new:cubes-=n
        need(min(h.values())>=0)
        E=[sum(x*comb(105-d,j-b)for (d,b),x in h.items() if 0<=j-b<=105-d)
           if 23<=j<=101 else 0 for j in range(106)]
        if not new:need(sum(E)==7134563566196480069691790)
    refine27(archive,h,E)
    L=archive['ceiling']
    E[:L+1]=[0]*(L+1)
    m=sum(E)
    low=L+1+len(outer[0][0])
    high=210-len(dual[0])
    B=[sum(E[i]*comb(105,k-i)for i in range(106) if 9<=k-i<=105)
       if low<=k<=high else 0 for k in range(211)]
    end=next((k for k,x in enumerate(B) if x*10**17>=comb(210,k)),211)-1
    total=sum(v[2]for v in archive['low'])
    print('Core ceiling',L,'visits',total)
    for k,log in archive['closed'].items():
        visits=sum(v[2]for v in log)
        print('Complete class',k,'prefix visits',visits,'old families',sum(n for d,b,n in archive['subtract'][k]))
        pairs,sha,finish=archive['reflection'][k]
        print('Prefix pending',balance(1,log),'reflected pairs',pairs,'reflected visits',sum(v[2]for v in finish),'pending',balance(pairs,finish))
        total+=visits+sum(v[2]for v in finish)
    pending=sorted(set(ROOTS)-set(map(int,archive['closed'])))
    print('Remaining classes',pending)
    pair_audit(pending)
    print('Representatives closed',20-len(pending),'words covered',64-sum(w[k]for k in pending))
    print('Visits in alternative reduction',sum(r[1]for t in archive['frontier'].values()for r in t[0]))
    print('Visits for size and class bounds',total+sum(t[2]for t in archive['partial27'][0]))
    print('Old families remaining before size cuts',cubes)
    print('Alternative reduction',sum(t[1] for t in archive['frontier'].values()),'families of order at most 179')
    print('Possible interior size',low,'through',high,'unique radius',(low-1)//2)
    print('Core upper count',m,'of',2**105)
    pct=(2**105-m)*10**14//2**105
    print('Coverage percent rounded down','%d.%012d'%divmod(pct,10**12))
    print('Fixed interior sizes below one in 10^17 through',end)
    if end<210:print('Last passing upper fraction',float(Fraction(B[end],comb(210,end))))
    return low,high,cubes,m,pct,end,pending

def replay(a,folder,mat,workers,recount=False):
    low=a['ceiling']
    exe=compile_engine(folder,low)
    search(exe,mat,ROOTS,low,workers,expected=a['low'])
    exe=compile_engine(folder,105)
    if recount:
        old=folder/'prior'
        subprocess.run(['g++','-std=c++20','-O3','-march=native','-ffp-contract=off',
                        str(base/'joint22.cpp'),'-o',str(old)],check=True)
        matrix=inputs(base)
        prefixes={tuple(t):s for t,s,_ in load_state(base/'frontier22.json.gz')}
        prior.workers=workers
    for k,log in a['closed'].items():
        _,src=search(exe,mat,[int(k)],105,workers,expected=log,rounds=len(log))
        finish_pairs(exe,mat,src,int(k),workers,a['reflection'][k])
        if recount:need(prior(old,matrix,int(k),prefixes)==a['subtract'][k])

    prefix,old27,stats=a['partial27']
    _,src=search(exe,mat,[27],105,workers,expected=prefix,rounds=len(prefix))
    need(projected(src)==stats)
    if recount:need(prior(old,matrix,27,prefixes)==old27)

def paired_matrix():
    """Integer multiple of the Schur complement forcing the pairs at positions 2 and 3."""
    fixed=[C[i] for i in (0,1,3,4)]
    free=[i for i in ORDER if i not in fixed]
    need([P[i]for i in fixed]==[(5,5,12),(5,12,5),(6,6,10),(6,10,6)])
    M=exact_matrix()
    def block(a,b):return fmpz_mat([[M[i][j]for j in b]for i in a])
    B=block(fixed,fixed)
    det=B.det()
    need(det>0 and len(free)==206)
    R=block(fixed,free)
    X,d=B.solve(R).numer_denom()
    need(d>0 and B*X==R*d)
    S=block(free,free)*d-block(free,fixed)*X
    need(all(S[i,i]>0 for i in range(206)))
    return S,free,d,det

def check_paired(index_sets,output=None):
    S,free,d,det=paired_matrix()
    fixed=[C[i]for i in (0,1,3,4)]
    M=exact_matrix()
    for ids in index_sets:
        need(len(set(ids))==len(ids) and all(0<=i<206 for i in ids))
        idx=fixed+[free[i]for i in ids]
        full=fmpz_mat([[M[i][j]for j in idx]for i in idx]).det()
        reduced=fmpz_mat([[S[i,j]for j in ids]for i in ids]).det() if ids else 1
        need(full*d**len(ids)==det*reduced)
        print('Orders',len(ids),len(idx),'determinant sign',int(full>0)-int(full<0))
        if full<=0:raise ArithmeticError('Nonpositive on '+str([P[i]for i in idx]))
    print('Exact Schur identities checked',len(index_sets))
    if output is not None:
        obj=dict(fixed=[P[i]for i in fixed],free=[P[i]for i in free],
                 scale=int(d)*22**22,matrix=[[int(v)for v in row]for row in S.tolist()])
        with gzip.open(output,'xt')as f:json.dump(obj,f,separators=(',',':'))
        need(load_state(output)['matrix']==obj['matrix'])
        print('Wrote integer matrix, order 206. Positivity still open.')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--paired',type=Path,help='Write the exact order-206 reduction to a new .json.gz file')
    mode.add_argument('--minor',type=int,nargs='*',help='Test a zero-based index set in the order-206 reduction')
    mode.add_argument('--summary',action='store_true')
    mode.add_argument('--export',type=Path,help='Regenerate the alternative reduction into a fresh directory')
    mode.add_argument('--replay',action='store_true')
    mode.add_argument('--search',type=Path,help='Working directory for resumable searches')
    parser.add_argument('--account',action='store_true',help='Also reconstruct the credited old families during replay')
    parser.add_argument('--reflect',action='store_true',
        help='Once, intersect an existing unfurled 153-flag queue with its mirror in a separate file')
    parser.add_argument('--mask',type=int,choices=ROOTS)
    parser.add_argument('--limit',type=int,default=105,help='Maximum selected K3 count. 105 is unrestricted.')
    parser.add_argument('--batches',type=int,default=10)
    parser.add_argument('--exhaust',action='store_true')
    parser.add_argument('--workers',type=int,default=8)
    args=parser.parse_args()
    a=read_archive()
    need(not args.account or args.replay)
    need(args.search or (args.mask is None and args.limit==105 and not args.exhaust))
    need(not args.reflect or (args.search and args.mask is not None))
    if args.paired or args.minor is not None:
        cases=[[],[0],[1],[0,1],[2,20,35,131],[5,12,68,92,145,163],list(range(206))]
        check_paired(cases if args.paired else [args.minor],args.paired)
        return
    if args.summary:
        print('Arithmetic only. Run --replay --account to regenerate the new proofs.')
        account(a)
        return
    with TemporaryDirectory() as d:
        folder=Path(d)
        mat=build(base)
        if args.export:
            export_frontier(a,folder,mat,args.workers,args.export)
            return
        if args.replay:
            export_frontier(a,folder,mat,args.workers)
            replay(a,folder,mat,args.workers,args.account)
            account(a)
            return
        out=args.search
        out.mkdir(parents=True,exist_ok=True)
        exe=compile_engine(folder,args.limit)
        remaining=sorted(set(ROOTS)-set(map(int,a['closed']))) if args.mask is None else [args.mask]
        need(args.batches>=0 and (not args.exhaust or args.batches>0))
        while remaining:
            live=[]
            for k in remaining:
                f=out/f'class{k}-limit{args.limit}.json.gz'
                if args.reflect:
                    parent=f
                    f=out/f'reflection{k}-limit{args.limit}.json.gz'
                    if not f.exists():
                        tag,_,src=load_state(parent)
                        need(tag==[[k],args.limit,fingerprint(mat)])
                        need(len(src)==len(set(src)) and all(set(t)<=set('01*')for t in src))
                        merged=list(reflected_pairs(src,k))
                        need(len(merged)==len(set(merged)))
                        print('Reflection',k,'input',len(src),digest(src),'output',len(merged),digest(merged))
                        store_state(f,[tag,[],merged])
                _,pending=search(exe,mat,[k],args.limit,args.workers,state=f,rounds=args.batches)
                if pending:live.append(k)
            print('Unfinished at ceiling',args.limit,live,flush=True)
            if not args.exhaust:break
            remaining=live
if __name__=='__main__':main()
