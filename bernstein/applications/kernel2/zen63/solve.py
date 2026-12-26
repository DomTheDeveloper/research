"""Resumable class 63 solver. Its quotient ledger is separate from all kernel2 ledgers."""
import argparse, os, subprocess, multiprocessing as mp, tempfile, json, hashlib, time, sys
from pathlib import Path
from plan63 import groups, tasks, verify_standard, check, HOME, DIGEST, records, smaller
FAST=HOME/'bin'/'fast'
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def binding(mode):
    files=[FAST]+sorted(HOME.glob('*.py'))+[HOME/'inputs.sha256']
    return hashlib.sha256((DIGEST+mode+''.join(map(sha,files))).encode()).hexdigest()
def keep(words):
    return words if mode=='direct' else [s for s in words if smaller(s) is None]
def solve(key):
    start=time.monotonic()
    words=table[key]
    live=keep(words)
    o=dict(group=key,leaves=len(words),omitted=len(words)-len(live),visits=0,cpu_ns=0,wall_ns=0,
           binding=identity,method='symmetry')
    with tempfile.TemporaryDirectory() as tmp:
        gram=Path('G0.bin')
        if live and key[0]=='r':
            cube,rec,*_=ref[int(key[1:])]
            if rec[0]=='lmi':
                check(records.build_record(cube,rec)==('lmi',True),'LMI',key)
                o['method']='lmi'
                live=[]
            else:
                gram=Path(tmp)/'gram'
                o['gram_sha256']=records.gram_file(cube,rec,gram)
        if live:
            o['method']='projection'
            o['gram_sha256']=sha(gram)
            if key in save:
                inputs=HOME/'inputs'
                inputs.mkdir(exist_ok=True)
                (inputs/(key+'.bin')).write_bytes(gram.read_bytes())
                (inputs/(key+'.in')).write_bytes(tasks(live))
            queue=live
            rounds=0
            while queue:
                rounds+=1
                check(rounds<=1024,'unresolved residuals',key)
                inp=tasks(queue)
                p=subprocess.run([FAST,gram],input=inp,capture_output=True,check=True)
                it=iter(p.stdout.splitlines())
                stamps=p.stderr.splitlines()
                check(len(stamps)==len(queue),'timers',key)
                pending=[]
                for i,word in enumerate(queue):
                    tag,tid,v,st,depth,n=next(it).split()
                    check(tag==b'R' and int(tid)==i and int(v)>0 and 0<=int(depth)<=153,'protocol',key)
                    check((int(st)==0 and int(n)==0) or (int(st)==1 and 0<int(n)<=153),
                          'abort or undischarged word',key,word,st)
                    clock,ci,c,w=stamps[i].split()
                    check(clock==b'NS' and ci==tid and min(int(c),int(w))>=0,'clock')
                    o['visits']+=int(v)
                    o['cpu_ns']+=int(c)
                    o['wall_ns']+=int(w)
                    for _ in range(int(n)):
                        t,r=next(it).split()
                        r=r.decode('ascii')
                        check(t==b'r' and len(r)==153 and set(r)<=set('01*')
                              and r!=word and all(a=='*' or a==b for a,b in zip(word,r)),'bad residual')
                        pending.append(r)
                check(next(it,None) is None,'trailing output')
                queue=pending
    o['elapsed_s']=time.monotonic()-start
    return o
def main():
    global table,ref,mode,identity,save
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode',choices=['direct','orbit'],default='orbit')
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--groups',nargs='+')
    ap.add_argument('--save-inputs',action='store_true',help='Export only specified direct groups for benchmarks')
    ap.add_argument('--output',type=Path,default=HOME/'run')
    args=ap.parse_args()
    for k in ('KERNEL2_H','KERNEL2_TRACE'): os.environ.pop(k,None)
    mode=args.mode
    save=set(args.groups or []) if args.save_inputs else set()
    check(not args.save_inputs or (save and mode=='direct'),'export requires direct groups')
    check(1<=args.workers<=len(os.sched_getaffinity(0)),'workers')
    identity=binding(mode)
    verify_standard()
    ref,table=groups()
    print('Verified standard data and partition',DIGEST,flush=True)
    dest=args.output/mode/identity
    dest.mkdir(parents=True,exist_ok=True)
    done=set()
    for p in dest.glob('*.json'):
        o=json.loads(p.read_text())
        key=p.stem
        check(key==o['group'] and o['binding']==identity and key in table and key not in done,'stale receipt')
        live=keep(table[key])
        check(o['leaves']==len(table[key]) and o['omitted']==len(table[key])-len(live),'stale leaf count')
        method='symmetry' if not live else ('lmi' if key[0]=='r' and ref[int(key[1:])][1][0]=='lmi' else 'projection')
        check(o['method']==method and (o['visits']>=len(live) if method=='projection' else o['visits']==0),'bad receipt')
        done.add(key)
    todo=list(dict.fromkeys(args.groups if args.groups else table))
    check(set(todo)<=set(table),'unknown group')
    todo=[k for k in todo if k not in done or k in save]
    if not args.groups:
        todo.sort(key=lambda k: (bool(keep(table[k])), -ref[int(k[1:])][2] if k[0]=='r' else 0))
    with mp.get_context('fork').Pool(args.workers) as pool:
        for o in pool.imap_unordered(solve,todo,chunksize=1):
            key=o['group']
            tmp=dest/(key+'.'+str(os.getpid())+'.tmp')
            tmp.write_text(json.dumps(o)+'\n')
            tmp.replace(dest/(key+'.json'))
            done.add(key)
            if args.groups or len(done)%100==0: print(len(done),key,o['method'],o['visits'],flush=True)
    print('mode',mode,'accounted for',len(done),'missing',len(table)-len(done),
          'COMPLETE' if done==set(table) else 'PARTIAL',flush=True)
if __name__=='__main__': main()
