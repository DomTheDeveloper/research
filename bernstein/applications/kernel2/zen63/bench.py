"""Prebuilt, identical inputs for each implementation. Each invocation must finish every leaf."""
import argparse, json, os, subprocess, hashlib, sys, random
from pathlib import Path
from statistics import median
here=Path(__file__).resolve().parent
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def run(folder,tag,binary,iteration):
    gram=folder/(tag+'.bin')
    tasks=folder/(tag+'.in')
    rows=tasks.read_bytes()
    inp=rows.splitlines()
    if not inp: raise ValueError('empty tasks')
    p=subprocess.run([here/'bin'/binary,gram],input=rows,capture_output=True,check=True)
    out=p.stdout.splitlines()
    times=p.stderr.splitlines()
    if not len(inp)==len(times)==len(out): raise RuntimeError(p.stdout[:200])
    nv=cpu=wall=depth=0
    for req,res,stamp in zip(inp,out,times):
        _,id,v,status,d,n=res.split()
        hdr,tid,c,w=stamp.split()
        if not (hdr==b'NS' and id==tid==req.split()[0] and status==n==b'0' and int(v)>0):
            raise RuntimeError((res,stamp))
        nv+=int(v); cpu+=int(c); wall+=int(w); depth=max(depth,int(d))
    return dict(group=tag,variant=binary,round=iteration,leaves=len(inp),status='exhausted',
                visits=nv,cpu_ns=cpu,wall_ns=wall,cpu_ns_per_visit=cpu/nv,wall_ns_per_visit=wall/nv,
                maxdepth=depth,tasks_sha256=sha(tasks),gram_sha256=sha(gram))
def main():
    a=argparse.ArgumentParser()
    a.add_argument('groups',nargs='+')
    a.add_argument('--inputs',type=Path,default=here/'inputs')
    a.add_argument('--runs',type=int,default=3)
    a.add_argument('--variants',default='stock,fast')
    args=a.parse_args()
    rng=random.Random(63)
    for k in ('KERNEL2_H','KERNEL2_TRACE'): os.environ.pop(k,None)
    for i in range(args.runs):
        rng.shuffle(args.groups)
        for g in args.groups:
            variants=args.variants.split(',')
            rng.shuffle(variants)
            for v in variants:
                print(json.dumps(run(args.inputs,g,v,i)),flush=True)
if __name__=='__main__': main()
