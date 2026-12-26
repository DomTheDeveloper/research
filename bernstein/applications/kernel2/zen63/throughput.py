"""One pool of persistent workers. All given leaves must close with no residuals."""
from pathlib import Path
import os, queue, random, time, sys, threading, subprocess, json, argparse, hashlib
HOME=Path(__file__).resolve().parent

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,default=HOME/'inputs')
    ap.add_argument('--binary',default='fast',choices=['stock','fast','same'])
    ap.add_argument('--workers',type=int,default=9)
    ap.add_argument('groups',nargs='+')
    args=ap.parse_args()
    if len(set(args.groups))!=len(args.groups): raise ValueError('duplicates')
    for k in ('KERNEL2_H','KERNEL2_TRACE'): os.environ.pop(k,None)
    work=queue.Queue()
    tasks=[]
    for tag in args.groups:
        gram=args.inputs/(tag+'.bin')
        if not gram.is_file() or len(str(gram).split())!=1: raise ValueError(gram)
        for line in (args.inputs/(tag+'.in')).read_text().splitlines():
            tid,s,b=line.split()
            tasks.append((tag+'_'+tid,s,b,str(gram)))
    random.Random(63).shuffle(tasks)
    for row in tasks: work.put(row)
    def worker(proc):
        while True:
            try: tid,s,b,g=work.get_nowait()
            except queue.Empty: return
            proc.stdin.write(f'{tid} {s} {b} {g}\n')
            proc.stdin.flush()
            t=proc.stdout.readline().split()
            stamp=proc.stderr.readline().split()
            if len(t)!=6 or t[:2]!=['R',tid] or t[3]!='0' or t[5]!='0' or stamp[:2]!=['NS',tid]:
                raise RuntimeError((tid,t,stamp))
            out.append([tid,int(t[2]),int(stamp[2]),int(stamp[3])])
    out=[]
    procs=[]
    cpus=sorted(os.sched_getaffinity(0))
    if not tasks or not 1<=args.workers<=len(cpus): raise ValueError('tasks or CPU count')
    start=time.monotonic_ns()
    for cpu in cpus[:args.workers]:
        p=subprocess.Popen([HOME/'bin'/args.binary,tasks[0][-1]],stdin=subprocess.PIPE,
                            stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        os.sched_setaffinity(p.pid,{cpu})
        procs.append(p)
    th=[threading.Thread(target=worker,args=(p,)) for p in procs]
    for t in th:t.start()
    for t in th:t.join()
    for p in procs:
        p.stdin.close()
        if p.wait()!=0:raise RuntimeError('child error')
    elapsed=time.monotonic_ns()-start
    if sorted(x[0] for x in out)!=sorted(x[0] for x in tasks): raise RuntimeError('missing tasks')
    n=sum(x[1] for x in out)
    print(json.dumps(dict(variant=args.binary,workers=args.workers,groups=args.groups,elapsed_ns=elapsed,
                          visits=n,wall_ns_per_visit=elapsed/n,cpu_ns=sum(x[2] for x in out),
                          leaves=len(out),results=sorted(out))))
if __name__=='__main__':main()
