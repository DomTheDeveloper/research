"""Run the remaining record groups in ascending order of prior workload."""
from pathlib import Path
import sys, os, json, argparse, time
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import solve as s
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--output',type=Path,default=Path('ongoing'))
    args=ap.parse_args()
    for k in ('KERNEL2_H','KERNEL2_TRACE'):os.environ.pop(k,None)
    s.mode='orbit'
    s.save=set()
    s.identity=s.binding(s.mode)
    dest=args.output/s.mode/s.identity
    dest.mkdir(parents=True,exist_ok=True)
    s.verify_standard()
    s.ref,table=s.groups()
    s.table={k:v for k,v in table.items() if k.startswith('r') and s.keep(v)}
    del table
    s.check(len(s.table)==9357,'expected 9357 record groups')
    keys=sorted(s.table,key=lambda key:(s.ref[int(key[1:])][2],key))
    print('input checks passed, record groups',len(keys),'binding',s.identity,flush=True)
    jobs=0
    start=time.monotonic()
    # The default solver runs in descending order. A rolling window bounds any overlap.
    with s.mp.get_context('fork').Pool(args.workers) as pool:
        for i in range(0,len(keys),args.workers*3):
            batch=[key for key in keys[i:i+args.workers*3] if not (dest/(key+'.json')).exists()]
            for o in pool.imap_unordered(s.solve,batch,chunksize=1):
                k=o['group']
                tmp=dest/(k+'.'+str(os.getpid())+'.tmp')
                tmp.write_text(json.dumps(o)+'\n')
                tmp.replace(dest/(k+'.json'))
                jobs+=1
                if jobs%20==0 or jobs<=3:
                    print(jobs,k,o['method'],o['visits'],round(time.monotonic()-start,1),flush=True)
    print('Queue finished. Run audit for coverage.',flush=True)
if __name__=='__main__': main()
