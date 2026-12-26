"""Merge orbit receipts strictly. Fresh proof work is required for all retained leaves."""
import os, sys, json, gzip, hashlib, re, argparse, collections
from pathlib import Path
HOME=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HOME))
import solve
from plan63 import check, DIGEST, groups, verify_standard, smaller
EXPECTED='afd3adb92af0c1c66ae2c412a3afb92abc29d20d8b1ba1875d3765dfb22e92be'
def load_counts(full):
    raw=gzip.decompress((HOME/'evidence/orientations.txt.gz').read_bytes())
    check(hashlib.sha256(raw).hexdigest()==EXPECTED,'orientation file')
    if full:
        verify_standard()
        ref, table=groups()
    counts={}
    for line in raw.splitlines():
        name,seq=line.decode().split()
        codes=bytes.fromhex(seq)
        check(name not in counts and codes and max(codes)<=5,'witness',name)
        if full:
            check(name in table and len(codes)==len(table[name]),'stale orientation count',name)
            for code,s in zip(codes,table[name]):
                g=smaller(s)
                check(code==(0 if g is None else g+1),'orientation',name)
        counts[name]=(len(codes),len(codes)-codes.count(0))
    check(len(counts)==21695 and sum(x-y for x,y in counts.values())==388855,'input')
    if full: check(counts.keys()==table.keys(),'partition')
    return counts
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directories',type=Path,nargs='*')
    ap.add_argument('--restore',type=Path)
    ap.add_argument('--snapshot',type=Path)
    ap.add_argument('--read',type=Path)
    ap.add_argument('--final',action='store_true')
    a=ap.parse_args()
    counts=load_counts(a.final or a.restore)
    identity=solve.binding('orbit')
    ref=solve.records.b_records(63) if a.final or a.restore else None
    got={}
    def validate(o):
        k=o['group']
        check(k in counts and counts[k]==(o['leaves'],o['omitted']),'counts',k)
        check(o['binding']==identity,'different build',k)
        n=o['leaves']-o['omitted']
        check(n>0,'unexpected non-numerical receipt',k)
        if o['method']=='lmi':
            check(k.startswith('r') and o['visits']==0 and o['cpu_ns']==o['wall_ns']==0,'lmi',k)
            if ref:
                c,r,*_=ref[int(k[1:])]
                check(r[0]=='lmi' and solve.records.build_record(c,r)==('lmi',True),'LMI replay',k)
        else:
            check(o['method']=='projection' and type(o['visits'])==int and o['visits']>=n
                  and o['wall_ns']>0 and o['cpu_ns']>0 and (o['visits']-n)%2==0,'invalid search',k)
            check(re.fullmatch('[a-f0-9]{64}',o['gram_sha256']),'gram',k)
            if k.startswith('s'):check(o['gram_sha256']==solve.sha(Path('G0.bin')),'standard gram')
            elif ref: check(ref[int(k[1:])][1][0]=='proj','wrong certificate',k)
        if k in got:
            for field in ('visits','method','gram_sha256'):
                check(got[k].get(field)==o.get(field),'disagreement',k,field)
        got[k]=o
    if a.read:
        j=json.loads(gzip.decompress(a.read.read_bytes()))
        check(j['partition']==DIGEST and j['binding']==identity and j['witnesses']==EXPECTED,'manifest')
        for o in j['results']:
            check(o['group'] not in got,'duplicate',o['group'])
            validate(o)
    live={k for k,(n,b) in counts.items() if n>b}
    for root in a.directories:
        path=root/'orbit'/identity
        check(path.is_dir(),'no matching build in',root)
        for p in path.glob('*.json'):
            check(p.stem in counts,'unknown group',p)
            if p.stem in live:
                o=json.loads(p.read_bytes())
                check(o['group']==p.stem,'key mismatch',p)
                validate(o)
    if a.restore:
        dest=a.restore/'orbit'/identity
        dest.mkdir(parents=True,exist_ok=False)
        for key,o in got.items():(dest/(key+'.json')).write_text(json.dumps(o)+'\n')
    data=dict(partition=DIGEST,witnesses=EXPECTED,binding=identity,results=[got[k] for k in sorted(got)])
    if a.snapshot:
        tmp=a.snapshot.with_suffix('.tmp')
        tmp.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
        tmp.replace(a.snapshot)
    print('binding',identity)
    for label in ['s','r']:
        keys=[k for k in live if k[0]==label]
        done=[k for k in keys if k in got]
        print(label,'groups',len(done),'of',len(keys),'retained leaves',sum(counts[k][0]-counts[k][1] for k in done),
              'visits',sum(got[k]['visits'] for k in done))
    print('numerical groups',len(got),'of',len(live),'missing',len(live-got.keys()))
    print('visits',sum(o['visits'] for o in got.values()))
    if a.final:
        check(live==got.keys(),'incomplete')
        print('Complete ledger, including full input and symmetry checks. Numerical replay is separate.')
    else: print('Checkpoint only. No closure claim.')
if __name__=='__main__':main()
