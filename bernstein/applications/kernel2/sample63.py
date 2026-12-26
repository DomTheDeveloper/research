"""Fresh tests of the largest retained projection group with both kernel variants.
Run in applications/kernel2 after plan.py 63 and zen63/build.sh.
"""
import gzip,json,re,hashlib,subprocess,tempfile
from pathlib import Path
import records
from crosscheck_cover import pairs
from sys import path
path.insert(0,'zen63')
from orbits import smaller
def require(x):
    if not x:raise ArithmeticError('record or kernel disagreement')
ledger=json.load(gzip.open('snapshot.json.gz'))
row=max(ledger['results'],key=lambda o:o['visits'])
group=row['group']
require(group=='r1866')
idx=int(group[1:])
s,r,_,_=records.b_records(63)[idx]
seeds=[x for x,i in pairs() if i==idx]
require(len(seeds)==row['leaves'] and all(all(a=='*' or a==b for a,b in zip(s,x)) for x in seeds))
keep=[x for x in seeds if smaller(x) is None]
require(len(keep)==len(seeds)-row['omitted'])
with tempfile.TemporaryDirectory() as t:
    gram=Path(t)/'g'
    require(records.gram_file(s,r,gram)==row['gram_sha256']==hashlib.sha256(gram.read_bytes()).hexdigest())
    print('Selected',group,'retained',len(keep),'of',len(seeds),'Gram',row['gram_sha256'],flush=True)
    req=''.join(f'{i} {x} 100000000\n' for i,x in enumerate(keep)).encode()
    previous=None
    for name in ('fast','fullrow'):
        p=subprocess.run([f'zen63/bin/{name}',gram],input=req,capture_output=True,check=True)
        lines=p.stdout.decode().splitlines()
        require(len(lines)==len(keep))
        visits=0
        for i,l in enumerate(lines):
            tag,a,v,status,depth,n=l.split()
            require(tag=='R' and int(a)==i and int(v)>0 and int(status)==int(n)==0 and 0<=int(depth)<=153)
            visits+=int(v)
        require(visits==row['visits'] and previous in (None,p.stdout))
        previous=p.stdout
        print(name,visits,'visits, zero residuals, output SHA256',hashlib.sha256(previous).hexdigest(),flush=True)

