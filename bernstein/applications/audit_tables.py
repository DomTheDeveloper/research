"""Cross-check the printed certificates, reference tables and second verifier records.
Run from applications. No verdict is inferred from a modular residue or receipt.
"""
from pathlib import Path
from fractions import Fraction as Q
import re, json, gzip, hashlib
from itertools import permutations
from collections import Counter
def require(ok,*details):
    if not ok: raise ValueError(details)
def read(f):return Path(f).read_text()
def unpack(f):
    with gzip.open(f,'rt') as inp:return json.load(inp)
def nums(x):return list(map(int,re.findall(r'\d+',x)))
src=read('threshold22.tex')
t=src.replace('\\,','')
def occurs(name,n):
    require(str(n) in t,name,n)
masks=nums(t.split('1040704,',1)[1].split(r'\big)',1)[0])
masks.insert(0,1040704)
from deletions23 import MASKS
require(masks==MASKS and sum(x.bit_count() for x in masks)==131,'degree 23 masks')
for m,file,deg in [(37,'bridge.json',243),(30,'tail.json',122)]:
    a=t.split('E_{'+str(m)+r'}=\{',1)[1].split(r'\}',1)[0]
    cells=[list(map(int,p)) for p in re.findall(r'\((\d+),(\d+)\)',a)]
    data=json.loads(read(file))
    require(sum(i+j-2 for i,j in cells)==deg and all(i+j<=m+2 for i,j in cells),'deletions')
    require(cells==data or cells in (data.values() if isinstance(data,dict) else data),file)
import orbits
printed=re.findall(r'(\d+) & \\texttt\{([0-9a-f]+)\} & (\d+)',src)
require(printed==[(str(d),h,str(r)) for d,h,r in zip(range(24,40),orbits.HEX,orbits.RESIDUES)],'hex masks')
table=t.split(r'\label{table}')[1].split(r'\bottomrule')[0]
for line in read('checks.txt').splitlines()[:16]:
    d,p,g,zero,b=nums(line)
    require(zero==0,'det column')
    require(f'{d}&{p}&{g}&{b}' in table,d,'table 1')
print('Printed orbit table and all 16 hexadecimal masks and residues match.')
print('Degree 23 bit masks and both deletion patterns match the manuscript.')
# Arithmetic checks for the first and second kernels and the final test
require(153*(Q(1,2**25)+Q(1,2**47))<Q(1,100),'diagonal')
require(153*Q(1,2**52)<Q(1,2**43),'FMA')
require(Q(256,2**43)+Q(1,2**48)<Q(3,10**11),'factor')
require(309*Q(8,10**11)<Q(1,2**25),'first')
require(Q.from_float(1.1)**2<Q(1211,1000) and 2+153*(Q(1211,1000)+Q(1,2**45))<190,'partial sums')
require(153*Q(1,2**45)+Q(1,2**44)+Q(1,2**48)<Q(1,2**37),'second')
require(156*Q(1,2**37)<Q(1,2**29),'second spectral')
require(156*Q(1,2**39)<Q(1,2**29),'kernel2 spectral')
q=Q(63,1000)
d=2*q*q*Q(34,100)+4*q*Q(15,100)**2
require(d<Q(1,100) and d*8/(2**53-8)+Q(1,2**990)<Q(2,10**17),'margin')
print('Rational checks of the rounding budgets in Sections 5.3 and 7 passed.')
pivots,trees,last=unpack('degree21.json.gz')
points=[(i,j,21-i-j) for i in range(1,20) for j in range(1,21-i)]
orbs=[set(permutations(points[i])) for i in pivots]
def leaf_count(x):
    return leaf_count(x[1])+leaf_count(x[2]) if len(x)==3 and isinstance(x[1],list) else 1
sizes=[leaf_count(x) for x in trees+[last]]
require(pivots==nums(t.split('p_j&')[1].split('\\\\')[0]),'pivots')
require(list(map(len,orbs))==nums(t.split('|O_j|&')[1].split('\\\\')[0]),'orbits')
require(sum(sizes)==5043 and sizes==nums(t.split(r'\text{leaves}&')[1].split(r'\end')[0]),'counts')
require(len(set.union(*orbs))==sum(map(len,orbs))==58,'distinct')
print('Degree 21 printed orbit and leaf counts verified for all 13 cases.')
def image(w,p):
    return sum(((w>>(j+3*h))&1)<<(p[j]+3*h) for j in range(3) for h in range(2))
classes=sorted({min(image(w,p) for p in permutations(range(3))) for w in range(64)})
require(classes==nums(t.split('representatives:')[1].split(r'\]')[0]),classes)
K=Path('kernel2')
tot=0
for c in classes:
    if c in (31,59,63):continue
    last=read(K/'runs'/('direct'+str(c))/'log.txt').strip().splitlines()[-1]
    require(re.fullmatch(r'EXHAUSTED visits=\d+ tasks=\d+ maxdepth=\d+ failed=0 aborted=0.*',last),c,last)
    tot+=nums(last)[0]
print('64 six-bit words in 20 orbits. 17 exhausted kernel2 direct logs, visits',tot)
direct=[nums(l) for l in read('forge22.txt').splitlines() if l.startswith('mask')]
require(len(direct)==14 and {x[0] for x in direct}==set(classes)-{15,27,31,57,59,63},'direct')
occurs('direct',sum(x[2] for x in direct))
for w in (15,57):
    u=read('forge_optimize.txt').split('Complete class '+str(w)+' prefix visits ')[1].splitlines()
    require(u[1].endswith('pending 0'),'reflection')
    occurs(w,nums(u[0])[0]+nums(u[1])[2])
u=read('forge_tight.txt')
require('Additional split visits 4 remaining 0' in u,'27')
occurs(27,int(re.search(r'Class 27 prefix visits (\d+)',u)[1])+4)
R=Path('forge_centre-work')
lm=0
for c in (31,59,63):
    _,prefix,seeds=unpack(R/f'tight{c}.json.gz')
    A=B=va=vb=closed=0
    for f in sorted(R.rglob(f'centre{c}.jsonl.gz')):
        with gzip.open(f,'rt') as lines:
            for line in lines:
                row=json.loads(line)
                if row[0]=='A':
                    A+=row[2]
                    va+=row[3]
                else:
                    require(row[0]=='B',f)
                    for cube,rec,v,n,_ in row[2]:
                        B+=1
                        vb+=v
                        closed+=int(n==0)
                        require(len(cube)==153 and cube[:6]==format(c,'06b')[::-1],c)
                        if rec[0]=='lmi':
                            require(v==n==0,'lmi')
                            lm+=1
                        else:require(rec[0]=='proj' and rec[3]>0 and 0<=v<=row[1] and (v or n==0),rec[0])
    vp=sum(x[1] for x in prefix)
    table=t.split(r'\label{stages}')[1].split(r'\bottomrule')[0]
    require([c,len(prefix),vp,len(seeds),A,va,B,vb]==nums(next(l for l in table.splitlines() if l.strip().startswith(str(c)+' &'))),c)
    occurs(c,vp+va+vb)
    require(closed=={31:3434,59:2844,63:17375}[c],c,closed)
    print('Reference',c,'visits',vp+va+vb,'second-stage records',B,'closed without children',closed)
    if c!=63:
        records=[json.loads(line) for line in read(K/'runs'/f'class{c}'/'results.jsonl').splitlines()]
        keys={r['gid'] for r in records}
        require(len(keys)==len(records)=={31:3979,59:3366}[c] and all(r['status']=='exhausted' and not r['open'] and not r['failed'] for r in records),'receipts',c)
        require(keys=={f'r{i}' for i in range(B)}|{f's{i}' for i in range(len(keys)-B)},'ids',c)
        print('Second verifier',c,len(keys),'groups, visits',sum(x['visits'] for x in records))
require(lm==9,'LMI')
Z=K/'zen63'
d=unpack(K/'snapshot.json.gz')
o=gzip.decompress((Z/'evidence/orientations.txt.gz').read_bytes())
require(hashlib.sha256(o).hexdigest()==d['witnesses'],'orientations')
codes={k.decode():bytes.fromhex(v.decode()) for k,v in (l.split() for l in o.splitlines())}
require(len(codes)==21695 and sum(map(len,codes.values()))==1334288 and all(max(v)<6 for v in codes.values()),'witness count')
rows={a['group']:a for a in d['results']}
require(len(rows)==len(d['results'])==9628 and set(rows)=={k for k,v in codes.items() if 0 in v},'groups')
require(all(rows[k]['leaves']==len(codes[k]) and rows[k]['omitted']==len(codes[k])-codes[k].count(0) and rows[k]['binding']==d['binding'] for k in rows),'counts')
require(Counter(x['method'] for x in rows.values())=={'projection':9626,'lmi':2},'methods')
require(sum(x['visits'] for x in rows.values())==12679811755 and sum(x.count(0) for x in codes.values())==388855,'visits')
for n in [21695,1334288,9628,12067,388855,945433,12679811755]:occurs(63,n)
print('Orbit 63 verified ledger totals and witness correspondence. Numerical replay is separate.')

