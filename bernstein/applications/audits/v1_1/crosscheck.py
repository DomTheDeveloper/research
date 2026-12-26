"""Additional checks for the threshold manuscript. Run from bernstein/applications with python3 -B (no -O)."""
import json,re,hashlib,gzip,itertools,math,random
from fractions import Fraction as R
from pathlib import Path
from collections import Counter
from flint import nmod_mat,fmpz
if not __debug__: raise RuntimeError('Enable checks.')
read=lambda p:Path(p).read_text()
unpack=lambda p:json.loads(gzip.decompress(Path(p).read_bytes()))
def determinant():
    # Use descending order, read masks from TeX, determine sign only after exact reconstruction.
    tex=read('threshold22.tex')
    rows=re.search(r'r_\{21\}\)=\\big\((.*?)\\big\)',tex,re.S)[1]
    masks=list(map(int,re.findall('[0-9]+',rows)))
    assert len(masks)==21
    pts=[(i,k,23-i-k) for i in range(21,0,-1) for k in range(22-i,0,-1) if (masks[i-1]>>(k-1))&1]
    assert len(pts)==len(set(pts))==131
    A=[[x**a*y**b*z**c for a,b,c in pts] for x,y,z in pts]
    # Hadamard bound, rounded up to the nearest integer.
    bound=1+math.isqrt(math.prod(sum(v*v for v in r) for r in A))
    mod=1; residue=0; p=fmpz(2**61); count=0
    while mod<=2*bound:
        p-=1
        while not p.is_prime():p-=1
        q=int(p)
        a=int(nmod_mat([[v%q for v in r] for r in A],q).det())
        residue+=mod*((a-residue)*pow(mod,-1,q)%q)
        mod*=q; count+=1
    x=residue if residue*2<mod else residue-mod
    digest=hashlib.sha256(str(x).encode()).hexdigest()
    assert abs(x)<bound and x<0 and len(str(-x))==2669 and x%1000000007==100396939
    assert digest=='950c05881f4b7791af6f71626f7510301578bd96367ec2be519b981c1da32c16'
    print('23: signed determinant reconstructed by CRT from',count,'primes. Modulus bits',mod.bit_length(),'bound bits',bound.bit_length(),'SHA256',digest)
def bounds():
    eps=R(1,2**53)
    # First kernel, include two-operation rounding for the reciprocal square root and final multiplication.
    rec=R(153,2**52)
    f=256*rec+(R(101,100)+256*rec)*((1+eps)**2/(1-eps)-1)+R(1,2**1074)
    assert R(101,100)**2>R(102,100) and rec<R(1,2**43) and f<R(3,10**11)
    perturb=(R(202,100)+f)*f+R(1,2**47)
    assert perturb<R(8,10**11) and 309*perturb<R(1,2**25)
    assert R(101,100)+153*(R(1,2**25)+R(1,2**47))<R(102,100)
    # Second kernel. Explicitly upper-bound the binary double representing 1.1.
    factor=R.from_float(1.1)
    assert factor**2<R(1211,1000)
    assert 2+153*(factor**2+R(1,2**45))<190
    assert R(1,2**53)+R(1,2**46)<R(1,2**45)
    assert R(102,100)*(((1+eps)/(1-eps))**2-1)<R(1,2**48)
    total=R(153,2**45)+R(1,2**44)+R(1,2**48)
    assert total<R(1,2**37) and 156*total<R(1,2**29)
    a,b,c=R(63,1000),R(34,100),R(15,100)
    assert a*R(33,100)<c*c
    S=2*a*a*b+4*a*c*c
    assert 2*b*b*3*eps/(1-3*eps)+R(1,2**990)<R.from_float(1.e-15)
    assert S*8*eps/(1-8*eps)+R(1,2**990)<R(2,10**17)<R.from_float(1.e-16)
    print('Bounds: first kernel 309-entry error below 2^-25, second kernel 156-entry error below 2^-29. Final minor and determinant budgets passed.')
def cover():
    # Derive the 20 orbits from colour multiplicities for each of three coordinate positions.
    classify=lambda m:tuple(sorted(((m>>i)&1,(m>>(i+3))&1) for i in range(3)))
    mins={}
    for i in range(64):mins.setdefault(classify(i),i)
    assert list(mins.values())==[0,1,3,7,8,9,10,11,14,15,24,25,27,28,29,31,56,57,59,63]
    print('22: all 64 words give 20 representatives by multiplicities of four ordered bit pairs.')
    # Count every leaf by its exact volume after fixing a particular missing representative.
    p,t,z=unpack('degree21.json.gz')
    grid=sorted((a,b,21-a-b) for a in range(1,20) for b in range(1,21-a))
    full=set(range(190)); fixed=set(); total=leaves=0
    def vol(tr,S):
        if isinstance(tr[1],list):
            k,l,r=tr
            assert k in S
            v,n=vol(l,S-{k}); w,m=vol(r,S-{k})
            return v+w,n+m
        assert len(tr)==len(S) and all(type(w)==int and 0<w<2**63 for w in tr)
        return 1<<len(S),1
    for k,tr in zip(p,t,strict=True):
        orbit={grid.index(q) for q in itertools.permutations(grid[k])}
        assert not (fixed&orbit)
        v,n=vol(tr,full-fixed-{k}); leaves+=n
        assert v==1<<(189-len(fixed))
        fixed.update(orbit)
        total+=((1<<len(orbit))-1)<<(190-len(fixed))
    v,n=vol(z,full-fixed)
    assert len(fixed)==58 and total+v==1<<190 and leaves+n==5043
    print('21: 13 cases, 5043 leaves. Argument by first incomplete orbit accounts for precisely 2^190 selections before symmetry reduction.')
def stage():
    base=Path('forge_centre-work')
    total=Counter()
    for k in [31,59,63]:
        files=sorted(base.rglob('centre%d.jsonl.gz'%k))
        kinds=Counter(); seen=set()
        for f in files:
            for line in gzip.open(f,'rt'):
                a=json.loads(line)
                if a[0]=='A':
                    assert a[1]==400000 and a[5]==0 and 0<=a[4]<=a[2] and 0<=a[3]<=a[1]*a[2]
                    continue
                assert a[:2]==['B',4000000]
                for s,(kind,q,p,b),v,n,h in a[2]:
                    assert s not in seen and len(s)==153 and set(s)<=set('01*') and int(s[:6][::-1],2)==k
                    seen.add(s)
                    assert len(q)==210 and len(p)==153-s.count('*')

                    assert all(type(i)==int for i in q+p+[b]) and min(p)>=0
                    assert all(q[i]>=0 for i in outer)
                    assert kind in ('proj','lmi') and 0<=v<=4000000 and n>=0
                    if kind=='proj':assert b>0
                    else:assert n==v==0
                    kinds[kind]+=1
                    if v==4000000:kinds['limit']+=1
        print('22: word',k,'unique valid second-stage records',len(seen),dict(kinds))
        total+=kinds
    assert total==Counter(lmi=9,proj=27497,limit=3853)
    print('All 27506 sign and shape checks passed. This does not check all positive-definiteness or projection inequalities.')
outer=[i for i,t in enumerate((a,b,22-a-b) for a in range(1,21) for b in range(1,22-a)) if min(t)==1]
assert len(outer)==57
bounds(); cover(); determinant(); stage()

