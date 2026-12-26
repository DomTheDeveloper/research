"""Read kernel2 plan.py's class 63 output. Independently check the partition and binding."""
import gzip, json, hashlib, re, sys, os, collections
from pathlib import Path
HOME=Path(__file__).resolve().parent
sys.path.insert(0,str(HOME.parent))
import records, data2
from orbits import smaller
DIGEST='ac278a9aa6d6fd2ca4dfbd55781a8c66124e36e8987b62094bf70d4aa80c0e83'
def check(ok,*error):
    if not ok: raise RuntimeError(error)
def groups():
    # The records and visit counts embedded in plan63 are never trusted.
    # Fetch integers afresh, bind the ordered owner list to the archived digest.
    for line in (HOME/'inputs.sha256').read_text().splitlines():
        h,path=line.split('  ',1)
        check(hashlib.sha256(Path(path).read_bytes()).hexdigest()==h,path)
    ref=records.b_records(63)
    check(len(ref)==21064,'record count')
    # Stream only the leaves to keep peak memory down. Any format change
    # is caught by the final digest comparison and partition test.
    rx=re.compile(rb'\["(111111[01*]{147})", (null|[0-9]+)\]')
    h=hashlib.sha256()
    stack=[]
    leaves=collections.defaultdict(list)
    std=total=0
    with gzip.open('plans/plan63.json.gz','rb') as f:
        carry=b''
        while buf:=f.read(1<<20):
            buf=carry+buf
            end=0
            for m in rx.finditer(buf):
                end=m.end()
                word,owner=m.groups()
                s=word.decode('ascii')
                if owner==b'null':
                    owner=b'None'
                    key='s%d'%(std//2000)
                    std+=1
                else:
                    i=int(owner)
                    check(0<=i<len(ref) and len(ref[i][0])==153 and
                          all(a=='*' or a==b for a,b in zip(ref[i][0],s)),'containment',i)
                    key='r%d'%i
                leaves[key].append(s)
                h.update(word+b' '+owner+b'\n')
                mask=int(word.replace(b'0',b'1').replace(b'*',b'0'),2)
                bits=int(word.replace(b'*',b'0'),2)
                total+=1<<(153-mask.bit_count())
                while stack and stack[-1][0]==mask:
                    diff=bits^stack[-1][1]
                    if diff.bit_count()!=1 or not bits&diff: break
                    stack.pop()
                    mask^=diff
                    bits^=diff
                stack.append((mask,bits))
            carry=buf[end:][-200:]
    check(h.hexdigest()==DIGEST and len(leaves)==21695 and std==1260861,'partition digest')
    check(total==1<<147 and stack==[(63<<147,63<<147)],'root')
    return ref,leaves

def verify_standard():
    check(data2.check_omega(),'omega')
    d,r,s=data2.standard_dr()
    K=data2.build_K(d,r,s)
    check(data2.is_pd(K),'standard K')
    check(data2.gram(K,s).astype('<i8').tobytes()==Path('G0.bin').read_bytes(),'standard gram')
def tasks(words):
    return ''.join('%d %s 10000000\n'%(i,s) for i,s in enumerate(words)).encode()
if __name__=='__main__':
    verify_standard()
    print('omega, standard K and G0 verified',flush=True)
    ref,g=groups()
    print('Class 63 partition collapsed to root. Ordered digest',DIGEST,len(g),'groups',flush=True)
    for prefix in 'rs':
        n=skip=full=volume=omitted=0
        for key,words in g.items():
            if key[0]!=prefix:continue
            count=0
            for s in words:
                v=1<<s.count('*')
                n+=1
                volume+=v
                if smaller(s) is not None:
                    omitted+=v
                    count+=1
            skip+=count
            full+=int(count==len(words))
        print(prefix,'leaves',n,'noncanonical',skip,'whole groups omitted',full,'volume',volume,'omitted volume',omitted,flush=True)
    for i in [0,20000,10000,10301,6048,909,11612,13142,4699,7546,7485,20737,3031]:
        key='r%d'%i
        if Path(key+'.in').exists():
            check(tasks(g[key])==Path(key+'.in').read_bytes(),'tasks',key)
    print('Benchmark task binding checks passed for locally present sample inputs.')
