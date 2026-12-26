"""Independent class-63 cover check. Use only the standard library.
Run from applications/kernel2 after generating plans/plan63.json.gz.
Read ordered leaf pairs from the JSON stream. Recompute all coordinate
permutations, matrix symmetries, interval bounds and complementary merges.
"""
from pathlib import Path
from itertools import permutations
from math import factorial,prod
import json,gzip,hashlib
def need(v):
    if not v:raise ValueError('cover check failed')
def pairs():
    with gzip.open('plans/plan63.json.gz','rt') as src:
        prefix='{"class": 63, "leaves": ['
        need(src.read(len(prefix))==prefix)
        decoder=json.JSONDecoder()
        buf=''
        pos=0
        while True:
            if len(buf)-pos<400:
                buf=buf[pos:]+src.read(1<<16)
                pos=0
            row,stop=decoder.raw_decode(buf,pos)
            yield row
            if buf[stop:stop+1]==']':
                need(buf[stop:stop+13].startswith('], "records"'))
                return
            need(buf[stop:stop+2]==', ')
            pos=stop+2
if __name__=='__main__':
    P=[(x,y,22-x-y) for x in range(1,21) for y in range(1,22-x)]
    A=[[prod(u**v for u,v in zip(x,z))*factorial(22)//prod(factorial(t) for t in z) for z in P] for x in P]
    C=[]
    for triple in [(5,5,12),(6,6,10),(4,9,9),(7,7,8),(4,4,14)]:
        C.extend(sorted(set(permutations(triple))))
    C.extend(p for p in P if min(p)>2 and p not in C)
    C.extend(p for p in P if min(p)==2)
    need(len(set(C))==len(C)==153 and len(P)==210)
    priority=[9,10,11,41,46,51,55,88,89,52,54,61,62,76,77,53,69,70,42,45,60,63,82,83]
    priority+=sorted(set(range(6,153))-set(priority))
    need(sorted(priority)==list(range(6,153)))
    actions=[None]
    for sig in permutations(range(3)):
        if sig==(0,1,2):continue
        def act(t):return tuple(t[j] for j in sig)
        perm=[P.index(act(p)) for p in P]
        need(all(A[i][j]==A[perm[i]][perm[j]] for i in range(210) for j in range(210)))
        need(set(map(act,C[:6]))==set(C[:6]))
        actions.append([(i,C.index(act(C[i]))) for i in priority if act(C[i])!=C[i]])
    def dominates(s,code):
        # Largest possible value of image minus original, bounding paired
        # unknowns independently. Fixed points have zero contribution.
        for i,j in actions[code]:
            low=0 if s[i]=='*' else int(s[i])
            high=1 if s[j]=='*' else int(s[j])
            if low!=high:return high<low
            if '*' in (s[i],s[j]):return False
        return False
    codes={}
    for line in gzip.open('zen63/evidence/orientations.txt.gz','rt'):
        k,val=line.split()
        need(k not in codes)
        codes[k]=bytes.fromhex(val)
    cursor=dict.fromkeys(codes,0)
    stack=[]
    standard=total=omitted=vol=0
    digest=hashlib.sha256()
    for word,idx in pairs():
        need(word.startswith('111111') and len(word)==153 and not set(word)-set('01*'))
        digest.update(f'{word} {idx}\n'.encode())
        if idx is None:
            k='s'+str(standard//2000)
            standard+=1
        else:
            need(type(idx)==int and 0<=idx<21064)
            k='r'+str(idx)
        code=codes[k][cursor[k]]
        cursor[k]+=1
        if code:
            need(1<=code<=5 and dominates(word,code))
            omitted+=1
        total+=1
        vol+=1<<word.count('*')
        while stack:
            left=stack[-1]
            if left.count('*')!=word.count('*'):break
            i=0
            while i<153 and left[i]==word[i]:i+=1
            if i==153 or left[i]!='0' or word[i]!='1' or left[i+1:]!=word[i+1:]:break
            stack.pop()
            word=word[:i]+'*'+word[i+1:]
        stack.append(word)
    need(stack==['111111'+'*'*147] and vol==2**147)
    need(len(codes)==21695 and all(cursor[k]==len(v) for k,v in codes.items()))
    need((total,standard,omitted)==(1334288,1260861,945433))
    need(digest.hexdigest()==json.load(gzip.open('snapshot.json.gz'))['partition'])
    print('All 5 coordinate actions checked on 210 x 210 integer entries.')
    print(total,'starting cubes collapsed to one root of size 2^147.')
    print(omitted,'strict comparisons verified.',total-omitted,'retained.')
    print('Ordered partition digest',digest.hexdigest())
