import json, gzip, sys, os
from collections import Counter
import os
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'forge_centre-work') + os.sep
def dirs(k):
    if k!=63: return [W]
    out=[]
    def rec(p):
        out.append(p)
        i=0
        while os.path.isdir(p+'rest-%d/'%i):
            rec(p+'rest-%d/'%i); i+=1
    for part in ('part63-0/','part63-1/','part63-2/'): rec(W+part)
    return out
for k in (31,59,63):
    B=[]; A=0; X=0; Av=0; kinds=Counter(); sq0=0; budgets=Counter()
    for d in dirs(k):
        for line in gzip.open(d+'centre%d.jsonl.gz'%k,'rt'):
            row=json.loads(line)
            if row[0]=='A': A+=1; Av+=row[3]; budgets[row[1]]+=1
            elif row[0]=='X': X+=1
            else:
                budgets['B%d'%row[1]]+=1
                for s,rec,v,n,sha in row[2]:
                    B.append((s,rec,v,n)); kinds[rec[0]]+=1
                    if rec[0]=='proj' and rec[3]==0: sq0+=1
    q0=json.load(gzip.open(W+'tight%d.json.gz'%k))[2]
    Bset=set(s for s,_,_,_ in B)
    print(k,'Q0',len(q0),'A steps',A,'A visits',Av,'X',X,'B records',len(B),'distinct',len(Bset),dict(kinds),'sq0',sq0,dict(budgets))
    print('  B cubes in Q0',sum(1 for s in Bset if s in set(q0)),' B with kids',sum(1 for b in B if b[3]>0),' total kids',sum(b[3] for b in B),' B visits',sum(b[2] for b in B))
    fixed=Counter(153-s.count('*') for s in Bset); print('  fixed-count range',min(fixed),max(fixed))
