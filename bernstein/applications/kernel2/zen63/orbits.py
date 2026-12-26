"""S3 reduction for class 63. Only complete the lexicographically least orientation."""
from itertools import permutations
from data2 import C, P, IDX

def moves():
    order = [9,10,11,41,46,51,55,88,89,52,54,61,62,76,77,53,69,70,42,45,60,63,82,83]
    order += [i for i in range(6,153) if i not in order]
    assert sorted(order)==list(range(6,153))
    out=[]
    for g in permutations(range(3)):
        if g==(0,1,2): continue
        m=[C.index(IDX[tuple(P[j][t] for t in g)]) for j in C]
        assert sorted(m[:6])==list(range(6)) and sorted(m)==list(range(153))
        out.append([(i,m[i]) for i in order if i!=m[i]])
    return out
MOVES=moves()

def smaller(s):
    if len(s)!=153 or not s.startswith('111111') or set(s)-set('01*'):
        raise ValueError('not a class 63 cube')
    for g,pairs in enumerate(MOVES):
        for i,j in pairs:
            a,b=s[i],s[j]
            if a=='*' or b=='*': break
            if a!=b:
                if a=='1': return g
                break
    return None
if __name__=='__main__':
    import records
    rs=records.b_records(63)
    skip=[i for i,(s,r,v,b) in enumerate(rs) if smaller(s) is not None]
    print('record cubes',len(rs),'noncanonical',len(skip),'reference visits on those records',sum(rs[i][2] for i in skip))
