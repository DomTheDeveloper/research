"""Check the reduction and save one coordinate-permutation witness per omitted leaf."""
from pathlib import Path
import sys, json, gzip, hashlib, itertools, collections
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plan63 import groups,check,HOME,smaller,data2,verify_standard,DIGEST
from orbits import MOVES
def main():
    ref,g=groups()
    perm=list(itertools.permutations([0,1,2]))[1:]
    # Cross-check each move against a fresh permutation of all 210 domain points.
    for mv,pairs in zip(perm,MOVES):
        lut=[data2.P.index(tuple(x[i] for i in mv)) for x in data2.P]
        check(sorted(lut)==list(range(210)) and sorted(lut[i] for i in data2.C[:6])==sorted(data2.C[:6]),'map')
        check(all(data2.A_INT[i][j]==data2.A_INT[lut[i]][lut[j]] for i in range(210) for j in range(210)),'matrix')
        check(all(data2.C[j]==lut[data2.C[i]] for i,j in pairs),'index map')
    counts=collections.Counter()
    records=[]
    # 0 = retained, 1 to 5 = index of a smaller image. Check strict comparison
    # against the fixed prefix, even when earlier positions are moved.
    for k in sorted(g):
        codes=bytearray()
        for s in g[k]:
            m=smaller(s)
            if m is None:codes.append(0);continue
            for i,j in MOVES[m]:
                check(s[i]!='*' and s[j]!='*','undecidable')
                if s[i]!=s[j]:
                    check(s[i]=='1' and s[j]=='0','orientation')
                    break
            else: raise ValueError('no strict improvement')
            codes.append(m+1)
        counts.update(codes)
        records.append(k+' '+codes.hex()+'\n')
    raw=''.join(records).encode()
    dst=HOME/'evidence'/'orientations.txt.gz'
    if dst.exists():check(gzip.decompress(dst.read_bytes())==raw,'certificate differs')
    else:dst.write_bytes(gzip.compress(raw,mtime=0))
    print('Partition',DIGEST,'verified all 5 permutations on the exact 210 x 210 matrix')
    print('Code frequencies',sorted(counts.items()))
    print('Uncompressed witness SHA256',hashlib.sha256(raw).hexdigest())
    pending=[k for k in g if any(smaller(s) is None for s in g[k])]
    print('Omitted groups',len(g)-len(pending),'remaining groups for numerical work',len(pending))
if __name__=='__main__':main()
