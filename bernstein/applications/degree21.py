"""Verify all subsets in degree 21. Python 3.10+, g++ and libgmp-dev.

The JSON contains [pivots, subtrees, final_weights]. Each pivot is a
zero-based index in lexicographic order of positive triples summing to 21.
Subtree k fixes all orbits earlier than k as retained and deletes only
the named representative of orbit k. A leaf lists positive weights in
the order of the remaining rows. An internal node is [label, left, right],
where left deletes label and right includes it via its Schur complement.
"""
import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile
import argparse

HERE = Path(__file__).resolve().parent
PTS = [(i,j,21-i-j) for i in range(1,20) for j in range(1,21-i)]
SIZE = len(PTS)


def require(test):
    if not test:
        raise ArithmeticError("invalid certificate")


def cases(data):
    pivots, subtrees, final = data
    require(len(subtrees) == len(pivots) and SIZE == 190)
    earlier = []
    for p, tree in zip(pivots, subtrees):
        require(type(p) is int and 0 <= p < SIZE and p not in earlier)
        yield earlier + [-1-p], tree
        earlier.extend(i for i,q in enumerate(PTS) if sorted(q) == sorted(PTS[p]))
    yield earlier, final


def encode(tree, labels, stream):
    require(type(tree) is list)
    if len(tree)==3 and type(tree[1]) is list:
        p, left, right = tree
        require(type(p) is int and p in labels)
        stream.append(str(p))
        left_count = encode(left, labels-{p}, stream)
        return left_count + encode(right, labels-{p}, stream)
    require(len(tree)==len(labels))
    require(all(type(w) is int and 0<w<2**63 for w in tree))
    stream.append("-1 " + " ".join(map(str,tree)))
    return 1


def verify(program, case):
    prefix, tree = case
    remaining=set(range(SIZE)) - {p if p>=0 else -1-p for p in prefix}
    stream=[" ".join(map(str,[len(prefix),*prefix]))]
    count=encode(tree,remaining,stream)
    result=subprocess.run([str(program)],input="\n".join(stream)+"\n",text=True,
                          stdout=subprocess.PIPE,check=True)
    require(result.stdout.strip()==f"leaves {count} failed 0")
    return count


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=3)
    args=parser.parse_args()
    data=json.loads(gzip.decompress((HERE/"degree21.json.gz").read_bytes()))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"d21"
        subprocess.run(["g++","-O3","-std=c++17",str(HERE/"d21_verify.cpp"),
                        "-lgmpxx","-lgmp","-o",str(exe)],check=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures=[pool.submit(verify,exe,c) for c in cases(data)]
            total=0
            for j,future in enumerate(futures):
                count=future.result()
                print(f"Case {j+1} verified with {count} leaves",flush=True)
                total+=count
        print(f"PASS: {total} leaves, every selection of the {SIZE} interior labels")


if __name__=="__main__":
    main()
