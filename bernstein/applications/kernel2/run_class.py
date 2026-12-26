"""Execute the plan of a re-centred class (31, 59, 63) with kernel2, resumable.

Each leaf of plans/planK.json.gz is a cube with a certificate: the standard Gram G0.bin, or the
integer data of one second-stage record, from which this program builds K (data2.build_K, all
sign conditions), checks K > 0 (data2.is_pd), encloses its Gram matrix (data2.gram) and runs
kernel2 below the leaf. 'lmi' records are accepted only if data2.is_pd(H) holds.
A leaf is exhausted when the kernel (with residual cubes re-run under the same certificate) ends
with nothing left and no status 2/3. The class is re-verified when every leaf is exhausted.

usage: python3 -B run_class.py K [--workers 4] [--chunk 2000] [--cap 4000000000]
results: runs/classK/results.jsonl (one line per finished group), log in runs/classK/log.txt
"""
import sys, os, json, gzip, time, argparse, subprocess, hashlib
from multiprocessing import Pool, current_process

HERE = os.path.dirname(os.path.abspath(__file__))
KERNEL = os.path.join(HERE, 'kernel2m')
G0 = os.path.join(HERE, 'G0.bin')
_k = {}


def _init(cls):
    import records  # noqa: heavy import in the worker only
    _k['records'] = records
    ident = current_process()._identity
    core = (ident[0] - 1) % os.cpu_count() if ident else 0
    os.sched_setaffinity(0, {core})
    _k['p'] = subprocess.Popen([KERNEL, G0], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    _k['cls'] = cls


def _kernel(cube, budget, gram):
    p = _k['p']
    p.stdin.write('t %s %d %s\n' % (cube, budget, gram))
    p.stdin.flush()
    head = p.stdout.readline().split()
    if not head or head[0] != 'R':
        raise RuntimeError('kernel protocol')
    visits, status, depth, nres = map(int, head[2:6])
    res = [p.stdout.readline().split()[1] for _ in range(nres)]
    return visits, status, depth, res


def inside(child, parent):
    return all(a == '*' or a == b for a, b in zip(parent, child))


def do_group(job):
    gid, leaves, ri, rec, budget, cap = job
    t = time.time()
    out = {'gid': gid, 'leaves': len(leaves), 'record': ri, 'visits': 0, 'tasks': 0, 'maxdepth': 0,
           'status': 'exhausted', 'open': [], 'failed': [], 'gram_sha': None}
    records = _k['records']
    gram = G0
    if ri is not None:
        cube = rec[0]
        for s in leaves:
            if not inside(s, cube):
                raise ValueError('leaf outside its record cube')
        if rec[1][0] == 'lmi':
            kind, ok = records.build_record(cube, rec[1])
            out['status'] = 'exhausted' if ok else 'lmi-rejected'
            out['kind'] = 'lmi'
            out['time'] = time.time() - t
            return out
        gram = os.path.join(HERE, 'grams', 'c%d_r%d_%d.bin' % (_k['cls'], ri, os.getpid()))
        try:
            out['gram_sha'] = records.gram_file(cube, rec[1], gram)
        except Exception as ex:
            out['status'] = 'certificate-rejected: %r' % ex
            out['time'] = time.time() - t
            return out
        out['gram_time'] = time.time() - t
    stack = list(leaves)
    while stack:
        if out['visits'] >= cap:
            out['status'] = 'capped'
            out['open'] = stack
            break
        c = stack.pop()
        v, st, d, res = _kernel(c, budget, gram)
        out['visits'] += v
        out['tasks'] += 1
        out['maxdepth'] = max(out['maxdepth'], d)
        for r in res:
            if not inside(r, c):
                raise RuntimeError('residual outside cube')
        if st == 3:
            out['status'] = 'aborted'
            out['failed'].append(c)
            out['open'] = stack
            break
        if st == 2:
            out['failed'].extend(r for r in res if '*' not in r)
            out['status'] = 'undischarged-word'
            res = [r for r in res if '*' in r]
        stack.extend(res)
    if gram != G0:
        os.remove(gram)
    out['time'] = time.time() - t
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('k', type=int)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--chunk', type=int, default=2000)
    ap.add_argument('--budget', type=int, default=10000000)
    ap.add_argument('--cap', type=int, default=4000000000)
    ap.add_argument('--only', default='all', choices=['all', 'records', 'standard'])
    a = ap.parse_args()
    k = a.k
    plan = json.load(gzip.open(os.path.join(HERE, 'plans', 'plan%d.json.gz' % k), 'rt'))
    recs = plan['records']
    refv = plan['ref_visits']
    leaves = plan['leaves']
    byrec = {}
    std = []
    for s, ri in leaves:
        if ri is None:
            std.append(s)
        else:
            byrec.setdefault(ri, []).append(s)
    jobs = []
    for ri in sorted(byrec, key=lambda r: -refv[r]):
        if a.only in ('all', 'records'):
            jobs.append(('r%d' % ri, byrec[ri], ri, recs[ri], a.budget, a.cap))
    if a.only in ('all', 'standard'):
        for i in range(0, len(std), a.chunk):
            jobs.append(('s%d' % (i // a.chunk), std[i:i + a.chunk], None, None, a.budget, a.cap))
    d = os.path.join(HERE, 'runs', 'class%d' % k)
    os.makedirs(d, exist_ok=True)
    os.makedirs(os.path.join(HERE, 'grams'), exist_ok=True)
    resf = os.path.join(d, 'results.jsonl')
    done = set()
    if os.path.exists(resf):
        for line in open(resf):
            done.add(json.loads(line)['gid'])
    todo = [j for j in jobs if j[0] not in done]
    log = open(os.path.join(d, 'log.txt'), 'a')
    plan_sha = hashlib.sha256(open(os.path.join(HERE, 'plans', 'plan%d.json.gz' % k), 'rb').read()).hexdigest()
    print('%s class %d: %d groups (%d done), %d record leaves, %d standard leaves, plan sha %s' % (
        time.strftime('%FT%TZ', time.gmtime()), k, len(jobs), len(done), sum(len(v) for v in byrec.values()),
        len(std), plan_sha), file=log, flush=True)
    t0 = time.time()
    n = 0
    vis = 0
    with Pool(a.workers, initializer=_init, initargs=(k,)) as pool, open(resf, 'a') as rf:
        for out in pool.imap_unordered(do_group, todo, chunksize=1):
            rf.write(json.dumps(out) + '\n')
            rf.flush()
            n += 1
            vis += out['visits']
            if out['status'] != 'exhausted':
                print('GROUP NOT EXHAUSTED', out['gid'], out['status'], file=log, flush=True)
            if n % 200 == 0 or out['record'] is not None and out['visits'] > 5e7:
                print('%.0fs groups %d/%d visits %d (last %s %d visits %.0fs)' % (
                    time.time() - t0, n, len(todo), vis, out['gid'], out['visits'], out['time']), file=log, flush=True)
    summarize(k, jobs, resf, log)


def summarize(k, jobs, resf, log=sys.stdout):
    res = {}
    for line in open(resf):
        o = json.loads(line)
        res[o['gid']] = o
    missing = [j[0] for j in jobs if j[0] not in res]
    bad = [g for g, o in res.items() if o['status'] != 'exhausted']
    vis = sum(o['visits'] for o in res.values())
    rv = sum(o['visits'] for o in res.values() if o['record'] is not None)
    tm = sum(o['time'] for o in res.values())
    msg = 'class %d: groups %d, finished %d, missing %d, not exhausted %d, visits %d (record leaves %d), worker time %.0fs -> %s' % (
        k, len(jobs), len(res), len(missing), len(bad), vis, rv, tm,
        'EXHAUSTED' if not missing and not bad else 'NOT (YET) EXHAUSTED')
    print(msg, file=log, flush=True)
    print(msg)


if __name__ == '__main__':
    main()
