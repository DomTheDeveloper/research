"""kernel2 driver: exhaust a list of cubes with one Gram enclosure, in parallel, with checkpoints.

The queue invariant (search principle of threshold22.tex): every selection with nonpositive
determinant lying in a starting cube lies in a cube of the queue. A task takes a cube from the
queue, runs kernel2 below it with a visit budget, and puts back the residual cubes the kernel
returns (the unexplored children when the budget ran out). The run proves the claim only if the
queue becomes empty and no task reported status 2 (an undischarged complete word) or 3 (a failed
bound check).

usage: python3 -B driver2.py STATE_DIR --gram G0.bin [--word W | --cubes FILE] [--budget N] [--workers 4]
Repeating the command with the same STATE_DIR resumes from the last checkpoint.
"""
import argparse, json, os, sys, time, threading, subprocess, hashlib, gzip
from collections import deque

HERE = os.path.dirname(os.path.abspath(__file__))
KERNEL = os.path.join(HERE, 'kernel2m')


def root(word):
    return ''.join('1' if (word >> i) & 1 else '0' for i in range(6)) + '*' * 147


class Worker:
    def __init__(self, gram, core):
        self.p = subprocess.Popen([KERNEL, gram], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  text=True, bufsize=1,
                                  preexec_fn=(lambda: os.sched_setaffinity(0, {core})))

    def run(self, tid, cube, budget):
        self.p.stdin.write('%s %s %d\n' % (tid, cube, budget))
        self.p.stdin.flush()
        head = self.p.stdout.readline().split()
        if not head or head[0] != 'R' or head[1] != tid:
            raise RuntimeError('kernel protocol error: %r' % head)
        visits, status, depth, nres = map(int, head[2:6])
        res = []
        for _ in range(nres):
            ln = self.p.stdout.readline().split()
            if ln[0] != 'r' or len(ln[1]) != 153:
                raise RuntimeError('kernel residual protocol error')
            res.append(ln[1])
        return visits, status, depth, res

    def close(self):
        self.p.stdin.close()
        self.p.wait()


def contained(child, parent):
    return all(p == '*' or p == c for p, c in zip(parent, child))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state')
    ap.add_argument('--gram', required=True)
    ap.add_argument('--word', type=int)
    ap.add_argument('--cubes')
    ap.add_argument('--budget', type=int, default=2000000)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--save', type=float, default=60.0)
    a = ap.parse_args()
    os.makedirs(a.state, exist_ok=True)
    ck = os.path.join(a.state, 'checkpoint.json.gz')
    log = open(os.path.join(a.state, 'log.txt'), 'a')
    if os.path.exists(ck):
        st = json.load(gzip.open(ck, 'rt'))
        if st['gram_sha'] != hashlib.sha256(open(a.gram, 'rb').read()).hexdigest():
            sys.exit('gram changed since checkpoint')
        print('resume', len(st['queue']), 'cubes, visits so far', st['visits'], file=log, flush=True)
    else:
        if a.word is not None:
            start = [root(a.word)]
        else:
            start = [l.split()[0] for l in open(a.cubes) if l.strip()]
        st = dict(gram=a.gram, gram_sha=hashlib.sha256(open(a.gram, 'rb').read()).hexdigest(),
                  start_count=len(start), start_sha=hashlib.sha256('\n'.join(start).encode()).hexdigest(),
                  queue=start, visits=0, tasks=0, maxdepth=0, failed=[], aborted=[], started=time.time(),
                  elapsed=0.0, done=False)
        print('start', len(start), 'cubes', file=log, flush=True)
    if st['done']:
        print('already finished:', 'EXHAUSTED' if not (st['failed'] or st['aborted']) else 'NOT EXHAUSTED')
        return
    queue = deque(st['queue'])
    inflight = {}
    lock = threading.Lock()
    cv = threading.Condition(lock)
    t0 = time.time()
    base_elapsed = st['elapsed']
    stop = [False]

    def snapshot():
        d = dict(st)
        d['queue'] = list(inflight.values()) + list(queue)
        d['elapsed'] = base_elapsed + time.time() - t0
        tmp = ck + '.tmp'
        with gzip.open(tmp, 'wt') as f:
            json.dump(d, f)
        os.replace(tmp, ck)

    def work(i):
        w = Worker(a.gram, i % os.cpu_count())
        n = 0
        while True:
            with cv:
                while not queue and inflight and not stop[0]:
                    cv.wait(1.0)
                if stop[0] or (not queue and not inflight):
                    cv.notify_all()
                    break
                cube = queue.popleft()
                n += 1
                tid = 'w%d_%d' % (i, n)
                inflight[tid] = cube
            try:
                visits, status, depth, res = w.run(tid, cube, a.budget)
            except Exception as ex:
                with cv:
                    st.setdefault('errors', []).append(repr(ex))
                    stop[0] = True
                    cv.notify_all()
                break
            with cv:
                del inflight[tid]
                for r in res:
                    if not contained(r, cube):
                        raise RuntimeError('residual not inside its cube')
                st['visits'] += visits
                st['tasks'] += 1
                st['maxdepth'] = max(st['maxdepth'], depth)
                if status == 3:
                    st['aborted'].append(cube)
                elif status == 2:
                    full = [r for r in res if '*' not in r]
                    st['failed'].extend(full)
                    queue.extend(r for r in res if '*' in r)
                else:
                    queue.extend(res)
                cv.notify_all()
        w.close()

    ths = [threading.Thread(target=work, args=(i,), daemon=True) for i in range(a.workers)]
    for t in ths:
        t.start()
    last = time.time()
    try:
        while any(t.is_alive() for t in ths):
            time.sleep(1.0)
            if time.time() - last > a.save:
                with lock:
                    snapshot()
                    print('t=%.0f visits=%d tasks=%d queue=%d inflight=%d maxdepth=%d' %
                          (base_elapsed + time.time() - t0, st['visits'], st['tasks'], len(queue), len(inflight),
                           st['maxdepth']), file=log, flush=True)
                last = time.time()
    except KeyboardInterrupt:
        stop[0] = True
    for t in ths:
        t.join()
    with lock:
        st['done'] = not queue and not inflight
        snapshot()
    ok = st['done'] and not st['failed'] and not st['aborted'] and not st.get('errors')
    msg = '%s visits=%d tasks=%d maxdepth=%d failed=%d aborted=%d wall=%.0fs' % (
        'EXHAUSTED' if ok else 'NOT EXHAUSTED', st['visits'], st['tasks'], st['maxdepth'], len(st['failed']),
        len(st['aborted']), base_elapsed + time.time() - t0)
    print(msg, file=log, flush=True)
    print(msg)


if __name__ == '__main__':
    main()
