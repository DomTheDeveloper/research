"""Agreement on recorded cubes (validation (c)); not part of any proof.

1. Stage A block: the first n cubes of the class-k prefix queue, standard data, budget 400,000 per
   cube, as in the first 'A' record line. Compare total visits and the set of cubes left open with
   the reference (the cubes of that block that reappear as second-stage records).
2. Second-stage sample: seeded random records; my kernel with the record's own K (rebuilt here)
   on the record cube with the reference budget 4,000,000, then (if open) without budget.
usage: python3 -B agree.py ablock K | python3 -B agree.py bsample K COUNT SEED
"""
import sys, os, json, gzip, random, subprocess, time
import records, data2

HERE = os.path.dirname(os.path.abspath(__file__))
KER = os.path.join(HERE, 'kernel2m')
LOG = open(os.path.join(HERE, 'logs', 'agree.log'), 'a')


def say(*a):
    m = ' '.join(str(x) for x in a)
    print(m, flush=True)
    print(m, file=LOG, flush=True)


class K2:
    def __init__(self, gram):
        self.p = subprocess.Popen([KER, gram], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)

    def run(self, cube, budget, gram=None):
        self.p.stdin.write('t %s %d%s\n' % (cube, budget, (' ' + gram) if gram else ''))
        self.p.stdin.flush()
        h = self.p.stdout.readline().split()
        v, st, d, n = map(int, h[2:6])
        res = [self.p.stdout.readline().split()[1] for _ in range(n)]
        return v, st, d, res


def ablock(k):
    first = None
    for line in gzip.open(records.record_dirs(k)[0] + 'centre%d.jsonl.gz' % k, 'rt'):
        row = json.loads(line)
        if row[0] == 'A':
            first = row
            break
    _, budget, n, visits, nkeep, nfull, sha = first
    q0 = records.prefix_queue(k)
    block = q0[:n]
    bcubes = set(s for s, rec, v, kk in records.b_records(k))
    ref_open = set(s for s in block if s in bcubes)
    K = K2(os.path.join(HERE, 'G0.bin'))
    t = time.time()
    tot = 0
    mine = set()
    for s in block:
        v, st, d, res = K.run(s, budget)
        tot += v
        if st == 3:
            say('ABORT on', s)
        if res:
            mine.add(s)
    say('class %d first A block: %d cubes, budget %d. reference: visits %d, open %d. kernel2: visits %d, open %d. '
        'open in both %d, only reference %d, only kernel2 %d (%.0fs)' % (
            k, n, budget, visits, nkeep, tot, len(mine), len(mine & ref_open), len(ref_open - mine),
            len(mine - ref_open), time.time() - t))
    if len(ref_open) != nkeep:
        say('  note: reference open set reconstructed from records has', len(ref_open), 'cubes')


def bsample(k, count, seed):
    recs = records.b_records(k)
    rnd = random.Random(seed)
    sample = rnd.sample(range(len(recs)), count)
    K = K2(os.path.join(HERE, 'G0.bin'))
    path = os.path.join(HERE, 'grams', 'agree_%d.bin' % os.getpid())
    agree = 0
    for i in sample:
        s, rec, v, nk = recs[i]
        if rec[0] == 'lmi':
            kind, ok = records.build_record(s, rec)
            say('class %d record %d lmi: H pd %s (reference closed it by part 1)' % (k, i, ok))
            agree += ok
            continue
        records.gram_file(s, rec, path)
        mv, st, d, res = K.run(s, 4000000, path)
        closed_ref = nk == 0
        closed_me = st == 0
        line = 'class %d record %d fixed %d: reference visits %d kids %d | kernel2 (budget 4e6) visits %d status %d residual %d' % (
            k, i, 153 - s.count('*'), v, nk, mv, st, len(res))
        if not closed_me and st == 1:
            # finish below the residual cubes with the same certificate
            tot = mv
            stack = list(res)
            while stack and tot < 2 * 10 ** 9:
                c = stack.pop()
                v2, st2, d2, r2 = K.run(c, 10 ** 7, path)
                tot += v2
                stack.extend(r2)
                if st2 >= 2:
                    break
            line += ' | to exhaustion: visits %d %s' % (tot, 'exhausted' if not stack else 'NOT')
        say(line)
        agree += (closed_ref == closed_me)
    say('class %d sample of %d records: same outcome within the 4e6 budget in %d' % (k, count, agree))
    os.remove(path)


if __name__ == '__main__':
    if sys.argv[1] == 'ablock':
        ablock(int(sys.argv[2]))
    else:
        bsample(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
