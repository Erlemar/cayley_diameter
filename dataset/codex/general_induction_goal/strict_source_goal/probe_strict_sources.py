"""Probe the fixed-lift waste cap q+4 on strict minimum sources.

Sources are ordinary at their maximum offset M with all backgrounds R.
The maximum layer is actually deleted and the quotient is independently
checked. Search has perfect-obstruction pruning disabled; exhausted, capped
and timed out are distinct. A result here is a finite gate, not a theorem.
"""

from pathlib import Path
import argparse
import hashlib
import itertools
import json
import random
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = Path('/home/artgor/cayley')
sys.path.insert(0, str(ROOT / 'theory/diameter/band'))
sys.path.insert(0, str(ROOT / 'theory/diameter/exact_upper_codex'))
sys.path.insert(0, str(ROOT / 'diameter_codex_2026_11_20/zero_corridor_review/general_compatible_goal'))
from nr_check import apply_move, ell, g_of
from code_finish import right_code
from maximum_deletion import delete_maximum


def compositions(total, size):
    if size == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, size - 1):
            yield (first,) + rest


def rotate_min(values):
    return min(values[i:] + values[:i] for i in range(len(values)))


def source(tau, gaps):
    m, n = len(tau), len(tau) + sum(gaps)
    M = sum(tau[i] > i for i in range(m))
    points, position = [], 0
    for gap in gaps:
        points.append(position)
        position += gap + 1
    sigma = dict(zip(points, (points[tau[i]] for i in range(m))))
    w = tuple(sigma[i] + M - n * (sigma[i] > i) if i in sigma
              else i + M for i in range(n))
    assert sum(w) == n * (n - 1) // 2
    row = delete_maximum(w)
    assert row['maximum'] == M and row['period'] == m
    assert row['deleted'] == [i for i in range(n) if i not in sigma]
    delta = [w[i] - i for i in range(n)]
    assert max(delta) - min(delta) < n
    f = row['negative_quotient']
    assert all(j - m + 1 <= f[j] <= j - 1 for j in range(m))
    u = row['quotient']
    r = m - M
    assert min(u[j] - j for j in range(m)) >= 1 - r
    assert max(u[j] - j for j in range(m)) <= M - 1
    incoming = [right_code(u)[j] - (u[j] - j) for j in range(m)]
    assert max(incoming) <= r - 1
    E = ell(w)
    q = M * r - ell(u)
    assert E + q == M * (n - M) and q >= M
    moves = (E + q + 4) // 3
    moves -= (moves - E) % 2
    return dict(n=n, m=m, M=M, r=r, E=E, q=q,
                tau=tau, gaps=gaps, source=w, source_code=right_code(w),
                quotient=u, quotient_code=right_code(u), incoming=incoming,
                width=max(delta)-min(delta), moves_cap=moves,
                g=g_of(E), D=(n*n//4+4)//3)


def literal_replay(row, path, waste_cap=None):
    state, waste = tuple(row['source']), 0
    for i, direction in path:
        old_length = ell(state)
        state, change = apply_move(state, i, direction)
        assert ell(state) == old_length + change
        waste += 3 + change
    assert state == tuple(range(row['n']))
    assert waste == 3 * len(path) - row['E']
    assert waste <= (row['q'] + 4 if waste_cap is None else waste_cap)
    return waste


def instances(mode, seed):
    rng = random.Random(seed)
    for n in (9, 11, 12, 13, 14):
        choices = sorted({(n - 1)//2, n//2})
        if mode == 'binary':
            for M in choices:
                m = M + 1
                tau = tuple(list(range(1, m)) + [0])
                necklaces = {rotate_min(g) for g in compositions(n-m, m)}
                for gaps in sorted(necklaces, key=lambda g:(max(g),sum(x*x for x in g),g)):
                    yield dict(kind='binary_high_length', **source(tau, gaps))
        else:
            seen = set()
            for _ in range(16000):
                m = rng.randrange(3, n)
                tau = list(range(m))
                rng.shuffle(tau)
                if any(tau[i] == i for i in range(m)):
                    continue
                M = sum(tau[i] > i for i in range(m))
                if M not in choices or m == M + 1:
                    continue
                ordinal = tuple(tau[i]+M-m*(tau[i]>i) for i in range(m))
                q = M*(m-M)-ell(ordinal)
                if q > M + 6:
                    continue
                gaps = [0]*m
                for _ in range(n-m):
                    gaps[rng.randrange(m)] += 1
                row = source(tuple(tau), tuple(gaps))
                if tuple(row['source']) in seen:
                    continue
                seen.add(tuple(row['source']))
                yield dict(kind='general_high_length', **row)
                if len(seen) >= 120:
                    break


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=('binary','general'), default='binary')
    parser.add_argument('--cap', type=int, default=250000)
    parser.add_argument('--timeout', type=float, default=20)
    parser.add_argument('--seed', type=int, default=22112026)
    parser.add_argument('--limit', type=int, default=0)
    args = parser.parse_args()
    checked, counts, start = [], {}, time.monotonic()
    solver = HERE / 'lift_solver_no_prune'
    output = HERE / ('strict_' + args.mode + '_probe.json')
    for row in instances(args.mode,args.seed):
        command = [str(solver), str(row['n']), str(row['moves_cap']), str(args.cap)]
        command += [str(x) for x in row['source']]
        try:
            run = subprocess.run(command, capture_output=True, text=True,
                                 timeout=args.timeout, check=True)
            result = json.loads(run.stdout)
        except subprocess.TimeoutExpired:
            result = {'status':'timed_out','nodes':None,'path':[]}
        row.update(search=result)
        status = result['status']
        counts[status] = counts.get(status,0)+1
        if status == 'found':
            row['waste'] = literal_replay(row,result['path'])
        checked.append(row)
        report = dict(complete=False,mode=args.mode,cap=args.cap,checks=checked,
                      counts=counts,checked=len(checked),elapsed=time.monotonic()-start,
                      solver_sha256=hashlib.sha256(solver.read_bytes()).hexdigest(),
                      scope='fixed-lift q+4 premise; finite evidence only')
        if len(checked)%10 == 0 or status != 'found':
            output.write_text(json.dumps(report,indent=2)+'\n')
            print(json.dumps({k:v for k,v in report.items() if k!='checks'}),flush=True)
        if status == 'exhausted':
            (HERE/'strict_premise_counterexample.json').write_text(json.dumps(row,indent=2)+'\n')
            break
        if args.limit and len(checked)>=args.limit:
            break
    report['complete'] = True
    output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='checks'}),flush=True)


if __name__ == '__main__':
    main()
