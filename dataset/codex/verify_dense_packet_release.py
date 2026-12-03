"""Independent wave-word certificates for the scaled dense packet-release family."""

from pathlib import Path
import hashlib
import json
import math
import sys

sys.dont_write_bytecode = True
SOURCE = '/home/artgor/cayley/theory/diameter/exact_upper_codex'
sys.path.insert(0,SOURCE)
from affine_code_three_probe import lift_from_code
from code_finish import finish_right

SEED = (0,0,6,0,3,3,0,3,3,0,3,3,0,3,3)


def literal_code(w):
    n = len(w)
    stop = n*(2+(max(w)-min(w))//n)
    return tuple(sum(w[i] > w[j%n]+(j//n)*n for j in range(i+1,stop+1))
                 for i in range(n))


def literal_right(w,start):
    n = len(w)
    cells = [start+k for k in range(4)]
    values = [w[i%n]+(i//n)*n for i in cells]
    assert all(values[0] > x for x in values[1:])
    result = list(w)
    for i,x in zip(cells,values[1:]+values[:1]):
        result[i%n] = x-(i//n)*n
    return tuple(result)


def certificate(r):
    base_code = tuple(r*x for x in SEED)
    base = lift_from_code(base_code)
    assert literal_code(base) == base_code
    seed_after = literal_right(base,2)
    seed_path = [(2,1)]+finish_right(seed_after)
    assert len(seed_path) == 10*r
    seed_state = base
    for start,direction in seed_path:
        assert direction == 1
        seed_state = literal_right(seed_state,start)
    assert seed_state == tuple(range(15))

    n = 15*r
    w = tuple(base[i%15]+15*(i//15) for i in range(n))
    assert sum(w) == n*(n-1)//2
    assert sorted(x%n for x in w) == list(range(n))
    assert literal_code(w) == base_code*r
    displacements = [base[i]-i for i in range(15)]
    span = max(displacements)-min(displacements)
    analytic_bound = 6*r+9*math.ceil(r/2)+math.ceil(3*r/14)
    assert max(displacements) == 6*r and span <= analytic_bound
    assert span <= n
    if r >= 2:
        assert analytic_bound <= n
    else:
        assert span == 13

    # Each seed move is applied to all its translates in one wave. Their
    # four-cell windows are disjoint; independent literal replay also checks
    # this lifting argument at the complete expanded period.
    path = [(start+15*k,1) for start,_ in seed_path for k in range(r)]
    state = w
    for start,direction in path:
        assert direction == 1
        state = literal_right(state,start)
    assert state == tuple(range(n))
    assert len(path) == 10*r*r and sum(base_code*r) == 3*len(path)
    return dict(r=r,n=n,base=base,base_code=base_code,displacements=displacements,
                displacement_range=span,range_bound=analytic_bound,
                length=30*r*r,moves=10*r*r,seed_path=seed_path,path=path)


def main():
    rows = [certificate(r) for r in range(1,7)]
    here = Path(__file__).resolve().parent
    report = dict(complete=True,cases=len(rows),verified_moves=sum(row['moves'] for row in rows),
                  minimum_ranges=[row['displacement_range'] for row in rows],
                  maximum_period=max(row['n'] for row in rows),
                  scope='Finite independent checks support the all-r analytic proof; full diameter remains open.',
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),cases_detail=rows)
    (here/'dense_packet_release_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:value for key,value in report.items() if key!='cases_detail'}),flush=True)


if __name__ == '__main__':
    main()
