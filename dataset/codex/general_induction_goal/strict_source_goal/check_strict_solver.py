"""Independent comparison of the new pruning/symmetry against unpruned DFS."""
from pathlib import Path
from itertools import permutations
import hashlib
import json
import random
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/band')
from nr_check import apply_move,check_path,ell,g_of


def minimum(p):
    n=len(p)
    forward=[(p[i]-i)%n for i in range(n)]
    selected=set(sorted(range(n),key=lambda i:(forward[i],i),reverse=True)[:sum(forward)//n])
    return tuple(i+forward[i]-n*(i in selected) for i in range(n))


def potentials(w):
    return [sum(abs((w[i]-s)//3-(i-s)//3) for i in range(len(w))) for s in range(3)]


def search(name,w,moves):
    command=[str(HERE/name),str(len(w)),str(moves),'100000',*map(str,w)]
    return json.loads(subprocess.run(command,capture_output=True,text=True,check=True).stdout)


def main():
    rng=random.Random(24112026)
    sources=[minimum(p) for p in permutations(range(6))]
    for _ in range(72):
        w=tuple(range(6))
        for _ in range(6):
            w,_=apply_move(w,rng.randrange(6),rng.choice((-1,1)))
        sources.append(w)
    checks=[]
    bound_checks=0
    for w in sources:
        original=potentials(w)
        for i in range(6):
            for direction in (-1,1):
                next_state,_=apply_move(w,i,direction)
                following=potentials(next_state)
                assert all(abs(x-y)<=2 for x,y in zip(original,following))
                bound_checks+=3
        for extra in (0,2):
            moves=g_of(ell(w))+extra
            raw=search('lift_solver_no_prune',w,moves)
            strong=search('strict_lift_solver',w,moves)
            if raw['status']!='capped' and strong['status']!='capped':
                assert raw['status']==strong['status'],(w,moves,raw,strong)
            for result in (raw,strong):
                if result['status']=='found':
                    assert len(result['path'])<=moves and check_path(w,result['path'])
            checks.append(dict(source=w,moves=moves,raw=raw['status'],strong=strong['status']))
    report=dict(complete=True,checks=len(checks),completed_comparisons=sum(row['raw']!='capped' and row['strong']!='capped' for row in checks),
                raw_caps=sum(row['raw']=='capped' for row in checks),strong_caps=sum(row['strong']=='capped' for row in checks),
                bucket_one_move_inequalities=bound_checks,
                constructor_sha256=hashlib.sha256((HERE/'strict_lift_solver.cpp').read_bytes()).hexdigest(),
                scope='small exact equivalence tests; affine bucket bound and symmetries have separate all-size proofs')
    (HERE/'strict_solver_validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
