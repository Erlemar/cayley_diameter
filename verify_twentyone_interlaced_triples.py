"""Certify the 21-site subgroup of interlaced triples and count its one-turn neighbors."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import subprocess

from verify_triple_tiles import turn
from verify_twentyone_agreeing_run import build_physical_search


def image(board, partition):
    return tuple(sorted(sum(1 << board[i] for i in cell) for cell in partition))


def joint_count(first, second, target_first, target_second):
    """Count the bijections sending each of two unordered partitions to its target."""
    groups = len(first)
    target = Counter(tuple((x & y).bit_count() for x in target_first) for y in target_second)
    matrix = [tuple((x & y).bit_count() for x in first) for y in second]
    within = prod(factorial(v) for column in matrix for v in column)
    permute_columns = prod(factorial(count) for count in target.values())
    fits = sum(Counter(tuple(col[i] for i in order) for col in matrix) == target
               for order in permutations(range(groups)))
    return fits * permute_columns * within


def neighborhood(groups, full_control=False):
    n = groups*3
    cells = [tuple(range(i,n,groups)) for i in range(groups)]
    ident = list(range(n))
    grid = image(ident,cells)
    shell = set()
    for i in range(1,n+1):
        for s in (-1,1):
            p = ident.copy()
            turn(p,s*i,True)
            shell.add(image(p,cells))
    assert grid not in shell
    second = min(shell)
    # Conjugation by a dihedral isometry preserving the grid is transitive on the shell.
    orbit = {tuple(sorted(sum(1 << ((origin+dir*i)%n) for i in range(n) if cell >> i & 1)
                          for cell in second)) for origin in range(n) for dir in (-1,1)}
    assert orbit == shell
    assert any((a & b).bit_count() >= 2 for a in grid for b in second)
    joint = joint_count(grid,second,second,grid)//2
    base = factorial(groups)*6**groups//2
    one = (1+len(shell))*base
    both = 2*one - (base + len(shell)**2*joint)
    if full_control:
        family = shell | {grid}
        direct = [0,0,0]
        for p in permutations(range(n)):
            if sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2:
                continue
            inv = [0]*n
            for i,x in enumerate(p):
                inv[x] = i
            left, right = image(p,cells) in family, image(inv,cells) in family
            direct[0] += image(p,cells)==grid
            direct[1] += left
            direct[2] += left or right
        assert direct == [base,one,both]
    return len(shell),joint,base,one,both


def lower_bounds():
    from verify_interval_target_extrema import fast_defect
    ident = list(range(21))
    for swap in (False,True):
        p = ident.copy()
        if swap:
            p[0],p[7] = p[7],p[0]
        assert fast_defect(p)==int(swap)
        adjacent = 110 - fast_defect(p)
        lower = (adjacent+2)//3
        lower += (lower-int(swap))%2
        assert lower == (37 if swap else 38)


def check_exceptional_chart():
    p = [1,12,11,14,13,17,16,8,19,18,0,20,3,2,15,5,4,7,6,10,9]
    word = [12,-13,10,-15,-17,-20,7,14,13,5,3,10,8,-21,2,-4,-5,8,-10,-9,11,2,1,19,
            18,17,16,14,13,11,9,7,6,4,-20,2,21]
    assert len(word)==37 and all(p[(i+7)%21]==(p[i]+7)%21 for i in range(21))
    for m in word:
        turn(p,m,True)
    assert p==list(range(21))


def replay(graphs,tables,work):
    program, environment = build_physical_search(tables,work,'verify_twentyone_interlaced_triples.cpp')
    log = subprocess.check_output([program,graphs.resolve(),'0','1'],cwd=work,env=environment,text=True)
    rows = [row for row in log.splitlines() if row.startswith('Residues ')]
    assert len(rows)==2 and not any(row.startswith('Unpriced ') for row in log.splitlines())
    for sign,row in enumerate(rows):
        data = tuple(map(int,re.findall(r'\d+',row)))
        stages = ((12324474,948324,49293),(12315726,2615045,429381))
        assert data[:7]==(260,260,sign,705438720,*stages[sign]) and data[-1]==0
        assert data[7] == (30127,362071)[sign]
    print(*rows,sep='\n',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--replay',type=Path,metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--tables',type=Path,metavar='PHYSICAL_TABLE_DIRECTORY')
    args = parser.parse_args()
    if bool(args.tables)!=bool(args.replay):
        parser.error('Supply the graph and physical-table directories together.')
    lower_bounds()
    check_exceptional_chart()
    print('Nine-site direct group and one-turn counts',neighborhood(3,True),flush=True)
    counts = neighborhood(7)
    assert counts==(42,41472,705438720,30333864960,59889134592)
    print('Interlaced triples on 21 sites, one-turn counts',counts,flush=True)
    if args.replay:
        with TemporaryDirectory() as tmp:
            replay(args.replay,args.tables,Path(tmp))
