"""Measure the exact linear four-turn distances in Claude's fifteen recorded seams."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from pathlib import Path
import re

from verify_twentyone_tight_rings import digest


def inversions(u):
    return sum(x>y for i,x in enumerate(u) for y in u[i+1:])


def moved(u,p,forward):
    assert 0<=p<=len(u)-4
    a=u[p:p+4]
    return u[:p]+(a[1:]+a[:1] if forward else a[-1:]+a[:-1])+u[p+4:]


@cache
def can_finish(u,remaining):
    inv=inversions(u)
    if inv==0:
        return True
    if inv>3*remaining or remaining==0:
        return False
    return any(can_finish(moved(u,p,d),remaining-1) for p in range(len(u)-3) for d in (False,True))


def run(path):
    assert digest(path)=='14c9f6c4828b809720ee8c7057716b1f92ca79ee85868e86044e1f96562c75ea'
    counts=Counter()
    for block in path.read_text().strip().split('\n\n'):
        rows={s.partition(' ')[0]:s.partition(' ')[2] for s in block.splitlines()}
        assert set(rows)=={'SEAM','FUNC','LINE','ACCOUNT','MOVES'}
        def fields(s):
            return dict(re.findall(r'(\w+)=([^\s]*)',rows[s]))
        line,account,seam,state=map(fields,('LINE','ACCOUNT','SEAM','FUNC'))
        u=tuple(map(int,line['rank'].split(',')))
        inv=inversions(u)
        assert sorted(u)==list(range(int(line['tokens']))) and inv==int(line['inversions'])
        assert len(line['kinds'])==len(line['part'])==len(u)
        turns=rows['MOVES'].split()
        j=len(turns)
        assert j==int(account['moves']) and 3*j==int(account['cost'])
        budget=int(seam['seamcredit'])+int(state['statecredit'])
        assert budget==int(account['budget']) and budget-3*j==int(account['rest'])>=0
        x=u
        for command in turns:
            assert re.fullmatch(r'\d+[<>]',command)
            y=moved(x,int(command[:-1]),command[-1]=='>')
            assert inversions(y)<inversions(x)
            x=y
        assert x==tuple(range(len(x))) and not can_finish(u,j-2)
        # Every four-turn is odd, so j-1 cannot attain identity.
        assert (j-inv)%2==0
        counts[inv,j]+=1
    assert counts=={(22,10):8,(24,10):4,(25,11):1,(29,11):2}
    print('Exact linear distances, with both turn signs at every legal start:',sorted(counts.items()))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('witnesses',type=Path)
    run(ap.parse_args().witnesses)
