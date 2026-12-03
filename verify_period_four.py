"""Reconstruct the repeating four-residue patterns and their signed local words.

Pipe the standard output into the finite chart verifier.  All displacements
are relative to an ordinary rotation chart on 4M sites.
"""
from fractions import Fraction
from pathlib import Path
import sys

from wrapped4_paired_blocks import replay

BASE = Path(__file__).resolve().parent


def canonical(d):
    inverse = [0]*4
    for i,x in enumerate(d):
        inverse[(i+x)%4] = -x
    return min(tuple(s*a[(s*i+j)%4] for i in range(4))
               for a in (d,inverse) for j in range(4) for s in (1,-1))


def patterns(limit):
    normalized = set()
    for x in range(-limit,limit+1):
        for y in range(-limit+abs(x),limit-abs(x)+1):
            r = limit-abs(x)-abs(y)
            for z in range(-r,r+1):
                d = (0,x,y,z)
                if len({(j+v)%4 for j,v in enumerate(d)}) != 4:
                    continue
                if d.count(0) >= 3 or (d[:2] == d[2:] and max(map(abs,d)) in (2,4)):
                    continue
                normalized.add(canonical(d))
    return sorted(normalized)


def slope(d):
    negative = [int(v<0) for v in d]
    winding = sum(d)//4
    result = (4-2*sum(negative))*winding
    for j in range(4):
        for i in range(j):
            c = (j+d[j]-i-d[i])//4
            result -= abs(c) if negative[i]==negative[j] else (negative[j]-negative[i])*c
    return result


def local_orders(d, mask, phase, count, back):
    """Full and gap-reduced orders after earlier periodic requests were extracted."""
    period = len(mask)
    inverse = [0]*4
    for i,v in enumerate(d):
        inverse[(i+v)%4] = -v
    def source(v):
        return v+inverse[v%4]
    def target(i):
        return i+d[i%4]
    unit = ([i for i in range(period) if not mask[i]] if back else
            [v for v in range(period) if mask[source(v)%period]])
    assert len(unit)==period//2 and 0<=phase<len(unit)
    def coordinate(rank):
        cycle,r = divmod(rank,len(unit))
        return cycle*period+unit[r]
    first = coordinate(phase)
    coords = [coordinate(i) for i in range(phase,phase+count)]
    if back:
        positions = list(map(target,coords))
        def previously_used(v):
            return not mask[source(v)%period] and source(v)<first
    else:
        positions = list(map(source,coords))
        def previously_used(i):
            return mask[i%period] and target(i)<first
    ranks = {pos:i for i,pos in enumerate(positions)}
    full, folded = [], []
    gap = 0
    for pos in range(min(positions),max(positions)+1):
        if previously_used(pos):
            continue
        if pos not in ranks:
            gap += 1
            continue
        for out,blanks in ((full,gap),(folded,gap%3)):
            next_blank = count+sum(r>=count for r in out)
            out.extend(range(next_blank,next_blank+blanks))
            out.append(ranks[pos])
        gap = 0
    return first,tuple(full),tuple(folded)


def read_plans():
    words = []
    for line in (BASE/'period_four_batches.txt').read_text().splitlines():
        shape,letters = (tuple(map(int,part.split())) for part in line.split('|'))
        assert sorted(shape)==list(range(len(shape)))
        assert replay(shape,letters,False)==list(range(len(shape)))
        inv = sum(v>w for i,v in enumerate(shape) for w in shape[i+1:])
        words.append((shape,3*len(letters)-inv))
    result = {}
    seen = set()
    for line in (BASE/'period_four_plans.txt').read_text().splitlines():
        row = line.split()
        d = tuple(map(int,row[:4]))
        mask = tuple(map(int,row[4]))
        period = len(mask)
        assert period in (4,8,12) and sum(mask)*2==period
        loss = sum(abs(d[i%4]) for i,x in enumerate(mask) if x!=(d[i%4]>0))
        rate = Fraction(8*loss,period)
        bands = []
        for back in range(2):
            phase,count,index = map(int,row[5+3*back:8+3*back])
            assert count>0 and count%3==0 and 2*count%period==0
            at,full,folded = local_orders(d,mask,phase,count,bool(back))
            shape,cost = words[index]
            assert shape in (full,folded) and cost>=0
            rate += Fraction(2*cost,count)
            bands.extend((at,count,cost))
            seen.add(index)
        margin = slope(d)-rate
        assert margin>=Fraction(1,3) and canonical(d)==d and d not in result
        result[d] = (row[4],*bands,margin.numerator,margin.denominator)
    assert seen==set(range(22)) and len(words)==22
    return result


if __name__=='__main__':
    plans = read_plans()
    ds = patterns(141)
    critical = {d for d in ds if sum(map(abs,d))<=106 and slope(d)<=7 and
                max(sum(v>0 for v in d),sum(v<0 for v in d))<=2}
    assert set(plans)==critical and len(critical)==365
    for d in ds:
        print(*d,*(plans.get(d,('-',0,0,0,0,0,0,0,1))))
    print('Verified 22 signed words and 365 periodic rate inequalities.',
          'Candidate signed orders:',len(ds),file=sys.stderr)
