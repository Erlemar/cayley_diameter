"""Count available inversion residues at free cuts of a prescribed six-letter ring."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import product

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_complete import get_profiles


def capacity(a,b):
    """An upper bound on the free cuts in any one inversion residue."""
    if a%3 and (a+b)%3==0:
        return (a+b)//3
    if a%3 and b%3==0:
        return b//3
    if a%3==0 and b%3:
        return 2*a//3
    return b


def residue_support(a,b,bad):
    """Return a bit set of possible numbers of skip-two rights if every free cut has a bad residue.

    For a fixed initial inversion residue the current residue is determined by
    the number of preceding rights and lefts. At closure also check the actual
    inversion residue from the gaps. An empty set of free cuts is allowed.
    """
    support=0
    for start in range(3):
        for first in (1,2):
            states={(first,0,0):1}
            for i in range(a):
                next_states={}
                for (height,left,area),counts in states.items():
                    after_right=(start-(i+1)*b+left*a)%3
                    for gap in range(max(0,b-left-2*(a-i-1)),min(2,b-left)+1):
                        for following in (1,2):
                            if not gap<=following<=gap+height:
                                continue
                            # The final left before a right of skip two is occupied by its second crossing.
                            free=max(0,gap-int(following==2))
                            if any((after_right+j*a)%3 not in bad for j in range(free)):
                                continue
                            key=(following,left+gap,(area+(i+1)*gap)%3)
                            next_states[key]=next_states.get(key,0)|(counts<<(height-1))
                states=next_states
            support|=states.get((first,b,start),0)
    return support


def check_small():
    checked=0
    for a in range(1,7):
        observed=Counter()
        for digits in product(range(6),repeat=a):
            h=[1+d//3 for d in digits]
            gaps=[d%3 for d in digits]
            if not all(gaps[i-1]<=h[i]<=gaps[i-1]+h[i-1] for i in range(a)):
                continue
            b=sum(gaps)
            if not b:continue
            bits=[]; blocked=set()
            for height,gap in zip(h,gaps):
                pos=len(bits);blocked.add(pos)
                if height==2:blocked.add((pos-1)%(a+b))
                bits.extend([1]+[0]*gap)
            seen=Counter()
            for cut in range(len(bits)):
                if cut in blocked:continue
                shifted=bits[cut:]+bits[:cut]
                inv=sum(sum(shifted[:j]) for j,bit in enumerate(shifted) if bit==0)
                seen[inv%3]+=1
            assert max(seen.values(),default=0)<=capacity(a,b)
            for mask in range(8):
                if all(mask&(1<<r) for r in seen):
                    observed[b,mask]|=1<<h.count(2)
            checked+=1
        for b in range(1,2*a+1):
            for mask in range(8):
                assert residue_support(a,b,{r for r in range(3) if mask&(1<<r)})==observed[b,mask]
    return checked


def outstanding(table,n,a):
    b=n-a;row=table[a,b]
    for h in range(max(a,b),2*a+1):
        area=a*b-h
        bad={r for r in range(3) if not signed_cap(area,row[r]+row[(area-r)%3],n)}
        if bad:
            yield h,bad


def verify(all_layers=False):
    checked=check_small()
    table=get_profiles()
    surviving=[]
    for n in range(70,79):
        for a in range(1,n):
            b=n-a
            if a<=14 or b<=10 or b>2*a or 22*min(a,b)>17*max(a,b):continue
            for h,bad in outstanding(table,n,a):
                assert n-h>len(bad)*capacity(a,b)
                surviving.append((n,a,b,h))
    assert surviving==[(72,31,41,41),(72,41,31,41),(74,32,42,42),(74,42,32,42),
                       (78,34,44,45),(78,44,34,45)]
    print(f'Checked all {checked:,} legal marked words with one to six rights and positive gap sum.')
    print('The six remaining profile cases from 70 to 78 sites all exceed the allowed free-cut capacity.')
    if all_layers:
        possible=cache(residue_support)
        totals=Counter()
        for n in range(30,79):
            for a in range(15,n-10):
                b=n-a
                if b>2*a or 22*min(a,b)>17*max(a,b):continue
                for h,bad in outstanding(table,n,a):
                    if n-h>len(bad)*capacity(a,b):
                        totals['capacity']+=1
                    elif len(bad)<3 and not (possible(a,b,frozenset(bad)) & (1<<(h-a))):
                        totals['transfer']+=1
                    else:
                        totals['remaining']+=1
        assert totals==dict(capacity=74,transfer=74,remaining=547)
        print('Of 695 population/skip triples, capacity excludes 74 and the exact transfer another 74.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--all-layers',action='store_true',help='also reproduce the 30 to 78 population sieve')
    verify(parser.parse_args().all_layers)
