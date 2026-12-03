"""Verify the prescribed cap through 29 sites and with at most 14 right movers at every size."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_complete import excess, get_profiles
from verify_tight_ring_finite import independent_layer, parse, verified_data
from verify_tight_ring_small_deficits import board, physical

TOTAL = (47_913_894_620,2_836_196_237,150_692,892_036_140,1_943_954_858,54_547)


def layers_to_check(table):
    batches=[]
    for n in range(27,64):
        for a in range((n+2)//3,n):
            b=n-a
            if a<=12 or b<=10 or (n>29 and a>14):
                continue
            if any(not signed_cap(a*b-h,excess(table,a,b,h),n) for h in range(max(a,b),2*a+1)):
                batches.append((n,a))
    return batches


def verify(native=None):
    table=get_profiles()
    lines=verified_data('tight_ring_fourteen_and_29.txt.gz',
                        'ba9261f99332617bf610f7f6db6ae068e014a64b670dba2c20ba8d285f00df9f')
    cut=lines.index('Words')
    layers,remaining=parse(lines[:cut])
    assert sorted(layers)==layers_to_check(table) and len(layers)==27
    if native:
        assert parse(l for f in native for l in f.read_text().splitlines())==(layers,remaining)
    totals=tuple(map(sum,zip(*layers.values())))
    assert totals==TOTAL
    by_layer=Counter((n,len(w)) for n,w in remaining)
    for (n,a),r in layers.items():
        assert independent_layer(n,a,table)==r[:4] and by_layer[n,a]==r[5]
    seen=set()
    turns=0
    for line in lines[cut+1:]:
        header,word=line.split('|')
        ns,w=header.split()
        n=int(ns)
        assert (n,w) in remaining and (n,w) not in seen
        rights,b,p,_=board(w)
        assert len(rights)==len(w) and len(p)==len(w)+b==n
        generators=list(map(int,word.split()))
        assert len(generators)<=(n*n//4+4)//3
        physical(p,generators)
        seen.add((n,w))
        turns+=len(generators)
    assert seen==remaining and turns==3_606_833
    print('Verified 27 mover-count layers, 2,836,196,237 necklaces and 54,547 labeled words,',
          'using 3,606,833 physical turns.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--layers',type=Path,nargs='+')
    parser.add_argument('--print-layers',action='store_true')
    args=parser.parse_args()
    if args.print_layers:
        for n,a in layers_to_check(get_profiles()):
            print(n,a)
    else:
        verify(args.layers)
