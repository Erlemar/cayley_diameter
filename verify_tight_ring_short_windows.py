"""Check the sharp wrapped-four cap with at most 12 right movers or at most 10 left movers."""
from argparse import ArgumentParser
from pathlib import Path

from verify_tight_ring_binary_bound import signed_cap
from verify_tight_ring_complete import excess,get_profiles
from verify_tight_ring_finite import independent_layer,parse
from verify_tight_ring_small_deficits import HERE,board,physical


def candidate_layers():
    table=get_profiles()
    groups=[]
    for n in range(27,64):
        for a in range((n+2)//3,n):
            b=n-a
            if a>12 and b>10:
                continue
            for h in range(max(a,b),min(2*a,a*b)+1):
                if not signed_cap(a*b-h,excess(table,a,b,h),n):
                    groups.append((n,a))
                    break
    return groups


def verify(native):
    groups=candidate_layers()
    data=(HERE/'tight_ring_short_windows.txt').read_text().splitlines()
    cut=data.index('Words')
    table=get_profiles()
    layers,unresolved=parse(data[:cut])
    assert sorted(layers)==groups and len(layers)==13
    if native:
        assert parse(l for path in native for l in path.read_text().splitlines())==(layers,unresolved)
    for (n,a),row in layers.items():
        assert row[:4]==independent_layer(n,a,table)
        assert row[5]==sum(size==n and len(w)==a for size,w in unresolved)
    for right,wanted in ((True,(514932,0,698,514228,6)),(False,(648417494,287859,644778664,3350971,0))):
        rows=[row[1:] for (n,a),row in layers.items() if (a<=12)==right]
        assert tuple(map(sum,zip(*rows)))==wanted
    seen=set()
    for line in data[cut+1:]:
        header,letters=line.split('|')
        ns,w=header.split();n=int(ns)
        assert (n,w) in unresolved and (n,w) not in seen and n==27
        r,b,p,_=board(w)
        assert len(p)==n and (len(r),b)==(12,15)
        moves=list(map(int,letters.split()))
        assert len(moves)<=62
        physical(p,moves)
        seen.add((n,w))
    assert seen==unresolved and len(seen)==6
    print('Verified all 13 remaining layers, 648,932,426 necklaces and six labeled sorts on 27 sites.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--print-layers',action='store_true')
    parser.add_argument('--layers',type=Path,nargs='+')
    args=parser.parse_args()
    if args.print_layers:
        for n,a in candidate_layers():
            print(n,a)
    else:
        verify(args.layers)
