"""Verify the diameter cap for every rotation of disjoint three-site reversals.

Run with Python 3 and assertions enabled. L, A and G records give a pattern,
offset, front length, and two linear sorting words. P records give a
pattern, offset, and physical sorting word. Signed starts are one-based.
"""
from functools import cache
from itertools import accumulate, combinations
from pathlib import Path
from random import Random

from verify_matching_bound import linear_guards, turn
from wrapped4_bridge import apply_affine
from wrapped4_general import shifted, undo
from wrapped4_growth import all_cut_bounds, envelope
from wrapped4_intervals import check, concatenate, insert_many, insert_physical_many
from wrapped4_runs import rectangle


FILE = Path(__file__).with_name('reversal_chart_words.txt')
WIDTH = {'F': 1, 'R': 3}


def width(shape):
    return sum(WIDTH[c] for c in shape)


def labels(shape):
    result = []
    for c in shape:
        start = len(result)
        result.extend(reversed(range(start, start+WIDTH[c])))
    return tuple(result)


def necklace(shape):
    return min(v[j:]+v[:j] for v in (shape, shape[::-1]) for j in range(len(v)))


def mirror(n,word):
    return [(-1 if m>0 else 1)*(1+(-abs(m)-3)%n) for m in word]


def all_linear_orientations(shape,b,p,q):
    n=width(shape)
    for e,front,back in ((b,p,q),(n-b,undo(q),undo(p))):
        yield shape,e,front,back
        yield shape[::-1],n-e,mirror(n,front),mirror(n,back)


def check_physical_guards(shape,b,word):
    n=width(shape)
    for e,path in ((b,word),(n-b,list(shifted(undo(word),-b,n)))):
        for u,f,z in ((shape,e,path),(shape[::-1],n-e,mirror(n,path))):
            initial=[(f+x)%n for x in labels(u)]
            assert [y%n for y in apply_affine(initial,z)]==list(range(n))
            bounds=all_cut_bounds(envelope(n,z))
            for j in list(accumulate((WIDTH[c] for c in u),initial=0))[:-1]:
                assert bounds[j][0]>=j+f-n and bounds[j][1]<=j+f


def record_words():
    rules, roots, tiles = set(), {}, []
    prices = {}
    linear_moves = extra_moves = gap_moves = physical_moves = 0
    for line in FILE.read_text().splitlines():
        kind, shape, raw_b, *rest = line.split()
        n, b = width(shape), int(raw_b)
        turns = list(map(int, rest))
        if kind in ('L','A','G'):
            split, *moves = turns
            tile = labels(shape), b, moves[:split], moves[split:]
            assert 0 <= split <= len(moves) and n % 3 == b % 3 == 0
            charge = 3*len(moves)-b*(n-b)
            for u,e,p,q in all_linear_orientations(shape,b,*tile[2:]):
                sizes=[WIDTH[c] for c in u]
                check((labels(u),e,p,q))
                assert list(linear_guards(sizes,e,p,q))==list(accumulate(sizes,initial=0))
                prices[u,e] = min(charge,prices.get((u,e),charge))
            if kind == 'L':
                assert shape.count('R')%2==0 and abs(n-2*b)<=3 and charge<=0
                rules.update((shape, shape[::-1]))
                tiles.append((shape,tile))
                linear_moves += len(moves)
            elif kind=='A':
                extra_moves += len(moves)
            else:
                gap_moves += len(moves)
        else:
            assert kind == 'P' and all(1 <= abs(m) <= n for m in turns)
            check_physical_guards(shape,b,turns)
            key = necklace(shape), min(b,n-b)
            assert key not in roots
            roots[key] = shape, b, turns
            physical_moves += len(turns)
    assert len(rules) == 28 and max(map(width,rules)) == 27 and linear_moves == 386
    print('Free shapes, physical records, turns in L/A/G/P:',len(rules),len(roots),linear_moves,extra_moves,gap_moves,physical_moves)
    return frozenset(rules), roots, tiles, prices


@cache
def automaton(rules):
    # Each surviving suffix is a proper prefix of a forbidden shape.
    prefixes = {''} | {s[:j] for s in rules for j in range(1,len(s))}
    names = sorted(prefixes)
    indices = {s:i for i,s in enumerate(names)}
    graph = []
    for prefix in names:
        row = []
        for c in 'FR':
            s = prefix+c
            if any(s.endswith(w) for w in rules):
                continue
            while s not in prefixes:
                s = s[1:]
            row.append((indices[s],c))
        graph.append(row)
    return graph


def avoiders(rules):
    graph = automaton(rules)
    # A depth bound above the number of states also rules out any reachable cycle.
    queue = [('',0)]
    for word,state in queue:
        assert len(word) < len(graph)
        queue.extend((word+c,dest) for dest,c in graph[state])
    assert (len(graph),len(queue),max(len(w) for w,_ in queue),max(width(w) for w,_ in queue)) == (86,232,13,29)


def toll(a,b):
    if a*b==0:
        return 0
    if a==b==1:
        return 14
    r = a*b % 3
    return 2*r+6*int(min(a,b)==1 and r!=0)


@cache
def absorption_products():
    """Store a short word for each overlapping product in twelve fixed cells."""
    n=12
    identity=tuple(range(n))
    moves=[sign*(i+1) for i in range(n-3) for sign in (1,-1)]
    def moved(x,m):
        y=list(x)
        turn(y,m)
        return tuple(y)
    def ball(start,depth):
        paths={start:()}
        layer=[start]
        for _ in range(depth):
            nxt=[]
            for x in layer:
                for m in moves:
                    y=moved(x,m)
                    if y not in paths:
                        paths[y]=paths[x]+(m,)
                        nxt.append(y)
            layer=nxt
        return paths
    products={}
    for h in (3,4):
        from_identity=ball(identity,2 if h==3 else 3)
        reversal=list(identity)
        reversal[4:4+h]=reversed(reversal[4:4+h])
        for m in moves:
            start=abs(m)-1
            if start+3<4 or start>=4+h:
                continue
            x=moved(reversal,m)
            other=ball(x,2)
            mid=next((v for v in other if v in from_identity),None)
            if mid is None:
                assert h==3
                j=next(j for j in (3,4) if x==identity[:j]+identity[j:j+4][::-1]+identity[j+4:])
                entry=(j-4,None)
            else:
                word=list(from_identity[mid])+undo(other[mid])
                assert tuple(apply_affine(identity,word))==x
                entry=(0,word)
            products[h,start-4,1 if m>0 else -1]=entry
    assert len(products)==26 and sum(w is None for _,w in products.values())==2
    return products


def restore_short_reversal(n,start,word):
    """Prepend a reversal at start for at most three extra turns when absorption succeeds."""
    if n<12:
        raise ValueError('The local product table uses a twelve-site circle or larger.')
    def offset(at,m):
        return (abs(m)-1-at+3)%n-3
    def rewrite(h,at,m,left=False):
        sign=1 if m>0 else -1
        shift,path=absorption_products()[h,offset(at,m),-sign if left else sign]
        if path is None:
            return (at+shift)%n,None
        return at,list(shifted(undo(path) if left else path,at-4,n))
    for i,m in enumerate(word):
        if offset(start,m)<3:
            at,short=rewrite(3,start,m)
            before,after=list(word[:i]),list(word[i+1:])
            if short is not None:
                return before+short+after
            for j,v in enumerate(after):
                if offset(at,v)<4:
                    _,short=rewrite(4,at,v)
                    return before+after[:j]+short+after[j+1:]
            for j in range(len(before)-1,-1,-1):
                if offset(at,before[j])<4:
                    _,short=rewrite(4,at,before[j],left=True)
                    return before[:j]+short+before[j+1:]+after
            break
    raise ValueError('The word leaves an isolated reversal on its support.')


def root_price(roots,prices):
    prices=dict(prices)
    prices['R',0]=prices['R',3]=9
    @cache
    def deletions(shape):
        options=set()
        for i in range(len(shape)):
            word=shape[i:]+shape[:i]
            for k in range(1,len(word)):
                part=word[:k]
                h=width(part)
                if h%3 or width(word)-h<3:
                    continue
                for j in range(0,h+1,3):
                    if (part,j) in prices:
                        options.add((necklace(word[k:]),h,j,prices[part,j]))
        return options
    @cache
    def price(shape,b):
        n=width(shape)
        best=9*shape.count('R')+toll(b,n-b)
        key=(shape,min(b,n-b))
        if key in roots:
            best=min(best,3*len(roots[key][2])-b*(n-b))
        for remaining,h,j,charge in deletions(shape):
            if 0<=b-j<=n-h:
                best=min(best,charge+price(remaining,b-j))
        # Clear an original R before constructing the word for its three fixed sites.
        if 'F' in shape:
            for i,c in enumerate(shape):
                if c=='R':
                    changed=necklace(shape[:i]+'FFF'+shape[i+1:])
                    best=min(best,9+price(changed,b))
        return best
    return price


def core_necklaces(n,rules):
    # Retain at least twelve sites and at least one singleton F.
    representatives = set()
    for fixed in range(n%3,n+1,3):
        if not fixed:
            continue
        reverse = (n-fixed)//3
        forbidden = [w for w in rules if width(w)<=n-12 and w.count('F')<fixed]
        def visit(w,f,r):
            if f>fixed or r>reverse or any(w.endswith(x) for x in forbidden):
                return
            if f==fixed and r==reverse:
                if not any(x in w+w for x in forbidden):
                    representatives.add(necklace(w))
                return
            visit(w+'F',f+1,r)
            visit(w+'R',f,r+1)
        visit('',0,0)
    return representatives


def check_centers(rules,roots,price):
    counts = []
    required = set()
    for n in range(12,39):
        shapes = core_necklaces(n,rules)
        for shape in shapes:
            for d in range(n%2,4,2):
                b = (n-d)//2
                if 'R' in shape:
                    required.add((shape,b))
                    _,_,word = roots[shape,b]
                    charge = 3*len(word)-b*(n-b)
                else:
                    charge = toll(b,n-b)
                assert charge <= 4
                if n%3 == b%3 == 0:
                    assert charge <= 3*(shape.count('R')%2)
            for d in range(4+n%2,8,2):
                b=(n-d)//2
                assert price(shape,b) <= 3*((n*n//4+4)//3)-b*(n-b)
        counts.append(len(shapes))
    assert counts == [9,11,15,5,6,6,8,9,12,9,7,7,5,7,7,1,2,0,1,1,0,0,0,0,0,0,0]
    assert len(required)==250
    print('Centered necklaces, offset pairs, and physical records:',sum(counts),2*sum(counts),len(required))


def check_small_widths(price):
    total=0
    for n in range(21,31):
        for b in range(1,6):
            allowance=3*((n*n//4+4)//3)-b*(n-b)
            candidates=set()
            for r in range(1,(n-1)//3+1):
                if 9*r+toll(b,n-b)<=allowance:
                    continue
                letters=n-2*r
                for positions in combinations(range(letters),r):
                    word=['F']*letters
                    for i in positions:
                        word[i]='R'
                    candidates.add(necklace(''.join(word)))
            assert all(price(w,b)<=allowance for w in candidates)
            total+=len(candidates)
    assert total==291
    print('Finite small-width necklace and offset pairs:',total)


def join_regions(prefix,suffix):
    if not prefix:
        return concatenate(suffix)
    if not suffix:
        return concatenate(prefix)
    s,b,front,back=concatenate(prefix)
    t,e,other_front,other_back=concatenate(suffix)
    n,h=len(s),len(t)
    first=list(front)+list(shifted(other_front,n,n+h))+rectangle(n-b,e,b)
    second=rectangle(h-e,b,n-b)+list(back)+list(shifted(other_back,n,n+h))
    return tuple(s)+tuple(n+i for i in t),b+e,first,second


def check_constructions(roots,tiles):
    rng=Random(40211)
    total=0
    for _ in range(48):
        shape,b,word=rng.choice(list(roots.values()))
        cuts=list(accumulate((WIDTH[c] for c in shape),initial=0))[:-1]
        outer=[]
        for cut in sorted(rng.sample(cuts,min(2,len(cuts)))):
            inner_shape,inner=rng.choice(tiles)
            inner_cut=rng.choice(list(accumulate((WIDTH[c] for c in inner_shape),initial=0))[:-1])
            _,grandchild=rng.choice(tiles)
            outer.append((cut,insert_many(inner,[(inner_cut,grandchild)])))
        initial,turns=insert_physical_many(labels(shape),b,word,outer)
        n=len(initial)
        assert [i%n for i in apply_affine(initial,turns)]==list(range(n))
        total+=len(turns)
    # Clear the remaining three-site reversals with halo restored, then test the two-region construction.
    for _ in range(96):
        s=rng.randrange(3,16)
        entries=[]
        for i in range(s):
            if rng.randrange(3)==0:
                entries.append(rng.choice(tiles)[1])
            entries.append(None)
        entries.append(rng.choice(tiles)[1])
        e=rng.randrange(s+1)
        pre,post=[],[]
        remaining=e
        for tile in entries:
            row=pre if remaining else post
            if tile is None:
                tile=((0,),int(remaining>0),[],[])
                remaining-=int(remaining>0)
            row.append(tile)
        sigma,b,p,q=join_regions(pre,post)
        n=len(sigma)
        second=list(shifted(q,b,n)); path=list(shifted(p,0,n))+second
        assert [i%n for i in apply_affine([(v+b)%n for v in sigma],path)]==list(range(n))
        assert 3*len(path)<=b*(n-b)+toll(e,s-e)
        # Intervals of three surviving sites that are physically consecutive may carry R.
        free=[];at=0
        for t in entries:
            if t is None:free.append(at)
            at+=1 if t is None else len(t[0])
        rev=[];i=0
        while i+2<len(free):
            if free[i+2]==free[i]+2 and rng.randrange(2):
                rev.append(free[i]);i+=3
            else:
                i+=1
        initial=[(v+b)%n for v in sigma];prefix=[]
        for j in rev:
            initial[j:j+3]=reversed(initial[j:j+3])
            prefix.extend(shifted((1,2,3,-1,-3),j,n))
        assert [i%n for i in apply_affine(initial,prefix+path)]==list(range(n))
        total+=len(prefix)+len(path)
    print('Labeled test words and turns:',144,total)


if __name__=='__main__':
    rules, roots, tiles, prices = record_words()
    absorption_products()
    avoiders(rules)
    price = root_price(roots,prices)
    check_centers(rules,roots,price)
    check_small_widths(price)
    check_constructions(roots,tiles)
