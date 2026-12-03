"""Physical charts for ordered moving classes with few crossings above their population."""
from argparse import ArgumentParser
from collections import defaultdict, deque
from functools import cache
from gzip import decompress
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from random import Random
import subprocess

from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_charts import ring_from_digits
from verify_tight_ring_cut_residues import capacity, outstanding, residue_support
from verify_tight_ring_complete import get_profiles
from verify_tight_ring_critical_tiles import Chart, join
from verify_tight_ring_small_deficits import physical
from verify_triple_tiles import turn
from wrapped4_general import shifted
from wrapped4_runs import rectangle


LEDGER = Path(__file__).with_name('tight_ring_ordered_tiles.txt.gz')


def rotation_budget(n):
    return (n*n//4+4)//3


def direct_sum(parts):
    values = []
    for part in parts:
        start = len(values)
        values.extend(start+x for x in part)
    return tuple(values)


def elementary(widths):
    return direct_sum((k, *range(k)) for k in widths)


def read_chart_file(path):
    charts = {}
    for row in decompress(path.read_bytes()).decode().splitlines():
        header, fwd, back = row.split('|')
        q, code = header.split()
        v = tuple(ord(c)-97 for c in code)
        q, n = int(q), len(v)
        assert sorted(v) == list(range(n)) and 0 < q < n and (q,v) not in charts
        f, b = list(map(int,fwd.split())), list(map(int,back.split()))
        assert all(1 <= abs(g) <= n-3 for g in f+b)
        physical([(x+q)%n for x in v],f+list(shifted(b,q,n)))
        charts[q,v] = Chart(n,q,f,b)
    return charts


def load_charts():
    charts = read_chart_file(LEDGER)
    assert len(charts) == 3130
    return charts


def cost(chart):
    return len(chart.front)+len(chart.back)


def shapes(q,t,z):
    """All line intervals with q positive displacements and strictly ordered classes."""
    k = q+z-t
    n = k+q
    if k < 1:
        return
    sites = set(range(n))
    for left_tail in combinations(range(1,n),q-1):
        left = (0,*left_tail)
        right = sorted(sites.difference(left))
        for extra in combinations_with_replacement(range(k),t):
            targets = [i-1 for i in right]
            for j in extra:
                targets[j] -= 1
            if targets[0] < 0 or any(x >= y for x,y in zip(targets,targets[1:])):
                continue
            rest = sorted(sites.difference(targets))
            if any(x >= y for x,y in zip(left,rest)):
                continue
            v = [0]*n
            for i,x in zip(left,rest):
                v[i] = x
            for i,x in zip(right,targets):
                v[i] = x
            yield tuple(v)


def literal_control():
    tally = 0
    for n in range(4,8):
        literal = defaultdict(set)
        for v in permutations(range(n)):
            left = [x for i,x in enumerate(v) if i<x]
            right = [x for i,x in enumerate(v) if i>x]
            if len(left)+len(right)!=n or left!=sorted(left) or right!=sorted(right):
                continue
            h = sum(i-x for i,x in enumerate(v) if i>x)
            literal[len(left),h-len(right),h-len(left)].add(v)
        for q in range(1,n):
            for t in range(3):
                z = n-2*q+t
                if z >= 0:
                    found = list(shapes(q,t,z))
                    assert len(found)==len(set(found)) and set(found)==literal[q,t,z]
                    tally += len(found)
    return tally


@cache
def six_actions():
    root = tuple(range(6))
    paths = {root:()}
    queue = deque([root])
    while queue:
        v = queue.popleft()
        for g in (1,-1,2,-2,3,-3):
            p = list(v)
            turn(p,g)
            w = tuple(p)
            if w not in paths:
                paths[w] = (*paths[v],g)
                queue.append(w)
    return paths


def exchange(a,b,at,n):
    if a+b >= 4:
        return list(rectangle(a,b,at))
    paths = []
    for start in range(max(0,at+a+b-6),min(at,n-6)+1):
        i = at-start
        v = list(range(6))
        v[i:i+a+b] = v[i+a:i+a+b]+v[i:i+a]
        paths.append(list(shifted(six_actions()[tuple(v)],start,n)))
    word = min(paths,key=len)
    assert len(word) <= rectangle_cost(a,b)
    return word


def group_charts(charts,n):
    """Join charts with a common ambient line. Short exchanges restore their borrowed sites."""
    def build(parts,at):
        if len(parts)==1:
            s = parts[0]
            return Chart(s.size,s.lower,list(shifted(s.front,at,n)),list(shifted(s.back,at,n)))
        a = build(parts[:-1],at)
        b = build(parts[-1:],at+a.size)
        p,q = a.size-a.lower,a.lower
        r,s = b.size-b.lower,b.lower
        return Chart(a.size+b.size,q+s,a.front+b.front+exchange(p,s,at+q,n),
                     exchange(r,q,at+p,n)+a.back+b.back)
    return build(charts,0)


def basic_price(k):
    a,b,c = k
    def end(x,y,z):
        return rectangle_cost(x,1)+rectangle_cost(y,1)+rectangle_cost(x+y,1)+rectangle_cost(z,2)
    return min(end(a,b,c),end(c,b,a))


def basic_chart(k):
    n = 3+sum(k)
    blocks = [Chart(x+1,1,[],[]) for x in k]
    a,b,c = k
    first = group_charts(blocks,n)
    # Build the other association in the same ambient line, including all guards.
    f = exchange(b,1,2+a,n)+exchange(a,2,1,n)
    r = exchange(b+c,1,a,n)+exchange(c,1,a+b+1,n)
    last = Chart(n,3,f,r)
    best = min((first,last),key=cost)
    assert cost(best) <= basic_price(k)
    return best


def elementary_lemma(charts):
    exceptions = 0
    for e in range(15):
        for x in range(e+1):
            for y in range(e-x+1):
                k = (1+x,1+y,1+e-x-y)
                price = basic_price(k)
                cap = 1 if e==0 else e-1 if e<=2 else e-2
                if price-sum(k)>cap:
                    ch = charts[3,elementary(k)]
                    assert cost(ch)-sum(k) <= cap
                    exceptions += 1
    # Four exchanges each have threefold excess at most 14.
    assert 53-15 <= 3*(15-2)
    for k,saving in [((1,)*6,0),((1,)*4+(2,)+(1,)*7,-1),
                     ((1,2)+(1,)*5+(2,)+(1,)*4,0)]:
        ch = charts[len(k),elementary(k)]
        assert cost(ch)-len(k)*sum(k)//3 <= saving
    for pos in range(6):
        k = tuple(3 if j==pos else 1 for j in range(6))
        assert cost(charts[6,elementary(k)]) <= 16
    assert all(rotation_budget(12+d)-6*(6+d)//3 >= d-2 for d in range(2,100))
    return exceptions


def elementary_trace(widths,charts):
    """Choose a cyclic cut and a cheapest sequence of certified three-, six- and twelve-block pieces."""
    m, n = len(widths), len(widths)+sum(widths)
    assert m%3==0
    candidates = []
    for j in range(m):
        k = widths[j:]+widths[:j]
        dp = {0:(0,[])}
        for i in range(3,m+1,3):
            choices = []
            for q in (3,6,12):
                if q>i:
                    continue
                block = tuple(k[i-q:i])
                ch = charts.get((q,elementary(block)))
                if q==3 and (ch is None or basic_price(block)<cost(ch)):
                    ch = basic_chart(block)
                if ch is not None:
                    old,parts = dp[i-q]
                    choices.append((old+cost(ch)-q*sum(block)//3,parts+[ch]))
            dp[i] = min(choices,key=lambda a:a[0])
        candidates.append((*dp[m],k))
    charge, parts, k = min(candidates,key=lambda a:a[0])
    ch = parts[0]
    for p in parts[1:]:
        ch = join(ch,p)
    assert cost(ch)==m*sum(k)//3+charge
    physical([(x+m)%n for x in elementary(k)],ch.front+list(shifted(ch.back,m,n)))
    d = sum(k)-m
    assert charge <= (1 if d==0 else d if d==1 else d-1)
    assert cost(ch) <= rotation_budget(n)
    return cost(ch)


def population_tables(charts):
    groups = defaultdict(list)
    for t in range(3):
        for z in range(12):
            for v in shapes(3,t,z):
                groups[t,z].append((v,cost(charts[3,v])-(len(v)-3)))
    singles = {k:max(c for _,c in vs) for k,vs in groups.items()}
    pairs = {}
    for t in range(3):
        for z in range(12):
            worst = -1000
            for r in range(t+1):
                for y in range(z+1):
                    for (v,c),(w,b) in product(groups[r,y],groups[t-r,z-y]):
                        price = c+b
                        if price>z%2:
                            u = direct_sum((v,w))
                            ch = charts.get((6,u))
                            if ch is not None:
                                price = min(price,cost(ch)-2*(len(u)-6))
                        worst = max(worst,price)
            pairs[t,z] = worst
    return singles,pairs


def sum_charges(parts,t,z):
    table = {(0,0):0}
    for bound in parts:
        nxt = {}
        for (r,y),value in table.items():
            for (a,b),price in bound.items():
                if r+a<=t and y+b<=z:
                    key = (r+a,y+b)
                    nxt[key] = max(nxt.get(key,-1000),value+price)
        table = nxt
    return table[t,z]


def tight_example(k,t,charts):
    # Perturb small ordered tiles and concatenate them at known free cuts.
    rng = Random(8013+k+t)
    m = 3*k
    parts = []
    z = 9+t
    for i in range(k):
        portion = rng.randrange(z+1) if i+1<k else z
        r = min(t,rng.randrange(3)) if i+1<k else t
        group = list(shapes(3,r,portion))
        v = rng.choice(group)
        parts.append(v)
        t -= r
        z -= portion
    source = direct_sum(parts)
    joined = []
    for i in range(0,len(parts)-1,2):
        v,w=parts[i:i+2]
        ch=join(charts[3,v],charts[3,w])
        alternative=charts.get((6,direct_sum((v,w))))
        if alternative and cost(alternative)<cost(ch):
            ch=alternative
        joined.append(ch)
    if len(parts)%2:
        joined.append(charts[3,parts[-1]])
    chart=joined[0]
    for ch in joined[1:]:
        chart=join(chart,ch)
    n=len(source)
    assert cost(chart)<=rotation_budget(n)
    physical([(x+m)%n for x in source],chart.front+list(shifted(chart.back,m,n)))
    return cost(chart)


def check_circular_classes():
    checked = 0
    exchanged = 0
    rng = Random(6214)
    for _ in range(10000):
        word = [rng.randrange(6)]
        for _ in range(rng.randrange(4,19)):
            x = word[-1]
            word.append(rng.choice([y for y in range(6) if x%3<=1+y//3<=x%3+1+x//3]))
        if not word[-1]%3<=1+word[0]//3<=word[-1]%3+1+word[-1]//3:
            continue
        a,b = len(word),sum(x%3 for x in word)
        h = sum(1+x//3 for x in word)
        if min(a,b)<2 or h-max(a,b)>2:
            continue
        sites,left,lift = ring_from_digits(''.join(map(str,word)))
        n = a+b
        rel = [(x-b)%n for x in lift]
        rights = set(sites)
        if a<b:
            inverse = [0]*n
            for i,x in enumerate(rel):
                inverse[x]=i
            rights = {rel[i] for i in left}
            rel = inverse
            exchanged += 1
        k,m = max(a,b),min(a,b)
        blocked = {(i-j)%n for i in rights for j in range((i-rel[i])%n)}
        cuts = sorted(set(range(n))-blocked)
        assert sum((i-rel[i])%n for i in rights)==h
        assert set(cuts).isdisjoint(rights) and len(cuts)>=m-(h-k)
        if not cuts:
            continue
        origin = cuts[0]
        v = tuple((rel[(origin+j)%n]-origin)%n for j in range(n))
        count = 0
        for end in range(1,n+1):
            if max(v[:end])==end-1:
                count+=1
                assert (origin+end)%n in cuts
        assert count==len(cuts)
        if h==k:
            widths=[]
            for i in range(n):
                if (origin+i)%n not in rights:
                    widths.append(0)
                else:
                    widths[-1]+=1
            assert len(widths)==m and min(widths)>=1 and elementary(widths)==v
        checked+=1
    assert checked>=150 and exchanged>=30
    return checked,exchanged


def kernel_prices(charts):
    rows=[]
    for (q,v),chart in sorted(charts.items()):
        k=tuple(x-i for i,x in enumerate(v) if x>i)
        if len(k)==q and max(k)<=3 and elementary(k)==v:
            rows.append(''.join(map(str,k))+' '+str(cost(chart)-q*sum(k)//3))
    return '\n'.join(rows)+'\n'


def kernel_checks(charts,native):
    for distance in range(1,60):
        changes=sum(((phase+distance)//3-phase//3)%2 for phase in range(3))
        assert changes==min(distance%6,(-distance)%6)
    for m in range(3,34,3):
        for mask in combinations(range(m),min(3,m)):
            gaps=[(mask[(j+1)%len(mask)]-pos)%m for j,pos in enumerate(mask)]
            total=0
            for phase in range(3):
                ids=sorted({((pos-phase)%m)//3 for pos in mask})
                total+=sum(((ids[(j+1)%len(ids)]-v)%(m//3) if len(ids)>1 else m//3)%2
                           for j,v in enumerate(ids))
            assert total==sum(min(g%6,(-g)%6) for g in gaps)
    if native:
        p=subprocess.run([native],input=kernel_prices(charts),capture_output=True,text=True,check=True)
        assert p.stdout==''
        results=[list(map(int,row.split()[1:])) for row in p.stderr.splitlines()]
        assert results==[[4,29,678,678,604,0],[5,66,2754,2754,2403,0],
                         [6,145,10770,10458,9011,0],[7,295,37776,37776,32232,0],
                         [8,594,131868,131868,111706,0]]
        print('Reduced circles physically covered',sum(row[4] for row in results))


def check_population():
    table = get_profiles()
    remaining = {}
    for n in (63,64,66,68,69):
        for a in range(15,n-10):
            b=n-a
            if b>2*a or 22*min(a,b)>17*max(a,b):
                continue
            for h,bad in outstanding(table,n,a):
                if n-h>len(bad)*capacity(a,b):
                    continue
                if residue_support(a,b,bad)&(1<<(h-a)):
                    remaining.setdefault(n,set()).add((min(a,b),max(a,b),h))
    assert remaining=={63:{(27,36,37)},69:{(30,39,39),(30,39,41)}}


def verify(native=None):
    charts=load_charts()
    controls=literal_control()
    exceptional=elementary_lemma(charts)
    kernel_checks(charts,native)
    print('Circular ordered-class controls, including inversions',check_circular_classes())
    singles,pairs=population_tables(charts)
    assert [[pairs[t,z] for z in range(12)] for t in range(3)]==[
        [0,1,0,1,0,1,0,1,4,3,4,3],[0,1,0,1,0,1,0,1,4,3,4,3],
        [0,1,0,1,2,1,2,3,4,3,4,5]]
    for m,k in ((27,36),(30,39)):
        ceilings=[]
        for t in range(3):
            parts=[pairs]*(m//6)+[singles]*(m%6//3)
            charge=sum_charges(parts,t,k-m+t)
            ceiling=m*k//3+charge
            assert ceiling<=rotation_budget(m+k)
            ceilings.append(ceiling)
        print('Ordered two-class physical ceilings',m,k,ceilings)
    check_population()
    rng=Random(112869)
    layouts=[(1,)*6,(3,)+(1,)*5,((2,)+(1,)*5)*5,((2,)+(1,)*11)*3,
             (20,1,2),(1,1,20),(2,20,1),(15,3,8),(1,2,1)*5]
    for m in (6,9,12,15,18,21):
        for _ in range(9):
            v=[1]*m
            for j in range(rng.randrange(16)):
                v[rng.randrange(m)]+=1
            layouts.append(tuple(v))
    turns=sum(elementary_trace(k,charts) for k in layouts)
    for m in (9,10):
        for t in range(3):
            turns+=tight_example(m,t,charts)
    print('Charts',len(charts),'local turns',sum(map(cost,charts.values())),
          'literal small layouts',controls,'elementary table exceptions',exceptional)
    print('Joined labeled replays',len(layouts)+6,'moves',turns)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--kernel',type=Path,help='Replay the finite neutral-gap census with the compiled C++ verifier.')
    args=parser.parse_args()
    verify(args.kernel.resolve() if args.kernel else None)
