"""Prove the last difference-six class for strict lifts with two extra crossings."""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import defaultdict
from functools import cache
from itertools import accumulate, product
from math import comb
import os
from pathlib import Path
from random import Random
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_four_run_diameter import rectangle_cost
from verify_tight_ring_crossing_surplus import Chart, local_action, merge
from verify_tight_ring_ordered_tiles import physical, shifted
from verify_tight_ring_two_marks_sparse import BANK, HERE, NEUTRAL, component, patterns, read_chart_file
from verify_tight_ring_two_surplus_gaps import shape

RESIDUAL = (123, (2, 0, 1, 2, 1, 2, 0, 3))


def line_plan(seq, forbidden, bank):
    """Cheapest linear chart whose leaves avoid every pair of designated positions."""
    pos = (0, *accumulate(bank[(a,)][0] for a in seq))
    neg = (0, *accumulate(bank[(a,)][1] for a in seq))
    @cache
    def split(i, j):
        leaf = bank.get(seq[i:j])
        value = leaf[2] if leaf and all(i > a or j <= b for a, b in forbidden) else 10**8
        chosen = 0
        for middle in range(i + 1, j):
            left, right = split(i, middle), split(middle, j)
            cost = left[0] + right[0] + rectangle_cost(neg[middle]-neg[i], pos[j]-pos[middle])
            cost += rectangle_cost(neg[j]-neg[middle], pos[middle]-pos[i])
            if cost < value:
                value, chosen = cost, middle
        return value, chosen

    def tree(i, j):
        middle = split(i,j)[1]
        if not middle:
            assert seq[i:j] in bank
            return i, j, None, None
        return i, j, tree(i, middle), tree(middle, j)
    cost = split(0,len(seq))[0]
    result = tree(0,len(seq))
    split.cache_clear()
    return 3*cost-pos[-1]*neg[-1], result


def half_plan(special, residues, flags, bank):
    seq, marks = [], []
    for j, (a,r) in enumerate(zip(special, residues)):
        marks.append(len(seq))
        seq.extend((a,)+(0,)*(r+6*((flags>>j)&1)))
    forbidden = [(marks[j],marks[j+1]) for j in range(3) if flags & (1<<j)]
    charge, tree = line_plan(tuple(seq), forbidden, bank)
    return charge, tuple(seq), tree, marks


def boundaries(tree):
    i, j, left, right = tree
    if left is None:
        return [i, j]
    return boundaries(left)[:-1] + boundaries(right)


def realize(seq, tree, additions, at, n, bank):
    """Insert six neutral pairs at each selected boundary, in the same physical tree."""
    neutral = (0,)*6
    def leaf(key, origin):
        q, k, _, kind, front, back = bank[key]
        if kind == 'word':
            f,b = (list(shifted(x,origin,n)) for x in (front,back))
        else:
            f,b = (local_action(x,origin,n) for x in (front,back))
        return Chart(q+k,q,f,b)

    def grow(node, origin):
        i, j, left, right = node
        if left is not None:
            a = grow(left,origin)
            return merge(a,grow(right,origin+a.size),origin,n)
        extra = additions.get(i,0)
        block = leaf(seq[i:j],origin+12*extra)
        for k in reversed(range(extra)):
            start = origin+12*k
            block = merge(leaf(neutral,start),block,start,n)
        return block
    block = grow(tree,at)
    for _ in range(additions.get(len(seq),0)):
        block = merge(block,leaf(neutral,at+block.size),at,n)
    return block


def expand(seq, additions):
    return tuple(a for j in range(len(seq)+1)
                 for a in ((0,)*(6*additions.get(j,0)) + seq[j:j+1]))


def replay(seq, chart, catalog):
    q,k,v = shape(seq,catalog)
    n=q+k
    assert (chart.size,chart.lower) == (n,q)
    word = chart.front + list(shifted(chart.back, q, n))
    physical([(x+q)%n for x in v],word)
    assert len(word) <= (n*n//4+4)//3
    return word


def code(r):
    return ((r[0]*6+r[1])*6+r[2])*6+r[3]


def independent_splits(cases, tables, catalog):
    """Group the first split by charge and residue, then test the three other cuts literally."""
    digits = list(product(range(6),repeat=4))
    summaries = {}
    for w, prices in tables.items():
        q,k,_ = shape(w,catalog)
        signatures = [(sum(r)%6,cost) for r,cost in zip(digits,prices)]
        by_value = defaultdict(list)
        for r, sig in zip(digits,signatures):
            by_value[sig].append(r)
        summaries[w] = q,k,signatures,by_value

    def meets(left, right, a, b):
        g,ca = a
        h,cb = b
        q,k = left[0]+g, left[1]+g
        e,l = right[0]+h, right[1]+h
        m,K = q+e,k+l
        toll = 3*(rectangle_cost(q,l)+rectangle_cost(e,k))-q*l-e*k
        cap = ((m+K)**2//4+4)//3
        price = (m*K + ca + cb + toll)//3
        return price-price%2 <= cap

    remaining = []
    first_misses = 0
    for i,s in cases.items():
        doubled = s+s
        halves = [(summaries[doubled[j:j+4]],summaries[doubled[j+4:j+8]]) for j in range(4)]
        left,right = halves[0]
        for a,ls in left[3].items():
            for b,rs in right[3].items():
                if meets(left,right,a,b):
                    continue
                first_misses += len(ls)*len(rs)
                for l,r in product(ls,rs):
                    g = l+r
                    for j,(x,y) in enumerate(halves[1:],1):
                        u = g[j:j+4]
                        v = g[j+4:]+g[:j]
                        if meets(x,y,x[2][code(u)],y[2][code(v)]):
                            break
                    else:
                        remaining.append((i,g))
    assert first_misses==420832 and remaining==[RESIDUAL]
    print('Independent grouped split test: first-cut misses',first_misses,
          'after the three other cuts',len(remaining),flush=True)


def controls(cases, tables, bank, catalog):
    rng = Random(1049)
    distinct = sorted(tables)
    # Independent Python linear recurrences at one residue for each half word.
    count = 0
    for w in distinct:
        r = tuple(rng.randrange(6) for _ in w)
        charges = [half_plan(w,r,f,bank)[0] for f in range(8)]
        assert max(charges) == tables[w][code(r)]
        count += len(charges)
    print('Independently reconstructed half charges across flag choices', count, flush=True)

    examples = turns = 0
    for index in sorted(cases)[::7]:
        kernel = cases[index]
        r = tuple(rng.randrange(6) for _ in kernel)
        m = 10+sum(r)
        n = 2*m+6
        for start in range(4):
            w,g=kernel[start:]+kernel[:start],r[start:]+r[:start]
            q = [sum(bank[(a,)][0] for a in w[i:i+4])+sum(g[i:i+4]) for i in (0,4)]
            k = [sum(bank[(a,)][1] for a in w[i:i+4])+sum(g[i:i+4]) for i in (0,4)]
            extra = sum(tables[w[i:i+4]][code(g[i:i+4])] for i in (0,4))
            extra += 3*rectangle_cost(q[0],k[1])-q[0]*k[1] + 3*rectangle_cost(q[1],k[0])-q[1]*k[0]
            upper = (m*(m+6)+extra)//3
            if upper-upper%2 <= (n*n//4+4)//3:
                break
        else:
            raise AssertionError((index,r))
        for flags in (0, 5, 7):
            parts = []
            for side in (0,4):
                half = w[side:side+4]
                digits = g[side:side+4]
                charge,seq,tree,marks = half_plan(half,digits,flags,bank)
                assert charge <= tables[half][code(digits)]
                cuts = boundaries(tree)
                grow = {}
                for j in range(3):
                    if flags & (1<<j):
                        place = cuts[bisect_left(cuts,marks[j]+1)]
                        assert place<=marks[j+1]
                        grow[place] = 1+(side+j)%2
                if flags:
                    grow[len(seq)] = 2
                actual = expand(seq,grow)
                parts.append((seq,tree,grow,actual))
            actual = parts[0][3]+parts[1][3]
            q,k,v = shape(actual,catalog)
            a = realize(*parts[0][:3],0,q+k,bank)
            b = realize(*parts[1][:3],a.size,q+k,bank)
            turns += len(replay(actual,merge(a,b,0,q+k),catalog))
            examples += 1
    print('Physical two-half circles with independent simultaneous enlargements',examples,'turns',turns,flush=True)


def final_root(kernel, residues, catalog, bank):
    seq = tuple(a for a,g in zip(kernel,residues) for a in (a,)+(0,)*g)
    best = None
    # Every leaf contains at most one nonneutral component, protecting all eight gaps.
    for cut in range(len(seq)):
        s = seq[cut:]+seq[:cut]
        marks = [i for i,a in enumerate(s) if a]
        charge, tree = line_plan(s,list(zip(marks,marks[1:])),bank)
        if best is None or charge < best[0]:
            best = charge, s, tree, cut
    charge, s, tree, cut = best
    q,k,v = shape(s,catalog)
    assert (q,k,charge)==(21,27,3)
    actual = realize(s,tree,{},0,q+k,bank)
    base = replay(s,actual,catalog)
    assert len(base)==190 and 3*len(base)-q*k == charge
    cuts = boundaries(tree)[:-1]
    marked = [i for i,a in enumerate(s) if a]
    protected = []
    for i,j in zip(marked,marked[1:]+[marked[0]+len(s)]):
        where = next(x for x in cuts if 0 < (x-i)%len(s) <= j-i)
        protected.append(where)
    assert len(set(protected))==8
    grown = []
    for j in range(9):
        growth = {x: 1+int(k%2==0) for k,x in enumerate(protected) if j==8 or k==j}
        enlarged = expand(s,growth)
        n = sum(len(catalog[a]) for a in enlarged)
        word = replay(enlarged,realize(s,tree,growth,0,n,bank),catalog)
        assert len(word) <= len(base) + ((n*n//4+4)//3-((q+k)**2//4+4)//3)
        grown.append(len(word))
    print('Last root sites',q+k,'offset',q,'cut',cut,'literal turns',len(base),
          'protected gaps',len(protected),'grown circles',len(grown),'grown turns',sum(grown),flush=True)
    print('Last root move word',*base,flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--controls', action='store_true',
                        help='Independently reconstruct half charges and replay simultaneous enlargements.')
    args=parser.parse_args()
    catalog=sorted({component(k,j) for k in range(1,10) for j in range(k+1)})
    assert catalog[0]==NEUTRAL
    bank,turns,guards=read_chart_file(HERE/'tight_ring_two_mark_sparse_charts.txt.gz',catalog,BANK)
    assert (len(bank),turns,guards)==(18771,492228,14)
    all_cases=patterns(6,6,catalog)
    cases={i:v for i,v in enumerate(all_cases) if sum(len(catalog[a])==4 for a in v)==2}
    assert len(all_cases)==195 and len(cases)==153
    for s in cases.values():
        q,k,p=shape(s,catalog)
        assert (q,k)==(10,16) and sorted(map(len,(catalog[a] for a in s)))==[3]*6+[4]*2
        assert sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2==0
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        prices=work/'prices'
        with prices.open('w') as f:
            for seq,(q,k,c,*_) in bank.items():
                print(q,k,c,*seq,file=f)
        jobs=work/'lists'
        jobs.write_text(''.join(' '.join(map(str,(i,*s)))+'\n' for i,s in cases.items()))
        def compile(name):
            exe=work/name
            subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17',
                            HERE/(name+'.cpp'),'-o',exe],check=True)
            return exe
        halves=compile('verify_strict_two_extra_halves')
        table_file=work/'half-charges'
        output=subprocess.check_output([halves,prices,jobs,table_file],text=True).splitlines()
        missing=[];verified={}
        for line in output[:-1]:
            row=line.split()
            if row[0]=='Residual':
                missing.append((int(row[1]),tuple(map(int,row[2:]))))
            else:
                assert row[0::2]==['List','bases','residual']
                i,base,opened=map(int,row[1::2])
                assert i in cases and i not in verified and base==6**8
                verified[i]=opened
        assert set(verified)==set(cases) and sum(verified.values())==1
        assert missing==[RESIDUAL] and verified[RESIDUAL[0]]==1
        assert output[-1]=='Total 153 bases 256981248 residual 1'
        tables={}
        for line in table_file.read_text().splitlines():
            header,data=line.split('|')
            w=tuple(map(int,header.split())); prices_by_residue=list(map(int,data.split()))
            assert w not in tables and len(prices_by_residue)==6**4
            tables[w]=prices_by_residue
        required={(s+s)[j:j+4] for s in cases.values() for j in range(8)}
        assert set(tables)==required and len(tables)==191
        independent_splits(cases,tables,catalog)
        print('Universal four-component half tables',len(tables),'charges',len(tables)*6**4,
              'flagged linear recurrences',8*len(tables)*6**4,flush=True)
        print('Two-half closures',len(cases)*6**8-1,'single remaining base',RESIDUAL,flush=True)
        i,r=RESIDUAL
        jobs.write_text(' '.join(map(str,(i,*cases[i])))+' | '+' '.join(map(str,r))+'\n')
        native=compile('verify_tight_ring_two_surplus_gaps')
        line=subprocess.check_output([native,prices,jobs,'0','0'],text=True).strip()
        assert line=='Family 123 1 4 0 0 3'
        print('Independent original cyclic-tree receipt:',line,flush=True)
        final_root(cases[i],r,catalog,bank)
        if args.controls:
            controls(cases,tables,bank,catalog)
    def multiplicity(s):
        stabilizer=sum(s[i:]+s[:i]==s for i in range(8))
        v,rem=divmod(100*comb(44,7),stabilizer)
        assert rem==0
        return v
    assert sum(map(multiplicity,cases.values()))==576724548400
    m,K=47,53
    twice=(m+K)*(m-1)*comb(K+1,m-1)+8*(m+K)*comb(K-1,m-1)
    assert twice==4802429450000
    print('All 256981248 residue classes closed for arbitrary independent enlargements.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    main()
