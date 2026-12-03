"""Prove signed sorting caps at every rotation of strict, low-surplus 21-site lifts."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, gcd
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_tight_rings import DATA, build, digest

HERE = Path(__file__).resolve().parent
N = 21
RECEIPTS = HERE/'twentyone_relative_surplus.tsv'


def assignments(sources, targets, direction, period=None):
    """Choose the most restricted source first. Targets may already have a lap added."""
    sources = sorted(sources, reverse=direction > 0)
    def fill(i, left):
        if i == len(sources):
            yield ()
            return
        x = sources[i]
        for j, y in enumerate(left):
            distance = direction*(y-x)
            if distance > 0 and (period is None or distance < period):
                for rest in fill(i+1, left[:j]+left[j+1:]):
                    yield ((x,y), *rest)
    return fill(0, tuple(sorted(targets)))


@cache
def pieces(q, k, extra):
    """Indecomposable labeled line orders with q positive, k negative and travel k+extra."""
    if q < 1 or k < 1 or q > extra+1 or k+extra < q:
        return ()
    n = q+k
    sites = set(range(n))
    result = []
    for raised in combinations_with_replacement(range(2,n-1), extra-q+1):
        heights = [0]+[1]*(n-1)+[0]
        for i in raised:
            heights[i] += 1
        if any(abs(a-b)>1 for a,b in zip(heights,heights[1:])):
            continue
        up = {i for i in sites if heights[i+1] > heights[i]}
        down = {i for i in sites if heights[i+1] < heights[i]}
        level = sorted(sites-up-down)
        if not 0 <= q-len(up) <= len(level):
            continue
        for both in combinations(level, q-len(up)):
            sources = up|set(both)
            ends = down|set(both)
            negatives = tuple(assignments(sites-sources,sites-ends,-1))
            for forward in assignments(sources,ends,1):
                for back in negatives:
                    perm = dict((*forward,*back))
                    result.append(tuple(perm[i] for i in range(n)))
    return tuple(result)


@cache
def line_count(q, k, extra):
    """Independent weighted walk. Count matchings without constructing any permutation."""
    n = q+k
    @cache
    def walk(i, left, height, remaining):
        if i == n:
            return int(left == height == remaining == 0)
        total = 0
        for source in (0,1):
            if not 0 <= left-source <= n-i-1:
                continue
            for end in (0,1):
                after = height+source-end
                if after < int(i+1<n) or after > remaining or (i+1==n and after):
                    continue
                choices = after if source else height
                if choices:
                    total += choices*walk(i+1,left-source,after,remaining-after)
        return total
    if not min(q,k)>0 or q>extra+1 or k+extra<q:
        return 0
    return walk(0,q,0,k+extra)


@cache
def sequences(q, k, extra, length):
    if not length:
        return int(q == k == extra == 0)
    if min(q,k)<length or q>length+extra or q>k+extra:
        return 0
    return sum(number*sequences(q-a,k-b,extra-e,length-1)
               for e in range(extra+1) for a in range(1,min(q-length+1,e+1)+1)
               for b in range(1,k-length+2) if (number:=line_count(a,b,e)))


def free_count(m, k, extra):
    total = 0
    for length in range(max(1,m-extra),min(m,k)+1):
        fixed = 0
        for rotation in range(length):
            block = gcd(length,rotation)
            copies = length//block
            if not (m%copies or k%copies or extra%copies):
                fixed += sequences(m//copies,k//copies,extra//copies,block)
        assert fixed%length == 0
        total += fixed//length
    return total


@cache
def available(q, k, extra, maximum):
    out = []
    for e in range(min(extra,maximum)+1):
        for a in range(1,min(q,e+1)+1):
            for b in range(1,k+1):
                if bool(q-a)!=bool(k-b) or q-a>k-b+extra-e:
                    continue
                for v in pieces(a,b,e):
                    agreements = sum(i==x+1 for i,x in enumerate(v))
                    out.append((e,a,b,v,agreements))
    return out


def free_boards(m, k, extra):
    """Root at a lexicographically greatest rotation of the component sequence."""
    def extend(q, u, e, maximum, parts, fixed):
        if not q:
            if u or e:
                return
            if any(parts[j][0]==maximum and parts[j:]+parts[:j]>parts for j in range(1,len(parts))):
                return
            offset = 0
            p = []
            for _,v in parts:
                p.extend(offset+x for x in v)
                offset += len(v)
            yield tuple(p),fixed
            return
        for t,a,b,v,count in available(q,u,e,maximum):
            if t==maximum and v>parts[0][1]:
                continue
            yield from extend(q-a,u-b,e-t,maximum,parts+((t,v),),fixed+count)
    for t,a,b,v,count in available(m,k,extra,extra):
        if t or not extra:
            yield from extend(m-a,k-b,extra-t,t,((t,v),),count)


def canonical(p):
    n = len(p)
    return min(tuple((p[(i+s)%n]-s)%n for i in range(n)) for s in range(n))


def cyclic_orders(sources, targets, n, direction):
    # Exactly one target crosses the chosen cut. Its lift is recovered by its sign.
    for seam in targets:
        lifted = (y+direction*n if y==seam else y for y in targets)
        yield from assignments(sources,lifted,direction,n)


def full_traffic(m, k, extra):
    n = m+k
    surplus = extra-m
    if surplus < 0:
        return
    assert surplus < n and k+extra-(m-1) < n and extra+1 < n
    sites = set(range(n))
    seen = set()
    for raised in combinations_with_replacement(range(1,n),surplus):
        heights = [1]*n
        for i in raised:
            heights[i] += 1
        if any(heights[i:]+heights[:i]<heights for i in range(1,n)):
            continue
        changes = [heights[(i+1)%n]-h for i,h in enumerate(heights)]
        if max(map(abs,changes))>1:
            continue
        up = {i for i in sites if changes[i]==1}
        down = {i for i in sites if changes[i]==-1}
        if m < len(up):
            continue
        for both in combinations(sorted(sites-up-down),m-len(up)):
            src = up|set(both)
            ends = down|set(both)
            negatives = tuple(cyclic_orders(sites-src,sites-ends,n,-1))
            for forward in cyclic_orders(src,ends,n,1):
                for back in negatives:
                    perm = dict((*forward,*back))
                    p = canonical(tuple(perm[i]%n for i in range(n)))
                    if p in seen:
                        continue
                    seen.add(p)
                    yield p,sum(x==(i-1)%n for i,x in enumerate(p))


def literal_control():
    counted = Counter()
    for n in range(2,10):
        for v in permutations(range(n)):
            if any(i==x for i,x in enumerate(v)) or any(max(v[:j])<j for j in range(1,n)):
                continue
            q = sum(x>i for i,x in enumerate(v))
            k = n-q
            e = sum(max(0,i-x) for i,x in enumerate(v))-k
            if e <= 6:
                assert v in pieces(q,k,e)
                counted[q,k,e] += 1
        for q in range(1,n):
            for e in range(7):
                assert counted[q,n-q,e] == len(pieces(q,n-q,e)) == line_count(q,n-q,e)
    print('Independent small labeled components',sum(counted.values()),flush=True)


def periodic_control():
    total=0
    for n in range(5,9):
        cases={(m,e) for m in range(2,n//2+1) for e in range(m,m+3)
               if n-m+e-(m-1)<n and e+1<n}
        found={key:set() for key in cases}
        for v in permutations(range(n)):
            if any(x==i for i,x in enumerate(v)) or v!=canonical(v):continue
            delta=tuple((x-i)%n for i,x in enumerate(v))
            k=sum(delta)//n;m=n-k
            if not any(a==m for a,e in cases):continue
            cover=[sum(1<<((i+j)%n) for j in range(d)) for i,d in enumerate(delta)]
            for positive in combinations(range(n),m):
                e=sum(delta[i] for i in positive)-k
                if (m,e) not in cases:continue
                edges=0
                for i in positive:edges|=cover[i]
                if edges==(1<<n)-1:found[m,e].add(v)
        for (m,e),expected in found.items():
            assert expected=={v for v,_ in full_traffic(m,n-m,e)}
            total+=len(expected)
    print('Independent small full-traffic orbits',total,flush=True)


def read_receipts():
    records = {}
    for row in RECEIPTS.read_text().splitlines():
        if row.startswith('#'):
            continue
        vals = tuple(map(int,row.split()))
        extra,m,full,all_boards,support = vals[:5]
        fixed = (extra,m,full)
        assert fixed not in records and len(vals)==15
        assert all(v>=0 for v in vals) and sum(vals[5:])==N*(all_boards-support)
        if not full:
            assert all_boards==free_count(m,N-m,extra)
        if full and extra==m:
            rooted = sum(comb(gcd(N,j),m//(N//gcd(N,j))) for j in range(N) if m%(N//gcd(N,j))==0)
            assert N*all_boards==rooted
        records[fixed] = vals[3:]
    expected={(e,m,full) for e in range(7) for m in range(max(1,10-e),11)
              for full in range(1+(e>=m))}
    assert records.keys()==expected
    return records


def replay(key,receipt,graphs,tables,screen,pricer,work):
    e,m,full = key
    inputs = work/'sources.txt'
    count = support = 0
    with inputs.open('w') as stream:
        for p,agree in (full_traffic if full else free_boards)(m,N-m,e):
            count += 1
            if agree >= N-9:
                support += 1
            else:
                print('x'*m,*p,file=stream)
    assert (count,support)==receipt[:2]
    for i,cap in enumerate((37,38)):
        leaves = work/'leaves.txt'
        result = subprocess.check_output([screen,str(cap),graphs,inputs,leaves,'--all-populations'],text=True)
        row, = (tuple(map(int,line.split()[2:])) for line in result.splitlines() if line.startswith(f'{cap} {m} '))
        assert row == receipt[2+5*i:7+5*i]
        if row[-1]==0:
            assert leaves.stat().st_size==0
            continue
        prices = work/'prices.txt'
        with prices.open('w') as output, leaves.open() as ids, subprocess.Popen(
            [pricer,HERE/'shortened_grid_profiles.txt',tables,str(cap)],stdin=subprocess.PIPE,stdout=output,text=True,
        ) as proc:
            number = 0
            for line in ids:
                label,phase,sites = line.split(' ',2)
                assert len(label)==m and 0<=int(phase)<N
                proc.stdin.write(f'{m} {sites}')
                number += 1
            proc.stdin.close()
            assert proc.wait()==0 and number==row[-1]
        counts, = (tuple(map(int,line.split()[1:])) for line in prices.read_text().splitlines() if line.startswith('Root '))
        assert counts[0]==m and sum(counts[1:])==row[-1] and counts[-1]==0
    print('Verified surplus, population, full traffic',*key,flush=True)


def main():
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    parser.add_argument('--case',nargs=3,type=int,metavar=('SURPLUS','POSITIVES','FULL'))
    args = parser.parse_args()
    if bool(args.graphs)!=bool(args.tables) or (args.case and not args.graphs):
        parser.error('Supply both input directories for a native replay.')
    literal_control()
    periodic_control()
    records = read_receipts()
    print('Verified the independent free-component necklace counts in',len(records),'signed cases.',flush=True)
    if args.graphs:
        for name,value in DATA.items():
            assert digest(args.graphs/name)==value
        hashes=re.findall(r'^([0-9a-f]{64}) (w4_packet_radius_[0-6]\.bin)$',
                          (HERE/'twenty_certificate.txt').read_text(),re.M)
        assert len(hashes)==7
        for value,name in hashes:
            assert digest(args.tables/name)==value
        with TemporaryDirectory() as directory:
            work = Path(directory)
            screen = build('verify_twentyone_tight_destinations',work)
            pricer = build('verify_twentyone_walk_terminals',work)
            for key in ([tuple(args.case)] if args.case else sorted(records)):
                replay(key,records[key],args.graphs.resolve(),args.tables.resolve(),screen,pricer,work)


if __name__=='__main__':
    main()
