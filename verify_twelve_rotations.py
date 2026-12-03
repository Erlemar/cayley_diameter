"""Verify arbitrary rotations of direct sums of arbitrary twelve-site orders.

Pass --census EXECUTABLE TABLE_DIRECTORY for the exhaustive local shape check.
Build the executable from verify_twelve_price_profiles.cpp.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import product
from pathlib import Path
import subprocess

from verify_translated_bins import PROFILES, price_table
from wrapped4_intervals import check

# Linear two-part words for the middle after two or three local preparations.
# The keys are the reductions from the centered local offsets of six.
MIDDLE = {
    (1, 1): (12, (12,15,-9,-6,-10,-7,-11,-8,-12,-9,-13,-10,
                  -12,-9,-13,-10,-14,-11,-15,-12,-16,-13,7,10)),
    (1, 0, 1): (36, (12,-9,-6,15,24,-21,-18,-10,-7,-22,-19,13,12,
                  11,10,9,8,16,15,14,13,12,11,27,-23,-24,
                  -25,-20,-21,-17,-18,-22,-14,-15,-19,-16,-18,-19,-20,
                  17,16,15,13,-21,-22,-23,-18,-19,-20,-11,26,-12,
                  -14,25,24,-15,-8,-9,-16,-21,-22,-23,-27,13,12,
                  11,-24,-28,-25,10,19,22)),
}


def verify_middle():
    for changes, (split, word) in MIDDLE.items():
        e = [6-j for j in changes]
        p = [12*i+(k-v)%12 for i,v in enumerate(e) for k in range(12)]
        check((p, sum(e), word[:split], word[split:]))
    assert [len(entry[1]) for entry in MIDDLE.values()] == [24,72]


@lru_cache(None)
def changes(length, total):
    if not length:
        return [()] if total == 0 else []
    return [(j,)+tail for j in range(min(6,total)+1) for tail in changes(length-1,total-j)]


@lru_cache(None)
def middle_cost(js):
    cost = 0
    for i,j in enumerate(js):
        for k,h in enumerate(js):
            if i == k:
                continue
            area = (6+j)*(6-h)
            cost += area//3+area%3+2*int(h==5 and area%3!=0)
    return min(cost,len(MIDDLE[js][1])) if js in MIDDLE else cost


@lru_cache(None)
def excess(types, deviation):
    k = len(types)
    return min(sum(PROFILES[t][j] for t,j in zip(types,js))+middle_cost(js)-12*k*k
               for js in changes(k,deviation))


def bad_windows(v, total_parity, width):
    pool = {()}
    for k in range(1,width+1):
        windows = set()
        for w in pool:
            for t in range(len(PROFILES)):
                a = w+(t,)
                if a[1:] not in pool:
                    continue
                rest = (total_parity+sum(PROFILES[i][0] for i in a))%2
                if excess(a,v)+rest>1:
                    windows.add(a)
        # On a circle every surviving window has both a predecessor and a successor.
        if k>1:
            while True:
                heads = {w[:-1] for w in windows}
                tails = {w[1:] for w in windows}
                keep = {w for w in windows if w[:-1] in tails and w[1:] in heads}
                if len(keep)==len(windows):
                    break
                windows = keep
        pool = windows
    return pool


def verify_language():
    assert not bad_windows(3,0,3)
    odd = bad_windows(3,1,3)
    assert {t for w in odd for t in w if PROFILES[t][0]%2} == {0}
    assert {w[i+1] for w in odd for i in (0,1) if w[i]==0} <= {0,4}
    assert not bad_windows(4,1,3) and not bad_windows(4,0,4)
    assert bad_windows(4,0,3) == {(7,7,7)} and PROFILES[7][0]%2==1
    assert not bad_windows(5,0,2) and not bad_windows(5,1,3)
    M = price_table()
    failures = []
    for r in range(1,17):
        for v in (7,8,9,10,11):
            if v>6*r:
                continue
            candidates = []
            for a in range(min(r,v//6)+1):
                for k in range(min(4,r-a)+1):
                    candidates.append(3*int(r>a+k)+69*a+M[k][v-6*a]-v*v)
            if min(candidates)>3:
                failures.append((r,v))
    assert failures==[(2,9)]


def read_words():
    verified = defaultdict(set)
    with gzip.open(Path(__file__).with_name('twelve_bin_shift_words.txt.gz'),'rt') as stream:
        for line in stream:
            kind,v,a,b,split,*letters = line.split()
            v, split = int(v), int(split)
            p = tuple(int(c,16) for c in a)+tuple(12+int(c,16) for c in b)
            w = list(map(int,letters))
            assert len(w) <= (48 if kind=='pair' else 49)
            check((p,12-v,w[:split],w[split:]))
            bucket = verified[kind,v]
            assert (a,b) not in bucket
            bucket.add((a,b))
    assert {key:len(val) for key,val in verified.items()} == {
        ('pair',2):784, ('pair',3):45, ('root',3):92, ('root',4):73, ('root',9):18}
    return verified


def pair_cost(x,y,v):
    return min(x[j]+y[v-j]+middle_cost((j,v-j))
               for j in range(max(0,v-6),min(6,v)+1))


def verify_local_data(command, directory, words):
    def query(mode, data=''):
        run = subprocess.run([command,directory,mode],input=data,text=True,capture_output=True,check=True)
        return run.stdout.splitlines()
    weights = Counter()
    types = defaultdict(list)
    for line in query('inventory'):
        *values,count = map(int,line.split())
        x = tuple(values)
        weights[x] = count
        dominate = tuple(i for i,r in enumerate(PROFILES)
                         if r[0]%2==x[0]%2 and all(a>=b for a,b in zip(r,x)))
        assert dominate
        types[dominate].append(x)
    assert sum(weights.values())==479001600 and len(weights)==12771

    outer = [x for x in weights if x[5]==20]
    assert sum(weights[x] for x in outer)==2 and all(x[0]<=11 and x[3]<=14 for x in outer)
    wanted = set()
    even = {x for x in weights if x[0]==12 and x[2]==14}
    odd_unique = {x for x in types[(0,)] if x[3]>=14}
    even_unique = set(types[(4,)])
    for profiles,count in ((even,28),(odd_unique,1),(even_unique,22)):
        assert sum(weights[x] for x in profiles)==count
        wanted.update(profiles)

    roots = defaultdict(list)
    for v in (3,4,9):
        for ka,A in types.items():
            for kb,B in types.items():
                if any(pair_cost(PROFILES[i],PROFILES[j],v)<=49 for i in ka for j in kb):
                    continue
                for x,y in product(A,B):
                    if pair_cost(x,y,v)>49:
                        roots[v].append((x,y))
                        wanted.update((x,y))
    text = ''.join(' '.join(map(str,x))+'\n' for x in sorted(wanted))
    names = defaultdict(set)
    for line in query('members',text):
        name,*fields = line.split()
        names[tuple(map(int,fields))].add(name)
    assert set(names)==wanted and all(len(names[x])==weights[x] for x in names)
    def expand(group):
        return set().union(*(names[x] for x in group))
    all_even,only_odd,only_even = map(expand,(even,odd_unique,even_unique))
    assert set(product(all_even,repeat=2)) == words['pair',2]
    partners = set(product(only_odd,only_odd|only_even))
    assert partners|{(b,a) for a,b in partners} == words['pair',3]
    for v in (3,4,9):
        pairs = set().union(*(set(product(names[x],names[y])) for x,y in roots[v]))
        assert pairs == words['root',v]
    print('Verified all 479,001,600 local profiles and every required exceptional pair')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--census',nargs=2,metavar=('EXECUTABLE','TABLE_DIRECTORY'))
    args = parser.parse_args()
    verify_middle()
    verify_language()
    words = read_words()
    print('Verified cyclic window bounds, two middle words and 1,012 full pair words')
    if args.census:
        verify_local_data(*args.census,words)
