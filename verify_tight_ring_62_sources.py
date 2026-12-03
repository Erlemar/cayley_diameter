"""Verify the 62-site population (27,35) at total skip 39 by its source words."""
from argparse import ArgumentParser
from collections import deque
from functools import cache
from gzip import decompress
from hashlib import sha256
from math import comb
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_binary_bound import AUTOMATA, machines
from verify_tight_ring_complete import get_profiles
from verify_tight_ring_small_deficits import board, cut_order, physical
from wrapped4_binary_excess import binary_bound, binary_word, inversions
from wrapped4_general import shifted, undo
from wrapped4_bridge import rotate_linear
from wrapped4_shuffles import labeled

HERE=Path(__file__).resolve().parent
LEDGER=HERE/'tight_ring_62_source_factors.txt.gz'
BOUND=(30,32,28)
# Prefix nodes, canonical linear survivors, rejected at the seam, physically priced, unpriced.
ROWS=(
    (2_375_674,179_233,60_298,118_935,0),
    (34_005_974,6_784_052,4_421_315,2_362_737,0),
    (359_496_441,61_487_900,43_141_865,18_346_035,0),
    (2_019_602_922,320_813_446,243_662_959,77_150_487,0),
    (7_009_492_605,1_023_609_859,822_990_955,200_618_904,0),
)


def allowance(a,b,r):
    if not a or not b:return 0
    e=binary_bound(b,a)
    return e-(e-2*r)%6


def read_factors():
    raw=LEDGER.read_bytes()
    assert sha256(raw).hexdigest()=='b090faef9500ff0f2d19f9f257c9d828ba1b2576b6c9453572c43c79a0e9adbc'
    factors={};placements={};turns=0
    for row in decompress(raw).decode().splitlines():
        h,letters=row.split('|');w,residue,start=h.split();r,j=int(residue),int(start)
        a=w.count('1');b=w.count('0');n=len(w);host=max(n,12)
        assert set(w)<={'0','1'} and a+b==n and not(a%3 or b%3) and b<=9 and 6<=n<=21 and 0<=r<3
        assert 0<=j<=host-n and r==factors.setdefault(w,r) and j not in placements.setdefault(w,set())
        placements[w].add(j);word=list(map(int,letters.split()))
        v=list(range(host));v[j:j+n]=[j+i for i in labeled(w)]
        for g in word:
            assert 1<=abs(g)<=host-3
            rotate_linear(v,g)
        assert v==list(range(host))
        area=inversions(w);e=3*len(word)-area
        assert e+allowance(34-a,26-b,(r-area)%3)<=BOUND[r]-6
        turns+=len(word)
    assert all(placements[w]==set(range(max(12-len(w),0)+1)) for w in factors)
    assert (len(factors),sum(map(len,placements.values())),turns)==(6690,6738,103383)
    assert '111111' in factors
    return factors


def word_automaton(words):
    edges=[{}];suffix=[0];forbidden=[False]
    for w in sorted(words):
        state=0
        for c in w:
            if c not in edges[state]:
                edges[state][c]=len(edges);edges.append({});suffix.append(0);forbidden.append(False)
            state=edges[state][c]
        forbidden[state]=True
    todo=deque()
    for c in '01':
        if c in edges[0]:todo.append(edges[0][c])
        else:edges[0][c]=0
    while todo:
        state=todo.popleft()
        for c in '01':
            if c in edges[state]:
                child=edges[state][c];suffix[child]=edges[suffix[state]][c]
                forbidden[child]|=forbidden[suffix[child]]
                todo.append(child)
            else:edges[state][c]=edges[suffix[state]][c]
    return [tuple(-1 if forbidden[e[c]] else e[c] for c in '01') for e in edges]


def read_machines(directory):
    data=[]
    for i,expected in enumerate(AUTOMATA):
        raw=(directory/f'binary-auto{i}.txt').read_bytes()
        assert sha256(raw).hexdigest()==expected
        rows=[tuple(map(int,l.split()[1:])) for l in raw.decode().splitlines()]
        assert all(len(row)==5 and min(row[0],row[2],row[4])>=0 for row in rows)
        data.append(rows)
    return data


def write_input(path,factors,tables,reverse=False):
    ac=word_automaton(w[::-1] if reverse else w for w in factors)
    with path.open('w') as out:
        print(len(ac),file=out)
        for row in ac:print(*row,file=out)
        for table in tables:
            print(len(table),file=out)
            for j,row in enumerate(table):print(j,*row,file=out)


def literal_cut(word,tables,thresholds=BOUND):
    if word.startswith('1') or word.endswith('0'):return -1
    r=inversions(word)%3
    active=word.lstrip('0').rstrip('1');reduced=[]
    for c in active:
        reduced.append(c)
        if len(reduced)>=3 and reduced[-2]==reduced[-3]==c:del reduced[-3:]
    for v in (active,''.join(reduced).lstrip('0').rstrip('1')):
        assert inversions(v)%3==r
        if allowance(v.count('1'),v.count('0'),r)<thresholds[r]:return 1
        for bits in (v,v[::-1].translate(str.maketrans('01','10'))):
            for table in tables:
                state=e=0
                for c in bits:
                    row=table[state];j=1+2*int(c);state=row[j];e+=row[j+1]
                if e+table[state][0]<thresholds[r]:return 1
    return 0


def check_cuts(native,path,tables,positive=27,negative=35,missing=4,thresholds=BOUND):
    example=[];rng=Random(352739)
    for z in range(missing+1):
        for j in range(32):
            k=[0]*z+[1]*(positive-z)
            for _ in range(negative-positive+z):k[rng.randrange(z,positive)]+=1
            rng.shuffle(k);example.append(k)
    req=''.join(' '.join(map(str,row))+'\n' for row in example)
    parameters=[] if positive+negative==62 else ['--population',str(positive+negative)]
    out=subprocess.run([native,path,*parameters,'--control'],input=req,text=True,capture_output=True,check=True)
    results=out.stdout.splitlines();assert len(results)==len(example)
    for k,line in zip(example,results):
        w=''.join('0'+'1'*i for i in k)
        assert tuple(map(int,line.split()))==tuple(literal_cut(w[pos:]+w[:pos],tables,thresholds)
                                                   for pos,v in enumerate(w) if v=='0')


def legal_rings(a, b, h):
    """Count original six-letter rings and sample physical representatives of the census."""
    # Each digit chooses the gap after a right source and its own skip, one or two.
    # The state here stores the current skip. Closing the last edge identifies the start.
    v = h-a
    def gaps(i,j):
        return range(max(0,j-i),j+1)
    @cache
    def count(left,ones,twos,i,first):
        if ones<0 or twos<0 or twos>left:
            return 0
        if left==0:
            return int(ones==twos==0 and i==first)
        return sum(count(left-1,ones-g,twos-(i==2),j,first)
                   for j in (1,2) for g in gaps(i,j))
    total=sum(count(a,b,v,i,i) for i in (1,2))
    # Independently group the cyclic skip strings by their number of runs of twos.
    by_runs=0
    for k in range(1,min(v,a-v)+1):
        mult=a*comb(v-1,k-1)*comb(a-v-1,k-1)//k
        poly=[1]
        for width in [1]*(a-v+k)+[2]*(v-k):
            poly=[sum(poly[j-d] for d in range(width+1) if 0<=j-d<len(poly))
                  for j in range(len(poly)+width)]
        if 0<=b-k<len(poly):
            by_runs+=mult*poly[b-k]
    assert total==by_runs and not total%a
    rng=Random(620039+a)
    examples=[]
    for _ in range(32):
        idx=rng.randrange(total);first=1
        if idx>=count(a,b,v,1,1):
            idx-=count(a,b,v,1,1);first=2
        i=first;ones=b;twos=v;digits=[]
        for left in range(a,0,-1):
            options=[(j,g,count(left-1,ones-g,twos-(i==2),j,first))
                     for j in (1,2) for g in gaps(i,j)]
            for j,g,amount in options:
                if idx<amount:break
                idx-=amount
            else:raise AssertionError('Unranking')
            digits.append(str(3*(i-1)+g));ones-=g;twos-=i==2;i=j
        assert ones==twos==idx==0 and i==first
        examples.append(''.join(digits))
    assert len(set(examples))==len(examples)
    return total//a,examples


def full_board_controls():
    def path(bits):
        core=bits.lstrip('0');at=len(bits)-len(core)
        return binary_word(core.rstrip('1'),at)
    counts=[];sizes=[]
    for a,b in ((27,35),(35,27)):
        rings,words=legal_rings(a,b,39);counts.append(rings)
        for digits in words:
            right,q,p,relative=board(digits);assert len(right)==a and q==b
            for i in range(a):
                if int(digits[i])%3!=1+int(digits[(i+1)%a])//3:continue
                cut=(right[i]+1)%62
                rel=cut_order(relative,cut);sources={(x-cut)%62 for x in right}
                targets={rel[x] for x in sources}
                front=''.join('1' if j in sources else '0' for j in range(62))
                rear=''.join('0' if j in targets else '1' for j in range(62))
                assert inversions(front)+inversions(rear)==906
                steps=list(shifted(path(front),cut,62))+list(shifted(undo(path(rear)),cut+q,62))
                if len(steps)<=320:
                    physical(p,steps);sizes.append(len(steps));break
            else:raise AssertionError('No demonstrative sorting word at 320')
    assert counts==[12_369_047_272,1_318_242_896_400]
    assert (len(sizes),sum(sizes),min(sizes),max(sizes))==(64,20_208,312,320)
    print('Legal six-letter necklaces for right population 27, 35:',*counts)
    print('Replayed 64 complete labeled boards in',sum(sizes),'turns, lengths',min(sizes),max(sizes))


def before_factors(z):
    @cache
    def comp(k,total,limit):
        if k==0:return int(total==0)
        return sum(comp(k-1,total-x,limit) for x in range(1,min(total,limit)+1))
    separated=27*comb(27-z,z)//(27-z)
    all_cases=separated*comp(27-z,35,5)+(comb(27,z)-separated)*comp(27-z,35,2)
    assert all_cases%27==0
    return all_cases//27


def run(native=None,automata=None,rooted=False,emit=None):
    factors=read_factors();profiles=get_profiles()
    assert tuple(profiles[27,35])==tuple(profiles[35,27])==BOUND
    assert all(BOUND[r]+BOUND[-r%3]==60 for r in range(3))
    assert 27*35-39==906 and (906+54)//3==320
    assert sum(before_factors(z) for z in range(5))==222_501_072_378
    assert sum(row[-2] for row in ROWS)==298_597_098
    full_board_controls()
    with TemporaryDirectory() as directory:
        temp=Path(directory)
        if automata is None:
            machines(temp)
            automata=temp
        tables=read_machines(automata)
        if emit:write_input(emit,factors,tables,reverse=rooted)
        if native:
            source=temp/'source.txt';write_input(source,factors,tables)
            check_cuts(native,source,tables)
            if rooted:
                reverse=temp/'reverse.txt';write_input(reverse,factors,tables,reverse=True)
            for z,row in enumerate(ROWS):
                got=subprocess.check_output([native,source,str(z)],text=True).split()
                assert got[:4]==['Final',str(z),'0','1'] and tuple(map(int,got[4:]))==row
                if rooted:
                    words=subprocess.check_output([native,reverse,'--rooted',str(z)],text=True).split()
                    assert words==['Rooted',str(z),'0','1',str((z or 8)*row[-2])]
    print('Replayed 6,738 local words in 103,383 turns. Cyclic source survivors',sum(r[-2] for r in ROWS))
    print('The signed physical length is at most 320 at populations 27 and 35 and total skip 39.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--kernel',type=Path)
    parser.add_argument('--automata',type=Path,help='Existing directory of authenticated binary machines.')
    parser.add_argument('--rooted',action='store_true',help='Also count marked sources with reversed forbidden factors.')
    parser.add_argument('--emit-input',type=Path)
    args=parser.parse_args()
    run(args.kernel.resolve() if args.kernel else None,args.automata,args.rooted,args.emit_input)
