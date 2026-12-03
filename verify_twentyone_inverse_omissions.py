"""Check inverse-window conditions on the actual labels of a signed half-walk."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import argparse
import os
import subprocess

from verify_twentyone_geodesic_trace import inverse_middle_control, literal_marks
from verify_twentyone_window_travel import reflect


LEDGER = Path(__file__).with_name('twentyone_inverse_omission_counts.tsv')
PREVIOUS = {37:509560370650944275,38:26228504980561780}
FINAL = {37:509521735237674309,38:26221305286532758}
PHYSICAL_LEDGER=Path(__file__).with_name('twentyone_physical_omission_counts.tsv')
PHYSICAL_SHA='a90f1cf2492c4fb4ed2d6b9899ecb606837804dea9ba32740a9d73780fdc6409'


def read_ledger():
    assert sha256(LEDGER.read_bytes()).hexdigest()=='9a2d298542284e2865bb460f81e6c13715b04847e1d3e3e4dabedfedb3ae68d0'
    groups = defaultdict(dict)
    seen = {cap:set() for cap in PREVIOUS}
    bounds = PREVIOUS.copy()
    for line in LEDGER.read_text().splitlines()[1:]:
        cap,depth,mask,old,new = map(int,line.split())
        assert cap in seen and mask not in seen[cap] and 0<=new<=old
        seen[cap].add(mask)
        groups[cap,depth][mask] = (old,new)
        bounds[cap] -= old-new
    assert set(groups)=={(cap,d) for cap in PREVIOUS for d in range(7,11)}
    for (cap,depth),rows in groups.items():
        assert len(rows)=={7:96,8:24,9:6,10:2}[depth]
        assert all(m!=reflect(21,10,m) and rows[reflect(21,10,m)]==v for m,v in rows.items())
    assert bounds==FINAL and factorial(21)-sum(bounds.values())==50555199131185232933
    return groups


def physical_counts(previous):
    assert sha256(PHYSICAL_LEDGER.read_bytes()).hexdigest()==PHYSICAL_SHA
    groups=defaultdict(dict)
    bounds=FINAL.copy()
    for line in PHYSICAL_LEDGER.read_text().splitlines()[1:]:
        cap,depth,mask,old,new=map(int,line.split())
        assert previous[cap,depth][mask][1]==old and mask not in groups[cap,depth] and 0<=new<=old
        groups[cap,depth][mask]=(old,new)
        bounds[cap]-=old-new
    for (cap,depth),rows in groups.items():
        assert rows and all(rows.get(reflect(21,10,m))==v for m,v in rows.items())
    return groups,bounds


def check_selection(cap,seven,groups):
    representatives = sorted((m for m in seven if m<reflect(21,10,m)),key=lambda m:(-seven[m],m))
    assert len(seven)==128 and len(representatives)==64
    for depth,start,end in ((7,16,64),(8,4,16),(9,1,4),(10,0,1)):
        masks = {r for m in representatives[start:end] for r in (m,reflect(21,10,m))}
        assert masks==groups[cap,depth].keys()


def replay_counts(graphs,program,work,workers,groups,one_pair=False,patterns=False):
    for (cap,depth),rows in sorted(groups.items()):
        masks = sorted(rows)
        if one_pair:
            if depth!=7:
                continue
            masks = sorted({masks[0],reflect(21,10,masks[0])})
        roots = work/f'origins-{cap}-{depth}'
        roots.write_text(''.join(f'{m}\n' for m in masks))
        lo,hi = (124,183) if cap==37 else (135,179)
        cmd = [program,'21',graphs/f'priority-projected{cap}',graphs/f'priority-edges{cap}',
               '--origin-masks',roots,str(workers),str(lo),str(hi),
               graphs/f'priority-projected{cap}.bin',str(depth),'--inverse-marks']
        modes=(['--inverse-endpoints'],['--inverse-endpoints','--physical-patterns',str(cap)]) if patterns else ([],['--inverse-endpoints'])
        for column,flags in enumerate(modes):
            lines = subprocess.check_output(cmd+flags,text=True).splitlines()
            assert lines[0]==f'Exact circular travel {lo} {hi}'
            observed = {m:(o if cap%2 else e) for m,e,o in (map(int,row.split()) for row in lines[1:])}
            assert len(lines)==len(masks)+1 and observed=={m:rows[m][column] for m in masks}
        print('Budget',cap,'omissions',depth,'replayed origin masks',len(masks),flush=True)


def literal_patterns(n,h,omissions):
    # Form the forbidden witnesses on complete labeled boards. A half-walk
    # certifies a witness only when it specifies the same arrows or the same
    # pair of sets in every bijective completion.
    def turn(x,k,d):
        j=(x-k)%n
        return (k+(j+d)%4)%n if j<4 else x
    arcs={frozenset((a+i)%n for i in range(w)) for a in range(n) for w in (4,5)}
    near={frozenset(turn(x,k,d) for x in arc) for arc in arcs for k in range(n) for d in (-1,1)}
    straight={tuple((d+i)%n for i in range(3)) for d in (-1,0,1)}
    moved={tuple(turn(x,k,e) for x in z) for z in straight for k in range(n) for e in (-1,1)}
    def passes(board,cap):
        inv=tuple(board.index(i) for i in range(n))
        for seq in omissions:
            sites={board[r] for r in seq}
            for p,domain in ((board,set(seq)),(inv,sites)):
                for r in domain:
                    triple=tuple((r+i)%n for i in range(3))
                    if set(triple)<=domain:
                        values=tuple((p[j]-r)%n for j in triple)
                        if values in straight or (cap==38 and values in moved):return False
            rest=[tuple(i for i in group if i not in seq) for group in (range(h),range(h,n))]
            pairs=[(a,b) for a in (arcs|near if cap==38 else arcs) for b in [frozenset(board[x] for x in a)]
                   if (a in arcs and b in arcs) or (cap==38 and ((a in arcs and b in near) or (a in near and b in arcs)))]
            if not pairs:continue
            for rv in permutations([board[i] for i in rest[0]]):
                for bv in permutations([board[i] for i in rest[1]]):
                    p=list(board)
                    for i,v in zip((*rest[0],*rest[1]),(*rv,*bv)):p[i]=v
                    pairs=[(a,b) for a,b in pairs if frozenset(p[i] for i in a)==b]
                    if not pairs:break
                if not pairs:break
            if pairs:return False
        return True
    return passes

def literal_control(work,program,patterns=False,neighbors=False,ungraded=None):
    assert not neighbors or patterns
    assert ungraded is None or neighbors
    n,h = 9,4
    full = (1<<n)-1
    masks = [sum(1<<x for x in v) for v in combinations(range(n),h)]
    idx = {m:i for i,m in enumerate(masks)}
    rng = Random(782)
    def rotate(m,o):
        return (m>>o)|((m&((1<<o)-1))<<(n-o))
    # Give the sparse graph several known full boards in both directions.
    # Populate the other marks independently so that the acceptance test must distinguish them.
    supported = set()
    links = {m:0 for m in masks}
    slides = defaultdict(int)
    ends = defaultdict(int)
    for _ in range(4):
        board = list(range(n))
        rng.shuffle(board)
        inv = tuple(board.index(i) for i in range(n))
        for p in (board,inv):
            for q in (p,tuple((h-1-p[(h-1-i)%n])%n for i in range(n))):
                for o in range(n):
                    a = [(q[(i+o)%n]-o)%n for i in range(n)]
                    m = sum(1<<v for v in a[:h])
                    supported.add(m)
                    links[m] |= 1<<a[-1]
                    slides[m,a[0]] |= 1<<a[h]
                    ends[m,a[0]] |= 1<<a[h-1]
    for m in masks:
        if m not in supported and rng.randrange(4)==0:
            continue
        for z in range(n):
            if m>>z&1:
                for b in range(n):
                    if b!=z and m>>b&1 and rng.randrange(5)>=2:
                        ends[m,z] |= 1<<b
                    if not m>>b&1 and rng.randrange(8):
                        slides[m,z] |= 1<<b
            elif rng.randrange(8):
                links[m] |= 1<<z
    graph,edges,marks,roots = (work/f'nine-{s}' for s in ('graph','edges','marks','roots'))
    with graph.open('w') as g,edges.open('w') as e:
        for m in masks:
            red = [x for x in range(n) if m>>x&1]
            print(m,idx[reflect(n,h,m)],links[m],*(ends[m,a] for a in red),file=g)
            print(m,*(slides[m,a] for a in red),file=e)
    roots.write_text(''.join(f'{m}\n' for m in masks))
    marked,relation = literal_marks(n,masks,links,ends,marks,True,31)
    lo,hi,middle = inverse_middle_control(n,masks,links,ends,relation)
    def edge(m,z):
        v = rotate(full^m^(1<<z),h)
        return (links[m]>>z&1 and links[reflect(n,h,m)] and links[v] and links[reflect(n,h,v)]>>((-2-z)%n)&1)
    front = {m:{c for c in range(n) if not m>>c&1 and
                edge(rotate(full^m^(1<<c),n-h),(c+h)%n)} for m in masks}
    back = {m:{z for z in range(n) if not m>>z&1 and edge(m,z)} for m in masks}
    arc = [(sum(1<<((o+i)%n) for i in range(h))) for o in range(n)]
    omissions = [tuple((j*(n-h if d else h)+(h if d else n-1))%n for j in range(h)) for d in (0,1)]
    supports = defaultdict(list)
    for o in range(n):
        for m in masks:
            if not (front[m] and back[m]):
                continue
            values = rotate(m,(n-o)%n)
            overlap = (values&arc[0]).bit_count()
            for d,seq in enumerate(omissions):
                signature = tuple((values>>r)&1 for r in seq)
                supports[o,d,overlap,signature].append(m)
    def passes(board,endpoints):
        root = sum(1<<x for x in board[:h])
        inv = tuple(board.index(i) for i in range(n))
        for d,seq in enumerate(omissions):
            for o in range(n):
                signature = tuple((arc[o]>>board[r])&1 for r in seq)
                possible = supports[o,d,(arc[o]&root).bit_count(),signature]
                if not possible:
                    return False
                if not endpoints:
                    continue
                a,b,c,z = (inv[(o+i)%n] for i in (0,h-1,h,-1))
                A,B,C,Z = ((v-o)%n for v in (a,b,c,z))
                if a in seq and not any(ends[m,A] for m in possible):
                    return False
                if b in seq and not any(ends[m,i]>>B&1 for m in possible for i in range(n) if m>>i&1):
                    return False
                if c in seq and not any(C in front[m] for m in possible):
                    return False
                if z in seq and not any(Z in back[m] for m in possible):
                    return False
                if a in seq and b in seq and not any(ends[m,A]>>B&1 for m in possible):
                    return False
        return True
    def forward(p):
        for o in range(n):
            m = sum(1<<((p[(o+j)%n]-o)%n) for j in range(h))
            a,c,z = ((p[(o+j)%n]-o)%n for j in (0,h,-1))
            if not (links[m]>>z&1 and slides[m,a]>>c&1):
                return False
        return True
    pattern_ok=literal_patterns(n,h,omissions) if patterns else None
    modes=[(),('--inverse-omissions',),('--inverse-endpoints',)]
    if patterns:
        modes.extend(('--inverse-endpoints','--physical-patterns',str(cap)) for cap in (37,38))
    if neighbors:
        lower=work/'nine-lower-graph'
        supported_lower={m for m in masks if min(m,reflect(n,h,m))*23%37!=1}
        with lower.open('w') as out:
            for m in masks:
                print(m,idx[reflect(n,h,m)],full^m if m in supported_lower else 0,*([0]*h),file=out)
        determined=set()
        for seq in omissions:
            rest=[set(block)-set(seq) for block in (range(h),range(h,n))]
            for o in range(n):
                arc_set={(o+j)%n for j in range(h)}
                for start in range(n):
                    for d in (-1,1):
                        a=frozenset((start+((x-start)%n+d)%4)%n if (x-start)%n<4 else x for x in arc_set)
                        if all(not (a&u) or u<=a for u in rest):determined.add((o,a))
        def neighbor_ok(board):
            return all(rotate(sum(1<<board[r] for r in a),o) in supported_lower for o,a in determined)
        modes.extend(('--inverse-endpoints','--updated-patterns',str(cap),'--rank-neighbor-masks',lower)
                     for cap in (37,38))
    counts = [{m:[0,0] for m in masks} for _ in modes]
    ungraded_counts = {m:[0,0] for m in masks} if ungraded else None
    for board in permutations(range(n)):
        if not forward(board) or not forward(tuple((h-1-board[(h-1-i)%n])%n for i in range(n))):
            continue
        travel = sum(min(abs(x-i),n-abs(x-i)) for i,x in enumerate(board))
        if not (ungraded or lo<=travel<=hi):
            continue
        if not (middle(board) and all(marked(board,t) for t in (-2*h,2*h))):
            continue
        root = sum(1<<v for v in board[:h])
        sign = sum(x>y for i,x in enumerate(board) for y in board[i+1:])%2
        if ungraded:
            if neighbor_ok(board):
                ungraded_counts[root][sign]+=1
            if not lo<=travel<=hi:
                continue
        counts[0][root][sign] += 1
        if passes(board,False):
            counts[1][root][sign] += 1
        if passes(board,True):
            counts[2][root][sign] += 1
            if patterns:
                for j,cap in enumerate((37,38),3):
                    if pattern_ok(board,cap):
                        counts[j][root][sign]+=1
                        if neighbors and neighbor_ok(board):counts[j+2][root][sign]+=1
    amounts = []
    for flags,expected in zip(modes,counts):
        cmd = [program,str(n),graph,edges,'--origin-masks',roots,'1',str(lo),str(hi),marks,str(h),'--inverse-marks',*flags]
        lines = subprocess.check_output(cmd,text=True).splitlines()[1:]
        actual = {m:[a,b] for m,a,b in (map(int,line.split()) for line in lines)}
        assert actual == expected,(flags,[(m,actual[m],expected[m]) for m in masks if actual[m]!=expected[m]][:6])
        amounts.append(tuple(map(sum,zip(*actual.values()))))
    assert amounts[:5]==[(196,168),(190,166),(165,139),(121,127),(36,43)][:len(counts)]
    if neighbors:
        assert amounts[5:]==[(59,54),(18,15)]
    if ungraded:
        cmd = [ungraded,str(n),graph,edges,'--origin-masks',roots,'1',str(lo),str(hi),marks,str(h),
               '--inverse-marks','--rank-neighbor-masks',lower]
        lines = subprocess.check_output(cmd,text=True).splitlines()[1:]
        assert {m:[e,o] for m,e,o in (map(int,line.split()) for line in lines)}==ungraded_counts
        print('Nine-site rank-neighbor controls without exact travel',*map(sum,zip(*ungraded_counts.values())),flush=True)
    print('Nine-site literal controls, base, inverse, and physical pattern predicates',amounts,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--program',type=Path)
    parser.add_argument('--replay',type=Path,metavar='PRIORITY_GRAPH_DIRECTORY')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--physical-patterns',action='store_true',help='check the physical interval and run exclusions')
    parser.add_argument('--one-pair',action='store_true',help='replay one seven-omission pair in each sign')
    args = parser.parse_args()
    if args.workers<1 or (args.one_pair and not args.replay):
        parser.error('Use a positive worker count and supply --replay with --one-pair.')
    groups = read_ledger()
    bounds=FINAL
    if args.physical_patterns:groups,bounds=physical_counts(groups)
    print('Remaining odd and even upper counts',bounds[37],bounds[38],
          'guaranteed coverage',factorial(21)-sum(bounds.values()),flush=True)
    with TemporaryDirectory() as temp:
        work = Path(temp)
        program = args.program.resolve() if args.program else work/'trace'
        if args.program is None:
            source = Path(__file__).with_name('verify_twentyone_exact_travel_trace.cpp')
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',source,'-o',program],check=True)
        literal_control(work,program,args.physical_patterns)
        if args.replay:
            replay_counts(args.replay.resolve(),program,work,args.workers,groups,args.one_pair,args.physical_patterns)
