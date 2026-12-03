"""Verify nine-run bounds by testing the high-defect width residues and their lifts."""
import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_run_packet_cutoffs import inversions, norm
from verify_twentyone_adjacent_layers import PROJECT, build
from wrapped4_single_site import turn


def block_board(width, target):
    blocks = [[] for _ in width]
    start = 0
    for i in target:
        blocks[i] = list(range(start, start+width[i]))
        start += width[i]
    return [x for block in blocks for x in block]


def physical_controls(program):
    rng = Random(724)
    identity = bytes(range(9))
    generators = []
    for start in range(9):
        for direction in (-1,1):
            board = list(identity)
            turn(board,start,4,direction)
            generators.append(bytes.maketrans(identity,bytes(board)))
    distance = {identity:0}
    todo = deque([identity])
    while todo:
        p = todo.popleft()
        for g in generators:
            after = p.translate(g)
            if after not in distance:
                distance[after] = 1+distance[p]
                todo.append(after)
    assert len(distance)==362880 and max(distance.values())==8
    rows, cases = [], []
    grown = 0
    for case in range(256):
        k = 3+case%5
        slots = list(range(k+1+(case%2)))
        # Some controls reserve three extra labels in one non-singleton run.
        width = [1]*len(slots)
        if k<=4 and case%3==0:
            width[rng.choice(slots)]+=4
        while sum(width)<9:
            width[rng.choice(slots)]+=1
        if sum(width)>9: continue
        target = list(range(k))
        rng.shuffle(target)
        c,d = (width[k:]+[0])[:2]
        sigma = block_board(width[:k],target)+list(range(sum(width[:k]),9))
        colors = 0
        start = 0
        for i,w in enumerate(width[:k]):
            if sigma[start]>start or (sigma[start]==start and rng.randrange(2)): colors|=1<<i
            start += w
        b = c+sum(width[i] for i in range(k) if colors>>i&1)
        actual = bytes((v+b)%9 for v in sigma)
        positions = bytes(actual.index(i) for i in range(9))
        q = sum(abs(i-v) for i,v in enumerate(sigma))-inversions(sigma)
        rows.append(' '.join(map(str,(k,colors,norm(c),norm(d),*map(norm,width[:k]),*target))))
        cases.append((positions,b*(9-b)-q))
        grown+=any(w>4 for w in width)
    result = subprocess.check_output([program,'--controls'],input='\n'.join(rows)+'\n',text=True,cwd=PROJECT)
    scores = list(map(int,result.split()))
    assert len(scores)==len(cases) and grown
    turns=0
    for cost,(p,area) in zip(scores,cases):
        assert (area+cost)%3==0 and 3*distance[p]<=area+cost
        while p!=identity:
            p=next(after for g in generators if distance[after:=p.translate(g)]==distance[p]-1)
            turns+=1
    print('Nine-site residue controls, physical words',len(cases),'grown types',grown,'turns',turns,flush=True)


def lift_controls(program,low=8,high=16,per_group=7):
    rng = Random(723 if low==8 else 723+low)
    rows, expected = [], []
    found = [0,0,0,0]
    for attempt in range(16000):
        base = [rng.choice((1,1,1,1,2,2,3)) for _ in range(8)]
        target = list(range(8))
        rng.shuffle(target)
        if low>=30 and attempt%2==0:
            # Preserve one or two designated internal boundaries while the
            # wider exchanged intervals supply the larger relative defect.
            base=[rng.choice((1,1,2,3,4,4)) for _ in range(8)]
            target=list(rng.choice(((1,0,3,2,5,4,7,6),(1,0,2,4,3,7,6,5),
                                    (1,0,2,4,3,5,7,6))))
        if target[0]==0 or target[-1]==7 or any(b==a+1 for a,b in zip(target,target[1:])):
            continue
        core = block_board(base,target)
        positions = [sum(base[:i]) for i in range(8)]
        fixed = [i for i,start in enumerate(positions) if core[start]==start]
        f = 1+len(fixed)
        q0 = sum(abs(i-v) for i,v in enumerate(core))-inversions(core)
        if f>3 or found[f]>=per_group or not low<=q0<=high: continue
        color = sum(1<<i for i,start in enumerate(positions) if core[start]>start or
                    (core[start]==start and rng.randrange(2)))
        c,d = 2,1
        records = []
        def enumerate_widths(width,total):
            i=len(width)
            if i<8:
                left=sum(base[i+1:])
                options=(base[i],) if base[i]==1 else range(base[i],high+13-total-left,3)
                for w in options: enumerate_widths([*width,w],total+w)
                return
            p=block_board(width,target)
            begins=[sum(width[:j]) for j in range(8)]
            deltas=[p[s]-s for s in begins]
            fixed=[j for j,v in enumerate(deltas) if not v]
            if len(fixed)>2 or any(width[j]!=base[j] for j in fixed): return
            if any((v>0 and not (color>>j&1)) or (v<0 and color>>j&1) for j,v in enumerate(deltas)): return
            moving=[j for j in range(8) if j not in fixed]
            if all(width[j]>1 for j in moving) or sum(width[j]>1 for j in moving)<2: return
            keep=[i for i,v in enumerate(p) if i!=v]
            m=len(keep)
            if not fixed and m<=12:return
            compressed=[keep.index(p[i]) for i in keep]
            q=sum(abs(i-v) for i,v in enumerate(p))-inversions(p)
            if not low<=q<=high:return
            assert q==sum(abs(i-v) for i,v in enumerate(compressed))-inversions(compressed)
            grow=[w+3*(j in fixed) for j,w in enumerate(width)]
            inflated=block_board(grow,target)
            assert q==sum(abs(i-v) for i,v in enumerate(inflated))-inversions(inflated)
            cuts=[sum(i<begins[j] for i in keep) for j in fixed]+[m]
            code=sum((width[j]-1+4*((color>>j)&1))<<(3*t) for t,j in enumerate(fixed))
            records.append((q,*width,len(fixed)+1,code,m,*compressed,*cuts))
        enumerate_widths([],0)
        if records:
            found[f]+=1
            rows.append(' '.join(map(str,(color,c,d,*base,*target))))
            expected.append(sorted(records))
        if min(found[1:])>=per_group:break
    assert min(found[1:])==per_group
    result=subprocess.check_output([program,'--lift-control',str(low),str(high)],
                                    input='\n'.join(rows)+'\n',text=True,cwd=PROJECT)
    groups=result.split('End\n')
    assert groups.pop()=='' and len(groups)==len(expected)
    for actual,want in zip(groups,expected):
        assert sorted(tuple(map(int,r.split())) for r in actual.splitlines())==want
    for option in ('--geometry-control','--tight-control'):
        result=subprocess.check_output([program,option,str(low),str(high)],
                                       input='\n'.join(rows)+'\n',text=True,cwd=PROJECT)
        groups=result.split('End\n')
        assert groups.pop()=='' and len(groups)==len(expected)
        for actual,records in zip(groups,expected):
            ceilings=([28,32,36,36,38,42,36,30,24] if option=='--tight-control' else
                      [28,32,36,42,44,44,38,30,24])
            want=[r[:9] for r in records if r[9]<=2 and r[0]<=ceilings[r[1:9].count(1)]-5 and
                  (r[9]!=1 or sum(w>1 for w in r[1:9])>=3)]
            assert sorted(tuple(map(int,r.split())) for r in actual.splitlines())==sorted(want)
    print('Literal residue lifts',low,high,'fixed-run counts',*found[1:],'verified vectors',sum(map(len,expected)),flush=True)


def isometry_controls():
    rng=Random(729)
    for _ in range(320):
        target=list(range(8));rng.shuffle(target)
        width=[rng.randint(1,9) for _ in target]
        c,d=rng.randint(0,7),rng.randint(1,7)
        m=sum(width);n=m+c+d
        sigma=block_board(width,target)+list(range(m,n))
        color=[sigma[s]>s or (sigma[s]==s and bool(rng.getrandbits(1))) for s in
               (sum(width[:i]) for i in range(8))]
        b=c+sum(w for w,s in zip(width,color) if s)
        p=[(x+b)%n for x in sigma]
        inverse=[p.index(i) for i in range(n)]
        j=lambda i:(m-1-i)%n
        transformed=([target.index(i) for i in range(8)],[width[i] for i in target],
                     [not color[i] for i in target],[(inverse[(i+b)%n]-b)%n for i in range(n)])
        mirrored=([7-i for i in reversed(target)],width[::-1],[not x for x in reversed(color)],
                  [j(p[j(i)]) for i in range(n)])
        for order,sizes,signs,expected in (transformed,mirrored):
            b2=d+sum(w for w,s in zip(sizes,signs) if s)
            s2=block_board(sizes,order)+list(range(m,n))
            assert b+b2==n and [(x+b2)%n for x in s2]==expected
            assert sum(abs(x-i) for i,x in enumerate(s2))-inversions(s2)==sum(abs(x-i) for i,x in enumerate(sigma))-inversions(sigma)
        assert all(color[i] or not color[j] for i in range(8) for j in range(i+1,8)
                   if target.index(i)>target.index(j))
    print('Both source and target isometries on 320 literal assignments',flush=True)


def orbit_counts(k=8):
    from itertools import permutations
    from collections import Counter
    sizes=Counter();colorings=0
    for target in permutations(range(k)):
        if target[0]==0 or target[-1]==k-1 or any(b==a+1 for a,b in zip(target,target[1:])):continue
        inverse=tuple(target.index(i) for i in range(k))
        def reflection(p):return tuple(k-1-x for x in reversed(p))
        orbit={target,inverse,reflection(target),reflection(inverse)}
        if target!=min(orbit):continue
        sizes[len(orbit)]+=1
        crossings=[(i,j) for i in range(k) for j in range(i+1,k) if inverse[i]>inverse[j]]
        before={i:{x for x,y in crossings if y==i} for i in range(k)}
        after={i:{y for x,y in crossings if x==i} for i in range(k)}
        plus={i for i in range(k) if after[i] and not before[i]}
        minus={i for i in range(k) if before[i] and not after[i]}
        free=sorted(set(range(k))-plus-minus)
        for mask in range(1<<len(free)):
            chosen=plus|{x for j,x in enumerate(free) if mask>>j&1}
            if all(y not in chosen or x in chosen for x,y in crossings):colorings+=1
    if k==8:assert sizes=={1:26,2:271,4:3160} and colorings==25435
    if k==9:assert sum(sizes.values())==30477 and sum(n*v for n,v in sizes.items())==120288 and colorings==309812
    print('Inversion and reflection orbit sizes',dict(sorted(sizes.items())),'colorings',colorings,flush=True)
    return colorings


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('low',type=int,nargs='?')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--geometric',action='store_true',help='enumerate the feasible moving widths before route pricing')
    parser.add_argument('--orbit-geometry',action='store_true',help='price feasible width lifts up to inversion and reflection')
    args=parser.parse_args()
    if args.workers<1 or (args.low is not None and not 6<=args.low<=39):parser.error('Invalid range or worker count.')
    with TemporaryDirectory() as tmp:
        work=Path(tmp);program=work/'high';ends=work/'ends'
        build(PROJECT/'verify_nine_high_defects.cpp',program)
        build(PROJECT/'verify_nine_uniform_ends.cpp',ends)
        physical_controls(ends)
        lift_controls(program)
        colorings=orbit_counts() if args.orbit_geometry else 182746
        if args.orbit_geometry:
            isometry_controls()
            lift_controls(program,21,25,3)
            lift_controls(program,33,37,2)
        if args.low is None:return
        def shard(i):
            output=work/f'open-{i}'
            option=['--orbit-geometry'] if args.orbit_geometry else ['--geometric'] if args.geometric else []
            rows=subprocess.check_output([program,str(args.low),str(i),'8',output,*option],cwd=PROJECT,text=True).splitlines()
            header,counts=rows[0].split(),tuple(map(int,rows[-1].split()[1::2]))
            assert header[:4]==['9','runs','13208','orders'] and len(counts)==7
            assert counts[0]==sum(counts[1:4]) and counts[-1]==len(output.read_text().splitlines())
            early=()
            if args.orbit_geometry:
                assert header[6:]==['representatives','3457']
                fields=rows[1].split()
                assert fields[:3]==['First','geometry','tests'] and fields[4]=='empty'
                early=(int(fields[3]),int(fields[5]))
            print('Part',i,'colorings',header[4],'type and lift counts',*counts,flush=True)
            return (int(header[4]),*early,*counts)
        with ThreadPoolExecutor(args.workers) as pool:
            totals=tuple(map(sum,zip(*pool.map(shard,range(8)))))
        assert totals[0]==colorings
        if args.low==33 and not (args.orbit_geometry or args.geometric):
            assert totals==(182746,2382,1342,914,126,74282,4772,0)
        if args.low==21 and args.orbit_geometry:
            assert totals==(25435,245837430,222716989,9541,0,9067,474,39535448,967,0)
        print('Relative defects from',args.low,'through 39, totals',*totals,flush=True)
        if totals[-1]:raise SystemExit('Some lifted profiles still need sorting words.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    main()
