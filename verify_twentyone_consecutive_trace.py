"""Cross-check the signed trace that tests every consecutive pair of omissions."""
from itertools import combinations,permutations
from random import Random
import subprocess

from verify_twentyone_geodesic_trace import inverse_middle_control,literal_marks
from verify_twentyone_window_travel import reflect


def long_mark_controls(work,program,n=13,graded=None):
    # Enumerate the literal positions in rank order. The native trace instead
    # moves half a circumference at a time, joining the two path counts.
    h=n//2
    rng=Random(728)
    links={};slides={};ends={}
    def state(p,o):
        v=[(p[(o+j)%n]-o)%n for j in range(n)]
        return sum(1<<x for x in v[:h]),v[0],v[h-1],v[h],v[-1]
    def reflected(p):
        return tuple((h-1-p[(h-1-i)%n])%n for i in range(n))
    for _ in range(4 if n==21 else 12):
        p=list(range(n));rng.shuffle(p)
        for board in (p,reflected(p)):
            for o in range(n):
                m,a,b,c,z=state(board,o)
                links[m]=links.get(m,0)|(1<<z)
                slides[m,a]=slides.get((m,a),0)|(1<<c)
                ends[m,a]=ends.get((m,a),0)|(1<<b)
    masks=sorted(links)
    for m in masks:
        for a in range(n):
            if m>>a&1:
                ends.setdefault((m,a),0);slides.setdefault((m,a),0)
    idx={m:i for i,m in enumerate(masks)}
    graph,edges,table=(work/s for s in ('six-step-graph','six-step-edges','six-step-marks'))
    with graph.open('w') as g,edges.open('w') as e:
        for m in masks:
            red=[i for i in range(n) if m>>i&1]
            print(m,idx[reflect(n,h,m)],links[m],*(ends[m,a] for a in red),file=g)
            print(m,*(slides[m,a] for a in red),file=e)
    marked=literal_marks(n,masks,links,ends,table,keep_denominator=19 if n==21 else 7)
    counts={length:[0,0] for length in range(4,h+1)}
    band_counts={length:[0,0] for length in counts}
    def record(p):
        for board in (p,reflected(p)):
            for o in range(n):
                m,a,_,c,z=state(board,o)
                if not (links.get(m,0)>>z&1 and slides.get((m,a),0)>>c&1):return
        sign=sum(x>y for j,x in enumerate(p) for y in p[j+1:])%2
        travel=sum(min(abs(i-x),n-abs(i-x)) for i,x in enumerate(p))
        for length in counts:
            if all(marked(p,side*t*h) for side in (-1,1) for t in range(2,length-1)):
                counts[length][sign]+=1
                if 105<=travel<=111:band_counts[length][sign]+=1

    def pairs(root,m,left,right,used):
        o=len(left)
        if o==h:
            rest=((1<<n)-1)^used
            assert rest.bit_count()==1
            record(left+right+(rest.bit_length()-1,))
            return
        remaining=root&~used
        while remaining:
            bit=remaining&-remaining;remaining-=bit
            x=bit.bit_length()-1;a=(x-o)%n
            choices=slides.get((m,a),0)
            while choices:
                add=choices&-choices;choices-=add
                y=(add.bit_length()-1+o)%n
                if (root|used)>>y&1:continue
                next_mask=(m^(1<<a))|add
                next_mask=(next_mask>>1)|((next_mask&1)<<(n-1))
                if next_mask in links:
                    pairs(root,next_mask,left+(x,),right+(y,),used|bit|(1<<y))
    for m in masks:pairs(m,m,(),(),0)
    assert all(0<=counts[length][s]<=counts[length-1][s] for length in range(5,h+1) for s in (0,1)),counts
    if n==13:assert all(0<counts[6][s]<counts[5][s]<counts[4][s] for s in (0,1)),counts
    for length,expected in counts.items():
        cmd=[program,str(n),graph,edges,'0','-1','2','-1','-1',table,str(length)]
        row=subprocess.check_output(cmd,text=True).splitlines()[-1].split()
        assert [int(row[4]),int(row[6])]==expected
    print('Literal signed counts by initial omissions, sites',n,counts,flush=True)
    if graded is not None:
        origins=work/'literal-long-origins'
        origins.write_text(''.join(f'{m}\n' for m in masks))
        for length in (8,9,10):
            cmd=[graded,str(n),graph,edges,'--origin-masks',origins,'1','105','111',table,str(length)]
            rows=subprocess.check_output(cmd,text=True).splitlines()[1:]
            actual=[sum(int(row.split()[i]) for row in rows) for i in (1,2)]
            assert actual==band_counts[length]
        assert all(band_counts[10]) and sum(band_counts[10])<sum(counts[10])
        print('Literal exact-travel counts at eight through ten omissions',
              [band_counts[k] for k in (8,9,10)],flush=True)


def controls(work,program,graded=None):
    rng=Random(698)
    for n in (7,9):
        h=n//2
        masks=[sum(1<<a for a in group) for group in combinations(range(n),h)]
        rng.shuffle(masks)
        idx={m:i for i,m in enumerate(masks)}
        links={m:sum(1<<x for x in range(n) if not m>>x&1 and rng.randrange(10)) for m in masks}
        ends={(m,a):sum(1<<b for b in range(n) if m>>b&1 and b!=a)
              for m in masks for a in range(n) if m>>a&1}
        slide={(m,a):sum(1<<c for c in range(n) if not m>>c&1 and rng.randrange(13))
               for m in masks for a in range(n) if m>>a&1}
        graph=work/f'pairtrace-graph-{n}'
        allowed=work/f'pairtrace-edges-{n}'
        with graph.open('w') as old,allowed.open('w') as new:
            for m in masks:
                print(m,idx[reflect(n,h,m)],links[m],*(ends[m,a] for a in range(n) if m>>a&1),file=old)
                print(m,*(slide[m,a] for a in range(n) if m>>a&1),file=new)
        def test(p):
            for o in range(n):
                a=(p[o]-o)%n
                c=(p[(o+h)%n]-o)%n
                z=(p[(o-1)%n]-o)%n
                m=sum(1<<((p[(o+i)%n]-o)%n) for i in range(h))
                if not (links[m]>>z&1 and slide[m,a]>>c&1):
                    return False
            return True
        mid=inverse_middle_control(n,masks,links,ends) if n==9 else None
        marked_path=work/f'pairtrace-marks-{n}'
        marks,relation=literal_marks(n,masks,links,ends,marked_path,True) if n==9 else (None,None)
        joint=inverse_middle_control(n,masks,links,ends,relation) if n==9 else None
        direct=[0,0]
        stronger=[0,0]
        joint_counts=[0,0];joint_roots={m:[0,0] for m in masks}
        origin_joint={m:[0,0] for m in masks}
        band=(17,23) if n==9 else (9,14)
        exact_travel={m:[0,0] for m in masks}
        forward_joint={m:[0,0] for m in masks}
        rooted={m:[0,0] for m in masks};restricted={m:[0,0] for m in masks}
        for p in permutations(range(n)):
            if not test(p):
                continue
            q=tuple((h-1-p[(h-1-i)%n])%n for i in range(n))
            if not test(q):
                continue
            sign=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
            direct[sign]+=1
            marked=mid and all(marks(p,s*2*h) for s in (-1,1))
            if marked and mid[2](p):
                stronger[sign]+=1
            if marked and joint[2](p):
                joint_counts[sign]+=1
                origin_joint[sum(1<<x for x in p[:h])][sign]+=1
            if graded and (not joint or (marked and joint[2](p))):
                distance=sum(min(abs(r-x),n-abs(r-x)) for r,x in enumerate(p))
                if band[0]<=distance<=band[1]:
                    exact_travel[sum(1<<x for x in p[:h])][sign]+=1
            windows=[sum(1<<((p[(o+i)%n]-o)%n) for i in range(h)) for o in range(n)]
            priorities=[min(idx[m],idx[reflect(n,h,m)]) for m in windows]
            if min(priorities)==priorities[0]:
                rooted[windows[0]][sign]+=1
                if marked and mid[2](p,priorities[0]): restricted[windows[0]][sign]+=1
                if marked and joint[2](p,priorities[0]): joint_roots[windows[0]][sign]+=1
                if marked and joint[2](p): forward_joint[windows[0]][sign]+=1
        cmd=[str(program),str(n),str(graph),str(allowed),'0','-1','2']
        def compare(cmd,expected):
            line=subprocess.check_output(cmd,text=True).splitlines()[-1].split()
            assert [int(line[4]),int(line[6])]==expected,(line,expected)
        compare(cmd,direct)
        if mid:
            compare([*cmd,str(mid[0]),str(mid[1]),str(marked_path),'4'],stronger)
            compare([*cmd,str(mid[0]),str(mid[1]),str(marked_path),'4','--inverse-marks'],joint_counts)
            assert all(0 < v < w for v,w in zip(joint_counts,stronger))
        roots=work/f'consecutive-roots-{n}';roots.write_text('\n'.join(map(str,masks))+'\n')
        anchored=[str(program),str(n),str(graph),str(allowed),'--roots',str(roots),'2']
        tests=[([],rooted)]
        if mid:
            extra=[str(mid[0]),str(mid[1]),str(marked_path),'4']
            tests.extend([(extra,restricted),([*extra,'--inverse-marks'],joint_roots),
                          ([*extra,'--inverse-marks','--forward-minimum'],forward_joint)])
            assert sum(map(sum,forward_joint.values()))>sum(map(sum,joint_roots.values()))
            command=[program,str(n),graph,allowed,'--origin-masks',roots,'2',*extra,'--inverse-marks']
            direct_rows=subprocess.check_output(command,text=True).splitlines()[1:]
            assert {m:[e,o] for m,e,o in (map(int,row.split()) for row in direct_rows)}==origin_joint
        for extra,expected in tests:
            lines=subprocess.check_output([*anchored,*extra],text=True).splitlines()[1:]
            assert {m:[even,odd] for m,even,odd in (map(int,row.split()) for row in lines)}==expected
        if graded:
            cmd=[graded,str(n),graph,allowed,'--origin-masks',roots,'2',*map(str,band)]
            if joint:cmd.extend([marked_path,'4','--inverse-marks'])
            lines=subprocess.check_output(cmd,text=True).splitlines()[1:]
            assert {m:[even,odd] for m,even,odd in (map(int,row.split()) for row in lines)}==exact_travel
            counts=tuple(map(sum,zip(*exact_travel.values())))
            assert all(0<x<y for x,y in zip(counts,joint_counts if joint else direct))
            print('Exact travel on literal boards, sites',n,'band',*band,'even and odd',*counts,flush=True)
        assert all(direct) and (not mid or all(stronger))
        print('All consecutive edges, sites',n,'direct signed counts',*direct,
              'with marked midpoint',*(stronger if mid else []),'with joint inverse marks',*(joint_counts if mid else []),flush=True)
