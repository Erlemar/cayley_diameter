"""Replay signed 21-site certificates for the specified twelve-run width profiles."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import permutations
import mmap
from pathlib import Path
from math import factorial
from random import Random
import struct
import subprocess
from tempfile import TemporaryDirectory

from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_adjacent_layers import PROJECT, build
from verify_twentyone_two_runs import THREE_CERTIFICATES, fits_intervals, unresolved_twelve_profile


# (source bracelets, visited prefixes, signed phases reaching the final tests, terminal charts).
CLAIMS={
    (37,'4333'):(85,570021029,239172846,0),
    (38,'33'):(708,261206302,39985988,0),
    (38,'43'):(1160,588101272,106653444,0),
    (38,'333222'):(781,221545023,34569949,0),
    (38,'33332'):(170,40585146,7022885,0),
}
SHAPES={'33':'3322222','43':'432222'}
GRAPH_DIGESTS={
    37:('afacb37cfa2b5a58acefbaed11adeceb714f8b5d98f50bb460572693ba8d5849',
        'f1a6cac3e70d022e48075ca9e4b468aaa5ce9417014db30c8d4459330a4048d8'),
    38:('caac690a5142c2a36f4a26920c2fa1268342599729dc205ede4de198d708f739',
        '1147ab1a0e57cad314de4c33ddd741e6013a0f7bd6b42b7bfdca8374e5d92bdb'),
}
PREFIX_WINDOWS=set()


def census(work):
    program=work/'join-profiles'
    build(PROJECT/'verify_twentyone_join_profiles.cpp',program)
    output=subprocess.check_output([program,'--profiles'],text=True).splitlines()
    counts={}
    for line in output:
        if line.startswith('Profile '):
            cols=line.split()
            widths=tuple(map(int,cols[1:-4]))
            assert cols[-4]=='even' and cols[-2]=='odd' and sum(widths)==21 and widths not in counts
            counts[widths]=int(cols[-3]),int(cols[-1])
    assert len(counts)==782 and tuple(map(sum,zip(*counts.values())))==(factorial(21)//2,)*2
    for sign in (0,1):
        patterns=[k[:3] for k in THREE_CERTIFICATES if k[-1]%2==sign]
        profile_bounds={tuple(map(int,SHAPES.get(k,k))) for cap,k in CLAIMS if cap%2==sign}
        def candidate(widths):
            pieces=tuple(w for w in widths if w>1)
            return (unresolved_twelve_profile(pieces,sign) and pieces not in profile_bounds
                    and not any(fits_intervals(pieces,pattern) for pattern in patterns))
        remaining={shape:values[sign] for shape,values in counts.items() if len(shape)==12 and candidate(shape)}
        total=sum(values[sign] for shape,values in counts.items() if len(shape)==12)
        through=sum(values[sign] for shape,values in counts.items() if len(shape)<=12)
        assert total==(41571991040580,41571352288830)[sign]
        assert through==(46560672808188,46559849365680)[sign]
        print('Sign',sign,'exactly twelve runs',total,'through twelve',through,
              'unresolved profile population',sum(remaining.values()),'widths',
              [''.join(str(w) for w in s if w>1) for s in sorted(remaining)],flush=True)
        if sign==0 and {(38,k) for k in ('33','43','333222','33332')}<=CLAIMS.keys():
            assert not remaining


def file_hash(path):
    h=sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()


def bracelets(kind):
    pattern=SHAPES.get(kind,kind)
    widths=tuple(map(int,pattern))+(1,)*(12-len(pattern))
    assert sum(widths)==21
    choices={x:widths.count(x) for x in set(widths)}
    result=set()
    def visit(prefix):
        if len(prefix)==12:
            result.add(max(x[i:]+x[:i] for x in (prefix,prefix[::-1]) for i in range(12)))
            return
        for w in choices:
            if choices[w]:
                choices[w]-=1;visit(prefix+(w,));choices[w]+=1
    visit(())
    return sorted(result)


def control(program,env,work,graph,cap):
    n=21
    raw={}
    for line in graph.read_text().splitlines():
        mask,_,next_sites,*ends=map(int,line.split())
        if next_sites:raw[mask]=(next_sites,ends)
    def turn(x,a,d):
        j=(x-a)%n
        return (a+(j+d)%4)%n if j<4 else x
    near={tuple((a+i)%n for i in range(3)) for a in range(-5,6)}
    if cap==38:
        near|={tuple(turn(x,a,d) for x in v) for v in list(near) for a in range(n) for d in (-1,1)}
        assert len(near)==103
    arcs={sum(1<<((a+j)%n) for j in range(w)) for w in range(8,14) for a in range(n)}
    index={}
    with Path(str(graph)+'.bin').open('rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as table:
        assert struct.unpack_from('=II',table)==(0x57344d4b,21) and (len(table)-8)%2204==0
        for off in range(8,len(table),2204):index[struct.unpack_from('=I',table,off)[0]]=off+4
        def marked(mask,a,b,c,z):
            if mask not in index:return False
            reds=[x for x in range(n) if mask>>x&1]
            blues=[x for x in range(n) if not mask>>x&1]
            if a not in reds or b not in reds or (c is not None and c not in blues) or (z is not None and z not in blues):return False
            offset=index[mask]+22*(reds.index(a)*10+reds.index(b))
            for last in (range(11) if z is None else (blues.index(z),)):
                allowed=struct.unpack_from('=H',table,offset+2*last)[0]
                if allowed and (c is None or allowed>>blues.index(c)&1):return True
            return False
        def fits(prefix,s):
            size=len(prefix)
            forward={r:(s+i)%n for i,r in enumerate(prefix)}
            for i in range(size-2):
                if tuple((r-i-s)%n for r in prefix[i:i+3]) in near:return False
            for r in forward:
                ranks=tuple((r+i)%n for i in range(3))
                if all(a in forward for a in ranks) and tuple((forward[a]-r)%n for a in ranks) in near:return False
            def joins(p):return sum((x+1)%n==y for x,y in zip(p,p[1:]))
            for i in range(size-5):
                part=prefix[i:i+6]
                for d in (1,3):
                    mid=part[1:5]
                    nxt=part[:1]+mid[d:]+mid[:d]+part[-1:]
                    if joins(nxt)-joins(part)>=(1 if cap==38 else 3):return False
            for i in range(size):
                for w in range(8,min(13,size-i)+1):
                    if sum(1<<v for v in prefix[i:i+w]) in arcs:return False
                if i+10>size:continue
                rel=lambda x:(x-i-s)%n
                suffix=tuple(rel(v) for v in prefix[i:i+10])
                mask=sum(1<<x for x in suffix)
                a,b=suffix[0],suffix[-1]
                c=rel(prefix[i+10]) if i+10<size else None
                z=rel(prefix[i-1]) if i else None
                if mask not in raw:return False
                step,ends=raw[mask]
                if not (ends[(mask&((1<<a)-1)).bit_count()]>>b&1):return False
                if z is not None and not step>>z&1:return False
                flip=lambda x:None if x is None else (9-x)%n
                mirror=sum(1<<flip(x) for x in suffix)
                if not marked(mask,a,b,c,z) or not marked(mirror,flip(b),flip(a),flip(z),flip(c)):return False
            return True
        rng=Random(396521)
        prefixes=list(permutations(range(21),3))
        for size in (6,8,9,10,11,12,13,15,17,19,21):
            batch=[tuple(rng.sample(range(21),size)) for _ in range(24)]
            widths=[3,3,2,2,2,2,2,1,1,1,1,1]
            for j in range(24):
                rng.shuffle(widths);at=0;pieces=[]
                for w in widths:pieces.append(tuple(range(at,at+w)));at+=w
                rng.shuffle(pieces);batch.append(sum(pieces,())[:size])
            prefixes.extend(batch)
        inp=''.join(' '.join(map(str,(len(p),*p)))+'\n' for p in prefixes)
        result=subprocess.check_output([program,str(cap),graph,'--probe'],input=inp,text=True,cwd=work,env=env)
        masks=list(map(int,result.split()));assert len(masks)==len(prefixes)
        for p,val in zip(prefixes,masks):
            want=sum(1<<s for s in range(21) if fits(p,s))
            assert val==want,(cap,p,val,want)
        print('Literal phase controls',len(prefixes),'prefixes and',len(prefixes)*21,'individual shifts',flush=True)


def verify(program,env,work,graph,cap,kind,workers,sample):
    expected=CLAIMS[cap,kind]
    layouts=bracelets(kind)
    assert len(layouts)==expected[0]
    groups=[(0,1)] if sample else [(i,min(i+32,len(layouts))) for i in range(0,len(layouts),32)]
    def run(job):
        a,b=job
        args=[program,str(cap),graph,kind,str(a),str(b)]
        if (cap,kind) in PREFIX_WINDOWS:args.append('--prefix-windows')
        lines=subprocess.check_output(args,cwd=work,env=env,text=True).splitlines()
        assert lines[0]==f'Class {kind} layouts {len(layouts)}' and len(lines)==b-a+1
        total=[0,0,0]
        for idx,line in enumerate(lines[1:],a):
            cols=line.split()
            assert cols[:3]==['Layout',str(idx),'widths'] and tuple(map(int,cols[3:15]))==layouts[idx]
            assert cols[15]=='prefixes' and cols[29]=='leaves' and cols[31]=='physical' and len(cols)==33
            visits=sum(map(int,cols[16:29]));leaves=int(cols[30]);physical=int(cols[32])
            assert 0<=physical<=leaves and visits>0
            for j,value in enumerate((visits,leaves,physical)):total[j]+=value
        return total
    with ThreadPoolExecutor(workers) as pool:groups_result=list(pool.map(run,groups))
    totals=tuple(map(sum,zip(*groups_result)))
    if not sample:assert totals==expected[1:]
    print('Signed budget',cap,'profile',kind,'checked layouts',sum(b-a for a,b in groups),
          'prefixes, signed phases and charts',*totals,flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tables',type=Path)
    p.add_argument('--graphs',type=Path)
    p.add_argument('--census',action='store_true',help='rebuild the signed run populations and remaining profiles')
    p.add_argument('--profile',choices=sorted({k for _,k in CLAIMS}),default='33')
    p.add_argument('--cap',type=int,choices=(37,38),default=38)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--sample',action='store_true')
    a=p.parse_args()
    if a.workers<1 or (a.cap,a.profile) not in CLAIMS:p.error('Choose a certified profile and a positive worker count.')
    if bool(a.tables)!=bool(a.graphs) or (not a.census and not a.tables):
        p.error('Supply both --tables and --graphs for a physical replay, or select --census.')
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        if a.census:census(work)
        if not a.tables:raise SystemExit(0)
        g=a.graphs.resolve()/f'priority-projected{a.cap}'
        assert (file_hash(g),file_hash(Path(str(g)+'.bin')))==GRAPH_DIGESTS[a.cap]
        program,env=build_physical_search(a.tables,work,'verify_twentyone_twelve_packets.cpp')
        control(program,env,work,g,a.cap)
        verify(program,env,work,g,a.cap,a.profile,a.workers,a.sample)
