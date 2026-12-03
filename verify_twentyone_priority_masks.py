"""Propagate the proved minimum canonical priorities through both signed window graphs."""
from hashlib import sha256
from math import factorial
import struct
import subprocess

from verify_twentyone_adjacent_layers import PROJECT
from verify_twentyone_geodesic_trace import remaining
from verify_twentyone_odd_frontier import TRACE_EXTENSIONS
from verify_twentyone_window_travel import reflect


def turn_differences(n):
    # A four-bit word indexes the XOR change of the entire site mask.
    result=[]
    for start in range(n):
        def embed(bits):
            return sum(((bits>>j)&1)<<((start+j)%n) for j in range(4))
        result.append([(embed(v)^embed(((v<<1)&15)|(v>>3)),
                        embed(v)^embed((v>>1)|((v&1)<<3))) for v in range(16)])
    return result


def turn_controls():
    from wrapped4_single_site import turn
    twists=turn_differences(9)
    for mask in range(1<<9):
        ring=mask|(mask<<9)
        for start,table in enumerate(twists):
            image=set()
            for direction in (-1,1):
                positions=list(range(9));turn(positions,start,4,direction)
                image.add(sum(1<<positions[i] for i in range(9) if mask>>i&1))
            assert image=={mask^x for x in table[(ring>>start)&15]}


def priority_graphs(work,output):
    base=PROJECT/'twentyone_reconstructed_roots.tsv'
    extra=PROJECT/'twentyone_additional_root_walks.tsv'
    assert sha256(base.read_bytes()).hexdigest()=='76909777b9fd2c217174a38db916ac3105b95ed812e0014e35079d66c97012e4'
    assert sha256(extra.read_bytes()).hexdigest()=='5664738d86ca303e8cc080d7e4883a53fe36473b1dc73592088d00d1f2675d61'
    reconstructed={37:set(),38:set()}
    for line in base.read_text().splitlines()+extra.read_text().splitlines()[1:]:
        c,m=map(int,line.split()[:2])
        assert m not in reconstructed[c]
        reconstructed[c].add(m)
    twists=turn_differences(21)
    live_by_cap={};eliminated={}
    for cap in (37,38):
        original=work/f'graph{cap}';projected=work/f'walk-graph{cap}'
        old,digest,count,_=TRACE_EXTENSIONS[cap]
        assert sha256(old.read_bytes()).hexdigest()==digest
        earlier={int(s.split()[0]) for s in old.read_text().splitlines()}
        candidates=set(remaining(original,cap))
        assert len(earlier)==count and earlier<=candidates
        assert reconstructed[cap]<=candidates-earlier
        candidates-=earlier|reconstructed[cap]
        assert len(candidates)=={37:51030,38:24696}[cap]
        lines=projected.read_bytes().splitlines()
        old_rows=[s.split(None,2)[:2] for s in original.read_bytes().splitlines()]
        assert [s.split(None,2)[:2] for s in lines]==old_rows
        rows=[tuple(map(int,s.split(None,3)[:3])) for s in lines]
        threshold=min(i for i,(m,other,_) in enumerate(rows) if m in candidates)
        assert threshold=={37:2430,38:3041}[cap]
        prior={m for m,mirror,steps in rows if steps}
        live={m for i,(m,other,steps) in enumerate(rows) if steps and min(i,other)>=threshold}
        dropped=prior-live
        if cap==38:
            lower=live_by_cap[37]
            def all_turns(m):
                ring=m|(m<<21)
                return all((m^x) in lower for start,table in enumerate(twists)
                           for x in table[(ring>>start)&15])
            live={m for m in live if all_turns(m)}
        assert all(reflect(21,10,m) in live for m in live)
        eliminated[cap]=prior-live;live_by_cap[cap]=live
        assert (len(prior),len(dropped),len(eliminated[cap]))=={37:(154404,200,200),38:(66948,138,148)}[cap]
        with (output/f'priority-graph{cap}').open('wb') as dest:
            for row,(m,other,steps) in zip(lines,rows):
                if steps and m not in live:
                    row=b' '.join([str(m).encode(),str(other).encode(),*([b'0']*11)])
                dest.write(row+b'\n')
        print('Budget',cap,'minimum priority',threshold,'projected masks',len(prior),
              'removed by floor',len(dropped),'removed by all tests',len(eliminated[cap]),flush=True)
    return eliminated


def prune_four_sites(work,output,program,eliminated,triples):
    for cap in (37,38):
        marks=output/f'priority-marks{cap}.bin'
        with (work/f'walk-marks{cap}.bin').open('rb') as old,marks.open('wb') as new:
            header=old.read(8)
            assert struct.unpack('=II',header)==(0x57344d4b,21)
            new.write(header)
            skipped=set()
            while mask:=old.read(4):
                m=struct.unpack('=I',mask)[0]
                row=old.read(2200)
                assert len(row)==2200
                if m in eliminated[cap]:skipped.add(m)
                else:new.write(mask+row)
            assert skipped==eliminated[cap]
        graph=output/f'priority-graph{cap}'
        closed=output/f'priority-closed{cap}.bin'
        cmd=[program,'--closure','21',graph,marks,work/f'walk-edges{cap}',triples[cap],closed]
        if cap==38:cmd.extend([output/'priority-projected37',output/'priority-projected37.bin'])
        lines=subprocess.check_output(cmd,text=True).splitlines()
        counts=tuple(int(lines[0].split()[i]) for i in (4,9))
        passes=tuple(int(row.split()[-1]) for row in lines[1:])
        assert (counts,passes)=={37:((684943159,684943159),(304747,6956,4168,0,684627288)),
                                38:((185171295,185150753),(390830,36,18,0,184759869))}[cap]
        print('\n'.join(lines),flush=True)
        cmd=[program,'--project','21',graph,closed,output/f'priority-projected{cap}',
             output/f'priority-edges{cap}',output/f'priority-projected{cap}.bin']
        row=subprocess.check_output(cmd,text=True).strip()
        assert tuple(map(int,row.split()[-4:]))=={37:(154204,1374437,11886071,11452519),
                                                  38:(66800,514493,4854224,3818754)}[cap]
        print(row,flush=True)


def origin_counts(work,output,exe,cap,masks,length=4,workers=2,projected=False,by_mask=False):
    # The earlier full traces count each physical origin separately.
    selected=sorted(masks); file=output/f'priority-origins-{cap}'
    file.write_text(''.join(f'{m}\n' for m in selected))
    lo,hi=(124,183) if cap==37 else (135,179)
    graph,edges,marks=(work/f'walk-graph{cap}',work/f'walk-edges{cap}',work/f'walk-marks{cap}.bin')
    if projected:
        graph,edges,marks=(output/f'priority-projected{cap}',output/f'priority-edges{cap}',
                           output/f'priority-projected{cap}.bin')
    rows=subprocess.check_output([exe,'21',graph,edges,
          '--origin-masks',file,str(workers),str(lo),str(hi),marks,
          str(length),'--inverse-marks'],text=True).splitlines()[1:]
    counts={m:(e,o) for m,e,o in (map(int,row.split()) for row in rows)}
    assert sorted(counts)==selected
    for m in selected:
        mirror=reflect(21,10,m)
        if mirror in counts:assert counts[m]==counts[mirror]
    total=sum(v[cap%2] for v in counts.values())
    print('Budget',cap,'origin masks',len(selected),'marked half length',length,'signed walks',total,flush=True)
    return {m:v[cap%2] for m,v in counts.items()} if by_mask else total


def deep_replacement(cap, seven, read_counts):
    representatives = [m for m in seven if m <= reflect(21,10,m)]
    assert len(representatives) == 64
    top = sorted(representatives, key=lambda m: (-seven[m], m))
    previous = seven
    difference = 0
    expected = {37: ((129367093306904,127195408899626), (37625886609284,36966542067928),
                     (9662207818660,9483094771742)),
                38: ((29036226734234,28939857768280), (8631778756118,8589235344082),
                     (2251822735180,2243260035194))}
    for length, count in ((8,16),(9,4),(10,1)):
        selected = {r for m in top[:count] for r in (m,reflect(21,10,m))}
        current = read_counts(selected, length)
        assert len(selected) == 2*count and set(current) == selected
        assert all(current[m] == current[reflect(21,10,m)] <= previous[m] for m in selected)
        before, after = sum(previous[m] for m in selected), sum(current.values())
        assert (before, after) == expected[cap][length-8]
        difference += after-before
        previous = current
        print('Budget',cap,'omissions',length,'origin masks',len(selected),
              'signed replacement',before,after,flush=True)
    return difference


def exact_travel_counts(work,plain,graded,workers,deep=False,inverse=False):
    bounds={};debits={}
    if inverse:
        from verify_twentyone_inverse_omissions import FINAL, PREVIOUS, check_selection, read_ledger, replay_counts
        assert deep
        groups=read_ledger()
    for cap,sample_size in ((37,512),(38,1024)):
        sampled=prefix_masks(work/f'walk-graph{cap}',sample_size)
        seven=origin_counts(work,work,plain,cap,sampled,7,workers,True,True)
        assert sum(seven.values())=={37:1247171616014282,38:308373651266198}[cap]
        representatives=[m for m in seven if m<=reflect(21,10,m)]
        top=sorted(representatives,key=lambda m:(-seven[m],m))[:64]
        selected={r for m in top for r in (m,reflect(21,10,m))}
        assert len(selected)==128
        exact=origin_counts(work,work,graded,cap,selected,7,workers,True,True)
        if inverse:
            check_selection(cap,exact,groups)
        assert all(exact[m]<=seven[m] for m in selected)
        before=sum(seven[m] for m in selected);after=sum(exact.values())
        assert (before,after)=={37:(411147935937090,410894911623246),
                                38:(87635113310818,87634724633538)}[cap]
        previous,six={37:(509590958964722613,1274496763483224),
                      38:(26230219642359768,309940449308930)}[cap]
        bounds[cap]=previous-six+sum(seven.values())-before+after
        if deep:
            def deeper(masks, length):
                return origin_counts(work,work,graded,cap,masks,length,workers,True,True)
            debits[cap]=deep_replacement(cap,exact,deeper)
    assert bounds=={37:509563380792939827,38:26228652455639756}
    assert factorial(21)-sum(bounds.values())==50555150138460860417
    print('Exact-travel replacement, odd and even upper counts',bounds[37],bounds[38],
          'signed coverage',factorial(21)-sum(bounds.values()),flush=True)
    if deep:
        final={cap:bounds[cap]+debits[cap] for cap in bounds}
        assert final=={37:509560370650944275,38:26228504980561780}
        covered=factorial(21)-sum(final.values())
        assert covered==50555153296077933945
        print('Through ten omissions, odd and even upper counts',final[37],final[38],
              'signed coverage',covered,flush=True)
        if inverse:
            assert final==PREVIOUS
            replay_counts(work,graded,work,workers,groups)
            print('With inverse-window endpoints, odd and even upper counts',FINAL[37],FINAL[38],
                  'signed coverage',factorial(21)-sum(FINAL.values()),flush=True)


def prefix_masks(graph,limit):
    live=sorted(int(r[0]) for line in graph.read_bytes().splitlines() if int((r:=line.split())[2]))
    pairs=set()
    for m in live[:limit]:
        mirror=reflect(21,10,m)
        if m<=mirror:pairs.update((m,mirror))
    return pairs


def verify_priority_counts(work,output,four,trace,workers):
    dead=priority_graphs(work,output)
    prune_four_sites(work,output,four,dead,{c:work/f'triple-rows{c}' for c in (37,38)})
    record=PROJECT/'twentyone_forward_root_exclusions.tsv'
    assert sha256(record.read_bytes()).hexdigest()=='72e4c4046ea4cfbf2fb8181ec7f874b7c2550b7d1e1bd6c0eaf80ba019bd720e'
    anchors={int(s.split()[0]) for s in record.read_text().splitlines()[1:]}
    anchors|={reflect(21,10,m) for m in tuple(anchors)}
    bounds={}
    for cap,k in ((37,512),(38,1024)):
        sampled=prefix_masks(work/f'walk-graph{cap}',k)
        assert len(sampled)==2*k
        assert (dead[cap]&sampled)==({64368,64752,1015867,2064444} if cap==37 else set())
        if cap==38:assert anchors.isdisjoint(dead[cap]|sampled)
        debit=origin_counts(work,output,trace,cap,dead[cap]-sampled,workers=workers)
        assert debit=={37:18293708035144,38:1430837932766}[cap]
        price=origin_counts(work,output,trace,cap,sampled,6,workers,True)
        assert price=={37:1274496763483224,38:309940449308930}[cap]
        # Each pair is the earlier full count and its exact contribution on the
        # same sampled origin masks, including their physical reflections.
        full,part={37:(514977551634973408,1373633603324650),
                   38:(26283834113709066,316095545548294)}[cap]
        bounds[cap]=full-part+price-debit-(112113800 if cap==38 else 0)
    assert bounds=={37:514860121087096838,38:26276248067423136}
    assert factorial(21)-sum(bounds.values())==50549805802554920026
    print('Odd and even candidate upper bounds',bounds[37],bounds[38],
          'boards within signed budgets',factorial(21)-sum(bounds.values()),flush=True)
    # The four-site full trace has the same live origin masks.  Its first
    # 512 representatives and their reflections are replaced on those exact
    # origins. The deleted walks outside that subset obey the stronger joint
    # test, which implies these forward four marks as well.
    odd=511292295342414334-1349932826725362+1274496763483224-18293708035144
    assert odd==511198565571137052
    assert factorial(21)-odd-bounds[38]==50553467358070879812
    print('Using the full forward four-site trace, odd candidates',odd,
          'boards within signed budgets',factorial(21)-odd-bounds[38],flush=True)
