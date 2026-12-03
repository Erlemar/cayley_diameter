"""Check the 21-site physical caps on adjacent layers and at small canonical widths."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from math import comb, gcd
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

from verify_complete_diagonal_bounds import native_args, ONE, ZERO
from verify_bounded_width_six import LINE_SHA
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS
from wrapped4_layers import layer_counts, packed_offset_layers
from wrapped4_general import minimum_lift

PATTERNS = {0:{9:3,10:12,11:52}, 1:{9:8,10:46,11:229}}
ROWS = {
    9:((45414400,484445,4,0,0),(31494745,689519,2496,1,0)),
    10:((45805780,253022,245,0,0),(36591136,529058,4919,4,0)),
    11:((61825223,270980,222,0,0),(47362009,549848,4032,0,0)),
}

# For each width, record the number of abstract words and literal lists above
# the required thresholds, in complementary and guarded order.
LITERAL_LISTS = {
    7: ((110, 109181), (4, 2201)),
    8: ((321, 56815), (2, 420)),
    9: ((697, 113466), (436, 1802977)),
    10: ((152, 8313), (1965, 14315775)),
    11: ((35, 1570), (8349, 95528914)),
}
LITERAL_ROWS = {
    7: ((5873801,226,0,0,0), (4429081,714,1,0,0)),
    8: ((1730024,38,0,0,0), (1589641,258,15,0,0)),
    9: ((309672729,1372662,19207,0,0), (239476672,2467867,205332,359,0)),
    10: ((222135948,1238672,25829,1,0), (185243214,2326277,260815,634,0)),
    11: ((253818685,557889,14961,0,0), (206084383,1196691,134147,222,0)),
}

INVERSE_LISTS = {
    6: ((3257,1733704), (15,9674)),
    7: ((3656,2467442), (94,110373)),
    8: ((4394,1912686), (137,112383)),
    9: ((7631,2728260), (4031,29426399)),
    10: ((1382,257946), (18128,263162261)),
}
INVERSE_ROWS = {
    6: ((482266349,65,0,0,0), (374464431,783,1,0,0)),
    7: ((344259501,6399,9,0,0), (260535314,25623,592,2,0)),
    8: ((238603576,121820,3089,0,0), (192599177,315706,42815,153,0)),
    9: ((9850286034,33908406,2781841,200,0), (7568995468,62863398,16759059,59962,0)),
    10: ((8532693098,40094752,3975214,177,0), (6831386972,72344869,23582960,76359,0)),
}

SITE_LEDGER=Path(__file__).with_name('twentyone_site_depth_layers.tsv')
LOCAL_LEDGER=Path(__file__).with_name('twentyone_local_depth_layers.tsv')


def site_claims(area,ledger=SITE_LEDGER):
    lists,rows={},{}
    for line in ledger.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        odd,b,u_words,u_lists,g_words,g_lists,*stats=map(int,line.split())
        if odd!=area:
            continue
        assert b not in rows and len(stats)==10
        lists[b]=((u_words,u_lists),(g_words,g_lists))
        rows[b]=tuple(stats[:5]),tuple(stats[5:])
        assert stats[4]==stats[9]==0
    return lists,rows


def centered_population():
    """Count the union of the two orientations by a zero-winding permanent."""
    def one_side(n,k):
        out=[0,0]
        for b,_,row in packed_offset_layers(n,n*n//4):
            if b<=k:
                for q,value in enumerate(row):
                    out[(b*(n-b)-q)%2]+=value
        return out
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'centered-band'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        Path(__file__).with_name('verify_centered_width_counts.cpp'),'-o',exe],check=True)
        def band(n,k):
            row=list(map(int,subprocess.check_output([exe,str(n),str(k)],text=True).split()))
            assert row[:2]==[n,k] and len(row)==3+2*k and row[2:]==row[:1:-1]
            return row[2+k]
        def signed_difference(n,k):
            # Coefficient of z^k in (1-z^((2k+1)/g))^g/(1-z).
            g=gcd(n,2*k+1)
            return sum((-1)**j*comb(g,j) for j in range(1+k//((2*k+1)//g)))
        for n in (3,5,7):
            orders=[]
            for p in permutations(range(n)):
                d=[x-i for i,x in enumerate(minimum_lift(p))]
                parity=sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
                orders.append((max(d),-min(d),parity))
            for k in range(1,n//2+1):
                both=[sum(a<=k and b<=k and sign==v for a,b,sign in orders) for v in (0,1)]
                assert sum(both)==band(n,k) and both[0]-both[1]==signed_difference(n,k)
                assert one_side(n,k)==[sum(a<=k and sign==v for a,b,sign in orders) for v in (0,1)]
        total,difference=band(21,6),signed_difference(21,6)
        assert (total,difference)==(1388553827625245,1)
        union=tuple(2*x-(total+(-1)**v*difference)//2 for v,x in enumerate(one_side(21,6)))
        assert union==(191524587623479641,191524587623425378)
        print('Width at most six in some orientation, by sign',union,'total',sum(union),flush=True)


def round_trip():
    records = 0
    for p in permutations(range(1,8)):
        v = (0,)+p
        plus = {i for i,y in enumerate(v) if y>i}
        ties = [i for i,y in enumerate(v) if i and i==y]
        for k in range(len(ties)+1):
            for extra in combinations(ties,k):
                selected = plus.union(extra)
                sources = sorted(selected,key=v.__getitem__)
                targets = [v[i] for i in range(1,8) if i not in selected]
                assert all(x<=j+1+7-len(sources) for j,x in enumerate(sources))
                assert all(x<=j+1+len(sources) for j,x in enumerate(targets))
                def digits(seq,layout):
                    layout=list(layout)
                    result=[]
                    for x in seq:
                        j=layout.index(x)
                        result.append(j)
                        layout.pop(j)
                    return result
                def undo(ds,layout):
                    layout=list(layout)
                    return [layout.pop(d) for d in ds]
                a=undo(digits(sources,range(8)),range(8))
                b=undo(digits(targets,range(1,8)),range(1,8))
                recovered=dict(zip(a,sorted(set(range(1,8))-set(b))))
                recovered.update(zip(sorted(set(range(1,8))-set(a)),b))
                assert tuple(recovered[i] for i in range(1,8))==p
                records += 1
    print('Direct two-list reconstructions on eight sites',records,flush=True)

def adjacency_controls():
    checked = 0
    for order in permutations(range(7)):
        for start in range(6):
            gone = set(order[:start])
            layout = [i for i in range(7) if i not in gone]
            for end in range(start+2, 8):
                for j in range(end-1, max(start, end-3), -1):
                    a, b = sorted(order[j-1:j+1])
                    actual = abs(layout.index(a)-layout.index(b)) == 1
                    assert actual == all(i in gone for i in range(a+1,b))
                    checked += 1
    print('Two-guard adjacency claims checked on',checked,'literal pairs.',flush=True)

def inverse_controls():
    checked=0
    for n in range(3,9):
        for p in permutations(range(n)):
            inverse=[0]*n
            for i,j in enumerate(p):inverse[j]=i
            disp=sorted(j-i for i,j in enumerate(minimum_lift(p)))
            other=sorted(j-i for i,j in enumerate(minimum_lift(inverse)))
            assert other==[-d for d in reversed(disp)]
            assert min(disp[-1],other[-1])<=n//2
            checked+=1
    print('Inverse canonical widths checked on',checked,'labeled permutations.',flush=True)


def area_counts(words,guard):
    counts=Counter()
    for word in words:
        current=Counter({0:1})
        for i,c in enumerate(word):
            digit=int(c)
            choices=[digit] if digit<2 else [d for d in range(2,20+guard-i) if d%3==digit-2]
            following=Counter()
            for a,mult in current.items():
                for d in choices:
                    if a+d<=74:following[a+d]+=mult
            current=following
        counts.update(current)
    return counts


def run(graphs,tables,odd_area,width=None,local=False):
    round_trip()
    literal=odd_area>71
    local_widths=set()
    if odd_area>=77:
        lists,rows=site_claims(odd_area)
        if local:
            additional,claims=site_claims(odd_area,LOCAL_LEDGER)
            assert additional and not (set(claims)&set(rows))
            local_widths=set(claims)
            lists.update(additional)
            rows.update(claims)
    else:
        rows={71:ROWS,73:LITERAL_ROWS,75:INVERSE_ROWS}[odd_area]
        lists=INVERSE_LISTS if odd_area==75 else LITERAL_LISTS
    areas = odd_area+3, odd_area
    limit=11 if odd_area>=75 else 21
    for area,sharp in zip(areas,(38,37)):
        possible=[b for b in range(limit) if b*(21-b)-area>5 and
                  area+ONE[b]+ZERO[20-b]>=3*(sharp+2)]
        if odd_area>77:
            assert 6 in rows and set(rows)<=set(possible)
            if local and odd_area==79:
                assert set(rows)==set(possible)==set(range(6,11))
            elif not local:
                assert list(rows)==[6]
        elif odd_area==77:
            assert possible==list(range(6,11)) and set(rows)==set(possible)
        else:
            assert possible==list(rows)
    population=layer_counts(21,110-odd_area)
    populations={71:[2513259657698503727,2691921482626344918],
                 73:[2182954212938600550,2618786238966863405],
                 75:[1742750532963646716,2365971654575458071],
                 77:[1267797456433916186,1972129325740945684],
                 79:[831630541061715676,1504712212992238172]}
    if odd_area in populations:
        assert [population[110-area] for area in areas]==populations[odd_area]
    if width is not None:
        if width not in rows:raise ValueError('No certified row for this width and layer.')
        rows={width:rows[width]}
    if odd_area>=77:
        print('Certified widths in this run',sorted(rows),flush=True)
    if literal: adjacency_controls()
    if odd_area>=75: inverse_controls()
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        prices=native_args(work)
        names={}
        counts={}
        cutoffs={}
        for b in rows:
            cutoffs[b]=117-odd_area-ONE[b], 117-odd_area-ZERO[20-b]
            for g,size in enumerate((20-b,b)):
                threshold=cutoffs[b][g]
                number=lists[b][g][0] if literal else PATTERNS[g][size]
                names[g,size]=work/f'words-{g}-{size}'
                with names[g,size].open('w') as out:
                    subprocess.run([*prices,'words',str(g),str(size),str(threshold)],stdout=out,check=True)
                last=''
                count=0
                with names[g,size].open() as f:
                    for line in f:
                        v,w=line.split()
                        assert int(v)>=threshold and len(w)==size and w>last
                        last=w
                        count+=1
                assert count==number
                if not literal:
                    with names[g,size].open() as f:
                        counts[g,size]=area_counts((line.split()[1] for line in f),g)
        if not literal:
            for b,expected in rows.items():
                for area,row in zip(areas,expected):
                    total=sum(m*counts[1,b][area-d] for d,m in counts[0,20-b].items())
                    assert total==row[0]
        print('Abstract pattern counts verified. Labeled layer sizes', [population[110-a] for a in areas],flush=True)
        if graphs is None:return
        edge_hashes={37:'30621209e4d2431f64e52c1bd95e0d8ee1e5eab0557d76873bf330076ea7ded5',
                     38:'4deccf2e52442648951e813740170fef9246b84c8a8b79b9d384a433a73e037a'}
        for cap,ed in edge_hashes.items():
            graph=graphs/f'priority-projected{cap}'
            assert (file_hash(graph),file_hash(Path(str(graph)+'.bin')))==GRAPH_DIGESTS[cap]
            assert file_hash(graphs/f'priority-edges{cap}')==ed
        native,env=build_physical_search(tables,work,'verify_twentyone_depth_layers.cpp')
        if local:
            line_table=tables.resolve()/'w4_packet_radius_0.bin'
            assert file_hash(line_table)==LINE_SHA
        for b,expected in rows.items():
            command=[native,graphs.resolve(),str(b),names[0,20-b],names[1,b]]
            if literal: command.extend([str(odd_area),*prices[1:],*map(str,cutoffs[b])])
            if b in local_widths: command.extend(['-1',line_table])
            out=subprocess.check_output(command,cwd=work,env=env,text=True)
            if literal:
                assert [s for s in out.splitlines() if s.startswith('Retained lists')] == [
                    f'Retained lists guard {g} width {b} count {count}' for g,(_,count) in enumerate(lists[b])]
            observed=[s for s in out.splitlines() if s.startswith('Depth layer ')]
            assert len(observed)==2 and 'Unpriced' not in out
            for area,row,claim in zip(areas,observed,expected):
                t=row.split()
                assert t[:5]==['Depth','layer',str(area),'width',str(b)]
                assert t[5::2]==['raw','ordinary','travel','charts','open']
                assert tuple(map(int,t[6::2]))==claim
                print(row,flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graphs',type=Path)
    parser.add_argument('--tables',type=Path)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--literal',dest='odd_area',action='store_const',const=73,
                      help='check 73 and 76 with literal removal positions')
    mode.add_argument('--inverse-width',dest='odd_area',action='store_const',const=75,
                      help='check 75 and 78 using the smaller canonical width of a board and its inverse')
    mode.add_argument('--site-bounds',dest='odd_area',type=int,nargs='?',const=77,choices=(77,79,81),
                      help='check bounded site coordinates, optionally choosing the odd adjacent layer')
    mode.add_argument('--local-batches',type=int,nargs='?',const=79,choices=(79,81),
                      help='add the certified widths using exact batches on twelve sites')
    parser.add_argument('--width',type=int,help='select a single certified width')
    parser.add_argument('--count-widths',action='store_true',help='check the exact population with width at most six in either orientation')
    parser.set_defaults(odd_area=71)
    a=parser.parse_args()
    if not __debug__ or bool(a.graphs)!=bool(a.tables):parser.error('Enable assertions and provide both physical directories together.')
    if a.count_widths:centered_population()
    run(a.graphs,a.tables,a.local_batches or a.odd_area,a.width,a.local_batches is not None)
