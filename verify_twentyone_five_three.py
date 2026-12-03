"""Check odd 21-site boards with disjoint increasing runs of lengths five and three."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from math import factorial
from pathlib import Path
import os
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_partial_adjacent_maxima import defect
from verify_twentyone_agreeing_run import build_physical_search
from verify_twentyone_twelve_packets import file_hash, GRAPH_DIGESTS
from verify_twentyone_two_runs import census, representatives, sparse_run_census
from wrapped4_bridge import apply_affine
from wrapped4_general import minimum_lift, outgoing_counts


LEDGER = Path(__file__).resolve().with_name("twentyone_five_three_placements.tsv")
RECEIPT = re.compile(r"Pair 37 (\d+) (\d+) (\d+) raw (\d+) masks (\d+) visits (\d+) terminals (\d+)")


def sharp_witnesses():
    orders = [p for p in permutations(range(6)) if all(i!=x for i,x in enumerate(p)) and defect(p)==3]
    assert len(orders)==5
    layouts = sorted(set(permutations((3,2,2,2,1))))
    assert len(layouts)==20
    boards, starts = set(), Counter()
    for tail in layouts:
        gaps = (5,*tail)
        sites = [sum(gaps[:i+1])+i for i in range(6)]
        triple = sites[gaps.index(3)-1]+1
        for order in orders:
            relative = list(range(21))
            for i,j in enumerate(order):
                relative[sites[i]] = sites[j]
            assert defect(relative)==3
            for offset in (10,11):
                for origin in range(21):
                    p = tuple((relative[(i-origin)%21]+origin+offset)%21 for i in range(21))
                    cuts = [i for i in range(21) if p[i]!=(p[i-1]+1)%21]
                    sizes = [(j-i)%21 for i,j in zip(cuts,cuts[1:]+cuts[:1])]
                    assert sorted(sizes)==[1]*7+[2]*3+[3,5]
                    assert cuts[sizes.index(5)]==origin and cuts[sizes.index(3)]==(origin+triple)%21
                    assert sum(outgoing_counts(minimum_lift(p)))==107
                    boards.add(p)
                    if offset==10 and origin==0:
                        starts[triple]+=1
    assert len(boards)==4200
    assert starts=={6:20,8:5,9:15,11:10,12:10,14:15,15:5,17:20}
    p = (10,11,12,13,14,18,16,17,15,19,3,0,1,2,20,4,5,9,7,8,6)
    word = (-9,4,3,-13,2,-5,15,-6,-17,1,20,1,14,3,1,-9,-6,20,19,17,
            -21,-2,20,-10,14,-7,-11,-12,-13,-8,5,4,-15,18,17,-9,-10)
    assert p in boards and len(word)==37
    assert [x%21 for x in apply_affine(p,word)]==list(range(21))
    print("Exact distance 37 at the highest odd layer of the five-and-three profile",len(boards),flush=True)


def exterior_counts(size):
    """Odd orders avoiding an exterior straight triple, with specified end sites fixed."""
    bounds = tuple((l,r) for l in range(3) for r in range(3))
    counts = dict.fromkeys(bounds,0)
    for selected in range(1<<(size-2)):
        edges = selected | (selected<<1)
        endpoints = [0,*(i+1 for i in range(size-1) if not (edges>>i)&1),size]
        blocks = list(zip(endpoints,endpoints[1:]))
        weight = (-1)**selected.bit_count()
        for left,right in bounds:
            free = [b-a for a,b in blocks if a>=left and b<=size-right]
            if sum(k%2 for k in free)>=2:
                counts[left,right] += weight*(factorial(len(free))//2)
    return counts


def exterior_census():
    for m in range(5,9):
        direct = Counter()
        for p in permutations(range(m)):
            if not sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2:
                continue
            if any(a+2==b+1==c for a,b,c in zip(p,p[1:],p[2:])):
                continue
            for left in range(3):
                for right in range(3):
                    if p[:left]==tuple(range(left)) and p[m-right:]==tuple(range(m-right,m)):
                        direct[left,right]+=1
        assert direct==Counter(exterior_counts(m))
    counts=exterior_counts(16)
    separate = counts[0,0]-counts[2,1]-counts[1,2]+counts[2,2]
    assert separate==9_899_778_961_122 and factorial(16)//2-separate==561_615_982_878
    print("Fixed five, odd boards in the disjoint family and outside it",
          factorial(16)//2-separate,separate,flush=True)
    maximal=[]
    for count in (counts,exterior_counts(15)):
        maximal.append(count[0,0]-count[1,0]-count[0,1]+count[1,1])
    assert maximal==[8_716_636_773_078,538_439_604_858]
    assert 84*maximal[0]+42*maximal[1]==754_811_952_342_588
    print("Unique maximal five or six, other runs at most two, per start and displacement",maximal,
          "odd placements surviving the straight-run bounds",84*maximal[0]+42*maximal[1],flush=True)
    return maximal


def window_census(graphs=None):
    project=LEDGER.parent
    newer=project/"twentyone_odd_five_window_counts.tsv"
    assert file_hash(newer)=="6618c3e1f1486ee6ce91e1b64ab0a47f16020edaeaae8328ecb147e46cb2da53"
    def rows(path):
        return [tuple(map(int,line.split())) for line in path.read_text().splitlines()[1:]]
    agy=rows(project/"agy_branch"/"twentyone_five_run_shift8_counts.tsv")
    cells={(d,(u-5)%21,(v-5)%21):c for d,u,v,c in agy}
    cells.update({(d,a,b):c for d,a,b,c in rows(newer)})
    assert len(cells)==678 and all(cells[d,b,a]==c>0 for (d,a,b),c in cells.items())
    within={}
    for d,expected in ((8,1_809_199_280_440),(9,2_924_054_235_404),(10,4_984_323_157_802)):
        group={(u,v):c for (e,u,v),c in cells.items() if e==d}
        assert len(group)==226 and sum(group.values())==expected
        within[d]=sum(c for (u,v),c in group.items() if d not in (u,v))
    assert within=={8:1_504_946_993_530,9:2_456_069_768_459,10:4_237_203_543_310}
    assert 42*(within[9]+within[10]+184_161_317_638)==288_852_254_435_094
    print("Odd long-run upper count with signed window restrictions",288_852_254_435_094,flush=True)
    if graphs:
        graphs=graphs.resolve()
        g=graphs/"priority-projected37"
        assert (file_hash(g),file_hash(Path(str(g)+".bin")))==GRAPH_DIGESTS[37]
        assert file_hash(graphs/"priority-edges37")=="30621209e4d2431f64e52c1bd95e0d8ee1e5eab0557d76873bf330076ea7ded5"
        with TemporaryDirectory() as work:
            exe=Path(work)/"signed-windows"
            subprocess.run([os.environ.get("CXX","c++"),"-O3","-std=c++17",
                            project/"verify_twentyone_five_run_windows.cpp","-o",exe],check=True)
            output=subprocess.check_output([exe,graphs,"--odd-five"],text=True).splitlines()
            result=[tuple(map(int,line.split()[1:])) for line in output if line.startswith("Cell ")]
            assert len(result)==len(cells) and {(d,a,b):c for d,a,b,c in result}==cells
            print("All 678 window cells reproduced, including the 226 independent AGY-11 controls",flush=True)


def receipts():
    cases = set(representatives(37,5,3))
    assert len(cases) == 176
    records = {}
    for line in LEDGER.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        a, r, b, mode, *stats = line.split()
        key = int(a), int(r), int(b)
        assert key in cases and key not in records and mode in ("marks","domains")
        assert len(stats)==4 and all(int(x)>=0 for x in stats)
        records[key] = mode, tuple(map(int,stats))
    assert set(records)==cases
    assert tuple(map(sum,zip(*(stats for _,stats in records.values()))))==(
        511_884_576_000,113_331,356_621_944,1_518)
    limit = max(w for w in range(5,11) if all(k in records for k in cases if min(k[2],21-k[2])<=w))
    assert limit >= 9
    for width, expected in [
        (7, (63, 80_111_808_000, 14_896, 3_351_233, 0)),
        (8, (99, 185_768_674_560, 35_777, 49_623_196, 0)),
        (9, (137, 334_231_591_680, 69_154, 141_881_708, 40)),
    ]:
        chosen = [stats for (_, _, b), (_, stats) in records.items() if min(b, 21-b) <= width]
        assert (len(chosen), *map(sum, zip(*chosen))) == expected
    # Normalize the five-run to positive displacement. Each pair here gives
    # the five-run displacement and the signed triple displacement modulo 21.
    possible_exceptions = {(8, 10), (9, 10), (10, 9), (10, 10), (10, 11)}
    proved = [k for k in cases if (k[0], k[2]) not in possible_exceptions]
    assert set(proved) <= records.keys()
    assert len(proved) == 142 and len(cases)-len(proved) == 34
    interior = [records[k][1] for k in cases if k[0] <= 9 and min(k[2], 21-k[2]) <= 9]
    assert (len(interior), *map(sum, zip(*interior))) == (
        91, 189_516_741_120, 38_213, 93_264_125, 0)
    partial = {(8,r,10) for r in (5,8,9,10)} | {(10,r,10) for r in (5,6)}
    partial |= {(10,r,9) for r in (6,8,9,10,11,12)}
    assert partial <= records.keys()
    assert tuple(map(sum, zip(*(records[k][1] for k in partial)))) == (
        56_809_347_840, 12_404, 30_881_606, 74)
    central = {(10,r,10) for r in range(7,12)}
    completed = cases - central
    assert completed <= records.keys() and len(completed) == 171
    assert tuple(map(sum,zip(*(records[k][1] for k in completed)))) == (
        484_164_172_800, 105_692, 306_014_609, 344)
    assert tuple(map(sum,zip(*(records[k][1] for k in central))))==(
        27_720_403_200,7_639,50_607_335,1_174)
    print("Complete triple displacements through",limit,"verified placement representatives",len(records),
          "of",len(cases),flush=True)
    return records


def verify(records, graphs, tables, workers, sample, placements):
    g = graphs.resolve()/"priority-projected37"
    assert (file_hash(g),file_hash(Path(str(g)+".bin"))) == GRAPH_DIGESTS[37]
    with TemporaryDirectory() as directory:
        work = Path(directory)
        exe, env = build_physical_search(tables,work,"verify_twentyone_two_runs.cpp")
        selected = sorted(records)
        if placements:
            selected=sorted(set(map(tuple,placements)))
            if any(k not in records for k in selected):
                raise ValueError("Choose representative placements listed in the ledger.")
        elif sample:
            # Replay the least and most visited placements in each displacement group.
            selected = set()
            for a,_,b in records:
                group = [k for k in records if k[0]==a and k[2]==b]
                selected.update((min(group,key=lambda k: records[k][1][2]),
                                 max(group,key=lambda k: records[k][1][2])))
            selected = sorted(selected)
        def run(job):
            mode, keys = job
            data = "".join(" ".join(map(str,k))+"\n" for k in keys)
            output = subprocess.check_output([exe,"37",g,"5","3","--pair-"+mode],cwd=work,
                                             env=env,input=data,text=True,stderr=subprocess.STDOUT)
            parsed = []
            for line in output.splitlines():
                if not line.startswith("Pair "):
                    continue
                m = RECEIPT.fullmatch(line)
                assert m, line
                values = tuple(map(int,m.groups()))
                key=values[:3]
                assert records[key]==(mode,values[3:])
                parsed.append(key)
            assert parsed==keys
            return len(parsed)
        jobs = []
        for mode in ("domains","marks"):
            group = [k for k in selected if records[k][0]==mode]
            jobs.extend((mode,group[i::workers]) for i in range(min(workers,len(group))))
        with ThreadPoolExecutor(workers) as pool:
            assert sum(pool.map(run,jobs))==len(selected)
        print("Physical placements replayed",len(selected),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--graphs",type=Path)
    parser.add_argument("--tables",type=Path)
    parser.add_argument("--window-census",type=Path,metavar="GRAPHS",help="Rebuild all 678 signed window counts")
    parser.add_argument("--workers",type=int,default=2)
    subset=parser.add_mutually_exclusive_group()
    subset.add_argument("--sample",action="store_true")
    subset.add_argument("--placement",type=int,nargs=3,action="append",metavar=("FIVE_SHIFT","TRIPLE_START","TRIPLE_SHIFT"))
    parser.add_argument("--census",action="store_true",help="Recount the signed families and all 4,200 tight profiles")
    args=parser.parse_args()
    if bool(args.graphs)!=bool(args.tables) or (args.placement and not args.graphs) or args.workers<1:
        parser.error("Supply both graph and table directories and a positive worker count.")
    records=receipts()
    if args.census:
        counts=census(21,5,3)
        assert sum(v for (_,_,s),v in counts.items() if s)==227_490_787_568_205
        twelve=sparse_run_census(21,12,9)
        assert sum(v for (s,p),v in twelve.items() if p and s[0]>=5)==12_777_783_483_402
        assert twelve[(5,3,2,2,2),1]==3_919_785_881_760
        sharp_witnesses()
        exterior_census()
    if args.census or args.window_census:
        window_census(args.window_census)
    if args.graphs:
        verify(records,args.graphs,args.tables,args.workers,args.sample,args.placement)
