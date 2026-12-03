"""Verify the physical cap for small canonical displacement widths."""
from argparse import ArgumentParser
from itertools import combinations, permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

from verify_boundary_selection import allowance
from verify_complete_diagonal_bounds import build, native_args, ONE, ZERO
from verify_twentyone_twelve_packets import file_hash


LINE_SHA="846153dea0580f0c4f3f011a0d67a366e3a0af015542415fd690d4937f0a9799"
# Threshold, abstract patterns, literal prefixes, surviving complementary words,
# surviving source sums, admissible source orders (counted by word), joined boards, open.
CLAIMS={
    22:(24,5411667,241046086,4720322,803839,7796,138205,480),
    23:(30,2436848,42920180,21925,4817,26,194,0),
    24:(36,106535,1398547,10,2,0,0,0),
    25:(42,150,1843,0,0,0,0,0),
}


def ordinary_controls():
    count=0
    for n in range(4,9):
        for perm in permutations(range(1,n)):
            v=(0,)+perm
            positive={i for i in range(1,n) if v[i]>i}
            ties=[i for i in range(1,n) if v[i]==i]
            for k in range(len(ties)+1):
                for chosen in combinations(ties,k):
                    selected=positive.union(chosen)
                    b=len(selected)
                    seq=sorted(selected,key=v.__getitem__)
                    other=[v[i] for i in range(1,n) if i not in selected]
                    def extract(xs,available):
                        sites=list(available)
                        ds=[]
                        for x in xs:
                            ds.append(sites.index(x))
                            sites.remove(x)
                        return ds
                    gd=extract(seq,range(n))
                    ud=extract(other,range(1,n))
                    assert all(1<=d<=n-b for d in gd) and all(0<=d<=b for d in ud)
                    inv=sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
                    assert sum(gd)==sum(seq)-b*(b-1)//2+inv
                    for ds in (gd,ud):
                        for i in range(len(ds)):
                            block=ds[i:]
                            free=list(range(n))
                            requests=[free.pop(d) for d in block]
                            assert max(requests)+1==max(j+1+d for j,d in enumerate(block))
                    count+=1
    print("Ordinary charts, literal depth bounds and local spans:",count,flush=True)


def universal_ranges():
    left={}
    for n in range(21,32):
        cap=(n*n//4+4)//3
        left[n]=[]
        for b in range(7):
            s=n-1-b
            second=min(allowance(s),ZERO[s] if s<len(ZERO) else allowance(s))
            largest=b*(n-b)+ONE[b]+second-3*(cap+1)
            if largest>=6:
                left[n].append((b,largest))
    assert {n:v for n,v in left.items() if v}=={
        21:[(6,15)],22:[(6,14)],23:[(6,12)],24:[(6,12)],25:[(6,6)]}
    # Four times nine times the difference of the lower quadratic and (109).
    def margin(n):
        return 9*(n*n-1)-36*6*(n-6)-4*(16*n+204)
    assert margin(32)>0 and margin(33)>margin(32)
    print("The width calculation leaves only width six at sizes 21 through 25.",flush=True)


def replay(tables,sizes):
    source=tables.resolve()/"w4_packet_radius_0.bin"
    assert file_hash(source)==LINE_SHA
    with TemporaryDirectory() as directory:
        work=Path(directory)
        physical=build("verify_bounded_width_six",work)
        prices=native_args(work)
        for n in sizes:
            claim=CLAIMS[n]
            args=[str(n),*prices[1:],source]
            generate=([physical,"--bounded-words",*args] if n==22 else
                      [*prices,"words","0",str(n-7),str(claim[0])])
            command=[physical,*(["--bounded"] if n==22 else []),*args]
            with subprocess.Popen(generate,stdout=subprocess.PIPE) as words:
                try:
                    result=subprocess.run(command,stdin=words.stdout,text=True,stdout=subprocess.PIPE)
                finally:
                    words.stdout.close()
                assert words.wait()==0
            assert result.returncode==int(claim[-1]>0)
            lines=result.stdout.splitlines()
            fields=lines[-1].split()
            assert fields[:3]==["Width","six",str(n)]
            assert fields[3::2]==["threshold","patterns","prefixes","complementary","sum","order","ordinary","remaining"]
            assert tuple(map(int,fields[4::2]))==claim
            assert len(lines)-1==claim[-1] and all(line.startswith('Remaining ') for line in lines[:-1])
            print(lines[-1],flush=True)
            if claim[-1]:
                recut=subprocess.check_output([physical,"--recut",*args],input=result.stdout,text=True)
                assert recut.strip()==f'Alternate origins {n} boards {claim[-1]} remaining 0'
                print(recut.strip(),flush=True)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--tables",type=Path)
    parser.add_argument("--size",type=int,choices=sorted(CLAIMS))
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    ordinary_controls()
    universal_ranges()
    if args.tables:
        replay(args.tables,[args.size] if args.size else sorted(CLAIMS))
