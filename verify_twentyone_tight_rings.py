"""Replay the six-letter board census and the signed cap at every 21-site destination."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import gcd
import os
from pathlib import Path
import re
import shlex
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_charts import ring_from_digits
from wrapped4_general import minimum_lift, outgoing_counts

HERE = Path(__file__).resolve().parent
DATA = {
    'priority-projected37':'afacb37cfa2b5a58acefbaed11adeceb714f8b5d98f50bb460572693ba8d5849',
    'priority-projected37.bin':'f1a6cac3e70d022e48075ca9e4b468aaa5ce9417014db30c8d4459330a4048d8',
    'priority-edges37':'30621209e4d2431f64e52c1bd95e0d8ee1e5eab0557d76873bf330076ea7ded5',
    'priority-projected38':'caac690a5142c2a36f4a26920c2fa1268342599729dc205ede4de198d708f739',
    'priority-projected38.bin':'1147ab1a0e57cad314de4c33ddd741e6013a0f7bd6b42b7bfdca8374e5d92bdb',
    'priority-edges38':'4deccf2e52442648951e813740170fef9246b84c8a8b79b9d384a433a73e037a',
}
COUNTS = {
    37:[11_444_013,1_672_843,2_502_844,5_379,2_474_590],
    38:[14_085_448,2_086_106,1_888_472,708,44_941],
}


def digest(path):
    checksum = sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):
            checksum.update(block)
    return checksum.hexdigest()


def marked_words(a,b):
    if not a <= 21 or not 0 <= b <= 2*a:
        return 0
    total = 0
    for first in range(6):
        states = Counter({(first,first%3):1})
        for _ in range(1,a):
            nxt = Counter()
            for (last,gaps),count in states.items():
                for d in range(6):
                    if last%3 <= 1+d//3 <= last%3+1+last//3 and gaps+d%3 <= b:
                        nxt[d,gaps+d%3] += count
            states = nxt
        total += sum(count for (last,gaps),count in states.items()
                     if gaps==b and last%3 <= 1+first//3 <= last%3+1+last//3)
    return total


def census():
    total = [0,0]
    for a in range(7,21):
        b=21-a
        fixed = 0
        for t in range(a):
            k=gcd(t,a)
            m=a//k
            if b%m==0:
                fixed+=marked_words(k,b//m)
        assert fixed%a==0
        total[0]+=marked_words(a,b)
        total[1]+=fixed//a
    assert total == [70_602_819,5_200_848]
    for word, board, lower in [('0'*19+'1',list(range(21)),110),
                               ('1'+'3'*17+'4',[1,0,*range(2,21)],109)]:
        assert [v%21 for v in ring_from_digits(word)[2]]==board
        phase=[(v+10)%21 for v in board]
        assert sum(outgoing_counts(minimum_lift(phase)))==lower
    print('Independent transfer counts and both signed sharpness witnesses passed.',flush=True)


def build(name,work):
    program=work/name
    subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17','-pthread',
                    HERE/(name+'.cpp'),'-o',program],check=True)
    return program


def replay(graphs,tables,work):
    for name,sha in DATA.items():
        assert digest(graphs/name)==sha,name
    prices=dict((name,sha) for sha,name in re.findall(r'^([0-9a-f]{64}) (w4_packet_radius_[0-6]\.bin)$',
               (HERE/'twenty_certificate.txt').read_text(),re.M))
    assert len(prices)==7
    for name,sha in prices.items():
        assert digest(tables/name)==sha,name
    enumerate_boards=build('verify_twentyone_tight_rings',work)
    filter_boards=build('verify_twentyone_tight_destinations',work)
    price=build('verify_twentyone_walk_terminals',work)
    residual=work/'necklaces.txt'
    result=subprocess.check_output([enumerate_boards,residual],text=True).splitlines()
    assert result[-2:]==['Distinct 1 orbits 5200649 even 54609433 odd 54603132',
                        'Distinct 21 orbits 5200630 even 1146794103 odd 1146661803']
    rows=[list(map(int,line.split())) for line in result[:-2]]
    assert len(rows)==14 and [sum(row[k] for row in rows) for k in (2,3,4,5)]==[
        70_602_819,5_200_848,3_476_784,1_724_064]
    assert all(marked_words(a,b)==marked and good+rest==neck for a,b,marked,neck,good,rest in rows)
    assert digest(residual)=='627b56e229cd43ce99d56e0b05f5220bfe34c6d44a64e15d075bef181968dbe9'
    for cap in (37,38):
        leaves=work/f'leaves{cap}.txt'
        log=subprocess.check_output([filter_boards,str(cap),graphs,residual,leaves],text=True)
        stats=[list(map(int,s.split())) for s in log.splitlines() if s.startswith(str(cap)+' ')]
        assert len(stats)==14 and [sum(row[k] for row in stats) for k in range(2,7)]==COUNTS[cap]
        argv=[price,HERE/'shortened_grid_profiles.txt',tables,str(cap)]
        log_path=work/f'charts{cap}.out'
        with log_path.open('w') as log, subprocess.Popen(argv,stdin=subprocess.PIPE,stdout=log,text=True) as proc:
            nrows=0
            with leaves.open() as file:
                for line in file:
                    word,rotation,sites=line.split(' ',2)
                    if nrows%30001==0:
                        p=ring_from_digits(word)[2]
                        assert list(map(int,sites.split()))==[(i+int(rotation))%21 for i in p]
                    proc.stdin.write(f'{len(word)} {sites}')
                    nrows+=1
            proc.stdin.close()
            assert proc.wait()==0 and nrows==COUNTS[cap][-1]
        summaries=[list(map(int,s.split()[1:])) for s in log_path.read_text().splitlines() if s.startswith('Root ')]
        assert len({r[0] for r in summaries})==len(summaries)
        assert all(r[1:]==[0,r[2],0,0,0,0] for r in summaries)
        assert sum(r[2] for r in summaries)==COUNTS[cap][-1]
        print('Signed cap',cap,'tested at every phase; literal direct chart checks',nrows,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--graphs',type=Path)
    ap.add_argument('--tables',type=Path)
    args=ap.parse_args()
    if bool(args.graphs)!=bool(args.tables):
        ap.error('Pass both --graphs and --tables for the full native replay.')
    census()
    if args.graphs:
        with TemporaryDirectory() as tmp:
            replay(args.graphs.resolve(),args.tables.resolve(),Path(tmp))
