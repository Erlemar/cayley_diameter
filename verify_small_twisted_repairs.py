"""Verify independent physical coverage of seven, eight and nine arbitrarily twisted triples."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from verify_five_run_steps import replay
from verify_three_exceptions import canonical
from verify_twentyone_adjacent_layers import PROJECT, build


COUNTS = {
    7: (4,100,135,5,16,6,13874,221,251576,66,33,1218),
    8: (5,780,732,26,32,24,51740,785,1175427,52459,11589,555978),
    9: (5,5992,4842,31,45,26,30692,737,747357,1955,1018,62032),
}


def symmetry_control():
    for p in permutations(range(6)):
        orders = (p, tuple(p.index(i) for i in range(6)))
        images = (tuple((d*(o[(s+d*i)%6]-s))%6 for i in range(6))
                  for o in orders for s in range(6) for d in (-1,1))
        assert canonical(p)==min(images)


def check(m, directory, program, bank):
    output = directory/f'physical-{m}.txt'
    with output.open('w') as stream:
        done = subprocess.run([program, str(m), PROJECT/'agy_branch/eleven_bin_certificates.txt'],
                              stdout=stream, stderr=subprocess.PIPE, text=True, check=True)
    summary = tuple(map(int,re.findall(r'\d+',done.stderr)))
    assert summary==COUNTS[m][:10], (m,summary)
    with output.open() as stream:
        boards = [tuple(map(int,line.split())) for line in stream]
    assert len(boards)==len(set(boards))==summary[-1]
    n=3*m
    assert all(sorted(p)==list(range(n)) for p in boards)
    keys=sorted({canonical(p) for p in boards})
    assert len(keys)==COUNTS[m][-2]
    turns=used=0
    with gzip.open(bank,'rt') as words:
        for line in words:
            size,index,length,*word=map(int,line.split())
            assert size in COUNTS
            if size!=m:
                continue
            assert index==used and length==len(word)<=(n*n//4+4)//3
            replay(keys[index],word)
            turns+=length
            used+=1
    assert (used,turns)==COUNTS[m][-2:]
    print('Bins',m,'terminal boards',len(boards),'physical words',used,'turns',turns,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--bins',type=int,choices=tuple(COUNTS),nargs='+',default=tuple(COUNTS))
    args=parser.parse_args()
    if args.workers<1:
        parser.error('The worker count must be positive.')
    symmetry_control()
    bank=PROJECT/'small_twisted_repair_words.txt.gz'
    assert sha256(bank.read_bytes()).hexdigest()=='672790a3f820538603d515d4bb76fe91bbf422eff5a44ab8cff2aa71e708af25'
    with TemporaryDirectory() as tmp:
        directory=Path(tmp)
        program=directory/'check'
        build(PROJECT/'verify_small_twisted_repairs.cpp',program)
        with ThreadPoolExecutor(args.workers) as workers:
            list(workers.map(lambda m:check(m,directory,program,bank),dict.fromkeys(args.bins)))
