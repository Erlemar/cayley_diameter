"""Replay the finite reduction, all exceptional words, and their required extensions at five runs."""

import argparse
import gzip
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_five_run_steps import replay
from verify_twentyone_adjacent_layers import build
from wrapped4_general import minimum_lift, outgoing_counts, shifted, undo
from wrapped4_growth import all_cut_bounds, envelope, inflated_permutation, inflate_word
from wrapped4_runs import gather, rectangle

PROJECT = Path(__file__).resolve().parent
ORDERS = ('1032','1320','2130','3021','3102','3210')


def layout(order,widths,c,d):
    m = sum(widths)
    n = m+c+d
    relative = list(range(n))
    displacement = [0]*4
    rank = 0
    for block in order:
        start = sum(widths[:block])
        size = widths[block]
        displacement[block] = rank-start
        relative[start:start+size] = range(rank,rank+size)
        rank += size
    b = c+sum(v for v,delta in zip(widths,displacement) if delta >= 0)
    return [(v+b)%n for v in relative],b,displacement


def check_routes():
    rng = Random(175652)
    turns = layouts = 0
    for name in ORDERS:
        order = tuple(map(int,name))
        for _ in range(80):
            widths = tuple(rng.randint(1,10) for _ in range(4))
            c,d = rng.randrange(10),rng.randrange(10)
            if not c+d:
                d = 1
            p,b,displacement = layout(order,widths,c,d)
            n = len(p)
            if n < 12:
                continue
            length = sum(outgoing_counts(minimum_lift(p)))
            source, target = range(6), (*order,4,5)
            chosen = {i for i,v in enumerate(displacement) if v >= 0}
            for last in (False,True):
                lengths = (*widths,d,c) if last else (*widths,c,d)
                selected = chosen | {4+int(last)}
                front = gather(source,[j for j in target if j in selected and lengths[j]],lengths)
                back = gather(target,[j for j in source if j not in selected and lengths[j]],lengths)
                assert len(front)+len(back) <= 4 and sum(u*v for _,u,v in front+back) == length
                first = [v for s,u,w in front for v in rectangle(u,w,s)]
                second = [v for s,u,w in back for v in rectangle(u,w,s)]
                word = first+list(shifted(undo(second),b,n))
                replay(p,word)
                turns += len(word)
                layouts += 1
    return layouts,turns


def check_extension(order,widths,c,d,b,p,word,packets,delta_y,delta_c,delta_d,fixed,strict):
    widths = list(widths)
    if delta_y:
        widths[fixed] += delta_y
    expected,new_b,_ = layout(order,widths,c+delta_c,d+delta_d)
    size = len(expected)
    actual = inflated_permutation(p,b,packets)
    assert size == len(actual) and 2*(new_b-b) == size-len(p)
    assert any(all((expected[(i+r)%size]-r)%size == actual[i] for i in range(size)) for r in range(size))
    moves = inflate_word(len(p),b,word,packets)
    assert len(moves)-len(word) == (size*size//4-len(p)**2//4)//3
    assert len(moves) <= (size*size//4+4)//3-int(strict)
    replay(actual,moves)
    return len(moves)


def check_seed(key,info,word,strict):
    name,*lengths,c,d = key
    order = tuple(map(int,name))
    fixed,q = info
    p,b,delta = layout(order,lengths,c,d)
    n = len(p)
    assert name in ORDERS and n >= 15 and len(word) <= (n*n//4+4)//3-int(strict)
    assert not strict or n%6 == 3
    assert [j for j,v in enumerate(delta) if v == 0] == ([] if fixed < 0 else [fixed])
    relative = [(v-b)%n for v in p]
    inv = sum(v > w for i,v in enumerate(relative) for w in relative[i+1:])
    assert sum(abs(v-i) for i,v in enumerate(relative))-inv == q
    assert sum(p[(i+1)%n] != (v+1)%n for i,v in enumerate(p)) == 5
    replay(p,word)
    positive = sum(w for w,v in zip(lengths,delta) if v > 0)
    negative = sum(w for w,v in zip(lengths,delta) if v < 0)
    grow_w = min(c,d) >= 2
    grow_y = fixed >= 0 and lengths[fixed] >= max(5,19+negative-positive)-3
    if not grow_w and not grow_y:
        return 0,0
    bounds = all_cut_bounds(envelope(n,word))
    def admissible(sites,sign):
        return [j for j in sites if (bounds[j][1]<=j+b if sign==1 else bounds[j][0]>=j+b-n)]
    outside = [*range(sum(lengths),n),0]
    right,left = admissible(outside,1),admissible(outside,-1)
    pairs = []
    if grow_w:
        assert right and left
        pairs.append(([(right[0],1),(left[-1],-1)],0,3,3))
    if grow_y:
        start = sum(lengths[:fixed])
        inside = range(start,start+lengths[fixed]+1)
        other_right,other_left = admissible(inside,1),admissible(inside,-1)
        assert (other_right and left) or (right and other_left)
        cuts = ([(other_right[0],1),(left[-1],-1)] if other_right and left
                else [(right[0],1),(other_left[-1],-1)])
        pairs.append((cuts,3,0,3))
    if len(pairs)==2:
        pairs.append((pairs[0][0]+pairs[1][0],3,3,6))
    extra = sum(check_extension(order,lengths,c,d,b,p,word,cuts,dy,dc,dd,fixed,strict) for cuts,dy,dc,dd in pairs)
    return len(pairs),extra


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--strict',action='store_true',help='check the B-1 maximum for n = 3 modulo 6, n >= 15')
    strict = parser.parse_args().strict
    with TemporaryDirectory() as directory:
        program = Path(directory)/'ranges'
        build(PROJECT/'verify_five_run_ranges.cpp',program)
        command = [str(program),'--strict'] if strict else [str(program)]
        rows = subprocess.check_output(command,text=True).splitlines()
    needed = {}
    for row in rows[:-1]:
        name,*raw = row.split()
        *values,fixed,q = map(int,raw)
        key = (name,*values)
        assert key not in needed
        needed[key] = fixed,q
    label,total,mark,count = rows[-1].split()
    assert (label,mark) == ('Checked','exceptional') and len(needed) == int(count)
    print(rows[-1],flush=True)
    seed_turns = grown = grown_turns = reused = 0
    banks = ['five_run_words.txt.gz']
    if strict:
        banks.append('five_run_strict_words.txt.gz')
    for index,bank in enumerate(banks):
        with gzip.open(PROJECT/bank,'rt') as words:
            for row in words:
                name,*raw = row.split()
                values = list(map(int,raw))
                key = (name,*values[:6])
                word = values[7:]
                assert len(word) == values[6]
                if strict and index==0:
                    n = sum(values[:6])
                    if key not in needed or len(word) >= (n*n//4+4)//3:
                        continue
                    reused += 1
                count,extra = check_seed(key,needed.pop(key),word,strict)
                seed_turns += len(word)
                grown += count
                grown_turns += extra
    assert not needed
    print('Seed turns',seed_turns,'enlarged layouts',grown,'enlarged turns',grown_turns,flush=True)
    if strict:
        print('Ordinary words already meeting the strict bound',reused,flush=True)
    layouts,turns = check_routes()
    print('Additional rectangle words',layouts,'physical turns',turns,flush=True)
