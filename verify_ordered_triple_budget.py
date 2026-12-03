"""Check AGY-18's winding correction and the arbitrary-neighbor triple construction."""

import argparse
import sys
from random import Random

from agy_branch import verify_two_stream_preparation_budget as agy


def compress(triple, source):
    x, y, z = triple
    word = []
    if source:
        while y-x-1 >= 3:
            word.append(x+1)
            x += 3
        while z-y-1 >= 3:
            word.extend((y+1, x+1))
            y += 3
            x += 3
    else:
        while y-x-1 >= 3:
            word.append(-(y-2))
            y -= 3
        while z-y-1 >= 3:
            word.append(-(z-2))
            z -= 3
    return x, (y-x-1, z-y-1), word


def triple_word(n, sources, targets, tables):
    a = len(sources)
    b = n-a
    assert len(targets) == a and a % 3 == 0 and b > 0 and n >= 11
    u, v, atoms = [], [], []
    excess = 0
    for j in range(0, a, 3):
        x, rx, wu = compress(sources[j:j+3], True)
        y, ry, wv = compress(targets[j:j+3], False)
        us, vs = tables[0][rx], tables[1][ry]
        pi = min(us.keys() & vs.keys(), key=lambda p: (us[p][0] + vs[p][0], p))
        es, u_local, xs = us[pi]
        et, v_local, ys = vs[pi]
        u += wu + agy.shift_local_word(n, x-2, u_local)
        v += wv + agy.shift_local_word(n, y-2, v_local)
        source_start, target_start = x+xs, y+ys
        assert j <= source_start <= j+b and j <= target_start <= j+b
        atoms.append((source_start,3,b+target_start-source_start))
        assert es+et <= 16
        excess += es+et
    initial_src, initial_dst = set(sources), set(targets)
    left_src = [j for j in range(n) if j not in initial_src]
    left_dst = [j for j in range(n) if j not in initial_dst]
    sigma = dict(zip(sources+left_src, targets+left_dst))
    p = [(sigma[j]+b) % n for j in range(n)]
    w = u + agy.schedule_1069(n, atoms) + agy.invert_word(agy.shift_local_word(n,b,v))
    assert agy.apply_word_circ(p,w) == list(range(n))
    reference = a*b + sum(targets)-sum(sources)
    assert 3*len(w) == reference+excess
    return len(w)


def changed_winding():
    n, b = 18, 9
    sigma = [i^1 if i < 12 else i for i in range(n)]
    u, v = (2,), (-2,-5,-6,-8,-9,4,-6,3,-6)
    s = agy.apply_word_linear(range(n), u)
    t = agy.apply_word_linear(range(n), v)
    original = set(range(1,12,2)) | {15,16,17}
    prepared = set(s[4:7]+s[9:12]+s[15:18])
    def price(right):
        ds = sum(s.index(j)-j for j in right)
        dt = sum(t.index(sigma[j])-sigma[j] for j in right)
        return 3*(len(u)+len(v))-ds+dt
    correction = sum(sigma[i]-i for i in prepared) - sum(sigma[i]-i for i in original)
    w = list(u) + agy.schedule_1069(n, [(4,3,5),(9,3,3),(15,3,9)])
    w += agy.invert_word(agy.shift_local_word(n,b,v))
    p = [(j+b)%n for j in sigma]
    d2 = agy.affine_length(agy.minimum_lift(p))
    assert agy.apply_word_circ(p,w) == list(range(n))
    assert (len(w),d2,price(original),price(prepared),correction) == (27,75,25,2,4)
    assert 3*len(w)-d2 == price(prepared)+correction


def recount():
    suite = agy.verify_suite_4_tables_and_universal_compiler
    result = []
    def capture(frame,event,arg):
        if event == "return":
            result.append((frame.f_locals["within_bn_count"],frame.f_locals["compiled_count"]))
        return capture
    def select(frame,event,arg):
        return capture if frame.f_code is suite.__code__ else None
    previous = sys.gettrace()
    try:
        sys.settrace(select)
        suite()
    finally:
        sys.settrace(previous)
    assert result == [(9,110)]
    print("AGY-18 Suite 4 produced 9 words within the cap among 110 sorted parents.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--recount-agy", action="store_true")
    args = parser.parse_args()
    changed_winding()
    tables = agy.build_triple_prep_tables(enforce_hull_landing=True)
    rng = Random(301819)
    cases = turns = 0
    for n in range(11,77):
        for a in range(3,n,3):
            for trial in range(3):
                x = sorted(rng.sample(range(n),a))
                y = sorted(rng.sample(range(n),a))
                if trial == 0:
                    x = list(range(n-a,n))
                if trial == 1:
                    y = list(range(a))
                turns += triple_word(n,x,y,tables)
                cases += 1
    print(f"{cases} rank-matched boards sorted in {turns} physical turns with the stated ledger; changed-winding example costs 27 on 18 sites.")
    if args.recount_agy:
        recount()


if __name__ == "__main__":
    main()
