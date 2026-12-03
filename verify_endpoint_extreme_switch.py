"""Check the six-label sweep used to locate near-diameter line permutations."""
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_six_mark_two_gaps import compile_checker


def line_cap(r):
    return (comb(r,2)+4)//3


def sweep(positions, r, start):
    """Move three unmarked positions to the left end and delete them."""
    tags = [-1]*r
    for name, pos in enumerate(positions):
        tags[pos] = name
    assert tags[start:start+3] == [-1]*3
    moves = 0
    for before in range(start-1,-1,-1):
        if tags[before] != -1:
            tags[before:before+4] = tags[before+1:before+4] + [tags[before]]
            moves += 1
    assert tags[:3] == [-1]*3
    child = tuple(tags.index(name)-3 for name in range(6))
    assert child == tuple(i-3*(i>start) for i in positions)
    assert moves == sum(i<start for i in positions)
    return child, moves


def max_saving(positions, r):
    # Each deletion of a triple with j preceding marks saves 6-j from G6(r).
    # At most (r-8)//3 deletions keep the final placement within (26).
    k = (r-8)//3
    saving = 0
    last = -1
    for j, i in enumerate(positions):
        take = min((i-last-1)//3, k)
        saving += (6-j)*take
        k -= take
        last = i
    return saving


def check(r, positions, verify_all_triples):
    saving = max_saving(positions,r)
    assert positions[-1] <= 17 + 3*saving
    if not verify_all_triples:
        return
    for j in range(positions[-1]-2):
        if all(i not in positions for i in (j,j+1,j+2)):
            child, moves = sweep(positions,r,j)
            assert moves <= 5
            if r >= 11:
                assert (2*(r-3)-7)+moves <= (2*r-7)-1
            assert len(child)==6


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    with TemporaryDirectory() as tmp:
        executable=Path(tmp)/"linear_packet"
        compile_checker(Path(__file__).with_name("linear_packet.cpp"), executable)
        subprocess.run([str(executable),"--rank-locations"],check=True)
    total = 0
    for r in range(12,24):
        assert line_cap(r)-line_cap(r-6) == 2*r-7
        for positions in combinations(range(r),6):
            check(r, positions, r<=15)
            total += 1
    rng = Random(381227)
    for r in range(24,241):
        for _ in range(12):
            check(r,tuple(sorted(rng.sample(range(r),6))),False)
        # The old label is r-1-h, the new label is l, and the sites differ by at most w.
        for h, l in product(range(6), repeat=2):
            for i, j in product((0,9,r//2,r-10,r-1), repeat=2):
                needed1 = max(0,(i-h)//3)
                needed2 = max(0,(r-1-l-j)//3)
                assert needed1+needed2 >= max(0,(r-3-h-l-abs(i-j))//3)
    print(f"Checked the location bound on {total:,} six-label placements at sizes 12 through 23; "
          "verified physical sweep moves through size 15 and displacement arithmetic through 240.")


if __name__ == "__main__":
    main()
