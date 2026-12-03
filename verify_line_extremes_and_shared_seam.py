"""Verify the line antipodes and the sorting construction at a common block boundary."""
from collections import Counter, deque
from functools import lru_cache
import gzip
import json
from math import comb, factorial
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_six_mark_two_gaps import compile_checker

ROOT = Path(__file__).resolve().parent


def cap(n):
    return (comb(n, 2) + 4) // 3


def deficit(w):
    return sum(a < b for i, a in enumerate(w) for b in w[i + 1:])


def switch(w, i):
    return w[:i] + w[i:i+2][::-1] + w[i+2:]


@lru_cache(maxsize=None)
def antipodes(n):
    rev = bytes(reversed(range(n)))
    neighbors = {switch(rev, i) for i in range(n-1)}
    if n % 3 != 2:
        return neighbors
    result = {switch(row, i) for row in neighbors for i in range(n-1)}
    assert rev in result and len(result) == comb(n, 2)
    return result


def reflect(w):
    return bytes(len(w)-1-x for x in reversed(w))


def inverse(w):
    return bytes(w.index(i) for i in range(len(w)))


def line_shifts(n):
    """Images of token positions after each signed window rotation."""
    shifts = {}
    for i in range(n-3):
        for sign in (1, -1):
            table = bytearray(range(256))
            for j in range(4):
                table[i+j] = i + (j-sign) % 4
            shifts[sign*(i+1)] = bytes(table)
    return shifts


@lru_cache(maxsize=None)
def six_paths(n):
    shifts = line_shifts(n)
    goal = bytes(range(n-6, n))
    queue = deque([goal])
    distance = {goal: 0}
    toward = {}
    while queue:
        w = queue.popleft()
        for move, shift in shifts.items():
            nxt = w.translate(shift)
            if nxt not in distance:
                distance[nxt] = 1 + distance[w]
                toward[nxt] = -move
                queue.append(nxt)
    assert len(distance) == factorial(n) // factorial(n-6)
    longest = 2*n-7
    assert max(distance.values()) == longest
    paths = {}
    for w, depth in distance.items():
        if depth == longest:
            current, path = w, []
            while current != goal:
                move = toward[current]
                path.append(move)
                current = current.translate(shifts[move])
            paths[w] = path
    assert len(paths) == 28
    return paths


def shifted(move, by):
    return move + (by if move > 0 else -by)


def candidates(n, children):
    base = 9 + n % 3
    moves = line_shifts(n)
    possible = set()
    for high, tail_path in six_paths(base).items():
        # Delete trailing triples. Every marked predecessor crosses one triple.
        path = [k+site+1 for k in range(0, n-base, 3) for site in sorted(high, reverse=True)]
        path.extend(shifted(m, n-base) for m in tail_path)
        free = bytes(i for i in range(n) if i not in high)
        dest, target = free, high
        for m in path:
            dest = dest.translate(moves[m])
            target = target.translate(moves[m])
        assert len(path) == 2*n-7 and target == bytes(range(n-6, n))
        assert sorted(dest) == list(range(n-6))
        for child in children:
            w = bytearray(n)
            for rank, site in enumerate(high):
                w[site] = n-6+rank
            for site, end in zip(free, dest):
                w[site] = child[end]
            possible.add(bytes(w))
    return {w for w in possible if reflect(w) in possible and inverse(w) in possible
            and reflect(inverse(w)) in possible}


def clean_six(w):
    n = len(w)
    for i in range(n-5):
        if (set(w[:i]) == set(range(n-i, n))
                and w[i:i+6] == bytes(range(n-i-1, n-i-7, -1))):
            return i
    return None


def delete_six(w, i):
    """Standardize the surviving ranks after deleting the chosen skew factor."""
    q = len(w)-6-i
    return bytes(x-6 if x >= q+6 else x for x in w[:i]+w[i+6:])


def replay(w, path):
    """Each step gives a window width and its signed one-based start."""
    a = bytearray(w)
    for width, m in path:
        i = abs(m)-1
        assert width in (3, 4) and 0 <= i <= len(a)-width
        window = a[i:i+width]
        a[i:i+width] = window[1:]+window[:1] if m > 0 else window[-1:]+window[:-1]
    return bytes(a)


def read_words():
    rows = json.loads(gzip.decompress((ROOT/"line_extreme_sorting_words.json.gz").read_bytes()))
    words = {}
    for hexword, sign, encoded in rows:
        w = bytes.fromhex(hexword)
        n = len(w)
        assert sorted(w) == list(range(n)) and (w, sign) not in words and sign in (-1,0,1)
        path = [(3, (n-2)*(1 if m > 0 else -1)) if abs(m) == n else (4, m) for m in encoded]
        assert [m for width, m in path if width == 3] == ([sign*(n-2)] if sign else [])
        assert sum(width-1 for width, _ in path) == comb(n, 2)-deficit(w)
        assert replay(w, path) == bytes(range(n))
        if sign:
            assert w in antipodes(n) and deficit(w) == (2 if n % 3 == 2 else 1)
        else:
            assert len(path) == cap(n)-2
        words[w, sign] = path
    return words


def finite_bases(work):
    executable = work/"packet"
    compile_checker(ROOT/"linear_packet.cpp", executable)
    subprocess.run([str(executable), "--line-extreme-bases", str(work)], stdout=subprocess.DEVNULL, check=True)
    far = {}
    for n in range(6, 12):
        data = (work/f"far{n}.bin").read_bytes()
        assert len(data) % n == 0
        far[n] = {data[i:i+n] for i in range(0, len(data), n)}
        assert len(far[n])*n == len(data)
        if n >= 9:
            assert far[n] == antipodes(n)
    assert [len(far[n]) for n in range(6, 12)] == [51, 11, 30, 8, 9, 55]
    return far


def classify(far, words):
    used = set()
    for n in range(12, 48):
        children = far[n-6] if n < 18 else antipodes(n-6)
        possible = candidates(n, children)
        assert antipodes(n) <= possible
        for w in possible-antipodes(n):
            i = clean_six(w)
            if n >= 15 and i is not None:
                child = delete_six(w, i)
                assert deficit(w) == deficit(child) and child not in antipodes(n-6)
                assert cap(n)-cap(n-6) == 2*(n-6)+5
            else:
                assert (w, 0) in words
                used.add(w)
    assert used == {w for w, sign in words if not sign} and len(used) == 177
    print("The 28 end placements and the finite induction check through width 47 passed."
          " All 177 residual orders have inversion-reducing physical sorts.")


def reversal_six_word():
    start = bytes(reversed(range(6)))
    queue = deque([(start, [])])
    seen = {start}
    while queue:
        w, path = queue.popleft()
        if w == bytes(range(6)):
            assert len(path) == 5
            return path
        for i in range(3):
            for s in (1,-1):
                move = (4, s*(i+1))
                nxt = replay(w, [move])
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append((nxt, path+[move]))
    raise AssertionError("No line sort of the six-site reversal")


def lift_to_right_boundary(w, i, path, reverse_six):
    # Park the six ranks on the left before running the child's boundary program.
    result = []
    for j in range(i-1, -1, -1):
        result.extend(((4, j+1), (4, j+4)))
    result.extend((width, shifted(m, 6)) for width, m in path)
    target = len(w)-6-i
    for j in range(target):
        result.extend(((4, -(j+4)), (4, -(j+1))))
    result.extend((width, shifted(m, target)) for width, m in reverse_six)
    assert len(result)-len(path) == 2*len(w)-7
    return result


def right_boundary(w, sign, words, reverse_six):
    path = words.get((w, sign))
    if path is None:
        i = clean_six(w)
        assert i is not None
        child = delete_six(w, i)
        path = lift_to_right_boundary(w, i, right_boundary(child, sign, words, reverse_six), reverse_six)
    assert [(width,m) for width,m in path if width == 3] == [(3, sign*(len(w)-2))]
    assert replay(w, path) == bytes(range(len(w)))
    return path


def test_shared_seam(words):
    qualifying = lambda n: sorted(w for w in antipodes(n) if deficit(w) != 0)
    bases = (9, 10, 11, 12, 13, 14, 17)
    expected = {(w, s) for n in bases for w in qualifying(n) for s in (-1, 1)}
    assert {key for key in words if key[1]} == expected and len(expected) == 638
    reverse_six = reversal_six_word()
    for r, s in ((9,9), (10,11), (12,17), (14,13), (20,26), (31,35), (51,50)):
        left, right = qualifying(r), qualifying(s)
        for index in (0, 1, 7, 19, 37):
            u, v = left[index % len(left)], right[(3*index) % len(right)]
            for direction in (-1, 1):
                a = right_boundary(u, direction, words, reverse_six)
                rb = right_boundary(reflect(v), -direction, words, reverse_six)
                b = [(width, shifted(-(1 if m>0 else -1)*(s-abs(m)-width+2), r))
                     for width,m in rb]
                i = next(k for k,(width,_) in enumerate(a) if width==3)
                j = next(k for k,(width,_) in enumerate(b) if width==3)
                assert b[j] == (3, direction*(r+1))
                bridge = [(4,r-2), (4,r)] if direction==1 else [(4,-r), (4,2-r)]
                path = a[:i]+b[:j]+bridge+a[i+1:]+b[j+1:]
                assert all(width==4 for width,_ in path)
                assert replay(u+bytes(r+x for x in v), path) == bytes(range(r+s))
                assert len(path) == cap(r)+cap(s)-2
    print("All 638 prescribed boundary orientations passed. Replayed two-block sorts"
          " with ordinary four-turns through widths 51 plus 50.")


def winding_length(row, wind):
    n = len(row)
    return sum(abs(wind[j]-wind[i]-int(row[i]>row[j]))
               for j in range(n) for i in range(j))


def fixed_site_windings():
    for r in range(1, 15):
        for s in range(1, 16):
            for fixed in range(1, 9):
                n = r+s+fixed
                lower = min(fixed,r+s)-(r-s)**2//4
                for p in range(r+1):
                    for q in range(s+1):
                        for f in range(fixed+1):
                            total = p+q+f
                            if total in (0,n):
                                continue
                            bound = total*(n-total)-2*(p*(r-p)+q*(s-q))
                            assert bound >= lower
                            if r==s:
                                assert bound >= fixed+1
    rng = Random(1135)
    for r in range(1, 25):
        for h in range(1, 10):
            gap = h//2
            n = 2*r+h
            row = (list(reversed(range(r))) + list(range(r,r+gap))
                   + list(reversed(range(r+gap,2*r+gap))) + list(range(2*r+gap,n)))
            wind = [0]*n
            wind[0], wind[2*r+gap-1] = -1, 1
            natural = winding_length(row, [0]*n)
            assert winding_length(row,wind)-natural == 2*(h+1)
            rng.shuffle(wind)
            first, second = rng.sample(range(n), 2)
            wind[first] -= 1
            wind[second] += 1
            if any(wind):
                assert winding_length(row,wind) >= natural+2*(h+1)
    print("Verified the winding level inequality and the sharp 2(h+1) extra crossings"
          " on reversed equal intervals with h fixed sites.")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    words = read_words()
    with TemporaryDirectory() as temp:
        far = finite_bases(Path(temp))
    classify(far, words)
    test_shared_seam(words)
    fixed_site_windings()


if __name__ == "__main__":
    main()
