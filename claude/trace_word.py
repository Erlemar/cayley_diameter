"""Trace a sorting word in affine codes.

usage: trace_word.py "p0,p1,..." "5L 1R 10L ..."
Finds the degree-zero lift of the start permutation for which the word ends at the affine identity
(the word's own lift), then prints the code vector and the length change after every move.
Move 'sL' = left rotation of the window s..s+3 (the token at s jumps right over three);
     'sR' = right rotation (the token at s+3 jumps left over three).  Same convention as tight2/band output.
"""
import itertools
import sys


def t_of(tgt, q):
    n = len(tgt)
    return tgt[q % n] + n * (q // n)


def codes(tgt):
    n = len(tgt)
    out = []
    for p in range(n):
        w = tgt[p]
        out.append(sum(1 for q in range(p + 1, p + 3 * n) if t_of(tgt, q) < w))
    return out


def move(tgt, s, d):
    n = len(tgt)
    vals = [t_of(tgt, s + i) for i in range(4)]
    new = [vals[1], vals[2], vals[3], vals[0]] if d == 0 else [vals[3], vals[0], vals[1], vals[2]]
    for i in range(4):
        q = s + i
        tgt[q % n] = new[i] - n * (q // n)


def main():
    arr = [int(v) for v in sys.argv[1].split(",")]
    # solver convention: 'L' = left rotation of the window (token at s jumps right over three),
    #                    'R' = right rotation (token at s+3 jumps left over three)
    word = [(int(m[:-1]), 0 if m[-1] in "Ll" else 1) for m in sys.argv[2].split()]
    n = len(arr)
    # run the word backwards from the affine identity to get the word's lift of the start
    tgt = list(range(n))
    for (s, d) in reversed(word):
        move(tgt, s, 1 - d)
    assert [v % n for v in tgt] == arr, "word does not sort this permutation"
    print("lift (target - position):", [tgt[p] - p for p in range(n)])
    c = codes(tgt)
    print(f"start      len={sum(c):3d}  codes={c}")
    prev = sum(c)
    for (s, d) in word:
        move(tgt, s, d)
        c = codes(tgt)
        cur = sum(c)
        print(f"{s:2d}{'L' if d == 0 else 'R'}  d_len={cur - prev:+d}  len={cur:3d}  codes={c}")
        prev = cur
    assert tgt == list(range(n))


if __name__ == "__main__":
    main()
