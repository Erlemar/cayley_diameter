"""Base cases for the inflation theorem (Lemma 14 and its corollary).

For a permutation x in S_n the script looks for a word of at most D(n) moves that is CLEAN: a block inserted at
any bond (two adjacent tokens with adjacent targets), in either direction, meets no obstructed move.  It also
records the number c of tokens that have to pass the block, for both directions.

usage: inflation_bases.py family nmin nmax [maxnodes]
   family = e1   : rotation by K times a transposition (0 j), K = n // 2, all j up to symmetry,
                   and the rotations by n // 2 - 1 (n even)
"""
import subprocess
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import block_insert_sim as bs

EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/mono_one.exe"


def D(n):
    return (n * n // 4 + 4) // 3


def rotate(arr, r):
    n = len(arr)
    out = [0] * n
    for pos in range(n):
        out[(pos - r) % n] = (arr[pos] - r) % n
    return out


def find_word(arr, T, maxnodes):
    """word of exactly T moves from mono_one (list of (s, kind)), or None"""
    n = len(arr)
    out = subprocess.run([EXE, str(n), str(T), ",".join(map(str, arr)), str(maxnodes), "1000000", "0"],
                         capture_output=True, text=True).stdout
    if "FOUND" not in out:
        return None
    line = [ln for ln in out.splitlines() if "word:" in ln][0].split("word:")[1].split()
    word = []
    for tok in line:
        tok = tok.rstrip("*")
        s = int(tok[:-1])
        word.append((s, "J" if tok[-1] == "L" else "K"))
    return word


def check_word(arr, word):
    cur = list(arr)
    for s, kind in word:
        bs.apply_move(cur, s, kind)
    return cur == list(range(len(arr)))


def bonds(arr):
    """pairs (p, q): start gap p (between positions p-1 and p) and target gap q for a block bonded there"""
    n = len(arr)
    out = []
    for p in range(1, n):
        if arr[p] == arr[p - 1] + 1:
            out.append((p, arr[p]))
    return out


def clean_report(arr, word):
    """for every bond and both directions: status and c.  Directions are obtained by moving the cut."""
    n = len(arr)
    res = []
    seen = set()
    for r in range(n):
        a2 = rotate(arr, r)
        w2 = [((s - r) % n, k) for s, k in word]
        for p, q in bonds(a2):
            # physical identity of the bond: target of the left token in the original labelling, plus direction
            left_target = (a2[p - 1] + r) % n
            direction = "R" if q > p else "L"
            key = (left_target, direction)
            if key in seen:
                continue
            seen.add(key)
            status, big, c = bs.simulate(a2, w2, p, q)
            if status == "ok":
                y = bs.insert_block(a2, p, q)
                chk = list(y)
                for s, kind in big:
                    bs.apply_move(chk, s, kind)
                if chk != list(range(n + 3)) or len(big) != len(word) + c:
                    status = "bad"
            res.append((key, status, c))
    return res


def base_search(arr, T, maxnodes):
    """try all rotations of the labelling until a clean word of T moves is found"""
    n = len(arr)
    K = sum(1 for p in range(n) if arr[p] < p)
    best = None
    for r in range(n):
        a2 = rotate(arr, r)
        w2 = find_word(a2, T, maxnodes)
        if w2 is None:
            continue
        word = [((s + r) % n, k) for s, k in w2]
        if not check_word(arr, word):
            return ("replay failed", None, None)
        rep = clean_report(arr, word)
        nbad = sum(1 for _, st, _ in rep if st != "ok")
        cR = sorted(set(c for (lt, d), st, c in rep if d == "R"))
        cL = sorted(set(c for (lt, d), st, c in rep if d == "L"))
        if best is None or nbad < best[0]:
            best = (nbad, word, (len(rep), cR, cL, K))
        if nbad == 0:
            break
    if best is None:
        return ("no word", None, None)
    return ("clean" if best[0] == 0 else "%d obstructed" % best[0], best[1], best[2])


def main():
    fam, nmin, nmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    maxnodes = int(sys.argv[4]) if len(sys.argv) > 4 else 2000000
    for n in range(nmin, nmax + 1):
        items = []
        if fam == "e1":
            K = n // 2
            for j in range(1, n // 2 + 1):
                pi = list(range(n))
                pi[0], pi[j] = pi[j], pi[0]
                items.append(("rot%d*(0 %d)" % (K, j), [(pi[p] + K) % n for p in range(n)]))
            if n % 2 == 0:
                items.append(("rot%d" % (K - 1), [(p + K - 1) % n for p in range(n)]))
        if fam == "e0":
            for K in sorted(set([n // 2, (n + 1) // 2])):
                items.append(("rot%d" % K, [(p + K) % n for p in range(n)]))
        for name, arr in items:
            L = gg.lmin(arr)
            X = n * n // 4
            f = (L + 2 * (L % 3)) // 3
            T = f
            status = None
            while T <= D(n):
                status, word, info = base_search(arr, T, maxnodes)
                if word is not None:
                    break
                T += 2
            if word is None:
                print("n=%d %s L=%d E=%d: NO WORD up to D=%d" % (n, name, L, X - L, D(n)), flush=True)
                continue
            nb, cR, cL, K2 = info
            print("n=%d %-14s L=%d E=%d T=%d D=%d  %s  bonds*dirs=%d  c(R)=%s c(L)=%s  K=%d n-K=%d  word=%s" % (
                n, name, L, X - L, T, D(n), status, nb, cR, cL, K2, n - K2,
                " ".join("%d%s" % (s, k) for s, k in word)), flush=True)


if __name__ == "__main__":
    main()
