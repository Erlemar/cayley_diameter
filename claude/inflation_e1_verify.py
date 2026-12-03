"""Verification of the base cases for the first layer (E = 1) of the inflation theorem.

Input: the output of inflation_bases.py (one line per base element with a word).  For every base element and every
run with at least four tokens the script
  1. recomputes which (bond, direction) pairs are clean for the stored word,
  2. picks two different bonds of that run, one clean in direction R and one clean in direction L,
  3. inserts a block at each (two applications of Lemma 14), replays the resulting word on the permutation of
     size n + 6, and checks that its length is T + n + 3 and that the new permutation has deficit 1 again,
  4. inserts two further blocks inside the two new blocks and checks the length T + (n + 3) + (n + 9).

usage: inflation_e1_verify.py bases_file [bases_file ...]
"""
import sys

sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import block_insert_sim as bs
from inflation_bases import rotate, D


def runs_of(arr):
    """runs as lists of physical tokens (identified by target), in ring order; a run is a maximal set of
    cyclically consecutive positions with consecutive targets"""
    n = len(arr)
    bond = [(arr[(p + 1) % n] - arr[p]) % n == 1 for p in range(n)]     # bond between p and p+1
    if all(bond):
        return [[arr[p] for p in range(n)]], True
    start = next(p for p in range(n) if not bond[(p - 1) % n])
    out = []
    cur = [arr[start]]
    p = start
    for _ in range(n - 1):
        if bond[p]:
            cur.append(arr[(p + 1) % n])
        else:
            out.append(cur)
            cur = [arr[(p + 1) % n]]
        p = (p + 1) % n
    out.append(cur)
    return out, False


def bond_list(a2):
    n = len(a2)
    return [(p, a2[p]) for p in range(1, n) if a2[p] == a2[p - 1] + 1]


def clean_pairs(arr, word):
    """dict (left token, direction) -> c for the clean pairs"""
    n = len(arr)
    res = {}
    for r in range(n):
        a2 = rotate(arr, r)
        w2 = [((s - r) % n, k) for s, k in word]
        for p, q in bond_list(a2):
            key = ((a2[p - 1] + r) % n, "R" if q > p else "L")
            if key in res:
                continue
            status, big, c = bs.simulate(a2, w2, p, q)
            res[key] = c if status == "ok" else None
    return res


def double_insert(arr, word, tokR, tokL):
    """insert a block in direction R at the bond whose left token is tokR and a block in direction L at the bond
    whose left token is tokL; returns (permutation, word) or None"""
    n = len(arr)
    for r in range(n):
        a2 = rotate(arr, r)
        w2 = [((s - r) % n, k) for s, k in word]
        bl = {(a2[p - 1] + r) % n: (p, q) for p, q in bond_list(a2)}
        if tokR not in bl or tokL not in bl:
            continue
        p, q = bl[tokR]
        p2, q2 = bl[tokL]
        if not (q > p and q2 < p2):
            continue
        st, big, c = bs.simulate(a2, w2, p, q)
        if st != "ok":
            return None
        y1 = bs.insert_block(a2, p, q)
        p3 = p2 + 3 if p2 > p else p2
        q3 = q2 + 3 if q2 > q else q2
        st, big2, c2 = bs.simulate(y1, big, p3, q3)
        if st != "ok":
            return None
        y2 = bs.insert_block(y1, p3, q3)
        chk = list(y2)
        for s, kind in big2:
            bs.apply_move(chk, s, kind)
        if chk != list(range(n + 6)):
            return None
        # tokens of the two new blocks in y2 (identified by target): first block targets q..q+2 (shifted by the
        # second insertion), second block targets q3..q3+2
        fR = [(t + 3 if t >= q3 else t) for t in (q, q + 1, q + 2)]
        fL = [q3, q3 + 1, q3 + 2]
        tmap = {}
        for tau in range(n):
            t1 = (tau - r) % n
            t1 = t1 + 3 if t1 >= q else t1
            tmap[tau] = t1 + 3 if t1 >= q3 else t1
        return y2, big2, fR, fL, c, c2, tmap
    return None


def main():
    total = 0
    bad = 0
    cross = [0, 0]
    for path in sys.argv[1:]:
        for line in open(path, encoding="utf-8"):
            if "word=" not in line:
                continue
            head, wtxt = line.split("word=")
            n = int(head.split()[0].split("=")[1])
            name = head.split()[1]
            T = int(head.split("T=")[1].split()[0])
            word = [(int(tok[:-1]), tok[-1]) for tok in wtxt.split()]
            # rebuild the permutation from the name
            if "*" in name:
                K = int(name.split("*")[0][3:])
                j = int(line.split("(0 ")[1].split(")")[0])
                pi = list(range(n)); pi[0], pi[j] = pi[j], pi[0]
                arr = [(pi[p] + K) % n for p in range(n)]
            else:
                K = int(name[3:])
                arr = [(p + K) % n for p in range(n)]
            cur = list(arr)
            for s, kind in word:
                bs.apply_move(cur, s, kind)
            assert cur == list(range(n)) and len(word) == T and T <= D(n), (n, name)
            cp = clean_pairs(arr, word)
            runs, cyclic = runs_of(arr)
            for run in runs:
                if len(run) < 4:
                    continue
                inner = run if cyclic else run[:-1]          # left tokens of the bonds of this run
                Rs = [t for t in inner if cp.get((t, "R")) is not None]
                Ls = [t for t in inner if cp.get((t, "L")) is not None]
                total += 1
                done = False
                for tR in Rs:
                    for tL in Ls:
                        if tR == tL:
                            continue
                        res = double_insert(arr, word, tR, tL)
                        if res is None:
                            continue
                        y2, w2, fR, fL, c, c2, tmap = res
                        ok1 = (len(w2) == T + n + 3) and (len(w2) <= D(n + 6))
                        E2 = (n + 6) ** 2 // 4 - gg.lmin(y2)
                        E1 = n * n // 4 - gg.lmin(arr)
                        # second level: blocks inside the new blocks
                        res2 = double_insert(y2, w2, fR[0], fL[0])
                        ok2 = res2 is not None and len(res2[1]) == len(w2) + (n + 6) + 3
                        if ok2:
                            E4 = (n + 12) ** 2 // 4 - gg.lmin(res2[0])
                            ok2 = (E4 == E1) and len(res2[1]) <= D(n + 12)
                        ok3 = True
                        if ok1 and ok2 and E2 == E1:
                            cp2 = clean_pairs(y2, w2)
                            for other in runs:
                                if other is run or len(other) < 4:
                                    continue
                                inn = other[:-1]
                                if not any(cp2.get((tmap[t], 'R')) is not None for t in inn):
                                    ok3 = False
                                if not any(cp2.get((tmap[t], 'L')) is not None for t in inn):
                                    ok3 = False
                            cross[0] += 1
                            if not ok3:
                                cross[1] += 1
                        if ok1 and ok2 and E2 == E1:
                            done = True
                            break
                    if done:
                        break
                if not done:
                    bad += 1
                    print("FAIL n=%d %s run of length %d: R-clean %d, L-clean %d" % (n, name, len(run), len(Rs), len(Ls)))
            print("n=%d %-14s T=%d D=%d runs=%s checked" % (n, name, T, D(n), [len(r) for r in runs]), flush=True)
    print("runs with at least four tokens checked: %d, failures: %d" % (total, bad))
    print("persistence checks of the other runs: %d, failures: %d" % (cross[0], cross[1]))


if __name__ == "__main__":
    main()
