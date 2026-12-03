"""Reproduce the six-mark phase lemma, the width-four theorem, and four labelled words."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import tempfile

from agy_branch.verify_mixed_six_mark_pairing import (
    apply_circ, compose_circle_universal, invert_word, load_seed_tables,
    rot_linear_inplace, shift_word, verify_chart_191, verify_tile_1079,
)
from verify_marked_interval_companion import Companion, DUAL
from verify_pair_triple_charts import LOCAL, seed_prices

ROOT = Path(__file__).resolve().parent
BLOCKS = dict(LOCAL, M=(0,))
MAX_MOVING = 90
LAST_LENGTHS = (54, 54, 49, 48, 42, 36, 29, 2, 2)

# Unpadded, signed, one-based local starts. Each entry is (offset, source, target).
CHARTS = {
    "A": (1, (), ()), "C": (1, (), ()), "M": (1, (), ()),
    "D": (1, (), (1,)), "BB": (4, (3,), (1,)),
    "BBMCM": (4, (2,-5,2), (-5,-2,8,-5,-6)),
    "BMB": (4, (1,4,2), (2,)), "BBM": (4, (-3,-4), (3,2)),
    "CBM": (4, (-1,-2,-4), (-3,)), "MBC": (4, (-2,), (-1,-3,-4)),
}
SHORT_BOARDS = {
    "BBCMBDBBMCCMBMBCMCM": (9, "BBM C M C BMB M C CBM C D C C M"),
    "BCMBBDBMCCMBMBCMCMB": (8, "BBM C M C BMB M C CBM C C D C M"),
    "CCMBBDBMCBBMCMCBMBM": (0, "BBM C C D C MBC C M BMB C M C M"),
}


def permutation(word):
    row = []
    for c in word:
        start = len(row)
        row.extend(start+x for x in BLOCKS[c])
    return tuple(row)


def physical_word(original, origin, names, dual=False):
    n = len(permutation(original))
    b = 3 + sum(0 if c == "M" else 2 if c in "BD" else 1 for c in original)
    word = original.translate(DUAL) if dual else original
    offset = n-b if dual else b
    assert "".join(names) == word[origin:]+word[:origin]
    charts = [(permutation(name), *CHARTS[name]) for name in names]
    assert sum(c[1] for c in charts) == offset and any(c[1] >= 3 for c in charts)
    assert all((len(sig)-e)%3 == 0 or e%3 == offset%3 for sig,e,_,_ in charts)
    price = sum(verify_chart_191(*chart) for chart in charts)
    moves = compose_circle_universal(n, offset, [("191", c) for c in charts])
    assert 3*len(moves)-b*(n-b) == price
    moves = shift_word(n, len(permutation(word[:origin])), moves)
    if dual:
        moves = invert_word(shift_word(n, b, moves))
    board = [(x+b)%n for x in permutation(original)]
    assert apply_circ(board, moves) == list(range(n))
    return len(moves), price


def check_words():
    assert verify_chart_191(permutation("MAAAAAMA"), 6,
                            (11,-7,-8,10,-9,-3,-4,6,-9,6,5,1,4), (-6,-7,-3)) == 0
    three_swaps = permutation("AAA")
    assert verify_chart_191(three_swaps,3,(),(2,-1,-3,-2)) == 3
    # The support argument in the proof reduces every cheaper padded chart to S6.
    # Enumerate both endpoint depths, including every (1,1) split.
    identity = tuple(range(6))
    levels = [{identity}]
    for _ in range(2):
        reached = set()
        for row in levels[-1]:
            for move in (1,-1,2,-2,3,-3):
                after = list(row)
                rot_linear_inplace(after,move)
                reached.add(tuple(after))
        levels.append(reached)
    for depth,fronts in enumerate(levels):
        for front in fronts:
            row = tuple(three_swaps[i] for i in front)
            assert all(row[3:]+row[:3] not in backs for backs in levels[:3-depth])
    long_tiles = "A BBMCM C C A M C C M BB BB BB M C C M".split()
    assert physical_word("MCCAMCCMBBBBBBMCCMABBMC", 18, long_tiles) == (244,-24)
    for word,(origin,tiles) in SHORT_BOARDS.items():
        assert physical_word(word, origin, tiles.split(), dual=True) == (172,-12)
    print("Checked the three-swap optimum and zero-charge counterexample, the 244-turn word at 55 sites,"
          " and three 172-turn words at 46 sites.", flush=True)


def compiler():
    flags = ["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror"]
    if sys.platform == "darwin":
        sdk = Path(subprocess.check_output(["xcrun","--show-sdk-path"],text=True).strip())
        clang = sdk.parent.parent/"usr"/"bin"/"clang++"
        flags[0] = str(clang) if clang.is_file() else subprocess.check_output(
            ["xcrun","--find","clang++"],text=True).strip()
        flags += ["-isysroot", str(sdk)]
    return flags


def extend_leaf_prices(companion, path):
    prices = {s:list(row) for s,row in companion.leaves.items()}
    ordinary, bridges, _ = load_seed_tables()

    def add(word, size, offset, cost):
        if len(word) <= 7 and set(word) <= set(companion.alphabet+"M"):
            row = prices[word]
            assert len(row) == size+1
            row[offset] = min(row[offset],cost)

    for (word,e),chart in ordinary.items():
        add(word, len(chart[0]), e, verify_chart_191(*chart))
    for word,bridge in bridges.values():
        size, _, starts, _, _ = bridge
        add(word, size, size-3*len(starts), verify_tile_1079(permutation(word),bridge))
    with path.open("w") as out:
        for word,row in prices.items():
            print(word, *row, file=out)


def enumerate_short_circles(edges, counts):
    """Choose a present letter as the last of the initial six letters of the circle."""
    alphabet = "BCDM"
    edges = {s for s in edges if all(s.count(c) <= v for c,v in zip(alphabet,counts))}
    while edges:
        internal = {s[:-1] for s in edges} & {s[1:] for s in edges}
        remaining = {s for s in edges if s[:-1] in internal and s[1:] in internal}
        if remaining == edges:
            break
        edges = remaining
    next_edges = defaultdict(list)
    for s in edges:
        next_edges[s[:-1]].append((s[-1],s[1:]))
    found = set()
    root = "D" if counts[2] else "B" if counts[0] else "C"
    for start in {s[1:] for s in edges if s[-1] == root}:
        left = [v-start.count(c) for c,v in zip(alphabet,counts)]
        if min(left) < 0:
            continue

        def visit(state, word, positions):
            if not positions:
                wrapped = word+start
                if all(wrapped[i:i+7] in edges for i in range(len(word))):
                    found.add(word)
                return
            for c,successor in next_edges[state]:
                i = alphabet.index(c)
                if left[i]:
                    left[i] -= 1
                    visit(successor, word+c, positions-1)
                    left[i] += 1

        visit(start, start, sum(left))
    return found


def check_small(companion):
    residual = set()
    inventories = 0
    for m in range(2,18):
        for nd in range(1,m+1):
            for nc in range((m-nd)//2+1):
                nb = m-nd-nc
                a,b = 3+nb+2*nc+2*nd, 3+2*nb+nc+2*nd
                cap = 3*(((a+b)**2+15)//12)-a*b
                # Either orientation of the circle is available. All block signs are even.
                if 2 in (a%3,b%3) or (a%3,b%3) == (1,1) or cap >= 6:
                    continue
                assert (a*b)%3 == 0 and nb-nc <= 2
                estimate = companion.hist[m,6][9]
                if -12 <= estimate <= cap:
                    continue
                inventories += 1
                edges = companion.surviving_edges(a,b,cap,count=m)
                residual.update(enumerate_short_circles(edges,(nb,nc,nd,6)))
    assert residual == set(SHORT_BOARDS)
    print(f"{inventories} short inventories needed the cyclic factor test."
          f" Exactly {len(residual)} rooted words survived.", flush=True)


def check_adjacent(companion, binary, leaf_file):
    # Inversion maps q+2 to q+4 on the conjugate inverse, so test all ordered
    # inventories at q+4. The previously certified aligned rows repeat after 74.
    for t,first in ((2,22),(4,18)):
        assert all(companion.hist[m,6][6+t] <= 0 for m in range(first,75))
    records = []
    inventories = 0
    for m in range(2,22):
        for nd in range(m+1):
            for nc in range(m-nd+1):
                nb = m-nd-nc
                a,b = 2+nb+2*nc+2*nd, 4+2*nb+nc+2*nd
                cap = 3*(((a+b)**2+15)//12)-a*b
                if 2 in (a%3,b%3) or (a%3,b%3) == (1,1):
                    continue
                if nd and cap >= 6:
                    continue
                if ((a%3 == 0 and -12 <= companion.hist[m,6][8] <= cap) or
                    (b%3 == 0 and -12 <= companion.hist[m,6][10] <= cap)):
                    continue
                inventories += 1
                edges = companion.surviving_edges(a,b,cap,count=m,mark_offset=4)
                for word in sorted(enumerate_short_circles(edges,(nb,nc,nd,6))):
                    records.append(f"{word} {a} {b}\n")
    assert inventories == 103 and len(records) == 4479
    result = subprocess.check_output([str(binary),str(leaf_file),"--cover"],
                                     input="".join(records),text=True)
    assert result.strip() == f"covered {len(records)}"
    print(f"Adjacent rotations: {inventories} short inventories, all {len(records)}"
          " surviving words have valid cyclic partitions.", flush=True)


def phase_bounds(binary, directory, request):
    alphabet, phase = request
    bank = "ABC" if alphabet == "ABC" else "BCD"
    run = subprocess.check_output([str(binary),str(directory/(bank+".leaves")),
                                   alphabet,str(phase)],text=True)
    lines = run.splitlines()
    assert lines[-1] == "dominance 84 90"
    rows = {}
    for row in lines[2:-1]:
        m,minus,center,plus = map(int,row.split())
        rows[m] = (minus,center,plus)
    assert set(rows) == set(range(1, MAX_MOVING+1))
    if alphabet != "ABC":
        maxima = tuple(max(rows[m][t] for m in range(2,MAX_MOVING+1)) for t in range(3))
        expected = ((6,6,6),(6,6,12),(2,2,2))[phase] if alphabet == "BCD" else (
            (4,4,4) if alphabet == "BC" else (4,10,4))
        assert maxima == expected
        result = f"charges {maxima} at q+2, q+3, q+4"
    else:
        thresholds = tuple(1+max((m for m in range(2,MAX_MOVING+1)
                                   if rows[m][1] > 4+d*d//4),default=1) for d in range(9))
        assert thresholds == LAST_LENGTHS
        result = f"thresholds {thresholds}"
    print(f"{alphabet} phase {phase}, {lines[0]}, {lines[1]}, {result}. 84 dominates 90.",
          flush=True)


def main():
    if not __debug__:
        raise RuntimeError("run without Python optimization so that assertions are enabled")
    check_words()
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        companion_binary, phase_binary = directory/"companion", directory/"phase"
        flags = compiler()
        for source,binary in (("marked_interval_companion.cpp",companion_binary),
                              ("mixed_marked_phase.cpp",phase_binary)):
            subprocess.run(flags+[str(ROOT/source),"-o",str(binary)],check=True)
        prices,_ = seed_prices()
        input_prices = "".join(f"{word} {e} {v}\n" for (word,e),v in sorted(prices.items()))
        subprocess.run([str(companion_binary),str(directory)],input=input_prices,text=True,check=True)
        for alphabet in ("ABC","BCD"):
            comp = Companion(directory,alphabet)
            extend_leaf_prices(comp,directory/(alphabet+".leaves"))
            if alphabet == "BCD":
                check_small(comp)
                check_adjacent(comp,phase_binary,directory/"BCD.leaves")
        requests = [("BCD",0),("BCD",1),("BCD",2),("BC",2),("C",2),("ABC",1)]
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(lambda req: phase_bounds(phase_binary,directory,req),requests))


if __name__ == "__main__":
    main()
