"""Prove the rectangle bound with inserted runs of oriented triples.

Run with Python 3 and a C++17 compiler. The compressed chart bank contains only
literal turns, including the split between the front and back words.
"""
from collections import defaultdict
from functools import cache
import gzip
from itertools import accumulate, product
from pathlib import Path
import subprocess
import sys
import tempfile

from wrapped4_binary_excess import binary_bound, local_excess
from wrapped4_intervals import check, common_cut

ROOT = Path(__file__).resolve().parent
B, C = (2, 1), (1, 2)


def parse_shape(text):
    return tuple(map(int, text.split(",")))


def local_certificates():
    prices = defaultdict(dict)
    count = 0
    with gzip.open(ROOT / "rectangle_chart_words.txt.gz", "rt") as bank:
        for line in bank:
            name, off, split, *moves = line.split()
            word = tuple(map(parse_shape, name.split("/")))
            offset, boundary = int(off), int(split)
            moves = tuple(map(int, moves))
            assert 0 <= boundary <= len(moves)
            widths = [a+b for a,b in word]
            n = sum(widths)
            relative = []
            for a,b in word:
                at = len(relative)
                relative.extend(at+(i-a)%(a+b) for i in range(a+b))
            tile = relative,offset,moves[:boundary],moves[boundary:]
            check(tile)
            good = tuple(common_cut(tile,j) for j in list(accumulate(widths))[:-1])
            charge = 3*len(moves)-offset*(n-offset)
            inverse = tuple((b,a) for a,b in word)
            for s,e,guards in ((word,offset,good),(word[::-1],offset,good[::-1]),
                               (inverse,n-offset,good),(inverse[::-1],n-offset,good[::-1])):
                mask = sum(int(g)<<i for i,g in enumerate(guards))
                key = e,mask
                prices[s][key] = min(prices[s].get(key,10000), charge)
            count += 1
    assert count == 5389
    print(f"Replayed {count} two-part charts and tested their internal cuts.", flush=True)
    return prices


def toll(a,b):
    if not a or not b:
        return 0
    if a == b == 1:
        return 14
    r = a*b%3
    return 2*r+6*(min(a,b) == 1 and r != 0)


class ChartPrices:
    def __init__(self, seeds):
        self.seeds = seeds

    @cache
    def get(self, word, mask=0):
        """Bit i requests protection between pieces i and i+1."""
        n = sum(a+b for a,b in word)
        values = [10000]*(n+1)
        for (e,good),cost in self.seeds.get(word,{}).items():
            if mask & ~good == 0:
                values[e] = min(values[e],cost)
        if len(word) == 1:
            for e in range(n+1):
                k = abs(e-word[0][0])
                values[e] = min(values[e], k*(n-k)+toll(k,n-k)-e*(n-e))
        for cut in range(1,len(word)):
            left = self.get(word[:cut],mask & ((1<<(cut-1))-1))
            right = self.get(word[cut:],mask >> cut)
            u,v = len(left)-1,len(right)-1
            for j,x in enumerate(left):
                for k,y in enumerate(right):
                    values[j+k] = min(values[j+k],x+y+toll(u-j,k)+toll(v-k,j))
        return tuple(values)


def binary_prices(path):
    def visit(word,stream):
        if word.endswith("0"):
            z = word.count("0")
            price = min(binary_bound(z,len(word)-z),local_excess(word))
            print(word,price,file=stream)
        if len(word) < 18:
            for digit in "01":
                if not word.endswith(2*digit):
                    visit(word+digit,stream)
    with path.open("w") as output:
        visit("1",output)


def check_exposed_gap(prices, core, gap, long_gap=False):
    """An unknown long gap supplies its first and last two letters in gap."""
    q = sum(a for a,b in core)
    k = len(core)
    n = len(gap)
    for prefix in range(3):
        for suffix in range(3):
            if prefix+suffix > n:
                continue
            before = gap[n-suffix:]
            after = gap[:prefix]
            s = sum(a for a,b in before+after)
            outer = before+core+after
            # Every other original gap lies at an internal boundary of core.
            mask = ((1<<(k-1))-1) << suffix
            outer_costs = prices.get(outer,mask)
            middle = gap[prefix:n-suffix]
            q_gap = sum(a for a,b in gap)
            for e in range(q%3,len(outer_costs),3):
                shift = e-q
                deviation = s-shift
                if long_gap:
                    if abs(deviation) <= 4 and outer_costs[e] <= 4:
                        return True
                    continue
                inner_offset = q_gap-shift
                if not 0 <= inner_offset <= 3*len(middle):
                    continue
                assert inner_offset%3 == 0
                if not middle:
                    inner = 0
                elif len(middle) <= 9:
                    inner = prices.get(middle)[inner_offset]
                else:
                    inner = 10000
                if len(middle) >= 8 and abs(deviation) <= 4:
                    inner = min(inner,0)
                if outer_costs[e]+inner <= 4:
                    return True
    return False


def marked_check(path):
    prices = ChartPrices(local_certificates())
    short = [s for m in range(2,12) for s in product((B,C),repeat=m)
             if sum(a for a,b in s)%3 == 0]
    long_ends = list(product((B,C),repeat=4))
    marked = gap_cases = 0
    for line in path.read_text().splitlines():
        word = tuple(map(parse_shape,line.split()))
        m = len(word)
        q = sum(a for a,b in word)
        rotations = [word[j:]+word[:j] for j in range(m)]
        if min(prices.get(w,(1<<(m-1))-1)[q] for w in rotations) <= 4:
            marked += 1
            continue
        for core in rotations:
            for gap in short:
                assert check_exposed_gap(prices,core,gap), (core,gap)
            for ends in long_ends:
                assert check_exposed_gap(prices,core,ends,True), (core,ends)
            gap_cases += 1
    print(f"Discharged {marked} orders directly and verified {gap_cases} choices of a nonempty gap.")


def main():
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        binary = work / "rectangles"
        cmd = ["c++","-std=c++17","-O3",str(ROOT/"verify_rectangular_intervals.cpp"),"-o",str(binary)]
        if sys.platform == "darwin":
            sdk = subprocess.check_output(["xcrun","--show-sdk-path"],text=True).strip()
            compiler = Path(sdk).parent.parent/"usr"/"bin"/"clang++"
            if compiler.is_file():
                cmd[0] = str(compiler)
            cmd[1:1] = ["-isysroot",sdk]
        subprocess.run(cmd,check=True)
        subprocess.run([str(binary)],check=True)
        table,remaining = work/"binary.txt",work/"remaining.txt"
        binary_prices(table)
        subprocess.run([str(binary),str(table),str(remaining)],check=True)
        marked_check(remaining)


if __name__ == "__main__":
    main()
