"""Verify the diameter bound for rotated sums of swaps and oriented triples.

Run python3 verify_pair_triple_charts.py with a C++17 compiler available.
The word bank contains signed linear four-turns, with the split after the
specified number of moves. All generated tables live in a temporary directory.
"""
from collections import defaultdict, deque
from functools import cache
import gzip
from itertools import permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile

from wrapped4_intervals import check

ROOT = Path(__file__).resolve().parent
LETTERS = "ABC"
LOCAL = {"A": (1, 0), "B": (1, 2, 0), "C": (2, 0, 1), "D": (2, 3, 0, 1)}
COMPLEMENT = str.maketrans("BC", "CB")
INFINITY = 200


def permutation(word):
    order = []
    for letter in word:
        offset = len(order)
        order.extend(offset + i for i in LOCAL[letter])
    return tuple(order)


def seed_prices(squares=False):
    prices = {}

    def record(word, offset, length):
        width = len(permutation(word))
        value = 3 * length - offset * (width - offset)
        key = word, offset
        prices[key] = min(prices.get(key, 10**6), value)

    count = 0
    banks = ["pair_triple_chart_words.txt.gz"]
    if squares:
        banks.append("square_chart_words.txt.gz")
    for path in banks:
        with gzip.open(ROOT / path, "rt") as bank:
            for line in bank:
                word, value, boundary, *moves = line.split()
                offset, split = int(value), int(boundary)
                moves = tuple(map(int, moves))
                assert 0 <= split <= len(moves)
                sigma = permutation(word)
                check((sigma, offset, moves[:split], moves[split:]))
                inverse = word.translate(COMPLEMENT)
                for text, cut in ((word, offset), (word[::-1], offset),
                                  (inverse, len(sigma) - offset),
                                  (inverse[::-1], len(sigma) - offset)):
                    record(text, cut, len(moves))
                count += 1

    identity = tuple(range(8))
    distances = {identity: 0}
    queue = deque([identity])
    while queue:
        order = queue.popleft()
        for start in range(5):
            block = order[start:start+4]
            for roll in (block[1:] + block[:1], block[-1:] + block[:-1]):
                child = order[:start] + roll + order[start+4:]
                if child not in distances:
                    distances[child] = distances[order] + 1
                    queue.append(child)
    assert len(distances) == 40320

    @cache
    def padded_length(order):
        width = len(order)
        return max(distances[identity[:j] + tuple(x+j for x in order) +
                             identity[j+width:]] for j in range(9-width))

    for k in range(1, 4):
        for symbols in product("ABCD" if squares else LETTERS, repeat=k):
            word = "".join(symbols)
            sigma = permutation(word)
            width = len(sigma)
            if width > 7:
                continue
            for front in permutations(range(width)):
                after = tuple(sigma[i] for i in front)
                front_cost = padded_length(front)
                for offset in range(width+1):
                    back = after[offset:] + after[:offset]
                    record(word, offset, front_cost + padded_length(back))
    return prices, count


def load_table(path):
    with path.open() as stream:
        return {word: tuple(map(int, values)) for word, *values in map(str.split, stream)}


def avoidance_graph(allowed_words):
    edges = defaultdict(set)
    for word in allowed_words:
        edges[word[:-1]].add(word[1:])
    vertices = set(edges)
    while vertices:
        incoming = {v for u in vertices for v in edges[u] if v in vertices}
        remaining = {u for u in incoming if edges[u] & incoming}
        if remaining == vertices:
            break
        vertices = remaining
    return {u: edges[u] & vertices for u in vertices}


def finite_factors(length, admits_suffix):
    words = {""}
    for _ in range(length):
        words = {s+c for s in words for c in LETTERS if admits_suffix(s+c)}
    return words


def prove_large(prices, contexts):
    # Costs needed when an imbalance of at least twenty is absorbed by one end.
    for word, local in prices.items():
        width = len(local)-1
        if 5 <= len(word) <= 7:
            quota = len(word)+word.count("B")
            cap = 6 if len(word)==5 else 9
            assert all(local[e] <= cap for e in range(0,width+1,3) if abs(e-quota) <= 2)
        if len(word) in (2, 3):
            assert local[0] <= 3*width
        if len(word) <= 7 and width >= 4:
            assert all(local[e] <= 12 for e in range(0,width+1,3) if -2 <= 2*e-width <= 4)

    global_cost = tuple(max(contexts[c][i] for c in LETTERS) for i in range(25))
    assert all(v <= k for v,k in zip(global_cost, (
        21,18,18,12,9,12,9,9,6,6,6,6,6,6,6,6,6,6,9,9,12,12,15,15,21)))

    def affordability(phase, imbalance, parity):
        product_residue = phase * (phase-imbalance) % 3
        limit = 3*((product_residue + imbalance**2//4 + 4)//3) - product_residue
        width_residue = (2*phase - imbalance) % 3

        @cache
        def affordable(word, context):
            local = prices[word]
            width = len(local)-1
            external = contexts[context] if context else global_cost
            charge_residue = 3*((parity-word.count("A")) % 2)
            for offset in range(phase, width+1, 3):
                shift = imbalance+width-2*offset
                if abs(shift) > 12:
                    continue
                charge = external[shift+12]
                if charge == INFINITY:
                    continue
                charge -= (charge-charge_residue) % 6
                residue = offset*(width_residue-width) % 3
                toll = 2*residue + 6*(offset == 1 and residue != 0)
                if charge + local[offset] + toll <= limit:
                    return True
            return False

        return affordable

    def applies_to_cycles(graph, phase, imbalance, parity):
        if not graph:
            return True
        triples = {v for v in graph if "A" not in v}
        swaps = {v for v in graph if set(v) == {"A"}}
        if triples | swaps != set(graph):
            return False
        if any((v in triples) != (w in triples) for v in graph for w in graph[v]):
            return False
        # With all triples, n=3m: 2b-d=0 mod 3 and m=d mod 2.
        return (not triples or parity == 1 or phase != 2*imbalance % 3 or
                imbalance % 2 == 0 or (phase == 0 and imbalance <= 3))

    checked = refined = 0
    for imbalance in range(20):
        for phase, parity in product(range(3), range(2)):
            direct = affordability(phase, imbalance, parity)
            dual = affordability((phase-imbalance) % 3, -imbalance, parity)
            bad = {w for w in prices if direct(w, "") or dual(w.translate(COMPLEMENT), "")}
            direct.cache_clear()
            dual.cache_clear()

            def short_suffix(text):
                return all(text[i:] not in bad for i in range(max(0, len(text)-9), len(text)))

            graph = avoidance_graph(finite_factors(9, short_suffix))
            if not applies_to_cycles(graph, phase, imbalance, parity):
                def with_context(text):
                    if not short_suffix(text):
                        return False
                    k = len(text)
                    for start in range(max(1, k-9), k):
                        word = text[start:]
                        before = text[max(0, start-4):start]
                        if direct(word, before) or dual(word.translate(COMPLEMENT), before.translate(COMPLEMENT)):
                            return False
                    for stop in range(max(1, k-4), k):
                        after = text[stop:][::-1]
                        for start in range(max(0, stop-9), stop):
                            local = text[start:stop]
                            if direct(local, after) or dual(local.translate(COMPLEMENT), after.translate(COMPLEMENT)):
                                return False
                    return True

                graph = avoidance_graph(finite_factors(13, with_context))
                assert applies_to_cycles(graph, phase, imbalance, parity), (phase, imbalance, parity)
                refined += 1
            direct.cache_clear()
            dual.cache_clear()
            checked += 1
    print(f"Verified {checked} imbalance, phase and parity cases, including {refined} context refinements.")


def main():
    squares = sys.argv[1:] == ["squares"]
    if sys.argv[1:] and not squares:
        raise SystemExit("Use no argument or the argument squares.")
    seeds, count = seed_prices(squares)
    print(f"Replayed {count} literal certificates. Computed {len(seeds)} seed prices.", flush=True)
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        binary = work/"charts"
        cmd = ["c++", "-O3", "-std=c++17", str(ROOT/"pair_triple_charts.cpp"), "-o", str(binary)]
        if sys.platform == "darwin":
            sdk = subprocess.check_output(["xcrun", "--show-sdk-path"], text=True).strip()
            sdk_tools = Path(sdk).parent.parent / "usr" / "bin" / "clang++"
            cmd[0] = str(sdk_tools) if sdk_tools.is_file() else subprocess.check_output(
                ["xcrun", "--find", "clang++"], text=True).strip()
            cmd[1:1] = ["-isysroot", sdk]
        subprocess.run(cmd, check=True)
        inputs = "".join(f"{w} {e} {v}\n" for (w,e),v in sorted(seeds.items()))
        subprocess.run([str(binary), str(work)]+(["squares"] if squares else []),
                       input=inputs, text=True, check=True)
        prices, contexts = load_table(work/"intervals.txt"), load_table(work/"context.txt")
        if squares:
            from verify_square_factors import prove_square_factors
            prove_square_factors(prices, contexts)
        else:
            prove_large(prices, contexts)


if __name__ == "__main__":
    main()
