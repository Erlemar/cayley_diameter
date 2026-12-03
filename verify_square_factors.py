"""Cyclic factor checks for swaps, oriented triples and four-site half-turns."""
from functools import cache
from itertools import product

from verify_pair_triple_charts import COMPLEMENT, avoidance_graph

SHAPE = str.maketrans("ABCD","ABBC")


def prove_square_factors(prices, contexts):
    global_price = tuple(max(contexts[c][i] for c in "ABC") for i in range(25))
    assert global_price == (21,18,18,12,12,12,9,9,6,6,6,6,6,6,6,6,6,6,9,12,12,12,15,15,21)
    for word,local in prices.items():
        width = len(local)-1
        if len(word) in (2,3):
            assert local[0] <= 3*width
        if len(word) <= 7 and width >= 4:
            assert all(local[e] <= 12 for e in range(0,width+1,3) if -3 <= 2*e-width <= 4)

    def cyclic_case(phase, imbalance, parity):
        @cache
        def one_direction(word, context, r, d):
            local = prices[word]
            width = len(local)-1
            other_width = (2*r-d-width)%3
            area = r*(r-d)%3
            limit = 3*((area+d*d//4+4)//3)-area
            bounds = contexts[context.translate(SHAPE)] if context else global_price
            for e in range(r,width+1,3):
                t = d+width-2*e
                if abs(t) > 12:
                    continue
                charge = bounds[t+12]
                charge -= (charge-3*((parity-word.count("A"))%2))%6
                residue = e*other_width%3
                if local[e]+charge+2*residue+6*(e == 1 and residue != 0) <= limit:
                    return True
            return False

        @cache
        def affordable(word, context):
            return (one_direction(word,context,phase,imbalance) or
                    one_direction(word.translate(COMPLEMENT),context.translate(COMPLEMENT),
                                  (phase-imbalance)%3,-imbalance))

        def core_covered(length):
            def allowed(word):
                m = len(word)
                for j in range(max(0,m-9),m):
                    if affordable(word[j:],""):
                        return False
                    if length > 9 and j and affordable(word[j:],word[max(0,j-4):j]):
                        return False
                if length > 9:
                    for end in range(max(1,m-4),m):
                        for j in range(max(0,end-9),end):
                            if affordable(word[j:end],word[end:][::-1]):
                                return False
                return True

            factors = {""}
            for _ in range(length):
                factors = {s+c for s in factors for c in "ABCD" if allowed(s+c)}
            graph = avoidance_graph(factors)
            edges = [u+v[-1] for u in graph for v in graph[u]]
            if all("D" not in edge or set(edge) == {"D"} for edge in edges):
                return True
            # With odd swap parity a walk containing no A is unrealizable.
            return parity == 1 and all("A" not in edge or set(edge) == {"A"} for edge in edges)

        short = core_covered(9)
        assert short or core_covered(13), (phase,imbalance,parity)
        affordable.cache_clear()
        one_direction.cache_clear()
        return int(not short)

    refined = sum(cyclic_case(r,d,p) for d,r,p in product(range(21),range(3),range(2)))
    print(f"Verified 126 cyclic cases, including {refined} thirteen-letter refinements.")
