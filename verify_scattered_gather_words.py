"""Independently construct and replay scattered stable placements at their certified prices."""
import argparse
from functools import cache
from random import Random

from verify_weighted_bins import TwelveSiteWords
from wrapped4_bridge import rotate_linear


def area(q):
    return sum(x > y for j, x in enumerate(q) for y in q[j+1:])


def recover(tables, q, marks, at, host, excess):
    """Find a physical word. Right moves precede the child, value moves follow it."""
    @cache
    def descend(word, k, start, budget):
        n = len(word)
        b = n-k
        if not k or tuple(sorted(word)) == word:
            return ()
        if word[0] == 0:
            return descend(tuple(v-1 for v in word[1:]), k-(b == 0), start+1, budget)
        if word[-1] == n-1:
            return descend(word[:-1], k-1, start, budget)
        inv = area(word)
        if n <= 12:
            moves = tuple(tables.word(word, start, host))
            if 3*len(moves)-inv <= budget:
                return moves

        # Sweep a designated triple of ordered blanks left. A preceding blank
        # merely transfers the designation to the preceding triple.
        for p in range(1, n-2):
            if max(word[p:p+3]) >= b:
                continue
            child = list(word)
            moves = []
            for j in range(p-1, -1, -1):
                if child[j] >= b:
                    rotate_linear(child, j+1)
                    moves.append(start+j+1)
            assert child[:3] == [0, 1, 2]
            tail = descend(tuple(v-3 for v in child[3:]), k, start+3, budget)
            if tail is not None:
                return tuple(moves)+tail

        # Test inversion-lowering turns first, breaking ties by reduced support.
        steps = []
        for sign in (1, -1):
            for p in range(n-3):
                move = sign*(start+p+1)
                as_sites = list(word)
                rotate_linear(as_sites, sign*(p+1))
                as_values = tuple(p+(v-p+sign)%4 if p <= v < p+4 else v for v in word)
                for left, child in ((False, tuple(as_sites)), (True, as_values)):
                    if tuple(v for v in child if v < b) != tuple(range(b)):
                        continue
                    waste = 3+area(child)-inv
                    if waste <= budget:
                        fixed = (child[0] == 0)+(child[-1] == n-1)
                        steps.append((waste, -fixed, child, left, move))
        for waste, _, child, left, move in sorted(steps):
            tail = descend(child, k, start, budget-waste)
            if tail is not None:
                return tail+(move,) if left else (move,)+tail

        for small in range(1, k):
            threshold = b+small
            low = tuple(v for v in word if v < threshold)
            blanks = iter(range(threshold))
            high = tuple(next(blanks) if v < threshold else v for v in word)
            for e in range(2*area(high)%6, budget+1, 6):
                high_word = descend(high, k-small, start, e)
                if high_word is not None:
                    low_word = descend(low, small, start, budget-e)
                    if low_word is not None:
                        return high_word+low_word
        return None
    return descend(tuple(q), marks, at, excess)


def check_examples(tables, filename, guards, neighbors=False):
    with open(filename) as f:
        prices = {(k,c,m): w for k,c,m,w in (map(int,row.split()) for row in f)}
    rng = Random(412*guards)
    turns = 0
    for case in range(560):
        k = 1+case%7
        marks = list(range(k))
        rng.shuffle(marks)
        gaps = [rng.randrange(5) for _ in marks]
        gaps[-1] = guards+rng.randrange(6)
        if neighbors and k >= 2:
            chain = 3 if k >= 3 and case%2 else 2
            rest = [v for v in marks if v >= chain]
            j = rng.randrange(len(rest)+1)
            marks = rest[:j]+list(range(chain))+rest[j:]
            gaps[j:j+chain-1] = [0]*(chain-1)
        blanks = sum(gaps)
        order = []
        blank = 0
        for g,v in zip(gaps,marks):
            order.append(blanks+v)
            order.extend(range(blank,blank+g))
            blank += g
        pos = [order.index(blanks+j) for j in range(k)]
        depths = [sum(x < blanks+j for x in order[pos[j]+1:]) for j in range(k)]
        code = sum((x%3)*3**j for j,x in enumerate(depths))
        mask = sum((pos[j+1] > pos[j]) << j for j in range(min(2,k-1)))
        if neighbors:
            claims = sum((pos[j+1] == pos[j]+1) << j for j in range(min(2,k-1)))
            mask = 4*mask+claims
        e = prices[k,code,mask]
        prefix = rng.randrange(4)
        host = max(12, len(order)+prefix+rng.randrange(4))
        word = recover(tables,order,k,prefix,host,e)
        assert word is not None and 3*len(word)-area(order) <= e, (order,e)
        physical = list(range(host))
        physical[prefix:prefix+len(order)] = [prefix+v for v in order]
        for move in word:
            assert 1 <= abs(move) <= host-3
            rotate_linear(physical,move)
        assert physical == list(range(host))
        turns += len(word)
    return turns


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table_directory')
    parser.add_argument('one_guard_prices')
    parser.add_argument('two_guard_prices')
    parser.add_argument('neighbor_prices', nargs='?')
    args = parser.parse_args()
    table = TwelveSiteWords(args.table_directory)
    turns = check_examples(table,args.one_guard_prices,1)+check_examples(table,args.two_guard_prices,2)
    print('1120 padded full-label words verified;',turns,'turns')
    if args.neighbor_prices:
        turns = check_examples(table,args.neighbor_prices,2,neighbors=True)
        print('560 additional words with neighbor claims verified;',turns,'turns')
