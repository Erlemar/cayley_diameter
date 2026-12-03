"""Certify a uniform preparation cost for arbitrary coarse permutations of triples."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random

from verify_five_run_steps import replay as replay_raw
from verify_scattered_bin_rotations import relative_order
from verify_twisted_transposition import individual_words
from wrapped4_bin_offsets import short
from wrapped4_general import minimum_lift, shifted
from wrapped4_intervals import physical_word
from wrapped4_triple_tiles import labels
from wrapped4_twisted_triples import coarse_exchanges, exchange, replay


DATA = Path(__file__).with_name('linear_twisted_bin_presorts.txt.gz')


def local_words():
    assert sha256(DATA.read_bytes()).hexdigest() == 'ee3e03d8f092a630da968d6dc7d54d0b9510c2e6d1eeb20ed1e004b8a9774e7f'
    words = {(i,): tuple(w) for i, w in enumerate(individual_words())}
    for k in (2, 3):
        for s in product(range(6), repeat=k):
            words[s] = tuple(physical_word(short(s, 0)))
    with gzip.open(DATA, 'rt', encoding='ascii') as file:
        for line in file:
            ids, *moves = line.split()
            s, w = tuple(map(int, ids)), tuple(map(int, moves))
            assert s not in words and len(s) in (4, 5) and all(0 <= x < 6 for x in s)
            words[s] = w
    lengths = Counter(map(len, words))
    assert lengths == {1: 6, 2: 36, 3: 216, 4: 1296, 5: 7772}
    for s, w in words.items():
        board = list(labels(s))
        if len(s) == 1:
            board.extend((3, 4))  # Two borrowed labels return to their sites.
        assert all(1 <= abs(v) <= len(board)-3 for v in w)
        replay_raw(board, w)
    assert sum(len(w) for s, w in words.items() if len(s) >= 4) == 70810
    return words


def maximum_costs(words):
    # Each state retains the last four symbols and consecutive prefix-cost changes.
    # Appending x tries every final tile. Subtract earlier changes to express its
    # cost relative to the current minimum, including when a change was negative.
    prices = {s: len(w) for s, w in words.items()}
    states = [((), ())]
    index = {states[0]: 0}
    transitions = []
    for symbols, changes in states:
        row = []
        for x in range(6):
            sequence = symbols+(x,)
            delta, saved = prices[x,], 0
            for length in range(2, len(sequence)+1):
                saved += changes[1-length]
                part = sequence[-length:]
                if part in prices:
                    delta = min(delta, prices[part]-saved)
            state = (sequence[-4:], (changes+(delta,))[-4:])
            if state not in index:
                index[state] = len(states)
                states.append(state)
            row.append((index[state], delta))
        transitions.append(row)
    assert len(states) == 9583
    by_state = {0: 0}
    history, maxima = {}, []
    for length in range(1, 20):
        after = {}
        for i, value in by_state.items():
            for j, delta in transitions[i]:
                offer = value+delta
                if j not in after or offer > after[j]:
                    after[j] = offer
        by_state = after
        maxima.append(max(after.values()))
        if length == 14:
            history = dict(after)
        if length == 19:
            assert after == {i: v+11 for i, v in history.items()}
    assert maxima == [5,6,8,11,13,15,17,19,22,24,26,28,31,33,35,37,39,42,44]
    assert all(value <= (11*m+12)//5 for m, value in enumerate(maxima, 1) if m>=2)
    return maxima


def sorting_word(y, shape, words):
    m = len(shape)
    costs, back = [0], [0]
    for end in range(1, m+1):
        cost, width = min((costs[end-k]+len(words[shape[end-k:end]]), k)
                          for k in range(1, min(end, 5)+1) if shape[end-k:end] in words)
        costs.append(cost)
        back.append(width)
    pieces, end = [], m
    while end:
        start = end-back[end]
        pieces.append((start, words[shape[start:end]]))
        end = start
    path = []
    for start, word in reversed(pieces):
        path.extend(shifted(word, 3*start, 3*m))
    assert len(path) == costs[m] <= (11*m+12)//5
    crossings = coarse_exchanges(minimum_lift(y))
    for start, _, _ in crossings:
        path.extend(shifted(exchange(0, 0), 3*start, 3*m))
    assert len(path) == costs[m]+3*len(crossings)
    return path, len(crossings)


def verify():
    words = local_words()
    maximum_costs(words)
    rng = Random(770)
    counts = Counter()
    for m in (5, 9, 12, 15, 24, 33, 50, 64, 80, 100):
        for j in range(8):
            if j < 4 and m >= 54:
                k = max(27, (2*m+4)//5) if j < 2 else m//2
                sites = sorted(rng.sample(range(m), k))
                e = (2, k-2, 3, k-3)[j]
                sigma = relative_order(m, sites, e)
                t = (0, m-1, m//2, (m+1)//2)[j]
                y = [(x+t)%m for x in sigma]
            else:
                y = list(range(m))
                rng.shuffle(y)
            shape = tuple(rng.randrange(6) for _ in range(m))
            path, length = sorting_word(y, shape, words)
            replay(y, shape, path)
            if 3*(m*m//4-length)+1+m%2 >= (11*m+12)//5:
                assert len(path) <= ((3*m)**2//4+4)//3
                counts['at cap'] += 1
            if j < 4 and m >= 54:
                assert 27 <= k <= m//2 and 2*m <= 5*k
                assert m*m//4-length >= e*(k-e) >= 2*k-4
                assert len(path) <= ((3*m)**2//4+4)//3
            counts['turns'] += len(path)
    print('Verified 9,068 local four- and five-bin words, 70,810 turns.')
    print('9,583 states, complete cost-vector recurrence from 14 to 19, increment 11.')
    print('80 reconstructed coarse sorts', dict(counts))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify()
