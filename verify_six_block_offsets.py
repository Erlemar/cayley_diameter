"""Verify the rotation offsets for independent six-site blocks.

Supply the directory of twelve-site tables rebuilt with certify_packet.cpp.
Only the first 720 squared entries of each table are needed for this test.
"""
from collections import Counter, deque
from math import factorial
from pathlib import Path
import gzip
import sys

from verify_six_block_bound import EVEN, INVERSE, ODD, ORDERS


def single_distances(offset):
    # Inverting the two-part equation gives distance from R_{-offset} to sigma
    # in the graph with both left and right nonwrapping moves.
    root = tuple((j-offset) % 6 for j in range(6))
    dist = {root: 0}
    todo = deque([root])
    while todo:
        p = todo.popleft()
        for i in range(3):
            w = p[i:i+4]
            for s in (1,-1):
                right = p[:i]+w[s:]+w[:s]+p[i+4:]
                left = tuple(i+(v-i+s)%4 if i <= v < i+4 else v for v in p)
                for q in (right,left):
                    if q not in dist:
                        dist[q] = dist[p]+1
                        todo.append(q)
    return tuple(dist[p] for p in ORDERS)


def recurrent_components(edges):
    nodes = {x for edge in edges for x in edge}
    forward = {a: set() for a in nodes}
    backward = {a: set() for a in nodes}
    for a,b in edges:
        forward[a].add(b)
        backward[b].add(a)
    seen = set()

    def finish(a, graph, output):
        seen.add(a)
        for b in graph[a]:
            if b not in seen:
                finish(b, graph, output)
        output.append(a)

    order = []
    for a in nodes:
        if a not in seen:
            finish(a, forward, order)
    seen.clear()
    for a in reversed(order):
        if a in seen:
            continue
        vertices = []
        finish(a, backward, vertices)
        group = set(vertices)
        if len(group) > 1 or a in forward[a]:
            yield group, {(u,v) for u in group for v in forward[u] if v in group}


def local_triples():
    result = {}
    data = Path(__file__).with_name("six_block_offset_words.txt.gz")
    with gzip.open(data, "rt") as f:
        for row in f:
            offset,a,b,c,split,*word = map(int,row.split())
            assert 0 <= split <= len(word) and all(0 <= i < 720 for i in (a,b,c))
            state = [6*j+v for j,u in enumerate((a,b,c)) for v in ORDERS[u]]
            for part, rotate in ((word[:split], True), (word[split:], False)):
                for m in part:
                    i = abs(m)-1
                    assert 0 <= i <= 14
                    s = 1 if m>0 else -1
                    w = state[i:i+4]
                    state[i:i+4] = w[s:]+w[:s]
                if rotate:
                    state = state[offset:]+state[:offset]
            assert state == list(range(18))
            key = offset,a,b,c
            assert key not in result
            result[key] = len(word)
    return result


def verify(directory):
    singles = [single_distances(j) for j in range(7)]
    assert [max(row) for row in singles] == [6,6,5,5,5,6,6]
    paths = local_triples()
    pair = []
    for b in range(7):
        path = Path(directory) / f"w4_packet_radius_{b}.bin"
        assert path.stat().st_size == factorial(12)
        with path.open("rb") as f:
            pair.append(f.read(720**2))
    assert [max(row) for row in pair] == [11,13,12,13,13,13,13]
    parity = [0]*720
    for a in ODD:
        parity[a] = 1
    used = set()
    summary = Counter()
    for d in range(1,7):
        for total_sign in (0,1):
            ids = [a for a in range(720)
                   if d > 3 or singles[3-d][a] > 4-(total_sign ^ parity[a])]
            table = pair[6-d]
            edges = {(a,b) for a in ids for b in ids
                     if table[720*INVERSE[a]+INVERSE[b]] > 13-(total_sign ^ parity[a] ^ parity[b])}
            for vertices, transitions in recurrent_components(edges):
                if total_sign and vertices.issubset(EVEN):
                    continue
                # At r=4 the centered companion to a triple is just one block.
                assert all(singles[3][a]-3 <= parity[a] for a in vertices)
                summary[d,total_sign] += len(vertices)
                for a,b in transitions:
                    for c in vertices:
                        if (b,c) not in transitions:
                            continue
                        key = 9-d,a,b,c
                        assert paths[key] <= 28-(total_sign ^ parity[a] ^ parity[b] ^ parity[c])
                        used.add(key)
    assert used == paths.keys() and len(used) == 445
    print("All seven restricted pair radii, recurrent components, and 445 three-block words verified.")
    print("Recurrent vertex counts after the sign test", sorted(summary.items()))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Usage: python3 verify_six_block_offsets.py TABLE_DIRECTORY")
    verify(sys.argv[1])
