"""Complete small semigroup of frozen charged four-triple transfers."""

from collections import deque
from itertools import product
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent


def multiply(A,B):
    out = 0
    for i in range(3):
        for j in range(3):
            if any(A&(1<<(3*i+k)) and B&(1<<(3*k+j)) for k in range(3)):
                out |= 1<<(3*i+j)
    return out


def main():
    data = (HERE/'frozen_bank_tile_tables.txt').read_bytes()
    values = list(map(int,data.split()))
    at = 3+3*16
    table = [values[at+3*i] for i in range(256)]
    symbols = []
    for letters in product('ABC',repeat=4):
        word = ''.join(letters)
        index = 0
        for c in word:
            index = 4*index+'IABC'.index(c)
        M = table[index]
        matrix = sum(1<<(3*i+j) for i in range(3) for j in range(3)
                     if M&(1<<(4*(i+1)+j+1)))
        symbols.append((word,matrix))
    identity = 0b100010001
    queue = deque([identity])
    witnesses = {identity:''}
    while queue:
        old = queue.popleft()
        for word,M in symbols:
            new = multiply(old,M)
            if new not in witnesses:
                witnesses[new] = witnesses[old]+word
                queue.append(new)
    assert 0 in witnesses
    report = dict(complete=True,states=len(witnesses),maximum_possible_states=512,
                  zero_witness=witnesses[0],table_sha256=hashlib.sha256(data).hexdigest(),
                  scope='all products of the charged four-triple normal relations, not the full cyclic parser',
                  relations=[dict(matrix=M,witness=w) for M,w in sorted(witnesses.items())])
    (HERE/'charged_monoid.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='relations'}),flush=True)


if __name__ == '__main__':
    main()
