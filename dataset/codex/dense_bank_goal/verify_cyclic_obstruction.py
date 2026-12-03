"""Independent all-cut check and structural proof gates for a cyclic rejection.

Uses explicit Boolean bit loops and a direct cyclic tiling DP. It imports no
producer, parser, bank antichain, or kernel-search implementation.
"""

from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
EXPECTED = '48d09c252fd3e3ce90d587809db8f1273c77153e66ed9bf953d56008b1d89559'
LETTERS = 'IABC'


def load_tables(data):
    values = list(map(int,data.split()))
    assert values[:3] == [16,4,3]
    tables = {}
    at = 3
    for size in (1,2,3):
        tables[size] = [tuple(values[at+3*i:at+3*i+3]) for i in range(16**size)]
        at += 3*16**size
    assert at == len(values)
    return tables


def index(word):
    value = 0
    for char in word:
        value = 4*value+LETTERS.index(char)
    return value


def decode(value,size):
    out = ''
    for _ in range(size):
        out = LETTERS[value%4]+out
        value //= 4
    return out


def multiply(A,B,size):
    out = 0
    for i in range(size):
        for j in range(size):
            for k in range(size):
                if A&(1<<(size*i+k)) and B&(1<<(size*k+j)):
                    out |= 1<<(size*i+j)
    return out


def charged(M):
    return sum(1<<(3*i+j) for i in range(3) for j in range(3)
               if M&(1<<(4*(i+1)+j+1)))


def apply(M,active):
    out = 0
    for i in range(4):
        for j in range(4):
            if active&(1<<i) and M&(1<<(4*i+j)):
                out |= 1<<j
    return out


def cyclic_normal_paths(word,T):
    N = len(word)
    accepting = []
    for cut in range(N):
        rotated = word[cut:]+word[:cut]
        for bank in range(4):
            dp = [0]*(N+1)
            dp[0] = 1<<bank
            for start in range(N):
                if not dp[start]:
                    continue
                for size in (1,2,3):
                    end = start+2*size
                    if end <= N:
                        dp[end] |= apply(T[size][index(rotated[start:end])][0],dp[start])
            if dp[N]&(1<<bank):
                accepting.append((cut,bank))
    return accepting


def cyclic_anchor_paths(word,T,event):
    N = len(word)
    accepting = []
    for cut in range(N):
        rotated = word[cut:]+word[:cut]
        for anchor_size in (2,3):
            end = 2*anchor_size
            A = T[anchor_size][index(rotated[:end])][event]
            initial = A&15  # Every advertised anchor has own bank zero.
            if not initial:
                continue
            dp = [0]*(N+1)
            dp[end] = initial
            for start in range(end,N):
                if not dp[start]:
                    continue
                for size in (1,2,3):
                    next_end = start+2*size
                    if next_end <= N:
                        dp[next_end] |= apply(T[size][index(rotated[start:next_end])][0],dp[start])
            if dp[N]&1:
                accepting.append((cut,anchor_size))
    return accepting


def main():
    data = (OLD/'bank_tile_tables.txt').read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == EXPECTED
    (HERE/'frozen_bank_tile_tables.txt').write_bytes(data)
    T = load_tables(data)
    catalogue_data = (OLD/'paired_iabc_kernels.atlas.json').read_bytes()
    catalogue_hash = hashlib.sha256(catalogue_data).hexdigest()
    metadata = json.loads((OLD/'bank_tile_tables.json').read_text())
    assert catalogue_hash == metadata['catalogue_sha256']
    assert digest == metadata['table_sha256']
    catalogue = json.loads(catalogue_data)
    rebuilt = {size:[[0,0,0] for _ in range(16**size)] for size in (1,2,3)}
    maximum_height = maximum_support = 0
    for row in catalogue:
        text = ''.join({0:'I',3:'A',4:'B',5:'C'}[x] for x in row['types'])
        size = len(text)//2
        cert = row['certificate']
        bank = row['charge_style']
        own,follow = row['own'],row['following']
        r = [sum(alpha for alpha,beta in state) for state in bank]
        v = [sum(beta for alpha,beta in state) for state in bank]
        N = 3*len(text)
        weights = [x for triple in cert['weights'] for x in triple]
        assert len(weights) == N and all(x in (0,1) for x in weights)
        assert N-sum(weights) == N//2+r[own]-r[follow]
        assert cert['correction']+cert['waste'] == v[own]-v[follow]+3*row['special']
        maximum_height = max(maximum_height,cert['minimum_bulk'])
        maximum_support = max(maximum_support,N+len(bank[own]))
        bit = 1<<(4*own+follow)
        if row['special']:
            rebuilt[size][index(text)][2] |= bit
        else:
            rebuilt[size][index(text)][0] |= bit
            if own == 0 and not row.get('early',False):
                rebuilt[size][index(text)][1] |= bit
    assert all([tuple(row) for row in rebuilt[size]] == T[size] for size in T)
    edge_checks = 0
    for size,rows in T.items():
        for value,(normal,anchor,special) in enumerate(rows):
            text = decode(value,2*size)
            parity = sum(c!='I' for c in text)%2
            assert anchor&~normal == 0 and anchor&~15 == 0 and special&~15 == 0
            for event,M in ((0,normal),(1,anchor),(2,special)):
                for own in range(4):
                    for follow in range(4):
                        if M&(1<<(4*own+follow)):
                            assert parity == int(own!=0)^int(follow!=0)^int(event==2)
                            edge_checks += 1
            if 'I' not in text and size in (1,3):
                assert normal == 0

    annihilator = 'ABCCCBCCAABA'
    matrices = [charged(T[2][index(annihilator[i:i+4])][0]) for i in range(0,12,4)]
    result = 0b100010001
    for M in matrices:
        result = multiply(result,M,3)
    assert result == 0

    corridor = 'A'*5+annihilator+'A'+annihilator+'A'+annihilator+'A'+annihilator+'A'*5
    assert len(corridor) == 61
    starts = [5,18,31,44]
    assert {p%4 for p in starts} == {0,1,2,3}
    assert all(corridor[p:p+12] == annihilator for p in starts)
    trims = 0
    for left in range(6):
        for right in range(6):
            span = corridor[left:len(corridor)-right if right else len(corridor)]
            if len(span)%4:
                continue
            result = 0b100010001
            for i in range(0,len(span),4):
                result = multiply(result,charged(T[2][index(span[i:i+4])][0]),3)
            assert result == 0
            trims += 1

    word = 'I'+corridor+'I'+corridor
    assert len(word) == 124 and word.count('I') == 2
    assert sum(c!='I' for c in word)%2 == 0
    assert all(not any(T[3][index((word+word)[i:i+6])]) for i in range(len(word)))
    normal_paths = cyclic_normal_paths(word,T)
    anchor_paths = cyclic_anchor_paths(word,T,1)
    special_paths = cyclic_anchor_paths(word,T,2)
    assert normal_paths == [] and anchor_paths == [] and special_paths == []

    (HERE/'cyclic_rejected_word.txt').write_text(word+'\n')
    witness = dict(word=word,letters=len(word),identity_positions=[0,62],
                   pairs=62,physical_period=372,height=186,
                   swap_parity=0,diameter_allowance=11533,parity_allowed_maximum=11532,
                   annihilator=annihilator,charged_matrices=matrices,corridor=corridor,
                   annihilator_positions=starts,table_sha256=digest,
                   scope='rejected by the frozen four-bank cyclic kernel language; no diameter counterexample')
    assert witness['height'] >= maximum_height and witness['physical_period'] >= maximum_support
    n,h = witness['physical_period'],witness['height']
    perms = {'I':(0,1,2),'A':(1,0,2),'B':(0,2,1),'C':(2,1,0)}
    sigma = tuple(3*j+x for j,char in enumerate(word) for x in perms[char])
    k = sum(char!='I' for char in word)
    selected = {i for i,x in enumerate(sigma) if x>i}
    fixed = [i for i,x in enumerate(sigma) if x==i]
    assert len(selected) == k
    selected.update(fixed[:h-k])
    assert len(selected) == h
    lift = tuple(x+h-n*int(i in selected) for i,x in enumerate(sigma))
    physical = tuple(x%n for x in lift)
    assert sum(lift) == n*(n-1)//2 and sorted(physical) == list(range(n))
    displacement = [lift[i]-i for i in range(n)]
    assert max(displacement)-min(displacement) == n
    length = sum(abs((lift[j]-lift[i])//n) for i in range(n) for j in range(i+1,n))
    assert length == h*h-k == 34474
    witness.update(physical_permutation=physical,ordinary_minimum_lift=lift,
                   L_cells=sorted(selected),cyclic_adjacent_length=length,
                   source_displacement_range=n,swapped_triples=k)
    (HERE/'cyclic_rejected_word.json').write_text(json.dumps(witness,indent=2)+'\n')
    report = dict(complete=True,table_sha256=digest,word_sha256=hashlib.sha256(word.encode()).hexdigest(),
                  catalogue_sha256=catalogue_hash,catalogue_rows=len(catalogue),
                  source_quota_and_exact_cost_checks=len(catalogue),
                  maximum_kernel_minimum_height=maximum_height,maximum_kernel_support=maximum_support,
                  parity_edge_checks=edge_checks,annihilator_product=0,trim_checks=trims,
                  cyclic_cuts=len(word),banks_per_cut=4,normal_closed_paths=normal_paths,
                  normal_anchor_paths=anchor_paths,special_anchor_paths=special_paths,
                  six_tiles_present=0,scope=witness['scope'])
    report['checker_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/'cyclic_obstruction_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in witness.items() if k not in ('physical_permutation','ordinary_minimum_lift','L_cells')}),flush=True)
    print(json.dumps(report),flush=True)


if __name__ == '__main__':
    main()
