"""Independent literal checks of count feasibility and all generated affine words.

Brute force enumerates background counts, constructs physical periodic labels,
and checks literal inversions; it does not use the constructor's residues,
charges, phase enumeration, ordinal deficit, or gap-capacity formulas.
"""

from itertools import product, permutations, combinations
from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
from residue_capacity import count_witness, certificate


def physical_lift(tau, b, gaps, counts):
    m = len(tau)
    n = m + sum(gaps)
    at, positions = 0, []
    for g in gaps:
        positions.append(at)
        at += g + 1
    targets = list(range(n))
    marked = set(positions)
    for i, pos in enumerate(positions):
        targets[pos] = positions[tau[i]]
    lifted = [x + b for x in targets]
    for pos in marked:
        if targets[pos] > pos:
            lifted[pos] -= n
    for pos, count in zip(positions, counts):
        for cell in range(pos+1, pos+1+count):
            lifted[cell] -= n
    return tuple(lifted)


def literal_codes(w):
    """Count targets to the right across periodic copies, without pair-floor code updates."""
    n = len(w)
    result = []
    for i, target in enumerate(w):
        stop = max(i+n, target-min(w)+n)
        result.append(sum(target > w[j % n] + (j//n)*n for j in range(i+1, stop+1)))
    return result


def brute_counts(tau, b, gaps):
    # Quota follows directly by enforcing the degree-zero sum on each literal lift.
    n = len(tau) + sum(gaps)
    degree_sum = n * (n-1) // 2
    for counts in product(*(range(g+1) for g in gaps)):
        if not any(x >= 3 for x in counts):
            continue
        w = physical_lift(tau, b, gaps, counts)
        if sum(w) != degree_sum:
            continue
        if all(c % 3 == 0 for c in literal_codes(w)):
            return counts
    return None


def brute_packet(tau,b,gaps):
    """Exhaust every physical winding assignment and inspect its literal codes."""
    m,n = len(tau),len(tau)+sum(gaps)
    at,marked = 0,set()
    for g in gaps:
        marked.add(at)
        at += g+1
    background = [i for i in range(n) if i not in marked]
    initial = physical_lift(tau,b,gaps,[0]*m)
    excess = sum(initial)-n*(n-1)//2
    assert excess % n == 0
    v = excess//n
    if not 0 <= v <= len(background):
        return None
    for chosen in combinations(background,v):
        w = list(initial)
        for cell in chosen:
            w[cell] -= n
        code = literal_codes(w)
        if all(c % 3 == 0 for c in code) and any(
                all(code[(start+k)%n] == 0 for k in range(3)) for start in range(n)):
            return chosen
    return None


def check_word(row):
    w = list(row['lift'])
    n = len(w)
    assert sorted(x % n for x in w) == list(range(n))
    assert sum(w) == n*(n-1)//2
    initial_length = sum(literal_codes(w))
    assert initial_length == row['length']
    assert all(c % 3 == 0 for c in literal_codes(w))
    for start, direction in row['path']:
        assert direction == 1
        cells = [start+k for k in range(4)]
        values = [w[j % n] + (j//n)*n for j in cells]
        assert all(values[0] > x for x in values[1:])
        rotated = values[1:] + values[:1]
        for j, value in zip(cells, rotated):
            w[j % n] = value - (j//n)*n
    assert w == list(range(n))
    assert 3 * len(row['path']) == initial_length
    assert row['moves'] <= (n*n//4+4)//3
    return len(row['path'])


def old_conditions(tau, b, gaps):
    m = len(tau)
    A = sum(tau[i] > i for i in range(m))
    D = m-A
    n = m+sum(gaps)
    return min(gaps) >= 2 and n-b >= 2*m+D and b >= 2*m+A+3


def main():
    rng = random.Random(20261120)
    comparisons = positives = moves = stronger = phase_needed = 0
    full_packet_comparisons = marked_packet_cases = 0
    examples = []
    digest = hashlib.sha256()

    # Exhaustive compact domain: every ordinal derangement on two to four
    # marked points, every gap 0..3, and every allowed offset at n=9..14.
    for m in range(2,5):
        for tau in permutations(range(m)):
            if any(tau[i] == i for i in range(m)):
                continue
            for gaps in product(range(4), repeat=m):
                n = m+sum(gaps)
                if not 9 <= n <= 14:
                    continue
                for b in range(3,n,3):
                    witness = count_witness(tau,b,gaps,background_only=True)
                    brute = brute_counts(tau,b,gaps)
                    assert (witness is not None) == (brute is not None), (tau,b,gaps,witness,brute)
                    comparisons += 1
                    digest.update(repr((tau,b,gaps,brute is not None)).encode())
                    if witness is not None:
                        row = certificate(tau,b,gaps)
                        moves += check_word(row)
                        positives += 1
                        stronger += not old_conditions(tau,b,gaps)
                        if len(examples) < 8:
                            examples.append(row)
                    general = count_witness(tau,b,gaps)
                    literal = brute_packet(tau,b,gaps)
                    assert (general is not None) == (literal is not None), (tau,b,gaps,general,literal)
                    full_packet_comparisons += 1
                    if general is not None and witness is None:
                        row = certificate(tau,b,gaps)
                        moves += check_word(row)
                        positives += 1
                        marked_packet_cases += 1
    print(json.dumps(dict(stage='compact_exhaustive',comparisons=comparisons,words=positives,moves=moves)),flush=True)

    # Interacting cycles make the independent phase choices material. These
    # literal domains include every type at support six and selected types at
    # support eight, with short gaps and both positive and negative outcomes.
    types = []
    for m in (6,8):
        pool = list(permutations(range(m))) if m == 6 else [tuple(rng.sample(range(m),m)) for _ in range(1500)]
        eligible = [p for p in pool if not any(p[i] == i for i in range(m))]
        rng.shuffle(eligible)
        types.extend(eligible[:100])
    for tau in types:
        m = len(tau)
        gaps = [rng.randrange(3) for _ in range(m)]
        gaps[rng.randrange(m)] += 3
        n = m+sum(gaps)
        for b in range(3,n,3):
            witness = count_witness(tau,b,gaps,background_only=True)
            brute = brute_counts(tau,b,gaps)
            assert (witness is not None) == (brute is not None), (tau,b,gaps)
            comparisons += 1
            digest.update(repr((tau,b,gaps,brute is not None)).encode())
            if witness is not None:
                row = certificate(tau,b,gaps)
                moves += check_word(row)
                positives += 1
                stronger += not old_conditions(tau,b,gaps)
                if witness['phases_checked'] > 1:
                    phase_needed += 1
                    examples.append(row)
    print(json.dumps(dict(stage='literal_phase_comparison',comparisons=comparisons,words=positives,moves=moves)),flush=True)

    # A crossing two-three-cycle seed genuinely needs a nonzero cycle phase.
    tau = (3,2,4,5,1,0)
    root_gaps = (2,3,2,3,1,1)
    root = certificate(tau,9,root_gaps)
    assert root is not None and root['moves'] == 25 and root['phases_checked'] > 1
    assert brute_packet(tau,9,root_gaps) is not None
    moves += check_word(root)
    positives += 1
    phase_needed += 1
    examples.append(root)
    # Balanced growth has exact distance 3s^2-2 even while two gaps remain one.
    for s in range(3,15):
        gaps = (2+3*(s-3),3+3*(s-3),2,3,1,1)
        row = certificate(tau,3*s,gaps)
        assert row is not None and row['moves'] == 3*s*s-2
        moves += check_word(row)
        positives += 1
        shown = physical_lift(tau,3*s,gaps,(3*s-7,3,0,0,0,0))
        positions,at = [],0
        for g in gaps:
            positions.append(at)
            at += g+1
        code = literal_codes(shown)
        assert [code[i] for i in positions] == [3*s-3,3,0,0,3*s-6,0]
        assert all(c % 3 == 0 for c in code)
    # Independently grow both classes in arbitrary gaps from the same seed.
    for _ in range(12):
        R = [rng.randrange(3) for _ in range(6)]
        L = [rng.randrange(3) for _ in range(6)]
        gaps = [root_gaps[i]+3*(R[i]+L[i]) for i in range(6)]
        b = 9+3*sum(L)
        row = certificate(tau,b,gaps)
        assert row is not None and row['moves'] == ((9+3*sum(R))*b-6)//3
        moves += check_word(row)
        positives += 1
    # No L backgrounds are needed when a marked zero packet is already present.
    for a,b in [(5,6),(9,9),(12,12),(13,15),(18,18),(30,30)]:
        m = b+1
        tau = tuple((i+1)%m for i in range(m))
        gaps = [0]*(m-1)+[a-1]
        row = certificate(tau,b,gaps)
        assert row is not None and row['v'] == 0 and row['extra_triples'] == 0
        assert row['moves'] == b*(a-1)//3
        moves += check_word(row)
        positives += 1
        examples.append(row)

    # All legacy sufficient examples through support seven, plus large
    # interacting matching examples, must be retained by the exact condition.
    from cycle_residue_uniform import certificate as legacy_certificate
    large_types = []
    for m in range(2,8):
        for tau in permutations(range(m)):
            if any(tau[i] == i for i in range(m)):
                continue
            gaps = [2]*m
            A = sum(tau[i] > i for i in range(m))
            a, b = 3*m-A, 2*m+A+3
            b += (-b)%3
            for _ in range(a+b-3*m):
                gaps[rng.randrange(m)] += 1
            try:
                legacy_certificate(tau,a,b,gaps)
            except ValueError as error:
                assert 'cycle charge' in str(error)
                continue
            assert count_witness(tau,b,gaps) is not None
            large_types.append((tau,b,gaps))
    for k in (3,6,9,12):
        tau = tuple((i+k)%(2*k) for i in range(2*k))
        m = len(tau)
        A = k
        a,b = 3*m-A,2*m+A+3
        b += (-b)%3
        gaps = [2]*m
        for _ in range(a+b-3*m):
            gaps[rng.randrange(m)] += 1
        large_types.append((tau,b,gaps))
    for tau,b,gaps in large_types:
        row = certificate(tau,b,gaps)
        assert row is not None
        moves += check_word(row)
        positives += 1

    report = dict(complete=True,exact_count_comparisons=comparisons,
                  exhaustive_full_packet_comparisons=full_packet_comparisons,
                  cases_added_by_marked_packets=marked_packet_cases,verified_words=positives,
                  verified_moves=moves,newly_eligible_count_cases=stronger,
                  cases_needing_nonzero_cycle_phase=phase_needed,
                  maximum_legacy_support=24,maximum_legacy_period=123,
                  comparison_digest=digest.hexdigest(),
                  scope='conditional compatible-cycle sorter; arbitrary-input diameter still unproved')
    here = Path(__file__).resolve().parent
    report['constructor_sha256'] = hashlib.sha256((here/'residue_capacity.py').read_bytes()).hexdigest()
    (here/'residue_capacity_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'residue_capacity_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__ == '__main__':
    main()
