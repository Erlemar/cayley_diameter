"""Targeted literal checks of the two newly proposed supply endpoints.

The parent constructor is read unchanged and compiled in a private namespace
with only its domain guard relaxed. These are boundary probes, not a repeat
of the parent's broad verifier or a proof of the all-size statement.
"""

from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
FRONT = Path('/home/artgor/cayley/diameter_codex_2026_11_20/full_goal/binary_front')
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(FRONT))
from verify_sparse_eight import cycles, verify


def main():
    source_path = FRONT / 'sparse_eight.py'
    original = source_path.read_text()
    guard = 'b < 3 * m + 2 * k or a < 3 * m + k'
    assert original.count(guard) == 1
    refined = original.replace(guard, 'b < 3 * m + 2 * k - 2 or a < 3 * m + k - 2')
    namespace = {'__name__': '_private_refined_supply_probe', '__file__': str(source_path)}
    exec(compile(refined, str(HERE / '_in_memory_refined_supply.py'), 'exec'), namespace)
    certificate = namespace['certificate']
    rng = random.Random(808802)
    checks = []
    for m in (2, 3, 4, 6, 8, 12):
        patterns = {
            tuple(list(range(1, m)) + [0]),
            tuple([m - 1] + list(range(m - 1))),
        }
        if m % 2 == 0:
            patterns.add(tuple(i ^ 1 for i in range(m)))
        for _ in range(3):
            while True:
                tau = list(range(m))
                rng.shuffle(tau)
                if all(tau[i] != i for i in range(m)):
                    patterns.add(tuple(tau))
                    break
        for tau in sorted(patterns):
            k = sum(1 for _ in cycles(tau))
            gaps = [8] * m
            gaps[0] += 6 * m
            b_low = 3 * ((3 * m + 2 * k) // 3)
            assert b_low >= 3 * m + 2 * k - 2
            if b_low < 3 * m + 2 * k:
                for cut in (0, m - 1):
                    row = certificate(tau, b_low, gaps, cut)
                    checks.append(dict(kind='new_L_endpoint', cut=cut, **verify(row)))
            a_low = 3 * m + k - 2
            n = m + sum(gaps)
            gaps[0] += (a_low - n) % 3
            n = m + sum(gaps)
            assert (n - a_low) % 3 == 0
            for cut in (0, m - 1):
                row = certificate(tau, n - a_low, gaps, cut)
                checks.append(dict(kind='new_R_endpoint', cut=cut, a=a_low, **verify(row)))
    report = dict(
        complete=True,
        checked=len(checks),
        checks=checks,
        counts={kind:sum(row['kind'] == kind for row in checks)
                for kind in ('new_L_endpoint', 'new_R_endpoint')},
        moves=sum(row['moves'] for row in checks),
        wrapped_moves=sum(row['wrapped_moves'] for row in checks),
        residue_one_sinks_without_four_L=sum(row['residue_one_sinks_without_four_L'] for row in checks),
        parent_constructor_sha256=hashlib.sha256(original.encode()).hexdigest(),
        scope='targeted new supply endpoints only; parent constructor remains unchanged',
    )
    (HERE / 'sparse_refined_supply_checks.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key:value for key,value in report.items() if key != 'checks'}, indent=2))


if __name__ == '__main__':
    main()
