"""Verify the newly admitted supply endpoints on the actual constructor."""

from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
from sparse_eight import certificate
from verify_sparse_eight import cycles, verify


def main():
    rng = random.Random(808802)
    checks = []
    for m in (2, 3, 4, 6, 8, 12):
        patterns = {tuple(list(range(1, m)) + [0]),
                    tuple([m - 1] + list(range(m - 1)))}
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
            b = 3 * ((3 * m + 2 * k) // 3)
            if b < 3 * m + 2 * k:
                for cut in (0, m - 1):
                    checks.append(dict(kind='new_L_endpoint', cut=cut,
                                       **verify(certificate(tau, b, gaps, cut))))
            a = 3 * m + k - 2
            n = m + sum(gaps)
            gaps[0] += (a - n) % 3
            n = m + sum(gaps)
            for cut in (0, m - 1):
                checks.append(dict(kind='new_R_endpoint', cut=cut, a=a,
                                   **verify(certificate(tau, n - a, gaps, cut))))
    here = Path(__file__).resolve().parent
    report = dict(complete=True, checked=len(checks), checks=checks,
                  counts={kind:sum(row['kind'] == kind for row in checks)
                          for kind in ('new_L_endpoint', 'new_R_endpoint')},
                  moves=sum(row['moves'] for row in checks),
                  wrapped_moves=sum(row['wrapped_moves'] for row in checks),
                  constructor_sha256=hashlib.sha256((here / 'sparse_eight.py').read_bytes()).hexdigest(),
                  core_sha256=hashlib.sha256((here / 'protected_core.py').read_bytes()).hexdigest(),
                  verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  scope='actual public constructor at the two newly admitted supply boundaries')
    (here / 'sparse_eight_endpoints_verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key:value for key,value in report.items() if key != 'checks'}, indent=2))


if __name__ == '__main__':
    main()
