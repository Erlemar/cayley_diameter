"""Literal source/quotient checks of the general maximum deletion theorem."""

from pathlib import Path
import hashlib
import json
import random
import sys

sys.dont_write_bytecode = True
ROOT = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from affine_code_three_probe import lift_from_code
from verify_zero_corridor import literal_code
from maximum_deletion import delete_maximum


def check(w):
    row = delete_maximum(w)
    original = literal_code(w)
    quotient = tuple(row['quotient'])
    child = literal_code(quotient)
    assert original==row['source_code']
    assert child==[original[i] for i in row['remaining']]==row['quotient_code']
    n,m,M = len(w),len(quotient),row['maximum']
    assert sum(quotient)==m*(m-1)//2 and sorted(x%m for x in quotient)==list(range(m))
    assert max(quotient[j]-j for j in range(m))-min(quotient[j]-j for j in range(m))<m
    assert M<=m
    for j,i in enumerate(row['remaining']):
        f = quotient[j]-M
        turns,k = divmod(f,m)
        assert row['remaining'][k]+turns*n==w[i]-M
    assert sum(original)-sum(child)==row['removed_length']
    assert max(child)<max(original)
    assert all(c%3==0 for c in child)
    return row


def main():
    rng = random.Random(2026112006)
    sources,layers = 0,0
    examples = []
    digest = hashlib.sha256()
    for n in (6,9,12,15,18,24,30,40):
        seen = set()
        wanted = 32 if n==6 else 64
        for _ in range(10000):
            top = min(4,(n-1)//3)
            code = tuple(0 if rng.random()<0.6 else 3*rng.randint(1,top) for _ in range(n))
            if not any(code) or 0 not in code or code in seen:
                continue
            w = lift_from_code(code)
            d = [w[i]-i for i in range(n)]
            if max(d)-min(d)>n:
                continue
            seen.add(code)
            assert literal_code(w)==list(code)
            first = None
            while any(literal_code(w)):
                row = check(w)
                if first is None:
                    first = row
                digest.update(repr((row['source'],row['remaining'],row['quotient'])).encode())
                layers += 1
                w = tuple(row['quotient'])
            assert w==tuple(range(len(w)))
            sources += 1
            if len(examples)<10 or n==40 and len(examples)<14:
                examples.append(first)
            if len(seen)>=wanted:
                break
        assert len(seen)==wanted,(n,len(seen))
    here = Path(__file__).resolve().parent
    report = dict(complete=True,minimum_compatible_sources=sources,
                  verified_maximum_layers=layers,periods=[6,9,12,15,18,24,30,40],
                  maximum_source_code=12,quotient_range_strict=True,
                  verification='literal periodic codes, degree, and inverse ordinal conjugation',
                  scope='structural source reduction; no sorting-word lifting claim',
                  digest=digest.hexdigest(),
                  constructor_sha256=hashlib.sha256((here/'maximum_deletion.py').read_bytes()).hexdigest())
    (here/'maximum_deletion_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (here/'maximum_deletion_examples.json').write_text(json.dumps(examples,indent=2)+'\n')
    print(json.dumps(report),flush=True)


if __name__=='__main__':
    main()
