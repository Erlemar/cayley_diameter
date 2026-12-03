"""Transport the fourth-layer certificates to arbitrary rotation offsets."""
from collections import Counter
from pathlib import Path
import gzip

from verify_growth_bound import cap, ordinals, signature
from verify_small_support_geodesics import deficit
from wrapped4_layers import band_budget


def central_size(a,b):
    """Retain the full shorter width and choose the central opposite width."""
    shorter,longer = sorted((a,b))
    offset = (0,1,-1)[(longer-shorter) % 3]
    return 2*shorter+offset


def check():
    directory = Path(__file__).resolve().parent
    exceptions = Counter()
    with gzip.open(directory/'deficit_four_certificates.txt.gz','rt') as rows:
        for row in rows:
            if row.startswith('P '):
                _,n,_,word,*_ = row.split()
                t,_ = signature([int(letter,36) for letter in word])
                exceptions[len(t),deficit(t),int(n)] += 1
    assert exceptions=={(8,4,12):16,(8,4,11):11}
    types = sorted({(m,q) for m in range(2,9) for _,q in ordinals(m) if q<=4})
    cases = skipped = 0
    for n in range(40,56):
        for b in range(min(n//2,11)+1):
            a = n-b
            for m,q in types:
                s = central_size(a,b)
                if s>=13 and s>=3*m-2:
                    skipped += 1
                    continue
                tail = n*((m-b)**2//4)//m if b<m else 0
                adjacent = a*b-q+2*tail
                length = (adjacent+band_budget(b)+band_budget(a))//3
                length -= (length-(a*b-q)) % 2
                assert length<=cap(n),(n,b,m,q)
                cases += 1
    print(f"Checked {cases} width and support bounds and {skipped} direct central reductions "
          f"at sizes 40 through 55. All 27 isolated certificate rows have eight marks and sizes 11 or 12.")


if __name__=='__main__':
    check()
