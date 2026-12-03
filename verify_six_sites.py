"""The six arbitrary changed sites theorem, including its small-width corrections."""
import gzip
from collections import defaultdict
from itertools import product
from pathlib import Path

from verify_defect_profile import key, minimum_layouts, origin_changes
from verify_growth_bound import ordinals, signature
from wrapped4_growth import supported_gaps


def read_records():
    records = defaultdict(set)
    with gzip.open(Path(__file__).with_name('six_site_certificates.txt.gz'),'rt') as stream:
        for row in stream:
            stage,size,width,symbols,*letters = row.split()
            n,b = int(size),int(width)
            perm = tuple(int(x,36) for x in symbols)
            assert sorted(perm)==list(range(n))
            t,g = signature(perm)
            assert key(t,g)==(t,g)
            record = n,b,t,g
            assert record not in records[stage]
            p = [(v+b)%n for v in perm]
            initial = list(p)
            word = list(map(int,letters))
            assert len(word)<=(b*(n-b)+4)//3
            for v in word:
                assert 1<=abs(v)<=n
                start = abs(v)-1
                i,j,k,l = [(start+d)%n for d in range(4)]
                if v>0:
                    p[i],p[j],p[k],p[l]=p[j],p[k],p[l],p[i]
                else:
                    p[i],p[j],p[k],p[l]=p[l],p[i],p[j],p[k]
            assert p==list(range(n))
            cuts = supported_gaps(initial,b,word)
            assert all(right and (stage!='C' and stage!='X' or left) for right,left in cuts)
            records[stage].add(record)
    return records


def residue_classes(m):
    for t,q in ordinals(m):
        if q<=4 or origin_changes(t)[0]!=t:
            continue
        for r in product(range(3),repeat=m):
            if key(t,r)==(t,r):
                yield t,r


def check():
    records = read_records()
    expected = defaultdict(set)
    center_need = set()
    for t,r in residue_classes(6):
        h = 6+sum(r)
        s = h
        while s<11:
            s += 3
        for g in minimum_layouts(r,s):
            for b in range((s-2)//2,s//2+1):
                u,gg = key(t,g)
                if 2*b==s:
                    inverse = tuple(t.index(i) for i in range(6))
                    u,gg = min((u,gg),key(inverse,g))
                center_need.add((s,b,u,gg))
        for b in range(6,10):
            n = s
            while n<2*b:
                n += 3
            if any((b-x)%3==0 and abs(s-2*x)<=3 and x<=b and s-x<=n-b for x in range(s)):
                continue
            for g in minimum_layouts(r,n):
                expected['R'].add((n,b,*key(t,g)))

    assert records['C']<=center_need
    for n,b,t,g in center_need-records['C']:
        assert b<6
        for i in range(6):
            enlarged = list(g)
            enlarged[i] += 3
            expected['X'].add((n+3,b+3,*key(t,tuple(enlarged))))
    for t,r in residue_classes(5):
        n = 5+sum(r)
        while n<12:
            n += 3
        for g in minimum_layouts(r,n):
            expected['F'].add((n,6,*key(t,g)))
    assert set(records)=={'C','X','R','F'}
    for stage in expected:
        assert records[stage]==expected[stage],stage
    print('Verified records', {k:len(v) for k,v in records.items()},
          'with',len(center_need-records['C']),'central cases requiring a short-width triple.')


if __name__=='__main__':
    check()
