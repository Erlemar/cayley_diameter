"""Verify physical bounds for the corrected 21-letter cycle and the 17/21 ratio."""
from collections import Counter

from verify_tight_ring_complete import get_profiles
from verify_tight_ring_corrected_periods import cap, replay, repeat_order
from verify_tight_ring_critical_tiles import Chart, join
from verify_tight_ring_cut_residues import capacity, outstanding
from verify_tight_ring_short_periods import free_seams
from verify_tight_ring_small_deficits import board, cut_order
from wrapped4_general import minimum_lift, outgoing_counts

WORD = '400231310013535553531'
FRONT = (-33, -22, -23, 20, 18, -26, -23, 17, -29, -26, 14, 13, 10, 7, -15, 13, 10, -16, -19, -20, -23, 13, -16, -17, -20, -30, 4, 7, 10, 3, 6, 13, 9, -27, -24, -21, 12, -18, -18, 16, 15)
BACK = (21, 24, 27, -18, -15, -19, 22, -16, 20, -18, -19, -21, 25, -22, 24, -12, -13, -15, -16, -18, -19, -22, 30, 28, -23, -25, -26, -29, 33, 32, 30, -9, 28, -10, -6, -12, -13, -15, -16, -7, -9, -10, -3, -12, -19, -20, 27, -22, -4, -13, -16, -17, 25, 24, 23, -26, -29, -19, -31, 22, -6, -7, -9, -10, -13, -14, -16, -19, -20)


def cyclic_form(bits):
    """Cancel monochromatic triples on a circle and take the least rotation."""
    while len(bits) >= 3:
        extended = bits + bits[:2]
        positions = [extended.find(color * 3) for color in 'AB']
        starts = [i for i in positions if 0 <= i < len(bits)]
        if not starts:
            break
        i = min(starts)
        bits = (bits[i:] + bits[:i])[3:]
    return min((bits[i:] + bits[:i] for i in range(len(bits))), default='')


def verify_period():
    assert len(WORD) == 21 and sum(int(c) % 3 for c in WORD) == 17
    assert sum(1+int(c)//3 for c in WORD) == 33
    assert all(int(WORD[i-1])%3 <= 1+int(WORD[i])//3 <= int(WORD[i-1])%3+1+int(WORD[i-1])//3
               for i in range(21))
    windows = [(WORD*2)[i:i+15] for i in range(21)]
    assert len(set(windows)) == 21
    assert all(u[1:] == v[:-1] for u,v in zip(windows, windows[1:] + windows[:1]))
    assert sum(4*(int(v[-1])%3)-3 for v in windows) == 5
    u = free_seams(WORD)[19]
    single = Chart(38,17,list(FRONT),list(BACK))
    assert len(FRONT)+len(BACK) == 110
    replay(u,single)
    right,b,p,lift = board(WORD)
    start = set(right)
    goal = {p[i] for i in right}
    source = cyclic_form(''.join('A' if i in start else 'B' for i in range(38)))
    target = cyclic_form(''.join('A' if i in goal else 'B' for i in range(38)))
    assert (source,target) == ('AABBAABBAABBAABBAABBABBABB','AABABAABBAABBABBABBAABBABB')
    assert source != target
    # Ordered relative lifts repeat, and all physical displacements have a strict sign.
    assert set(lift[i]-i for i in start) == {-2,-1}
    assert set(lift[i]-i for i in range(38) if i not in start) <= set(range(1,7))
    assert max(lift[i]-i for i in range(38) if i not in start) < 21
    current = single
    count = 0
    for copies in range(1,11):
        if copies>1:
            current=join(current,single)
        right,b,p,lift=board(WORD*copies)
        assert cut_order(lift,19) == list(repeat_order(u,copies))
        assert sum(outgoing_counts(minimum_lift(p))) == 357*copies**2-33*copies
        turns = len(current.front)+len(current.back)
        assert turns == 119*copies**2-9*copies <= cap(38*copies)
        replay(repeat_order(u,copies),current)
        count += turns
    print('Corrected 21-edge cycle, 15-letter excess 5. Single physical distance 110.')
    print('First ten joined labeled boards replayed in',count,'turns.')


def verify_ratio():
    table=get_profiles()
    counts=Counter()
    low_surplus=[]
    for n in range(86,105):
        for a in range(15,n-10):
            b=n-a
            m,K=sorted((a,b))
            if b>2*a or 21*m>17*K or 22*m<=17*K:
                continue
            counts['pairs']+=1
            counts['triples']+=2*a-K+1
            for h,bad in outstanding(table,n,a):
                counts['over']+=1
                if n-h>len(bad)*capacity(a,b):
                    counts['capacity']+=1
                else:
                    low_surplus.append((n,a,b,h))
    assert counts=={'pairs':42,'triples':1810,'over':24,'capacity':19}
    assert low_surplus==[(86,48,38,48),(90,40,50,51),(90,50,40,51),
                         (92,51,41,52),(94,42,52,52)]
    assert all(h-max(a,b) in (0,1) for n,a,b,h in low_surplus)
    print('17/21 rotation bound from 86 sites, 1810 smaller integer triples and 5 prior low-surplus cases.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify_period()
    verify_ratio()
