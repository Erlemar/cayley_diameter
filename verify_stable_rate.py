"""Verify the periodic worst bound for the residue-sensitive stable placement recurrence."""
from pathlib import Path


def prices():
    raw = list(map(int,Path(__file__).with_name('stable_residue_bounds.txt').read_text().split()))
    result = [()]
    offset = 0
    for k in range(1,8):
        end = offset+3**k
        row = raw[offset:end]
        assert len(row)==3**k
        for code,v in enumerate(row):
            total = 0
            while code:
                code,r = divmod(code,3)
                total += r
            assert 0<=v<=(16 if k==7 else 14) and (v-2*total)%6==0
        result.append(row)
        offset = end
    assert offset==len(raw)
    return result


def insert_maximal(group, candidate):
    if any(all(x>=y for x,y in zip(old,candidate)) for old in group):
        return
    group[:] = [old for old in group if not all(x>=y for x,y in zip(candidate,old))]
    group.append(candidate)


def band_bound(s):
    if s==0:
        return 0
    if s<=14:
        return (14,14,14,14,14,14,16,28,28,28,28,28,30,32)[s-1]
    return 2*s+(6,12,10,8,6,4,4)[s%7]


def ordered_band_bound(s):
    """Exact worst certified price of the 28-rule ordered placement recurrence."""
    initial = (0,14,14,14,14,14,14,16,26,28,28,28,28,30,32,38,40,
               42,42,42,44,46,50,52,54,56)
    if s < len(initial):
        return initial[s]
    periods, remainder = divmod(s-len(initial),9)
    return (56,58,60,62,64,66,68,70,70)[remainder]+16*periods


def check():
    table = prices()
    suffix_costs = [tuple(table[k][v%3**k] for k in range(7,0,-1))
                    for v in range(3**7)]
    states = {0:[(10000,)*6+(0,)]}
    first_period = None
    for length in range(1,43):
        following = {}
        for suffix,histories in states.items():
            for h in range(3):
                v = 3*suffix+h
                penalties = suffix_costs[v]
                group = following.setdefault(v%729,[])
                for history in histories:
                    tail = min(x+c for x,c in zip(history,penalties))
                    insert_maximal(group,history[1:]+(tail,))
        states = following
        actual = max(v[-1] for group in states.values() for v in group)
        assert actual==band_bound(length), (length,actual)
        if length==35:
            first_period = {suffix:{tuple(x+14 for x in v) for v in group}
                            for suffix,group in states.items()}
    assert all(set(group)==first_period[suffix] for suffix,group in states.items())
    assert set(states)==set(first_period)
    constants = (6,12,10,8,6,4,4)
    double = [max(constants[i]+constants[(j-i)%7] for i in range(7)) for j in range(7)]
    assert double==[16,18,24,22,20,18,16]
    print('Verified period 7, increment 14,',len(states),'suffixes,',
          sum(map(len,states.values())),'maximal histories and double-band constants',double)


if __name__=='__main__':
    check()
