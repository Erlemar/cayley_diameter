"""Complete concrete-height searches for the two missing pair bank roles.

All nonwrapping four-cycle moves are allowed; there is no typed-carrier
restriction, uniform-sign restriction, depth cap, or node cap. The waste
budget makes the finite search depth at most h.
"""

from functools import lru_cache
from pathlib import Path
import hashlib
import json
import sys

sys.dont_write_bytecode = True
OLD = Path('/home/artgor/cayley/theory/diameter/exact_upper_codex')
sys.path.insert(0,str(OLD))
from charged_bucket_probe import candidates

HERE = Path(__file__).resolve().parent
BANKS = tuple(tuple(tuple(p) for p in s) for s in json.loads((OLD/'bank5_mixed_states.json').read_text()))


def jump(state,start,direction):
    state = list(state)
    steps = (0,1,2) if direction == 1 else (2,1,0)
    for offset in steps:
        i = start+offset
        a,b = state[i],state[i+1]
        state[i],state[i+1] = (b,a-1) if a>b else (b+1,a)
    return tuple(state)


def main():
    height = 12
    records = []
    @lru_cache(None)
    def search(state,remaining_waste):
        if all(c==0 for c in state[:5]) and all(c%3==0 for c in state[5:]):
            return ()
        energy = sum(state)+remaining_waste
        if energy < 3:
            return None
        neighbors = []
        for start in range(len(state)-3):
            for direction in (1,-1):
                child = jump(state,start,direction)
                cost = 3+sum(child)-sum(state)
                if cost>remaining_waste:
                    continue
                assert cost in (0,2) and min(child)>=0
                assert sum(child)+remaining_waste-cost == energy-3
                rank = (sum(c!=0 for c in child[:5]),sum(c%3!=0 for c in child[5:]),cost)
                neighbors.append((rank,start,direction,child,cost))
        for _,start,direction,child,cost in sorted(neighbors):
            result = search(child,remaining_waste-cost)
            if result is not None:
                return ((start,direction),)+result
        return None

    for types in ((0,4),(0,5)):
        possible = candidates(types,0,3,0,0,BANKS)
        for _,symbolic,correction,weights,budget in possible:
            state = tuple(a*height+b for a,b in symbolic)
            assert sum(state)+budget == 3*height
            before = search.cache_info().misses
            path = search(state,budget)
            row = dict(types=types,height=height,correction=correction,budget=budget,
                       weights=weights,initial_code=state,status='found' if path is not None else 'exhausted',
                       path=path,new_states=search.cache_info().misses-before)
            if path is not None:
                out = state
                waste = 0
                for start,direction in path:
                    child = jump(out,start,direction)
                    waste += 3+sum(child)-sum(out)
                    out = child
                assert waste<=budget and all(c==0 for c in out[:5]) and all(c%3==0 for c in out[5:])
                row.update(output_code=out,waste=waste)
            records.append(row)
            (HERE/'concrete_pair_role_check.json').write_text(json.dumps(dict(records=records),indent=2)+'\n')
        print(json.dumps(dict(types=types,source_count=len(possible),
                              found=sum(r['status']=='found' for r in records if r['types']==types),
                              states=search.cache_info().misses)),flush=True)
    report = dict(complete=True,height=height,checked_sources=len(records),
                  found=sum(r['status']=='found' for r in records),
                  visited_states=search.cache_info().misses,records=records,
                  maximum_possible_depth=height,restrictions='nonwrapping window only; no typed, sign, depth, or node cap',
                  scope='local pair bank roles at h=12; not a cyclic-language rejection')
    report['checker_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/'concrete_pair_role_check.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='records'}),flush=True)


if __name__ == '__main__':
    main()
