"""Exact finite local packet gathering for a compatible affine source.

This searches a stated workspace only. It is not a universal source reduction.
An exhausted search is a local-workspace obstruction; a cap is inconclusive.
"""

from collections import deque
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(ROOT/'exact_upper_codex'))
sys.path.insert(0,str(ROOT/'band'))
from code_finish import right_code,finish_right
from nr_check import W,apply_move,ell,check_path


def local_codes(order,external):
    code,inv = [],0
    for i,label in enumerate(order):
        smaller = sum(label>x for x in order[i+1:])
        inv += smaller
        code.append(external[label]+smaller)
    return code,inv


def gather(w,start,width,budget=6,cap=500000):
    w = tuple(w)
    n = len(w)
    if not 4<=width<=n or budget<0 or cap<1:
        raise ValueError('Use a valid finite workspace, nonnegative waste and positive cap')
    if sum(w)!=n*(n-1)//2 or sorted(x%n for x in w)!=list(range(n)):
        raise ValueError('Use a degree-zero affine permutation')
    full_code = right_code(w)
    if any(c%3 for c in full_code):
        raise ValueError('The source must have outgoing codes divisible by three')
    targets = [W(w,start+i) for i in range(width)]
    rank = {x:i for i,x in enumerate(sorted(targets))}
    initial = tuple(rank[x] for x in targets)
    external = [None]*width
    initial_inv = 0
    for i,label in enumerate(initial):
        internal = sum(label>x for x in initial[i+1:])
        initial_inv += internal
        external[label] = full_code[(start+i)%n]-internal
        assert external[label]>=0
    maximum_moves = (initial_inv+budget)//3
    queue = deque([(initial,0)])
    parents = {initial:None}
    processed = 0
    while queue:
        order,depth = queue.popleft()
        code,inv = local_codes(order,external)
        waste = 3*depth+inv-initial_inv
        assert waste>=0
        if waste>budget:
            continue
        processed += 1
        if all(c%3==0 for c in code) and any(code[i:i+3]==[0,0,0] for i in range(width-2)):
            prefix = []
            at = order
            while parents[at] is not None:
                before,move = parents[at]
                prefix.append(((start+move[0])%n,move[1]))
                at = before
            prefix.reverse()
            state = w
            changes = []
            for i,d in prefix:
                state,change = apply_move(state,i,d)
                changes.append(change)
            after = right_code(state)
            assert [after[(start+i)%n] for i in range(width)]==code
            active = {(start+i)%n for i in range(width)}
            assert all(after[i]==full_code[i] for i in range(n) if i not in active)
            assert all(c%3==0 for c in after)
            assert 3*len(prefix)+ell(state)-ell(w)==waste
            tail = finish_right(state)
            assert tail is not None
            path = prefix+tail
            assert check_path(w,path) and len(path)==(ell(w)+waste)//3
            return dict(status='found',n=n,start=start,width=width,source=w,
                        source_code=full_code,external=external,initial_order=initial,
                        final_order=order,local_output_code=code,prefix=prefix,
                        prefix_changes=changes,waste=waste,path=path,moves=len(path),
                        processed=processed,seen=len(parents),
                        physical_equality_not_claimed=True)
        if depth>=maximum_moves:
            continue
        for i in range(width-3):
            for d in (1,-1):
                part = order[i:i+4]
                part = part[1:]+part[:1] if d==1 else part[-1:]+part[:-1]
                child = order[:i]+part+order[i+4:]
                if child in parents:
                    continue
                if len(parents)>=cap:
                    return dict(status='capped',n=n,start=start,width=width,
                                processed=processed,seen=len(parents),budget=budget)
                parents[child] = (order,(i,d))
                queue.append((child,depth+1))
    return dict(status='exhausted',n=n,start=start,width=width,
                processed=processed,seen=len(parents),budget=budget,
                maximum_moves=maximum_moves,external=external,initial_order=initial,
                scope='no packet normalization of this waste inside the stated workspace')
