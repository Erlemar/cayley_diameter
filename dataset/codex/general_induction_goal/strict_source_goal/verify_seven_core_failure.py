"""Exact nonwrapping radius-two meet-in-the-middle for the rejected seven-core."""
from pathlib import Path
import hashlib
import json

HERE=Path(__file__).resolve().parent


def move(state,start,direction):
    window=state[start:start+4]
    values=window[1:]+window[:1] if direction==1 else window[-1:]+window[:-1]
    return state[:start]+values+state[start+4:]


def ball(start,radius=2):
    seen={start};level={start};layers=[1]
    for _ in range(radius):
        following={move(state,i,d) for state in level for i in range(len(start)-3) for d in (-1,1)}-seen
        seen.update(following);level=following;layers.append(len(level))
    return seen,layers


def digest(states):
    return hashlib.sha256(('\n'.join(','.join(map(str,state)) for state in sorted(states))+'\n').encode()).hexdigest()


def main():
    code=(2,1,0,0,0,2,3,0,0,0)
    available=list(range(10));source=tuple(available.pop(value) for value in code)
    left,lc=ball(source);right,rc=ball(tuple(range(10)))
    assert len(left)==len(right)==166 and not left&right
    report=dict(complete=True,status='exhausted',source=source,code=code,E=8,cap=4,
                graph='nonwrapping consecutive four-cell rotations, both directions',
                left_ball_size=len(left),right_ball_size=len(right),left_layers=lc,right_layers=rc,
                intersection_size=0,left_sha256=digest(left),right_sha256=digest(right),
                scope='rejects the proposed four-move local seven-core closure only; no diameter refutation')
    (HERE/'seven_core_h4_nonwrapping_cap4.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
