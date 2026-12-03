"""Complete tiny affine ball certifying the rectangle-area counterexample."""
from pathlib import Path
import hashlib
import json

HERE=Path(__file__).resolve().parent


def move(w,start,direction):
    n=len(w)
    labels=[w[(start+k)%n]+((start+k)//n)*n for k in range(4)]
    values=labels[1:]+labels[:1] if direction==1 else labels[-1:]+labels[:-1]
    out=list(w)
    for k,value in enumerate(values):
        out[(start+k)%n]=value-((start+k)//n)*n
    return tuple(out)


def length(w):
    n=len(w)
    return sum(abs((w[j]-w[i])//n) for i in range(n) for j in range(i+1,n))


def replay(w,path):
    for start,direction in path:w=move(w,start,direction)
    return w


def main():
    n=9
    w=(-7,1,3,4,5,6,7,8,9)
    identity=tuple(range(n))
    level={identity}
    seen=set(level)
    layers=[1]
    for _ in range(3):
        following={move(state,start,direction) for state in level
                   for start in range(n) for direction in (-1,1)}-seen
        seen.update(following)
        level=following
        layers.append(len(level))
    assert w not in seen
    fixed_path=((6,-1),(3,1),(2,1),(3,1),(2,1))
    assert replay(w,fixed_path)==identity
    physical_path=((7,-1),(4,-1),(1,-1))
    word_source=identity
    for start,direction in reversed(physical_path):
        word_source=move(word_source,start,-direction)
    assert replay(word_source,physical_path)==identity
    assert tuple(value%n for value in word_source)==tuple(value%n for value in w)
    assert word_source==(2,-8,3,4,5,6,7,8,9)
    E=length(w)
    assert E==7 and length(word_source)==9
    delta=[w[i]-i for i in range(n)]
    assert max(delta)-min(delta)==8<n
    M=1;q=1
    rectangle=M*(n-M)
    assert E+q==rectangle
    proposed=(E+q+4)//3
    proposed-=(proposed-E)%2
    assert proposed==3
    D=(n*n//4+4)//3
    actual=D-(D-E)%2
    report=dict(complete=True,n=n,source=w,projection=[value%n for value in w],
                E=E,maximum=M,q=q,rectangle=rectangle,width=8,
                proposed_waste_cap=q+4,proposed_move_cap=proposed,
                affine_ball_radius=3,affine_ball_size=len(seen),layers=layers,
                ball_sha256=hashlib.sha256(('\n'.join(','.join(map(str,state)) for state in sorted(seen))+'\n').encode()).hexdigest(),
                fixed_distance=5,fixed_word=fixed_path,fixed_waste=3*len(fixed_path)-E,
                physical_distance=3,physical_word=physical_path,physical_word_lift=word_source,
                physical_word_lift_length=length(word_source),D=D,actual_parity_cap=actual,
                scope='refutes the proposed rectangle-area fixed-source bound; actual diameter bound holds')
    (HERE/'rectangle_counterexample_verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
