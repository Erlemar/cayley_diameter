"""Literal finite-workspace probes for a new general gathering argument."""

from pathlib import Path
import json
import sys

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from verify_zero_corridor import literal_code
from local_gather import gather


def step(w,start,direction):
    n = len(w)
    cells = [start+k for k in range(4)]
    values = [w[i%n]+(i//n)*n for i in cells]
    if direction==1:
        change = sum(-1 if values[0]>x else 1 for x in values[1:])
        values = values[1:]+values[:1]
    else:
        change = sum(-1 if values[-1]<x else 1 for x in values[:-1])
        values = values[-1:]+values[:-1]
    out = list(w)
    for i,value in zip(cells,values):
        out[i%n] = value-(i//n)*n
    return tuple(out),change


def verify(row):
    w = tuple(row['source'])
    n = len(w)
    initial = literal_code(w)
    assert initial==row['source_code']
    changes = []
    state = w
    for i,d in row['prefix']:
        state,change = step(state,i,d)
        changes.append(change)
    after = literal_code(state)
    assert changes==row['prefix_changes']
    assert all(c%3==0 for c in after)
    assert 3*len(changes)+sum(changes)==row['waste']<=6
    assert any([after[(row['start']+i+k)%n] for k in range(3)]==[0,0,0]
               for i in range(row['width']-2))
    for i,d in row['path'][len(row['prefix']):]:
        assert d==1
        state,change = step(state,i,d)
        assert change==-3
    assert state==tuple(range(n))
    assert len(row['path'])==(sum(initial)+row['waste'])//3


def main():
    here = Path(__file__).resolve().parent
    rows = []
    for M,repeats in [(3,6),(6,6),(9,9)]:
        n = 2*repeats
        w = tuple(i-M if i%2==0 else i+M for i in range(n))
        assert literal_code(w)==[0,M]*repeats
        assert 2*M<=n
        for width in (6,7,8,9):
            for start in (0,1):
                row = gather(w,start,width)
                if row['status']=='found':
                    verify(row)
                rows.append(dict(row,level=M))
                (here/'local_gather_probe.json').write_text(json.dumps(rows,indent=2)+'\n')
                print(json.dumps({k:row[k] for k in ('status','n','start','width','processed','seen')}
                                 | dict(level=M,waste=row.get('waste'),prefix=row.get('prefix'))),flush=True)
    print(json.dumps(dict(completed=True,found=sum(r['status']=='found' for r in rows),
                          exhausted=sum(r['status']=='exhausted' for r in rows),
                          capped=sum(r['status']=='capped' for r in rows))),flush=True)


if __name__=='__main__':
    main()
