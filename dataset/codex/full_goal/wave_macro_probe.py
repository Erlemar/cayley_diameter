"""Search simple all-period wave identities for alternating affine shifts.

A positive word is literal fixed-lift evidence, not an all-size proof.
Templates must be algebraically verified before they can be used in the
full upper proof. Negative template searches do not refute other words.
"""

import itertools,json,sys
from pathlib import Path

sys.dont_write_bytecode=True
sys.path.insert(0,'/home/artgor/cayley/theory/diameter/band')
from nr_check import apply_move,check_path


def act(w,word):
    for start,direction in word:
        w,_=apply_move(w,start,direction)
    return w


def shift(n,c):
    return tuple(i-c if i%2==0 else i+c for i in range(n))


def two_move_inputs(n):
    identity=tuple(range(n))
    out={}
    alphabet=list(itertools.product(range(n),(1,-1)))
    for word in itertools.product(alphabet,repeat=2):
        inverse=[(i,-d) for i,d in reversed(word)]
        out.setdefault(act(identity,inverse),word)
    return out


def relative(word,n):
    return tuple((i if i<n//2 else i-n,d) for i,d in word)


def tiled(n,template):
    a,b,s,t,order=template
    blocks=range(n//6) if order==1 else reversed(range(n//6))
    return [move for j in blocks for move in [((6*j+a)%n,s),((6*j+b)%n,t)]]


def wave(n,template):
    parity,sign,order=template
    indices=list(range(parity,n,2))
    if order==-1:indices.reverse()
    return [(i,sign) for i in indices]


def main():
    records=[]
    for kind,c,periods in [('two_step',2,(6,12,18)),('six_step',6,(12,18,24))]:
        fixes={n:two_move_inputs(n) for n in periods}
        if kind=='two_step':
            candidates=itertools.product(range(6),range(6),(1,-1),(1,-1),(1,-1))
        else:
            waves=list(itertools.product((0,1),(1,-1),(1,-1)))
            candidates=itertools.product(waves,repeat=2)
        positives=[]
        for template in candidates:
            examples=[]
            common=None
            for n in periods:
                prefix=tiled(n,template) if kind=='two_step' else wave(n,template[0])+wave(n,template[1])
                state=act(shift(n,c),prefix)
                correction=fixes[n].get(state)
                if correction is None:break
                r=relative(correction,n)
                if common is not None and r!=common:break
                common=r
                word=prefix+list(correction)
                assert check_path(shift(n,c),word)
                examples.append(dict(n=n,c=c,path=word,moves=len(word)))
            else:
                positives.append(dict(template=template,correction=common,examples=examples))
        records.append(dict(kind=kind,periods=periods,positive_templates=positives,
                            scope='these template families only; no general negative or all-size conclusion'))
        print(json.dumps({'kind':kind,'positives':len(positives),'first':positives[:2]}),flush=True)
    Path(__file__).with_name('wave_macro_probe.json').write_text(json.dumps(records,indent=2)+'\n')


if __name__=='__main__':main()
