"""Replay the signed central-five count and the six independent odd pilot cells."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from verify_twentyone_central_five import CONTROLS, JOBS, validate
from verify_twentyone_five9_and_triple7 import radius
from verify_tight_ring_small_deficits import physical

HERE=Path(__file__).resolve().parent
FILE='twentyone_central_five_sixteen_windows.tsv'
PILOTS='twentyone_central_five_pilots.json'


def verify(native=None):
    files={FILE:'4922ac6a82f7b2d8bbf27e97a9e50249b2767d17eeebc6dd24dc051f45a22c18',
           PILOTS:'4c5c29d9ea181e0af40dc8c9f986bc77b9080eb1eab58cef953bdcc11505883d'}
    for name,digest in files.items():assert sha256((HERE/name).read_bytes()).hexdigest()==digest
    with (HERE/FILE).open() as f:
        matrix={(int(r['u']),int(r['v'])):tuple(int(r[k]) for k in ('twelve','sixteen','trimmed'))
                for r in csv.DictReader(f,delimiter='\t')}
    assert len(matrix)==226
    for (u,v),row in matrix.items():assert matrix[v,u]==row and row[0]>=row[1]>=row[2]>0
    for k,expected in enumerate((4237203543310,4032692982487,3960185554652)):
        assert sum(v[k] for pair,v in matrix.items() if 15 not in pair)==expected
    assert sum(v[1] for v in matrix.values())==4762096146973
    assert sum(v[2] for v in matrix.values())==4674416216453
    if native:
        rows=native.read_text().splitlines()
        counted={(int(x[1]),int(x[2])):int(x[3]) for line in rows for x in [line.split()] if x[:1]==['Cell']}
        assert counted=={k:r[2] for k,r in matrix.items()}
        assert 'Corner 9 endpoint exterior index six odd 12280247338' in rows
        assert 'Shift 10 windows 16 trim 1 odd 4674416216453 even-minus-odd 0 nonextending 3960185554652' in rows
    saved=json.loads((HERE/PILOTS).read_text());jobs={j.name():j for j in JOBS+CONTROLS}
    wanted={'0-0','0-8','7-7','7-8','8-8','9-9-20_0'}
    completed=set();used=set();stats=[0]*5;removed=units=0;opt=0
    for r in saved['receipts']:
        j=jobs[r['job']];validate(j,r)
        assert j.name() not in completed and not r['open_boards'];completed.add(j.name())
        if j in CONTROLS:
            assert r['counts'][2:]==[0,0,0];continue
        assert j.name() in wanted
        cell=12280247338 if j.extra else matrix[j.u,j.v][2]
        removed+=j.weight()*cell;units+=j.weight()
        stats=[a+b for a,b in zip(stats,r['counts'])]
        for k,p in enumerate(r['terminals']):
            key=f'{j.name()}.{k}';word=saved['sorting_words'][key];used.add(key)
            physical(p,word);d=radius(p);lower=(d+2)//3;lower+=(lower-d)%2
            assert lower<=len(word)<=35;opt+=len(word)==lower
    assert completed==wanted|{j.name() for j in CONTROLS} and used==saved['sorting_words'].keys()
    assert stats==[264481459200,9583,46505669,11,0] and units*factorial(14)//2==348713164800
    assert removed==105217756527
    rest=3960185554652-removed
    assert rest==3854967798125 and 42*(rest+184161317638)==169643422862046
    print('Six pilot searches and two controls passed. All eleven physical words sort within 35,',
          opt,'attain their adjacent parity lower bound. Five-or-six global candidate ceiling 169,643,422,862,046.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__);p.add_argument('--native',type=Path)
    verify(p.parse_args().native)
