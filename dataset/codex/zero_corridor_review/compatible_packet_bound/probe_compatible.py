"""Search code-divisible minimum lifts for a counterexample to waste six.

Native failures are counterexamples only when the queue exhausts; a node cap
is inconclusive. Existing original solver is compiled here with every optional
perfect/component/color prune disabled.
"""

from itertools import product
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys

sys.dont_write_bytecode = True
ORIGINAL = Path('/home/artgor/cayley/theory/diameter')
sys.path.insert(0,str(ORIGINAL/'exact_upper_codex'))
sys.path.insert(0,str(ORIGINAL/'band'))
from affine_code_three_probe import lift_from_code
from code_finish import finish_right,right_code
from nr_check import apply_move,check_path,ell


def rotation_key(code):
    return min(code[i:]+code[:i] for i in range(len(code)))


def verify(w,path,budget):
    initial = tuple(w)
    for start,direction in path:
        n = len(w)
        values = [w[(start+k)%n]+((start+k)//n)*n for k in range(4)]
        if direction==1:
            values = values[1:]+values[:1]
        else:
            values = values[-1:]+values[:-1]
        out = list(w)
        for k,value in enumerate(values):
            out[(start+k)%n] = value-((start+k)//n)*n
        w = tuple(out)
    assert w==tuple(range(len(w))) and len(path)<=budget
    assert (len(path)-ell(initial))%2==0
    assert 3*len(path)-ell(initial)<=6


def packet_word(w):
    word = finish_right(w)
    if word is not None:
        return word,'initial_packet'
    code,n = right_code(w),len(w)
    for start in range(n):
        if code[start]<=max(code[(start+k)%n] for k in (1,2,3)):
            continue
        new,drop = apply_move(w,start,1)
        assert drop==-3
        tail = finish_right(new)
        if tail is not None:
            return [(start,1)]+tail,'one_perfect_release'
    return None,None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--n-min',type=int,default=6)
    parser.add_argument('--n-max',type=int,default=10)
    parser.add_argument('--levels',type=int,default=1)
    parser.add_argument('--cap',type=int,default=200000)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    binary = here/'solver_no_prune'
    output = here/f'probe_n{args.n_min}_n{args.n_max}_levels{args.levels}.json'
    rows = []
    counts = dict(codes=0,rotation_classes=0,minimum_sources=0,packets=0,
                  one_jump=0,found=0,capped=0,exhausted=0,native_nodes=0)
    for n in range(args.n_min,args.n_max+1):
        seen = set()
        for values in product(range(args.levels+1),repeat=n):
            if 0 not in values or not any(values):
                continue
            counts['codes'] += 1
            code = tuple(3*x for x in values)
            key = rotation_key(code)
            if key in seen:
                continue
            seen.add(key)
            counts['rotation_classes'] += 1
            w = lift_from_code(key)
            assert tuple(right_code(w))==key
            displacement = [w[i]-i for i in range(n)]
            span = max(displacement)-min(displacement)
            if span>n:
                continue
            assert sum(w)==n*(n-1)//2 and sorted(x%n for x in w)==list(range(n))
            length = sum(key)
            assert length<=n*n//4
            counts['minimum_sources'] += 1
            budget = length//3+2
            path,method = packet_word(w)
            if path is not None:
                verify(w,path,budget)
                counts['packets' if method=='initial_packet' else 'one_jump'] += 1
                row = dict(n=n,code=key,lift=w,span=span,length=length,budget=budget,
                           status='found',method=method,path=path,nodes=0)
            else:
                native = subprocess.run([str(binary),str(n),str(budget),str(args.cap),*map(str,w)],
                                        check=True,capture_output=True,text=True)
                answer = json.loads(native.stdout)
                assert answer['component_prunes']==answer['color_prunes']==0
                counts[answer['status']] += 1
                counts['native_nodes'] += answer['nodes']
                if answer['status']=='found':
                    verify(w,answer['path'],budget)
                row = dict(n=n,code=key,lift=w,span=span,length=length,budget=budget,
                           method='exact_unpruned_native',**answer)
                rows.append(row)
                if answer['status']!='found':
                    print(json.dumps({k:row[k] for k in ('n','code','length','span','status','nodes')}),flush=True)
            if row['status']=='exhausted':
                report = dict(completed=False,counterexample=True,parameters=vars(args),
                              counts=counts,rows=rows,scope='minimum compatible fixed-lift bound')
                output.write_text(json.dumps(report,indent=2)+'\n')
                print(json.dumps(report),flush=True)
                return
        report = dict(completed=n==args.n_max,counterexample=False,parameters=vars(args),
                      counts=counts,rows=rows,scope='finite source domain; caps inconclusive')
        output.write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(dict(completed_n=n,**counts)),flush=True)
    print(json.dumps(dict(completed=True,counterexample=False,counts=counts)),flush=True)


if __name__=='__main__':
    main()
