"""Certify the joint choices of starting phase on an ordinary line of arbitrary length."""
from functools import cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shlex
import subprocess

from verify_tight_ring_disordered_peaks import extra_charts, signed_allowance
from verify_tight_ring_height_one_three_positive import prior
from verify_tight_ring_two_surplus_lines import make_dictionary

HERE=Path(__file__).resolve().parent
# Difference, residue representative, negative width, two interior sites, neutral flanks, worst charge.
CASES=((5,7,3,1,3,4,6),(5,7,3,2,4,4,6),(5,8,1,1,2,9,7),
       (6,8,1,1,2,9,8),(6,10,1,1,2,7,8))
LAYERS=(15,219,3110,30299,176272,636827,1703982,3755881,7248683)


def possibilities(terminal_key):
    prices=extra_charts('middle-phases')
    rows=[]
    for case in CASES:
        d,m,k,a,b,h,_=case
        weight=d+3-k
        limit=signed_allowance(m,d,False,False)
        options={}
        for left,right in product(range(h+1),repeat=2):
            key=terminal_key(k,a,b,(1,)*left,(1,)*right)
            q,order=key
            if q%3!=m%3 or key not in prices:
                continue
            charge=3*prices[key]-q*(len(order)-q)+2*((q*weight)%3)
            first,last=(h-right)%6,(h-left)%6
            assert (first+last+m-3-2*h)%3==0
            options[first,last]=min(charge,options.get((first,last),10**6))
        assert options
        for (first,last),charge in sorted(options.items()):
            rows.append((*case[:6],limit,weight,(m-3-2*h)%6,first,last,charge))
    return rows


def machine():
    dictionary=make_dictionary(prior.attach,prior.triple_charge)
    words={phrase:value for phrase,value in dictionary.items()
           if all(min(t)>=1 for t in phrase) and sum(sum(t)-3 for t in phrase)<=8}
    assert len(words)==278
    prefixes={()}|{p[:i] for p in words for i in range(1,len(p))}

    @cache
    def triple(prefix,history,letter):
        end=prefix+(letter,)
        delta=min(words[end[i:]]-(history[len(end)-i-2] if len(end)-i>1 else 0)
                  for i in range(len(end)) if end[i:] in words)
        while end not in prefixes:
            end=end[1:]
        return end,((delta,)+tuple(delta+d for d in history))[:len(end)],delta

    states=[((),(),())]
    indices={states[0]:0}
    table=[]
    for prefix,history,tail in states:
        row=[]
        for width in range(1,10):
            pending=tail+(width,)
            if len(pending)<3:
                state,cost=(prefix,history,pending),0
            elif sum(pending)-3<=8:
                new_prefix,new_history,cost=triple(prefix,history,pending)
                state=(new_prefix,new_history,())
            else:
                row.append((-1,0))
                continue
            if state not in indices:
                indices[state]=len(states)
                states.append(state)
            row.append((indices[state],cost))
        table.append(row)
    assert len(table)==10647
    # Compare incremental prices against direct interval partitioning.
    def check(sequence):
        letters=tuple(tuple(sequence[i:i+3]) for i in range(0,len(sequence),3))
        best=[0]
        for j in range(1,len(letters)+1):
            best.append(min(best[i]+words[letters[i:j]] for i in range(j) if letters[i:j] in words))
        state=cost=0
        for width in sequence:
            state,add=table[state][width-1]
            assert state>=0
            cost+=add
        assert cost==best[-1]
    for phrase in words:
        sequence=tuple(x for letter in phrase for x in letter)
        check(sequence)
        check((1,)*6+sequence+(1,)*3)
    for sequence in product(range(1,4),repeat=6):
        if sum(sequence)-6<=8:
            check(sequence)
    return table


@cache
def certified():
    from verify_tight_ring_middle_three import terminal_key
    table=machine()
    options=possibilities(terminal_key)
    with TemporaryDirectory() as directory:
        work=Path(directory)
        transitions=work/'transitions'
        targets=work/'targets'
        transitions.write_text(''.join(' '.join(str(x) for pair in row for x in pair)+'\n' for row in table))
        targets.write_text(''.join(' '.join(map(str,row))+'\n' for row in options))
        binary=work/'verify'
        compiler=shlex.split(os.environ.get('CXX','c++'))
        subprocess.run([*compiler,'-O3','-std=c++17',str(HERE/'verify_tight_ring_middle_phases.cpp'),
                        '-o',str(binary)],check=True)
        output=subprocess.run([str(binary),str(transitions),str(targets)],check=True,
                              capture_output=True,text=True).stdout
    layers=[]
    achieved={}
    for line in output.splitlines():
        fields=line.split()
        if fields[0]=='layer':
            w,count=map(int,fields[1:])
            assert w==len(layers)
            layers.append(count)
        else:
            assert fields[0]=='case'
            *case,value=map(int,fields[1:])
            assert tuple(case) not in achieved
            achieved[tuple(case)]=value
    assert tuple(layers)==LAYERS and achieved=={row[:-1]:row[-1] for row in CASES}
    for d,m,k,a,b,h,worst in CASES:
        assert worst<=signed_allowance(m,d,False,False)
    print('Joint phase states by ordinary excess',layers,'worst charges',list(achieved.values()),flush=True)
    return {row[:5]:row[5] for row in CASES}


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    certified()
