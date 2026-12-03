"""Check both physical population-ratio cases with uniform source residues at 50 and 56 sites."""
from argparse import ArgumentParser
from collections import Counter
from gzip import decompress
from hashlib import sha256
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from verify_tight_ring_62_sources import (allowance,check_cuts,legal_rings,read_machines,shifted,undo,word_automaton,write_input)
from verify_tight_ring_binary_bound import machines
from verify_tight_ring_offset_tiles import add_bounds,population_filter
from verify_tight_ring_ordered_tiles import cost,get_profiles,load_charts,population_tables,read_chart_file
from verify_tight_ring_small_deficits import board,cut_order,physical
from wrapped4_binary_excess import binary_word,inversions
from wrapped4_bridge import rotate_linear
from wrapped4_shuffles import labeled

HERE=Path(__file__).resolve().parent
CASES={50:(21,29,2,(24,26,28)),56:(24,32,3,(30,26,28))}
SURVIVORS={50:(12_407,144_334,693_176),56:(42_633,647_570,3_954_159,13_164_138)}
RINGS={(50,21):(3_602_742,6526),(50,29):(283_528_245,6552),
       (56,24):(221_948_804,8218),(56,32):(20_605_632_450,8194)}


def factors():
    data=(HERE/'tight_ring_uniform_source_factors.txt.gz').read_bytes()
    assert sha256(data).hexdigest()=='07e44925b141e315a92166abcb89a0be993946ca0f646f9d6598545b94629ff2'
    sets={n:{} for n in CASES}
    layouts={}
    moves=0
    for row in decompress(data).decode().splitlines():
        h,letters=row.split('|');w,s1,s2,loc=h.split();j=int(loc)
        a,b=w.count('1'),w.count('0')
        assert a+b==len(w) and not(a%3 or b%3) and len(w)<=21 and (s1,s2)!=('-1','-1')
        host=max(12,len(w));I=inversions(w)
        assert 0<=j<=host-len(w) and j not in layouts.setdefault(w,set())
        layouts[w].add(j)
        p=list(range(host));p[j:j+len(w)]=[j+y for y in labeled(w)]
        word=list(map(int,letters.split()))
        for g in word:
            assert 1<=abs(g)<=host-3
            rotate_linear(p,g)
        assert p==list(range(host))
        moves+=len(word)
        for (n,(m,K,t,U)),raw in zip(CASES.items(),(s1,s2)):
            r=int(raw)
            if r<0:
                assert r==-1
                continue
            assert 0<=r<3 and sets[n].setdefault(w,r)==r
            assert m//3-(b+3)//3>t
            assert 3*len(word)-I+allowance(K-1-a,m-1-b,(r-I)%3)<=U[r]-6
    assert all(v==set(range(max(0,12-len(w))+1)) for w,v in layouts.items())
    assert tuple(map(len,sets.values()))==(6755,6542) and all('111111' in a for a in sets.values())
    assert (len(layouts),sum(map(len,layouts.values())),moves)==(7144,7186,107018)
    return sets


def shortened(n,z,ac):
    m,K,_,_=CASES[n]
    counts=Counter()
    def valid(gaps):
        w=''.join('0'+'1'*g for g in gaps)
        cyclic=w+w[:21]
        if '000' in cyclic and '111' in cyclic:return False
        state=0
        for c in cyclic:
            state=ac[state][int(c)]
            if state<0:return False
        return True
    for copies in range(2,gcd(m,K)+1):
        if m%copies or K%copies or z%copies:continue
        p=m//copies
        def extend(seq,ones,zeros):
            left=p-len(seq)
            if not left:
                if ones or zeros:return
                if any(seq[i:]+seq[:i]<=seq for i in range(1,p)):return
                if valid(seq*copies):counts[copies]+=1
                return
            for k in range(6):
                rem=ones-k;zz=zeros-(k==0)
                if 0<=zz<left and left-1-zz<=rem<=5*(left-1-zz):
                    extend(seq+(k,),rem,zz)
        extend((),K//copies,z//copies)
    return counts


def layers():
    profiles=get_profiles()
    allrows={n:population_filter(profiles,n) for n in CASES}
    for n,(m,K,t,U) in CASES.items():
        maximum=(n*n//4+4)//3;L=m*K-(K+t);S=maximum-(maximum-L)%2
        old=profiles[m,K]
        assert old==profiles[K,m]
        assert all(U[r]-6+old[(L-r)%3]+L==3*S for r in range(3))
        assert {(min(a,b),max(a,b),h-max(a,b)) for a,b,h,_ in allrows[n]}==(
            {(21,29,0),(21,29,2)} if n==50 else {(24,32,0),(24,32,1),(24,32,3)})
        assert K%3==2 and m%3==0
    charts=load_charts()
    for key,chart in read_chart_file(HERE/'tight_ring_offset_tiles.txt.gz').items():
        assert key not in charts or cost(chart)<cost(charts[key])
        charts[key]=chart
    _,paired=population_tables(charts)
    # With t=1 a phase exists making all eight three-row boundaries free.
    # Four paired triples with total z=9 then suffice.
    assert 24*32//3+add_bounds([paired]*4,1,9)==259


def full_boards():
    def word(bits):
        inner=bits.lstrip('0')
        return binary_word(inner.rstrip('1'),len(bits)-len(inner))
    for n,(m,K,t,_) in CASES.items():
        L=m*K-K-t
        cap=(n*n//4+4)//3
        cap-=(cap-L)%2
        for a,b in ((m,K),(K,m)):
            assert gcd(gcd(a,b),K+t)==1
            number,examples=legal_rings(a,b,K+t)
            sizes=[]
            for digits in examples:
                right,q,p,relative=board(digits)
                assert len(right)==a and q==b
                for i in range(a):
                    if int(digits[i])%3!=1+int(digits[(i+1)%a])//3:continue
                    cut=(right[i]+1)%n
                    rel=cut_order(relative,cut)
                    start={(x-cut)%n for x in right};end={rel[x] for x in start}
                    front=''.join('1' if i in start else '0' for i in range(n))
                    rear=''.join('0' if i in end else '1' for i in range(n))
                    assert inversions(front)+inversions(rear)==L
                    path=list(shifted(word(front),cut,n))+list(shifted(undo(word(rear)),cut+b,n))
                    if len(path)<=cap:
                        physical(p,path);sizes.append(len(path));break
                else:raise AssertionError('Sample exceeds its permitted length')
            assert len(sizes)==32 and (number,sum(sizes))==RINGS[n,a]
            print('Right movers',a,'size',n,'six-letter necklaces',number,'full words',len(sizes),'turns',sum(sizes))


def run(native=None,automata=None,emit=None):
    F=factors()
    layers()
    full_boards()
    with TemporaryDirectory() as tmp:
        directory=Path(tmp)
        if automata is None:
            machines(directory)
            automata=directory
        tables=read_machines(automata)
        for n,(m,K,t,U) in CASES.items():
            forward=(emit or directory)/f'uniform-{n}.in'
            reverse=(emit or directory)/f'uniform-{n}-reversed.in'
            write_input(forward,F[n],tables)
            write_input(reverse,F[n],tables,reverse=True)
            if native:check_cuts(native,forward,tables,m,K,t,U)
            ac=word_automaton(F[n])
            for z,whole in enumerate(SURVIVORS[n]):
                short=shortened(n,z,ac)
                h=z or (K-m)
                marked=h*(whole-sum(short.values()))+sum(count*(h//s) for s,count in short.items())
                assert all(h%s==0 for s in short)
                if native:
                    row=subprocess.check_output([native,forward,'--population',str(n),str(z)],text=True).split()
                    assert row[:4]==['Final',str(z),'0','1'] and tuple(map(int,row[-2:]))==(whole,0)
                    count=subprocess.check_output([native,reverse,'--population',str(n),'--rooted',str(z)],text=True).split()
                    assert count==['Rooted',str(z),'0','1',str(marked)]
                print('Size',n,'zero gaps',z,'cyclic sources',whole,'short periods by repetition',dict(short),'marked',marked)
    print('Physically replayed 7,186 local words in 107,018 turns. Both ratio classes meet their targets.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--kernel',type=Path)
    p.add_argument('--automata',type=Path)
    p.add_argument('--emit-inputs',type=Path,help='Existing directory for native census inputs.')
    args=p.parse_args()
    run(args.kernel.resolve() if args.kernel else None,args.automata,args.emit_inputs)
