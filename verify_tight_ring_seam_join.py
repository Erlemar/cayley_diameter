"""Check the legal seam/function joins omitted from the archived block-mode comparison."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import lzma
from pathlib import Path
import tarfile

from verify_tight_ring_small_deficits import board, physical

HERE=Path(__file__).resolve().parent


def exclusions(tail,context):
    h=lambda c:int(c)//3+1
    g=lambda c:int(c)%3
    prev,last=tail
    if not context or not g(last)<=h(context[0])<=g(last)+h(last):
        return False,False
    a=g(prev)==g(last)==0 and h(prev)==h(last)==h(context[0])
    b=len(context)>=2 and g(last)==g(context[0])==0 and h(last)==h(context[0])==h(context[1])
    return a,b


def seam_keys(word):
    # Width four has no wide seam. Two guard letters follow the first row
    # at which the cumulative gap reaches max(5, offset+3).
    gap=int(word[0])%3
    height=1+int(word[1])//3
    first=int(word[1])%3
    requested=2-gap
    for offset in range(4):
        if first<requested or offset<requested or 4-height<=requested:
            continue
        total=first
        for k,digit in enumerate(word[2:],1):
            total+=int(digit)%3
            if total>=max(5,offset+3):
                width=k+2
                if width<=8:
                    yield width,(str(gap),str(height),str(first),word[2:2+width],str(offset),'0')
                break


def full_tables(rows, failures=None):
    raw=gzip.decompress((HERE/'tight_ring_join_contexts.txt.gz').read_bytes())
    assert sha256(raw).hexdigest()=='10261f1ecc889ebaa415e29482a0359a109a5eb77158d3212c2d6e4002e4b135'
    contexts=set(raw.decode().splitlines())
    assert len(contexts)==67_542 and all(set(c)<=set('012345') for c in contexts)
    starts=Counter(c[:2] for c in contexts)
    @cache
    def missed(tail):
        return sum(n for s,n in starts.items() if any(exclusions(tail,s)))
    @cache
    def compatible(tail):
        omitted={c for c in contexts if any(exclusions(tail,c))}
        return omitted,{c[:i] for c in omitted for i in range(min(len(c),8)+1)}
    ledger={}
    for key,value in rows.items():
        fields=key.split()
        short=tuple(fields[:5]+fields[7:])
        assert short not in ledger
        ledger[short]=value
    tab=(HERE/'CLAUDE_seamtab.txt.xz').read_bytes()
    assert sha256(tab).hexdigest()=='f7e321871cfdde3e8e8cda2c64bc84082c09b087bea599e7d68f133fb007ec37'
    uses=Counter()
    lookup={}
    hits=Counter()
    windows=lzma.decompress(tab).decode().splitlines()
    assert len(windows)==162_565
    for line in windows:
        word,*record=line.split()
        emitted=[(k,key) for k,key in seam_keys(word) if key in ledger]
        assert len(record)==2*len(emitted)
        for (k,key),length,num in zip(emitted,record[::2],record[1::2]):
            number=int(num)
            assert int(length)==k and lookup.setdefault(number,key)==key
            uses[number]+=1
            tested,passed,failed,undecided,_=ledger[key]
            if len(emitted)==1 and failed==undecided==0:
                hits['sole universal']+=1
                tail=key[3][-2:]
                omitted,prefixes=compatible(tail)
                suffix=word[2+k:]
                if suffix in prefixes or any(suffix[:i] in omitted for i in range(1,len(suffix)+1)):
                    hits[number]+=1
        if word=='0231113001':
            assert record==['6','313'] and emitted==[(6,('0','1','2','311130','2','0'))]
    assert set(lookup)==set(range(len(ledger))) and set(lookup.values())==ledger.keys()
    universal={i for i,key in lookup.items() if ledger[key][2:4]==(0,0)}
    zero={i for i in universal if not ledger[lookup[i]][0]}
    assert len(universal)==2903 and len(zero)==53 and 313 in universal-zero
    assert hits['sole universal']==134 and set(hits)=={'sole universal',313,1548}
    assert hits[313]+hits[1548]==30
    pos_pairs=sum(missed(lookup[i][3][-2:]) for i in universal-zero)
    zero_pairs=sum(missed(lookup[i][3][-2:]) for i in zero)
    assert pos_pairs==7_123_674
    assert all(lookup[i][3].endswith('00') and missed('00')==24_623 for i in zero)
    assert zero_pairs==1_305_019 and sum(uses[i] for i in zero)==133
    if failures:
        assert sha256(failures.read_bytes()).hexdigest()=='4a335161d3ca242112f3a794188f9d1cca268d254231af7b349bc587fb875383'
        observed=set()
        seen=set()
        with lzma.open(failures,'rt',encoding='ascii') as f:
            for line in f:
                number,*bad=line.split()
                number=int(number)
                assert number not in seen and (bad==['='])==(number in universal)
                seen.add(number)
                if number not in universal:
                    observed.update(bad)
        assert seen==set(lookup) and observed==contexts
    print(f'{pos_pairs:,} skipped pairs across positive seams, {zero_pairs:,} more across all'
          f' {len(zero)} zero-tested seams ({sum(uses[i] for i in zero):,} table uses).')
    print('30 ten-letter windows have only one recorded seam and admit a known omitted context,'
          ' at universal IDs 313 and 1548.')


def verify(failures=None):
    archive=HERE/'CLAUDE_seam_provenance.tar.xz'
    assert sha256(archive.read_bytes()).hexdigest()=='d7fd2cb5ff9915ae1615cf23f58f37d8a6995f612258a31c88a8829c4a6da286'
    with tarfile.open(archive) as z:
        src=z.extractfile('corr/seamtest8b.cpp').read()
        assert sha256(src).hexdigest()=='d0f2704466fbe0a03f3c7e301ca36c1a631793ed3af872d0f14d4f8ab9323e10'
        lines=src.decode().splitlines()
        assert 'if (!getenv("SEAM_BLOCKS")' in lines[157]
        assert lines[184].strip()=='if (d >= 1 && gK1 == 0 && gK == 0 && hK1 == hK && hK == rowh[0]) continue;'
        assert lines[185].strip()=='if (d >= 2 && gK == 0 && rowg[0] == 0 && hK == rowh[0] && rowh[0] == rowh[1]) continue;'
        for f in ('corr/vm_corr.sh','corr/vm_corr_r1c.sh'):
            run=z.extractfile(f).read().decode()
            assert 'SEAM_BLOCKS=1' in run and 'SEAM_ANYTAG=1' in run
        ledger=z.extractfile('corr/seam_blk63_r1.txt').read().decode().splitlines()
    rows={}
    for line in ledger:
        key,data=line.split(' : ')
        tested,passed,failed,undecided,context=data.split()
        assert key not in rows
        rows[key]=(int(tested),int(passed),int(failed),int(undecided),context)
    contexts={r[-1] for r in rows.values() if r[-1]!='-'}
    assert len(rows)==58_178 and len(contexts)==95
    assert rows['0 1 2 311130 2 6 2 0']==(29_781,29_781,0,0,'-')
    assert rows['0 1 2 30014411 2 8 0 0'][-1]=='0125'
    assert exclusions('30','0125')==(False,True)
    assert rows['0 1 2 401433 2 6 2 0'][2:4]==(0,0) and '3014' in contexts
    assert exclusions('33','3014')[0]
    @cache
    def known(tail):
        flags=[exclusions(tail,c) for c in contexts]
        return any(a for a,b in flags),any(b for a,b in flags),sum(a or b for a,b in flags)
    stats=Counter()
    for key,(tested,passed,failed,undecided,_) in rows.items():
        if not tested or tested!=passed or failed or undecided:
            continue
        a,b,pairs=known(key.split()[3][-2:])
        stats.update(positive=1,first=int(a),second=int(b),either=int(a or b),pairs=pairs)
    assert stats==dict(positive=2850,first=24,second=536,either=536,pairs=6668)
    full_tables(rows,failures)
    w='2'+'311130'+'0125'+'4'+'1'*8+'0'
    rights,left,p,_=board(w)
    assert (len(rights),left,len(p))==(21,19,40)
    assert (w[-1:]+w)[:15]=='023111300125411' and (w[-1:]+w)[8:12]=='0125'
    header,word=(HERE/'tight_ring_seam_join_witness.txt').read_text().split('|')
    assert header.split()==[w,'40','134']
    g=list(map(int,word.split()))
    assert len(g)==(40*40//4+4)//3==134
    physical(p,g)
    print('Among 2,850 positive seams, 536 skip at least one of 95 recorded contexts;',
          '6,668 distinct seam/context pairs. Replayed the 40-site board in 134 turns.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--failures',type=Path,help='also regenerate the context set from the original compressed failure table')
    verify(parser.parse_args().failures)
