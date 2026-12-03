"""Verify every internal ordering of a doubly crossed edge at population difference seven."""
from collections import Counter
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shlex
import subprocess

import verify_tight_ring_two_surplus as prior
from verify_tight_ring_disordered_peaks import HERE, one_end, signed_controls
from verify_tight_ring_eight_two_ended import accepts, compatible_ends, joint_price, reflected
from verify_tight_ring_peak_gaps import DIGEST, catalog, compositions, cyclic_lists
from verify_tight_ring_two_surplus_gaps import (
    NEUTRAL, component, growth_control, read_chart_file,
)


@cache
def one_price(seq):
    q,k,c=joint_price(seq)
    return q,k,min(c,joint_price(tuple(reflected(a) for a in reversed(seq)))[2])


def middle_lists(peak,cells,weight,ids):
    start=cells.index(None)
    missing=cells.count(None)
    assert cells[start:start+missing]==[None]*missing
    remaining=weight-sum(x-1 for x in cells if x is not None)
    for parts in compositions(remaining):
        widths=cells[:start]+[1+x for x in parts]+cells[start+missing:]
        sequence=(ids[peak],)+tuple(ids[component(w,0)] for w in widths if w>1)
        yield min(sequence[i:]+sequence[:i] for i in range(len(sequence)))


def endings(ordered,ids):
    pairings=((False,False),) if ordered else prior.DISORDER
    failures,rows=one_end(7,pairings,one_price)
    singles=[z for _,_,z in rows]
    assert singles==([5,0,0,0,5,0] if ordered else [16,0,1,24,2,0])
    lists=set()
    compatible=extra=0
    for (m,k,a,sx,sy,limit),rights in failures.items():
        peak=prior.ordinary_peak(k,a,sx,sy)
        lefts=failures.get((m,k,k-a,sx,sy,limit),())
        h=len(next(iter(rights)))
        for slots in range(m-2,2*h+7,6):
            for cells,used in compatible_ends(rights,lefts,slots,9-k):
                compatible+=1
                if slots<=2*h and 2*(slots+2)+7<=20:
                    continue
                if accepts(m,peak,cells,h,9-k-used,limit,False,force=True,joint=True,difference=7):
                    continue
                assert None in cells
                extra+=1
                lists.update(middle_lists(peak,cells,9-k,ids))
    assert (len(failures),compatible,extra)==((4,12,0) if ordered else (15,119,8))
    print('Ordered' if ordered else 'Disordered','signed boards',signed_controls(7,pairings),
          'one-ended rows',rows,'compatible',compatible,'requiring gap proof',extra,flush=True)
    return lists


def gaps(atoms,lists):
    counts=Counter(map(len,lists))
    assert counts=={2:4,3:12,4:14,5:6}
    bank,turns,guards=read_chart_file(HERE/'two_surplus_peak_gap_charts.txt.gz',atoms,DIGEST)
    assert (len(bank),turns,guards)==(18659,566881,19)
    all_rows={seq:i for i,seq in enumerate(cyclic_lists(7,atoms))}
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        prices=work/'prices'
        with prices.open('w') as out:
            for seq,(q,k,c,*_) in bank.items():
                print(q,k,c,*seq,file=out)
        jobs=work/'jobs'
        with jobs.open('w') as out:
            for seq in sorted(lists):
                print(all_rows[seq],*seq,file=out)
        kernel=work/'peak-gaps'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++17',
                        HERE/'verify_tight_ring_two_surplus_gaps.cpp','-o',kernel],check=True)
        lines=subprocess.check_output([kernel,prices,jobs,str(atoms.index(NEUTRAL)),'1'],text=True).splitlines()
    assert lines==(HERE/'two_surplus_peak_gap_seven_36.txt').read_text().splitlines()
    assert len(lines)==len(lists)
    totals=Counter()
    for seq,row in zip(sorted(lists),lines):
        tag,number,base,visits,small,unpriced,grown=row.split()
        assert tag=='Family' and int(number)==all_rows[seq]
        assert int(base)==6**len(seq) and int(visits)==int(base)+int(grown)
        assert int(small)==int(unpriced)==0
        totals.update({'seeds':int(base),'visits':int(visits),'extensions':int(grown)})
    assert totals=={'seeds':67536,'visits':71762,'extensions':4226}
    moves=sum(growth_control(atoms,seq,bank) for seq in lists)
    print('Residual lists',dict(sorted(counts.items())),dict(totals),
          'physical base and grown boards',2*len(lists),'turns',moves,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    prior.verify_line_bounds(prior.attach,prior.triple_charge)
    atoms=catalog()
    ids={v:i for i,v in enumerate(atoms)}
    lists=endings(True,ids)|endings(False,ids)
    gaps(atoms,lists)
