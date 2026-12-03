"""Rebuild the signed 21-site root census and replay the certified Hall searches."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from verify_twentyone_adjacent_layers import BASE_ARCHIVE, BASE_SHA, PROJECT, SOURCE_ARCHIVE, SOURCE_SHA, build
from verify_twentyone_travel_ranges import prepare_physical

SHARP = 'twentyone_sharp_exclusions.zip'
NINE = 'twentyone_nine_window_sources.zip'
PREVIOUS = 'twentyone_remaining_root_update.zip'
PUBLISHED = PROJECT/'twentyone_odd_frontier.tsv'
PUBLISHED_SHA = 'e468397183dc39fba57bea478b217d3a654b6dba19e07f09684d893979b76ce4'
EXTENSION = PROJECT/'twentyone_odd_frontier_extension.tsv'
EXTENSION_SHA = 'b66fc41a1a60fd479b4cfeef73c4bdff7c9b4ed83648ad200d6bc458de0074af'
SCORES = {
    37: (PROJECT/'twentyone_score_37.tsv','dc8720b6446789a6b6f5158f8f621e022cb49a7204d94ed31f937cd7f6268291',
         113,(4354033,0,0,0)),
    38: (PROJECT/'twentyone_score_38.tsv','de5f0a337ec584a193f03bd6689c2a53c05f305bfe14e82b0925e5848673375f',
         511,(6796352,0,0,0)),
}
SCORE_EXTENSIONS = {
    37: (PROJECT/'twentyone_score_extension_37.tsv','6b749d28af0e46d97206c6d7ce498b915c3be6f52edc970e0c2c5008796761d6',
         238,(7695206,212,101,0),120,1261),
    38: (PROJECT/'twentyone_score_extension_38.tsv','c529b00fe4db231764f42c480d2d6da6fb9642cdc092d0520bd6a76acfac2d6b',
         604,(16590134,0,0,0),108,1733),
}
TRACE_EXTENSIONS = {
    37: (PROJECT/'twentyone_trace_extension_37.tsv','3ba65fb7b5d4d19d111732458efbfbad166c277982638089808beafca762fb0a',
         1,(20344,0,0,0)),
    38: (PROJECT/'twentyone_trace_extension_38.tsv','82ba3df7150d434372805dd14271320d8037040a7461dca64680c5f9ea4a36c0',
         246,(4770762,0,0,0)),
}
ARCHIVES = {
    BASE_ARCHIVE: BASE_SHA,
    SOURCE_ARCHIVE: SOURCE_SHA,
    SHARP: '44e486ee1a14c93e8a7330394bd3ab9f9e04de064dd6ad22cfd17db6552bac8c',
    NINE: 'f4ce647b95cede4a73eed3e3d12237732efd463dec9698908a520b03c7f026e5',
    PREVIOUS: '64fb5d4c9436d8fa5f867d13e1341a1569edd6db7d5a3bd39e13b38d9033ea09',
}


def extract_hall(work):
    with ZipFile(PROJECT/SOURCE_ARCHIVE) as source, ZipFile(PROJECT/BASE_ARCHIVE) as base:
        source.extractall(work)
        base.extract('fourcut-masks-10-1.bin',work)
    with ZipFile(PROJECT/NINE) as archive:
        archive.extractall(work)


def link_marked_prices(tables,work):
    manifest = {name:digest for digest,name in (row.split() for row in
                (work/'PHYSICAL-SHA256SUMS.txt').read_text().splitlines())}
    for width in (9,10,11,12):
        for name in (f'alternating{width}.bin',f'w4marked{width}ends.txt',f'w4prefix-prices-{width}.bin'):
            external = tables/name
            assert sha256(external.read_bytes()).hexdigest() == manifest[name]
            (work/name).symlink_to(external)


def verify(tables,record,workers,work,conditioned=False,cap=37):
    for name,digest in ARCHIVES.items():
        assert sha256((PROJECT/name).read_bytes()).hexdigest() == digest
    with ZipFile(PROJECT/SHARP) as archive:
        old = {int(row.split()[0]) for row in archive.read(f'sharp-{cap}.tsv').splitlines()}
    with ZipFile(PROJECT/PREVIOUS) as archive:
        recent = {int(row.split()[0]) for row in archive.read(f'nine-{cap}.tsv').splitlines()}
    assert not old & recent and len(old | recent) == (25171 if cap == 37 else 8988)
    previous = old | recent
    extract_hall(work)
    if tables:
        tables = tables.resolve()
        environment = prepare_physical(tables,{cap},False,work)
        # prepare_physical writes its canonical masks to the file named roots.
        roots = work/'roots'
    else:
        roots = work/'roots'
        build(work/'signed-root-counts.cpp',work/'graphs')
        subprocess.run([str(work/'graphs'),str(work),str(cap),str(work/f'graph{cap}'),str(roots)],check=True)
    canonical = set(map(int,roots.read_text().split()))
    assert len(canonical) == (78521 if cap == 37 else 35269) and previous <= canonical
    published = record.resolve() == PUBLISHED.resolve()
    extended = record.resolve() == EXTENSION.resolve()
    scored = record.resolve() == SCORES[cap][0].resolve()
    next_scores = record.resolve() == SCORE_EXTENSIONS[cap][0].resolve()
    traced = record.resolve() == TRACE_EXTENSIONS[cap][0].resolve()
    earlier = []
    if extended or ((scored or next_scores or traced) and cap == 37):
        earlier.append((PUBLISHED,PUBLISHED_SHA,1869))
    if (scored or next_scores or traced) and cap == 37:
        earlier.append((EXTENSION,EXTENSION_SHA,59))
    if next_scores or traced:
        earlier.append(SCORES[cap][:3])
    if traced:
        earlier.append(SCORE_EXTENSIONS[cap][:3])
    for path,digest,count in earlier:
        assert sha256(path.read_bytes()).hexdigest() == digest
        prior_rows = [row.split() for row in path.read_text().splitlines()]
        prior_masks = {int(row[0]) for row in prior_rows}
        assert len(prior_masks) == len(prior_rows) == count
        assert prior_masks <= canonical and not previous & prior_masks
        previous |= prior_masks
    if extended:
        assert sha256(record.read_bytes()).hexdigest() == EXTENSION_SHA
    if scored:
        assert sha256(record.read_bytes()).hexdigest() == SCORES[cap][1]
    if published:
        assert sha256(record.read_bytes()).hexdigest() == PUBLISHED_SHA
    if next_scores:
        assert sha256(record.read_bytes()).hexdigest() == SCORE_EXTENSIONS[cap][1]
    if traced:
        assert sha256(record.read_bytes()).hexdigest() == TRACE_EXTENSIONS[cap][1]
    claims = {}
    for row in record.read_text().splitlines():
        mask,method,*raw = row.split()
        mask = int(mask)
        stats = tuple(map(int,raw))
        assert method == 'hall-nine' and len(stats) == 4
        visits,leaves,odd,open_count = stats
        assert visits >= 1 and visits >= leaves >= odd >= open_count == 0
        assert mask in canonical and mask not in previous and mask not in claims
        claims[mask] = stats
    assert claims
    totals = tuple(map(sum,zip(*claims.values())))
    if published:
        assert len(claims) == 1869 and totals == (14946063,6722,3352,0)
    if extended:
        assert len(claims) == 59 and totals == (9707741,13939,6967,0)
    if traced:
        assert (len(claims),totals)==TRACE_EXTENSIONS[cap][2:4]
        assert len(canonical)-len(previous)-len(claims)==(51070 if cap==37 else 24920)
    if scored or next_scores:
        definition = SCORE_EXTENSIONS[cap] if next_scores else SCORES[cap]
        assert (len(claims),totals) == definition[2:4]
        rows = {}
        last = ()
        for i,line in enumerate((work/f'graph{cap}').read_text().splitlines()):
            m,mirror,steps,*ends = map(int,line.split())
            degree = steps.bit_count()
            key = (degree*sum(v.bit_count() for v in ends),degree,m)
            assert last < key
            last = key
            if i <= mirror and steps:
                rows[m] = key[:2]
        assert rows.keys() == canonical
        remaining = canonical-previous-claims.keys()
        first = definition[4] if next_scores else (115 if cap == 37 else 84)
        assert min(rows[m][0] for m in remaining) == first
        if next_scores:
            assert sum(score<first for score,_ in rows.values()) == definition[5]
        cutoff = 110 if cap == 37 else 80
        assert sum(score<=cutoff for score,_ in rows.values()) == (1137 if cap == 37 else 1013)
        if cap == 38:
            assert sum(d<=3 for _,d in rows.values()) == 926 and min(rows[m][1] for m in remaining) == 4
        print('Smallest remaining canonical score',min(rows[m][0] for m in remaining),flush=True)
    cumulative = len(previous)+len(claims)
    print('Additional roots',len(claims),'visits, leaves, target-parity terminals, unresolved',
          *totals,flush=True)
    print('Signed budget',cap,'excluded',cumulative,'remaining',len(canonical)-cumulative,flush=True)
    if not tables:
        return
    link_marked_prices(tables,work)
    program = work/'hall'
    if conditioned:
        source = work/'signed-hall-nine.cpp'
        contents = source.read_text()
        declaration = '    void dfs(int k,int used,int parity) {'
        descend = '            if(valid)dfs(k+1,used|bit(absolute),parity^diff);'
        assert contents.count(declaration) == contents.count(descend) == 1
        contents = contents.replace(declaration,'#include "twentyone_conditional_rank.hpp"\n'+declaration)
        contents = contents.replace(descend,
            '            if(valid && k>=5 && k<=13)valid=conditional_rank(k+1,used|bit(absolute));\n'+descend)
        source.write_text(contents)
    sources = ('signed-hall-nine.cpp','signed-hall-screen.cpp','signed-hall-terminal.cpp')
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-pthread','-I'+str(PROJECT),'-I'+str(work),
                    *(str(work/name) for name in sources),'-o',str(program)],check=True)
    # Alternating large and small reported traversal sizes balances independent workers.
    ordered = sorted(claims,key=lambda mask:-claims[mask][0])
    batches = [ordered[i::workers] for i in range(min(workers,len(ordered)))]
    def replay(batch):
        budget = str(1+max(claims[m][0] for m in batch))
        result = subprocess.check_output([str(program),str(work),str(work/f'graph{cap}'),str(cap),budget],
                                         cwd=work,env=environment,text=True,
                                         input=''.join(f'{m}\n' for m in batch))
        rows = [line.split() for line in result.splitlines()]
        completed = {int(row[0]):tuple(map(int,row[2:])) for row in rows
                     if len(row)>=2 and row[1]=='completed'}
        assert not any((row and row[0]=='B') or (len(row)>=2 and row[1]=='pending') for row in rows)
        assert set(completed) == set(batch)
        for m,stats in completed.items():
            if conditioned:
                assert stats[-1] == 0 and all(new<=old for new,old in zip(stats,claims[m]))
            else:
                assert stats == claims[m]
        return len(completed),sum(v[0] for v in completed.values())
    with ThreadPoolExecutor(workers) as pool:
        results = list(pool.map(replay,batches))
        assert sum(v[0] for v in results) == len(claims)
    if conditioned:
        print('Visits with rank conditioning',sum(v[1] for v in results),flush=True)
    print('Independently replayed every additional branch at budget',cap,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',type=Path,metavar='TABLE_DIRECTORY')
    records = parser.add_mutually_exclusive_group()
    records.add_argument('--claims',type=Path,default=PUBLISHED)
    records.add_argument('--extension',action='store_true',help='check the unrestricted root extension')
    records.add_argument('--score-budget',type=int,choices=(37,38),help='check the low-score signed roots')
    records.add_argument('--score-extension',type=int,choices=(37,38),help='check the next signed score levels')
    records.add_argument('--trace-extension',type=int,choices=(37,38),help='check the additional roots chosen by the closed-walk count')
    parser.add_argument('--conditioned',action='store_true',help='also prune by one unassigned rank during replay')
    parser.add_argument('--workers',type=int,default=1)
    args = parser.parse_args()
    if args.workers<1:
        parser.error('Expected a positive worker count.')
    if args.conditioned and not args.replay:
        parser.error('Rank conditioning applies to a physical replay.')
    with TemporaryDirectory() as directory:
        record = EXTENSION if args.extension else args.claims
        cap = args.trace_extension or args.score_extension or args.score_budget or 37
        if args.score_extension or args.score_budget:
            record = (SCORE_EXTENSIONS if args.score_extension else SCORES)[cap][0]
        if args.trace_extension:
            record=TRACE_EXTENSIONS[cap][0]
        verify(args.replay,record,args.workers,Path(directory),args.conditioned,cap)
