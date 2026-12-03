"""Reconstruct the cumulative radius-39 frontier and replay every contributed terminal word."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

from verify_twentyone_progress import read_checkpoint, roots_from_tables


def cumulative(base, delta):
    assert sha256(base.read_bytes()).hexdigest()==(
        '0350d9a50d6749005f45e6a50b3a969de912644098c0e9333a2a6f119e05969d')
    with ZipFile(base) as initial, ZipFile(delta) as later:
        original = initial.read('checkpoint.tsv').decode('ascii').splitlines()
        ordered, previous, _, _, _ = read_checkpoint(original)
        old_projection = set(map(int,initial.read('projection-roots.txt').split()))
        graph_data = [initial.read(k) for k in ('fourcut-masks-10-1.bin','fourcut-layer-39.bin')]
        additions={}
        for line in later.read('traversals.tsv').decode('ascii').splitlines():
            m,source,visits,leaves,odd=line.split()
            root=int(m)
            assert root not in previous and root not in old_projection and root not in additions
            additions[root]=(source,visits,leaves,odd)
        merged=[]
        used=set()
        for line in original:
            fields=line.split()
            if fields[0]=='R' and int(fields[2]) in additions:
                root=int(fields[2])
                assert fields[3:]==['-']
                used.add(root)
                line=' '.join([*fields[:3],*additions[root]])
            merged.append(line)
        assert used == set(additions)
        new_words=later.read('words.tsv').decode('ascii').splitlines()
        merged.extend('B '+line for line in new_words)
        ordered_again, finished, boards, lengths, exact = read_checkpoint(merged)
        assert ordered_again==ordered
        proved=finished.keys()|old_projection
        claims=[]
        for line in later.read('subdivision.tsv').decode('ascii').splitlines():
            m,kind,limit,cap,visits,tried,charts=line.split()
            m,limit,cap,visits,tried,charts=map(int,(m,limit,cap,visits,tried,charts))
            assert m not in proved and m in {v for _,v in ordered}
            assert kind in ('interval','physical','balanced') and 1<=visits<=limit and 0<=charts<=tried
            if kind=='interval':
                assert cap==tried==charts==0
            else:
                assert cap>0
            proved.add(m)
            claims.append((m,kind,limit,cap,visits,tried,charts))
    traversals = [line.split()[2:] for line in merged
                  if line.startswith('R ') and line.split()[3]!='-']
    return ordered, graph_data, finished, boards, lengths, exact, proved, claims, traversals


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--graph',type=Path,help='export the ordered graph')
    parser.add_argument('--pending',type=Path,help='export open roots in decreasing priority')
    parser.add_argument('--boards',action='store_true',help='emit the physically replayed boards')
    parser.add_argument('--claims',metavar='METHOD',help='emit root, visits, leaves and odd leaves for replay')
    parser.add_argument('--roots',type=Path,help='export every canonical root in decreasing priority')
    args=parser.parse_args()
    local=Path(__file__).resolve().parent
    result=cumulative(local/'twentyone_root_progress.zip',local/'twentyone_root_frontier.zip')
    ordered,data,finished,boards,lengths,exact,proved,claims,traversals=result
    assert roots_from_tables(*data,graph_output=args.graph)==ordered
    if args.pending:
        args.pending.write_text(''.join(f'{m}\n' for _,m in reversed(ordered) if m not in proved))
    if args.roots:
        args.roots.write_text(''.join(f'{m}\n' for _,m in reversed(ordered)))
    if args.claims:
        if args.claims not in {r[1] for r in traversals}:
            parser.error('Unknown traversal method')
        for root,source,visits,leaves,odd in traversals:
            if source==args.claims:
                print(root,visits,leaves,odd)
    elif args.boards:
        for row in boards:
            print(*row)
    else:
        print('Canonical roots',len(ordered),'completed traversals',len(finished),
              'without odd boards',sum(v==0 for v in finished.values()))
        print('Odd boards',len(boards),'turns replayed',sum(lengths),'lengths',dict(sorted(Counter(lengths).items())),
              'attaining the adjacent and parity lower bound',exact)
        print('Original joint interval exclusions',103,'new disjoint subdivision exclusions',len(claims))
        print('Closed',len(proved),'remaining',len(ordered)-len(proved))
