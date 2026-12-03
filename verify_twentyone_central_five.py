"""Distribute the 120 odd central-five searches with both boundary extensions excluded."""
import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
from math import factorial
import os
from pathlib import Path
from random import Random
import shlex
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
if (HERE / 'dispatch.py').is_file():
    import dispatch as base
else:
    import verify_twentyone_shift10_batch as base

PARENT_MANIFEST = 'e1b9d6e7e8e42a97c547b83478e4e099736817adb43f2aba9b50558d0366f9e2'
SOURCE_HASH = '8a2ce773a5a8db85d4ed5167a1e2c8499fb136a9065c248059dfa14d5d9ad399'
SOURCE = HERE / 'agy_branch' / 'verify_twentyone_five_run_shift9.cpp'
INPUTS = {
    'priority-projected37': 'afacb37cfa2b5a58acefbaed11adeceb714f8b5d98f50bb460572693ba8d5849',
    'priority-projected37.bin': 'f1a6cac3e70d022e48075ca9e4b468aaa5ce9417014db30c8d4459330a4048d8',
    'fourcut-layer-36.bin': 'ff97a346375c0ac8525907669785b6e928ec499008088495f027cfa4b1a3b6b0',
}
FIRST_DRIVER = 'df2ba53a862d1c54ca6c7e5169e4d6b7729a68d193504ce0987212035a4b172f'
N = 21
GENERIC = (*range(9), *range(16, 21))
CORNER_SITES = (*range(9), *range(15, 21))


@dataclass(frozen=True)
class Job:
    u: int
    v: int
    extra: tuple = ()

    def tag(self):
        return [str(self.u), str(self.v), *(f'{r}:{x}' for r, x in self.extra)]

    def name(self):
        return '-'.join(self.tag()).replace(':', '_')

    def pins(self):
        return dict([(i, i+10) for i in range(5)] +
                    [(5, self.u), ((14-self.v) % N, 9), *self.extra])

    def weight(self):
        return 1 if self.u == self.v else 2


JOBS = [Job(u, v) for u in GENERIC for v in GENERIC if u <= v]
JOBS += [Job(9, 9, ((20, x),)) for x in CORNER_SITES]
TRIPLE = ((7, 0), (8, 1), (9, 2))
CONTROLS = [Job(8, 8, TRIPLE), Job(9, 9, ((20, 20), *TRIPLE))]


def check_partition():
    assert len(JOBS) == len({j.name() for j in JOBS}) == 120
    assert sum(j.weight() for j in JOBS) == 211
    assert 240*factorial(14)//2 == factorial(16)//2
    rng = Random(210510)
    for j in JOBS:
        pins = j.pins()
        assert len(pins) == len(set(pins.values())) == 7
        assert pins[5] != 15 and 9 in pins.values() and pins.get(20) != 9
        free = sorted(set(range(N))-pins.keys())
        targets = sorted(set(range(N))-set(pins.values()))
        for _ in range(4):
            rng.shuffle(targets)
            q = pins | dict(zip(free, targets))
            p = [q[i] for i in range(N)]
            mirrored = [(14-p.index((14-i) % N)) % N for i in range(N)]
            assert mirrored[:5] == p[:5] == list(range(10, 15))
            assert (j.u, j.v) == (p[5], (14-p.index(9)) % N)
            assert (j.v, j.u) == (mirrored[5], (14-mirrored.index(9)) % N)
            assert p[20] != 9 and mirrored[20] != 9
    print('120 searches cover 211 nonextending cells and', 211*factorial(14)//2, 'odd boards.')


@lru_cache(maxsize=1)
def version():
    return ':'.join((PARENT_MANIFEST, SOURCE_HASH, base.digest(Path(__file__))))


def worker_source():
    # Keep the AGY-12 artifact byte-exact. Reuse its physical search and change
    # only the prescribed arrows, the guard on branch-specific pruning and I/O.
    assert base.digest(SOURCE) == SOURCE_HASH
    source = SOURCE.read_text()
    headers = source[:source.index('namespace five_shift9_census_windows')]
    body = source[source.index('namespace five_shift9_physical'):source.index('} // namespace five_shift9_physical')]
    def once(old, new):
        nonlocal body
        assert body.count(old) == 1, old
        body = body.replace(old, new)
    once('norm(i + 9)', 'norm(i + 10)')
    once('norm(13 - v), 8', 'norm(14 - v), 9')
    once('"Cell 37 9 "', '"Cell 37 10 "')
    once('    SharedTables tables(37, graph_path);', '''
    // The authenticated line-price initializer prints BFS layer sizes. Finish
    // that one-time initialization before the concurrent machine-readable stream.
    std::array<int,21> control{9,10,11,12,13,2,15,18,17,16,1,0,20,14,5,4,3,8,7,6,19};
    std::array<int,21> inverse{};
    for (int i=0;i<21;++i) inverse[control[i]]=i;
    auto* previous = std::cout.rdbuf(std::cerr.rdbuf());
    bool sorted = covered_sharp_board(control.data(),37) || covered_sharp_board(inverse.data(),37);
    std::cout.rdbuf(previous);
    if (!sorted) throw std::runtime_error("Published odd physical terminal control failed");
    SharedTables tables(37, graph_path);''')
    once('nodes = terminals = open_count = 0;', '''
        // Both guards are prescribed. Any six-run overlapping the central five
        // would extend it. Every other six-run contains a disjoint triple (908).
        if (pos[5] < 0 || pos[5] == 15 || labels[9] < 0 || labels[9] == 20)
            throw std::runtime_error("Central five must be nonextending on both sides");
        nodes = terminals = open_count = 0;''')
    once('std::vector<std::string> results(jobs.size());', 'std::mutex output_mutex;')
    start = body.index('            results[idx] =')
    end = body.index('\n        }\n    };', start)
    body = body[:start] + '''            auto result = w.certify_arrows(jobs[idx].tag, jobs[idx].extras);
            std::lock_guard<std::mutex> lock(output_mutex);
            std::cout << result << "\\nEND " << jobs[idx].tag << std::endl;''' + body[end:]
    once("    for (const auto& s : results) std::cout << s << '\\n';", '')
    return headers + body + '}\nint main(int argc,char** argv) {\n' + (
        '    if (argc!=3) return 2;\n'
        '    return five_shift9_physical::run_search(argv[1], std::stoi(argv[2]));\n}\n')


def prepare(bundle, work, inputs):
    manifest = bundle/'MANIFEST.sha256'
    assert base.digest(manifest) == (work/'ready').read_text().strip() == PARENT_MANIFEST
    for name, sha in base.read_hashes(manifest).items():
        if name.startswith('src/') or name == 'TABLES.sha256':
            assert base.digest(bundle/name) == sha, name
        elif name.startswith('inputs/'):
            assert base.digest(work/Path(name).name) == sha, name
    for name, sha in base.read_hashes(bundle/'TABLES.sha256').items():
        assert base.digest(work/name) == sha, name
    for name, sha in INPUTS.items():
        src = inputs/name
        assert base.digest(src) == sha, name
        dst = work/name
        if not dst.exists():
            dst.symlink_to(src)
        assert base.digest(dst) == sha, name
    src = bundle/'src'
    with TemporaryDirectory(dir=work) as tmp:
        code = Path(tmp)/'central.cpp'
        binary = Path(tmp)/'central'
        code.write_text(worker_source())
        subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-O3', '-std=c++17', '-pthread',
                        '-I'+str(src), code, src/'signed-hall-terminal.cpp', '-o', binary], check=True)
        os.replace(binary, work/'central-five-worker')
    base.atomic_write(work/'central-five-ready', version()+'\n')


def validate(j, row):
    # The first dispatch used exactly the same search and terminal predicates.
    # Its line-price initialization took place lazily at the first physical leaf.
    first = ':'.join((PARENT_MANIFEST,SOURCE_HASH,FIRST_DRIVER))
    assert row['job'] == j.name() and row['version'] in (version(),first)
    counts = row['counts']
    assert len(counts) == 5 and all(type(x) is int and x >= 0 for x in counts)
    raw, masks, visits, terms, opened = counts
    assert masks <= raw and opened <= terms <= visits
    ts, us = row['terminals'], row['open_boards']
    assert len(ts) == terms and len(us) == opened
    assert len({tuple(p) for p in ts}) == terms and len({tuple(p) for p in us}) == opened
    assert all(p in ts for p in us)
    for p in ts:
        assert sorted(p) == list(range(N)) and all(p[r] == x for r, x in j.pins().items())
        assert sum(a > b for i, a in enumerate(p) for b in p[i+1:]) % 2 == 1
    return row


def run(work, out, jobs, workers):
    assert workers >= 1 and (work/'central-five-ready').read_text().strip() == version()
    out.mkdir(parents=True, exist_ok=True)
    pending = {}
    for j in jobs:
        path = out/(j.name()+'.json')
        if path.exists():
            validate(j, json.loads(path.read_text()))
        else:
            pending[tuple(j.tag())] = j
    if not pending:
        return
    cmd = [work/'central-five-worker', work/'priority-projected37', str(workers)]
    env = dict(os.environ, WRAPPED4_TABLES=str(work))
    with subprocess.Popen(cmd, cwd=work, env=env, text=True,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        try:
            for j in pending.values():
                fields = (j.u, j.v, *(x for pair in j.extra for x in pair))
                proc.stdin.write(' '.join(map(str, fields))+'\n')
            proc.stdin.close()
            row = None
            for line in proc.stdout:
                f = line.split()
                if f[:3] == ['Cell', '37', '10']:
                    assert row is None
                    k = f.index('raw')
                    tag = tuple(f[3:k])
                    assert f[k::2] == ['raw', 'masks', 'visits', 'terminals', 'open']
                    row = dict(version=version(), job=pending[tag].name(), counts=list(map(int, f[k+1::2])),
                               terminals=[], open_boards=[])
                elif f[:1] in (['TERM'], ['OPEN']):
                    assert row is not None and tuple(f[1:-N]) == tag
                    row['terminals' if f[0] == 'TERM' else 'open_boards'].append(list(map(int, f[-N:])))
                elif f[:1] == ['END']:
                    assert row is not None and tuple(f[1:]) == tag
                    j = pending.pop(tag)
                    validate(j, row)
                    base.atomic_write(out/(j.name()+'.json'), json.dumps(row)+'\n')
                    print(j.name(), *row['counts'], flush=True)
                    row = None
                else:
                    raise ValueError('Unexpected worker output '+line)
            assert proc.wait() == 0 and not pending and row is None
        except BaseException:
            proc.kill()
            raise


def merge(out):
    covered = searched = opened = 0
    totals = [0]*5
    for j in JOBS:
        path = out/(j.name()+'.json')
        if path.exists():
            row = validate(j, json.loads(path.read_text()))
            searched += 1
            if row['open_boards']:
                opened += len(row['open_boards'])
            else:
                covered += j.weight()
            totals = [a+b for a,b in zip(totals,row['counts'])]
    print(f'{searched}/120 searches, {covered}/211 closed direct cells, {opened} open boards. '
          f'Established for {covered*factorial(14)//2} odd completions. Totals {totals}.')
    return 0 if covered == 211 else 2


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bundle', type=Path, default=HERE)
    ap.add_argument('--work', type=Path, default=HERE/'work')
    ap.add_argument('--inputs', type=Path, default=HERE/'central-inputs')
    ap.add_argument('--out', type=Path, default=HERE/'central-five-receipts')
    sub = ap.add_subparsers(dest='mode', required=True)
    for mode in ('check', 'prepare', 'control', 'merge'):
        sub.add_parser(mode)
    sp = sub.add_parser('run')
    sp.add_argument('--job', nargs='+', choices=[j.name() for j in JOBS])
    sp.add_argument('--workers', type=int, default=8)
    a = ap.parse_args()
    work, out = a.work.resolve(), a.out.resolve()
    if a.mode == 'check':
        check_partition()
    elif a.mode == 'prepare':
        prepare(a.bundle.resolve(), work, a.inputs.resolve())
    elif a.mode == 'control':
        run(work, out, CONTROLS, 2)
        for j in CONTROLS:
            assert validate(j, json.loads((out/(j.name()+'.json')).read_text()))['counts'][2:] == [0,0,0]
    elif a.mode == 'run':
        run(work, out, [j for j in JOBS if not a.job or j.name() in a.job], a.workers)
    else:
        raise SystemExit(merge(out))
