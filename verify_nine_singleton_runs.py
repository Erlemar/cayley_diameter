"""Prove the nine-run bound when at most one moving run has length above one."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from verify_eight_gap_diameter import check_arbitrary_cuts
from verify_eight_packet_endpoints import nine_singleton_ceiling, seeds, verify_paired_word
from verify_nine_wide_runs import check_row
from verify_twentyone_adjacent_layers import PROJECT, build


# Fixed runs and number of moving widths above one. Four fixed runs are (711).
EXPECTED = {
    (1, 0): (0, 0, 0, 0, 0, 0, 0, 0, 0),
    (1, 1): (473410, 119184, 2860416, 893503, 1966913, 0, 0, 0, 0),
    (2, 0): (4676, 1169, 205744, 85, 203461, 2198, 1665, 497, 876),
    (2, 1): (493096, 123348, 21709248, 3229587, 18476560, 3101, 2766, 285, 390),
    (3, 0): (768, 212, 290016, 3393, 285083, 1540, 1339, 187, 390),
    (3, 1): (111162, 28311, 38729448, 5596831, 33120772, 11845, 11283, 526, 775),
}
DEFECT_TWELVE = {
    1: (246340, 61974, 1487376, 17786, 1469586, 4, 4, 0, 0),
    2: (658212, 164690, 28985440, 638998, 28345936, 506, 473, 31, 46),
    3: (102500, 26144, 35764992, 1362384, 34400429, 2179, 2085, 88, 98),
}
DEFECT_THIRTEEN_FOURTEEN = {
    1: (1095596, 274883, 6597192, 180926, 6416266, 0, 0, 0, 0),
    2: (996374, 249217, 43862192, 1994005, 41868187, 0, 0, 0, 0),
    3: (91848, 23334, 31920912, 1940413, 29980498, 1, 1, 0, 0),
}


def check_group(work, generator, pricer, compatible, fixed, long_count=None, defects=(6,12)):
    name = f'{fixed}-{long_count}'
    source, direct = (work / f'{name}-{s}' for s in ('cores', 'direct'))
    k = 9 - fixed
    defect_mode = long_count is None
    methods = ('--nine-defects', '--nine-defect-control') if defect_mode else ('--nine-singletons', '--nine-control-singletons')
    low,high = defects
    argument = high if defect_mode else k - long_count
    for method, dest in zip(methods, (source, direct)):
        with dest.open('wb') as out:
            subprocess.run([generator, method, str(fixed), str(argument), *([str(low)] if defect_mode else [])],
                           stdout=out, check=True, cwd=PROJECT)
    samples = []
    rng = Random(713 + 2 * fixed + argument)
    with source.open('rb') as stream, direct.open('rb') as control:
        for count, line in enumerate(stream, 1):
            if int(line.split(None, 3)[2]) <= k + 6:
                assert line == control.readline()
            take = rng.randrange(count)
            if count <= 16 or take < 16:
                q, perm, cuts = check_row(line, fixed, 1)
                starts = [0] + [i for i in range(1, len(perm))
                                if perm[i] != perm[i-1] + 1 or i in cuts or perm[i] in cuts]
                longer = sum(b-a > 1 for a,b in zip(starts, starts[1:]+[len(perm)]))
                if defect_mode:
                    assert low <= q <= high and 2 <= longer < k
                else:
                    assert longer == long_count
                if count <= 16:
                    samples.append((perm, cuts))
                else:
                    samples[take] = perm, cuts
        assert not control.readline()
    if samples:
        check_arbitrary_cuts(samples, fixed)
    remainder, ends = work / f'{name}-packets', work / f'{name}-ends'
    mode = '--nine-refined' if defect_mode else '--nine-wide'
    fields = subprocess.check_output([pricer, mode, source, remainder, '-1'], text=True, cwd=PROJECT).split()
    counts = tuple(int(fields[i]) for i in (1, 3, 7, 9, 12, 14))
    with remainder.open() as inp, ends.open('w') as out:
        result = subprocess.run([compatible], stdin=inp, stdout=out, stderr=subprocess.PIPE, text=True, check=True, cwd=PROJECT)
    fields = result.stderr.split()
    visited, closed, improved, left = (int(fields[i]) for i in (3, 5, 7, 9))
    assert visited == counts[-1] and closed + left == visited and improved == 0
    live = 0
    cases = set()
    for row in ends.read_text().splitlines():
        local = set(seeds(nine_singleton_ceiling(row), pair_requests=True, imbalance_bound=11))
        live += bool(local)
        cases.update(local)
    actual = (*counts, closed, live, len(cases))
    expected = (DEFECT_TWELVE if low==6 else DEFECT_THIRTEEN_FOURTEEN)[fixed] if defect_mode else EXPECTED[fixed, long_count]
    assert actual == expected, (name, actual, expected)
    print('Fixed runs', fixed, 'width class', f'mixed at defects {low} to {high}' if defect_mode else long_count,
          'counts', *actual, flush=True)
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--defect-twelve', action='store_true', help='check the mixed moving widths at relative defect at most twelve')
    group.add_argument('--defects-13-14', action='store_true', help='check relative defects thirteen and fourteen')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('Expected a positive worker count.')
    with TemporaryDirectory() as temp:
        work = Path(temp)
        programs = []
        for file in ('verify_seven_long_runs', 'verify_eight_multiple_gaps', 'verify_nine_compatible_routes'):
            dest = work / file
            build(PROJECT / (file + '.cpp'), dest)
            programs.append(dest)
        with ThreadPoolExecutor(args.workers) as pool:
            if args.defects_13_14:
                classes = [(f,None,(13,14)) for f in DEFECT_THIRTEEN_FOURTEEN]
            else:
                classes = [(f,None) for f in DEFECT_TWELVE] if args.defect_twelve else EXPECTED
            groups = list(pool.map(lambda key: check_group(work, *programs, *key), classes))
        cases = sorted(set().union(*groups))
        if args.defects_13_14:
            assert not cases
            print('All assignments have uniform sorting certificates.',flush=True)
            return
        if args.defect_twelve:
            size, expected_turns = 144, (7382, 20958)
            bank, digest = 'nine_defect_twelve_words.txt.gz', 'a9d4cecd730da2d583ba79cc88d9dfedd16d95eb193c45cea151eb54c1235fb1'
        else:
            size, expected_turns = 2431, (120544, 329250)
            bank, digest = 'nine_singleton_gap_words.txt.gz', 'be850a7af03e0cbff4de6951bf9060ca5704f97a1a5939ecffa4e11fe294a730'
        assert len(cases) == size and sha256((PROJECT / bank).read_bytes()).hexdigest() == digest
        turns = grown = 0
        with gzip.open(PROJECT / bank, 'rt') as file:
            for i, case in enumerate(cases):
                j, d, *word = map(int, next(file).split())
                assert j == i and d == len(word)
                turns += d
                grown += verify_paired_word(*case, word)
            assert not file.readline()
        assert (turns, grown) == expected_turns
        print('Seed words', len(cases), 'seed and enlarged turns', turns, grown, flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
