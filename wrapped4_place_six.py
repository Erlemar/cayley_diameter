"""Place a cyclic interval of six target labels in at most n-3 physical moves.

Build linear_packet.cpp and run the binary with --central DIR first. The CLI
takes DIR and the binary path, then reads physical permutations from stdin.
All labels are zero-based. Signed one-based starts use positive for a left turn.
"""
from functools import cache
from pathlib import Path
import subprocess
import sys

from verify_adaptive_six import centered_data, check_word, pattern, signed


def translated(move, offset, n):
    return (1 if move > 0 else -1)*(1+(abs(move)-1+offset) % n)


def move_positions(positions, move, n):
    start = abs(move)-1
    sign = 1 if move > 0 else -1
    result = []
    for v in positions:
        j = (v-start) % n
        result.append((start+(j-sign) % 4) % n if j < 4 else v)
    return tuple(result)


@cache
def small_distances(directory, n):
    return centered_data(directory, n)


@cache
def alternatives():
    entries = {}
    for row in Path(__file__).with_name("six_window_words.txt").read_text().splitlines():
        n, *v = map(int, row.split())
        positions = tuple(v[:6])
        first, seam, *word = v[6:]
        check_word(n, positions, first, seam, word)
        entries[n, positions] = first, seam, word
    return entries


def sweep(positions, left, right, offset, n):
    """Sweep blank triples starting at left and right to the ends of the current line."""
    if not (left+3 <= right and all(v not in range(left, left+3) and
                                    v not in range(right, right+3) for v in positions)):
        raise ValueError("The two designated blank triples overlap a mark or each other.")
    word = [translated(v+1, offset, n) for v in sorted(positions, reverse=True) if v < left]
    word.extend(translated(-(v-2), offset, n) for v in sorted(positions) if v >= right+3)
    remaining = tuple(v-3*(v >= left+3)-3*(v >= right+3) for v in positions)
    return remaining, word


def greedy_reduction(positions, n, seam):
    word = []
    size = n
    while size > 23:
        sites = (-1, *sorted(positions), size)
        gaps = [(lo+1, hi-3) for lo, hi in zip(sites, sites[1:]) if hi-lo >= 4]
        positions, part = sweep(positions, gaps[0][0], gaps[-1][1], seam, n)
        word.extend(part)
        size -= 6
        seam += 3
    return word, size, positions, seam


def finite_word(executable, n, positions):
    command = [str(Path(executable).resolve()), "--place", str(n)]
    result = subprocess.run(command, input=" ".join(map(str, positions))+"\n",
                            capture_output=True, text=True, check=True)
    tag, count, *letters = result.stdout.split()
    if tag != "Word" or int(count) != len(letters):
        raise ValueError("Invalid finite word")
    return list(map(int, letters))


def alternate_word(positions, n, chart, base, record):
    first, shift, suffix = record
    word = []
    if first:
        local_start = signed(abs(first)-1, base)
        local = (1 if first > 0 else -1)*(1+local_start % n)
        word.append(translated(local, chart, n))
        positions = move_positions(positions, local, n)
    seam = chart+shift
    current = tuple((v-shift) % n for v in positions)
    low = [signed(v,n)-shift >= 0 for v in positions]
    size = n
    while size > base:
        left = max((-1, *(v for v, take in zip(current, low) if take)))+1
        right = min((size, *(v for v, take in zip(current, low) if not take)))-3
        current, part = sweep(current, left, right, seam, n)
        word.extend(part)
        size -= 6
        seam += 3
    word.extend(translated(v, seam, n) for v in suffix)
    return word


def place_six(permutation, directory, executable):
    n = len(permutation)
    if n < 15 or sorted(permutation) != list(range(n)):
        raise ValueError("Supply a zero-based permutation of at least fifteen sites.")
    inverse = [0]*n
    for i, v in enumerate(permutation):
        inverse[v] = i
    for target in range(n):
        chart = (target-(n-6)//2) % n
        positions = tuple((inverse[(target+j) % n]-chart) % n for j in range(6))
        front, size, core, seam = greedy_reduction(positions, n, chart)
        excess = small_distances(Path(directory), size).get(pattern(core, size), -3)
        if len(front)+size+excess <= n-3:
            suffix = finite_word(executable, size, core)
            word = front+[translated(v, seam, n) for v in suffix]
        else:
            base = n if n <= 23 else 18+(n-18) % 6
            record = alternatives().get((base, tuple(signed(v,n) for v in positions)))
            if record is None:
                continue
            word = alternate_word(positions, n, chart, base, record)
        physical = tuple((v+chart) % n for v in positions)
        for v in word:
            physical = move_positions(physical, v, n)
        if len(word) > n-3 or physical != tuple((target+j) % n for j in range(6)):
            raise RuntimeError("Physical word failed verification.")
        return target, word
    raise RuntimeError("No admissible target block was found.")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python3 wrapped4_place_six.py DIRECTORY LINEAR_PACKET_BINARY")
    for row in sys.stdin:
        target, word = place_six(list(map(int, row.split())), sys.argv[1], sys.argv[2])
        print("Target", target, "length", len(word), "word", *word)
