"""Validate guarded endpoint words and the local and opposite-edge marked-gap lemmas."""
import gzip
from hashlib import sha256
from pathlib import Path
import subprocess
import tempfile

from agy_branch.verify_residual_gap_offset_transfer import (
    boundaries, build_verified_bank, perm_word, verify_chart_191, word_w,
)
from verify_six_mark_two_gaps import compile_checker

ROOT = Path(__file__).resolve().parent


def chart_prices():
    prices = {}
    tables = {"six_mark_two_gap_charts.txt.gz":29506, "six_swap_transfer_charts.txt.gz":7495,
              "paired_marked_gap_charts.txt.gz":19229}
    for name, count in tables.items():
        seen = set()
        with gzip.open(ROOT/name, "rt") as rows:
            for line in rows:
                word, e, v, boundary, *signed = line.split()
                e, v, boundary = int(e), int(v), int(boundary)
                moves = list(map(int, signed))
                assert 0 <= boundary <= len(moves)
                assert 0 <= e <= word_w(word) and (e%3 == 0 or (word_w(word)-e)%3 == 0)
                key = word, e
                assert word and key not in seen
                seen.add(key)
                chart = perm_word(word), e, moves[:boundary], moves[boundary:]
                assert verify_chart_191(chart, boundaries(word)) == v
                prices[key] = min(prices.get(key, v), v)
        assert len(seen) == count
    for key, record in build_verified_bank()["guarded"].items():
        v = record["price"]
        prices[key] = min(prices.get(key, v), v)
    assert len(prices) == 41336
    return prices


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    residual = ROOT/"paired_marked_gap_residual.tsv.gz"
    prices = chart_prices()
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        graph = work/"residual.tsv"
        graph.write_bytes(gzip.decompress(residual.read_bytes()))
        assert sha256(graph.read_bytes()).hexdigest() == "204599a19f9de2ff75c3f18eb5c05dd4268d9d2b973e8d5cbbb692d80e2f8064"
        charts = work/"prices.txt"
        with charts.open("w") as out:
            for (word, offset), cost in sorted(prices.items()):
                print(word, offset, cost, file=out)
        binary = work/"opposite"
        compile_checker(ROOT/"opposite_marked_gap_transfer.cpp", binary)
        print(f"Replayed signed turns and checked every letter cut in {len(prices):,} merged chart entries.", flush=True)
        subprocess.run([str(binary), str(charts), str(graph)], check=True)


if __name__ == "__main__":
    main()
