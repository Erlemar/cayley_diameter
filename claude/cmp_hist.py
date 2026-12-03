"""Compare two (b, e, d) histogram files (old 4-column format vs bfs2 5-column format)."""
import sys


def load(path):
    out = {}
    for line in open(path, encoding="utf-8"):
        if line.startswith("#"):
            print(line.strip()[:240])
            continue
        parts = line.split()
        b, e, d, c = map(int, parts[:4])
        out[(b, e, d)] = c
    return out


a = load(sys.argv[1])
b = load(sys.argv[2])
print("identical:", a == b, len(a), len(b))
