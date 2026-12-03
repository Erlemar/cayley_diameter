"""Show one right-jumps-only word for a ring given as "h0 g0 h1 g1 ..." on the command line (quoted), with the
arrangement after every jump of type (a) and a summary of who pairs with whom.
usage: cramped_show.py "h0 g0 h1 g1 ..." [maxnodes]"""
import subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/jonly.exe"
v = [int(x) for x in sys.argv[1].split()]
maxnodes = sys.argv[2] if len(sys.argv) > 2 else "30000000"
h, g = v[0::2], v[1::2]
a = len(h); b = sum(g); n = a + b
gg.N, gg.A, gg.B = n, a, b
word = "L" * g[a - 1]
for i in range(a):
    word += "R"
    if i < a - 1:
        word += "L" * g[i]
arr, pi = gg.build(word, h)
left = set(p for p in range(n) if word[p] == "L")
line = ",".join(map(str, arr)) + " " + " ".join(map(str, sorted(left)))
out = subprocess.run([EXE, str(n), "0", maxnodes], input=line + "\n", capture_output=True, text=True).stdout.strip()
print(out[:200])
if "word:" not in out:
    sys.exit()
moves = out.split("word:")[1].split()
# lifted targets
e = [(arr[p] - p) % n for p in range(n)]
t = [p + e[p] - (n if p in left else 0) for p in range(n)]
name = {}
k = 0
for p in range(n):
    if p not in left:
        name[t[p] % n] = "P%d" % k
        k += 1
def T(q):
    return t[q % n] + n * (q // n)
def show():
    return " ".join(name.get(t[p] % n, ".") for p in range(n))
print("start: " + show())
pairs = []
for i, mv in enumerate(moves):
    star = mv.endswith("*")
    s = int(mv.rstrip("*"))
    vals = [T(s + j) for j in range(4)]
    if star:
        big = [x for x in vals[1:] if x > vals[0]][0]
        pairs.append((name[vals[0] % n], name[big % n], i))
    new = [vals[1], vals[2], vals[3], vals[0]]
    for j in range(4):
        q = s + j
        t[q % n] = new[j] - n * (q // n)
    if star:
        print("%3d %-4s %s" % (i, mv, show()))
print("pairs (jumper, passed, move index): " + " ".join("%s>%s@%d" % p for p in pairs))
print("moves: %d, type (a): %d" % (len(moves), len(pairs)))
