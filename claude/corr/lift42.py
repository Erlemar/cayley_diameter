"""Least parent length for a prescribed child trace (Codex's 42-site instance, 2026-11-30).
Input JSON: n, m, board (site -> destination), mark_sites, mark_displacements, source_live_zero, child words.
A parent word must (1) make the live-live adjacent exchanges of the child word, in order, and nothing else between
live labels; (2) end with every label at its destination in the stated winding (integer lift = start + displacement,
live displacement taken in (-n/2, n/2], marks as given).  Marked labels are free.
Search: depth-first on (site array, trace pointer) with remaining budget; bound 3 * turns left >= trace left +
marked deficit, where the marked deficit is the number of affine inversions, incident to a mark, between the current
lift and the target lift.  Turns: signed one-based window start; positive rotates the four entries left.
usage: lift42.py file.json key_of_child_word extra_min extra_max node_limit [out_word_file]"""
import sys, json
J = json.load(open(sys.argv[1], encoding="utf-8"))
KEY = sys.argv[2]; EMIN, EMAX, LIMIT = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
OUT = sys.argv[6] if len(sys.argv) > 6 else None
n, m = J["n"], J["m"]; board = J["board"]
marks = J["mark_sites"]; mdisp = dict(zip(marks, J["mark_displacements"]))
ismark = [s in mdisp for s in range(n)]
T = [0] * n
for s in range(n):
    if ismark[s]: T[s] = s + mdisp[s]
    else:
        d = (board[s] - s) % n
        if d > n // 2: d -= n
        T[s] = s + d
    assert T[s] % n == board[s]
live = [s for s in range(n) if not ismark[s]]
z = live.index(J["source_live_zero"]); live = live[z:] + live[:z]      # child site c holds parent token live[c]
# child trace
C = list(live); trace = []
for w in J[KEY]:
    j = abs(w) - 1; idx = [(j + k) % m for k in range(4)]
    t = [C[i] for i in idx]
    if w > 0:
        for v in t[1:]: trace.append((t[0], v, 1))
        C[idx[0]], C[idx[1]], C[idx[2]], C[idx[3]] = t[1], t[2], t[3], t[0]
    else:
        for v in (t[2], t[1], t[0]): trace.append((t[3], v, -1))
        C[idx[0]], C[idx[1]], C[idx[2]], C[idx[3]] = t[3], t[0], t[1], t[2]
NT = len(trace); JL = len(J[KEY])
def term(a, b, Pa, Pb): return abs((Pa - Pb) // n - (T[a] - T[b]) // n)
P = list(range(n)); at = list(range(n))
dm0 = sum(term(a, b, P[a], P[b]) for a in range(n) for b in range(a + 1, n) if ismark[a] or ismark[b])
dl0 = sum(term(a, b, P[a], P[b]) for a in range(n) for b in range(a + 1, n) if not (ismark[a] or ismark[b]))
print("n %d, child word %s: %d turns, %d live exchanges; live inversions of the target winding %d; marked deficit %d" % (n, KEY, JL, NT, dl0, dm0))
print("lower bound on parent turns from counting: %d" % (-(-(NT + dm0) // 3))); sys.stdout.flush()
sys.setrecursionlimit(100000)
nodes = 0; failed = {}; path = []; found = False
def dfs(q, r, dm):
    global nodes, found
    if 3 * r < (NT - q) + dm: return False
    if r == 0: return q == NT and dm == 0
    nodes += 1
    if nodes > LIMIT: return False
    key = (tuple(P), q)          # the integer lift, so that states of different winding are never identified
    if failed.get(key, -1) >= r: return False
    cand = []
    for w in range(n):
        s = [w, (w + 1) % n, (w + 2) % n, (w + 3) % n]
        t = [at[x] for x in s]
        for dr in (1, -1):
            piv = t[0] if dr > 0 else t[3]
            passed = t[1:] if dr > 0 else [t[2], t[1], t[0]]
            q2 = q; ok = True; d2 = dm; pp = P[piv]
            mp = ismark[piv]
            for i, v in enumerate(passed):
                if not mp and not ismark[v]:
                    if q2 < NT and trace[q2] == (piv, v, dr): q2 += 1
                    else: ok = False; break
                else:
                    old = term(piv, v, P[piv], P[v])
                    new = abs((P[piv] - P[v]) // n + dr - (T[piv] - T[v]) // n)
                    d2 += new - old
            if ok and 3 * (r - 1) >= (NT - q2) + d2: cand.append((d2 - (q2 - q), w, dr, q2, d2))
    cand.sort()
    for _, w, dr, q2, d2 in cand:
        s = [w, (w + 1) % n, (w + 2) % n, (w + 3) % n]; t = [at[x] for x in s]
        if dr > 0:
            at[s[0]], at[s[1]], at[s[2]], at[s[3]] = t[1], t[2], t[3], t[0]
            P[t[0]] += 3; P[t[1]] -= 1; P[t[2]] -= 1; P[t[3]] -= 1
        else:
            at[s[0]], at[s[1]], at[s[2]], at[s[3]] = t[3], t[0], t[1], t[2]
            P[t[3]] -= 3; P[t[0]] += 1; P[t[1]] += 1; P[t[2]] += 1
        path.append((w + 1) * dr)
        if dfs(q2, r - 1, d2): return True
        path.pop()
        at[s[0]], at[s[1]], at[s[2]], at[s[3]] = t
        if dr > 0: P[t[0]] -= 3; P[t[1]] += 1; P[t[2]] += 1; P[t[3]] += 1
        else: P[t[3]] += 3; P[t[0]] -= 1; P[t[1]] -= 1; P[t[2]] -= 1
        if nodes > LIMIT: return False
    failed[key] = r
    return False
for extra in range(EMIN, EMAX + 1, 2):
    nodes = 0; failed.clear(); del path[:]
    ok = dfs(0, JL + extra, dm0)
    if ok:
        good = all(P[x] == T[x] for x in range(n))
        print("extra %d (parent %d turns): FOUND, nodes %d, every label at its lift target: %s" % (extra, JL + extra, nodes, good))
        print("parent word: " + " ".join(map(str, path)))
        if OUT: open(OUT, "w", encoding="utf-8").write(" ".join(map(str, path)) + "\n")
        break
    print("extra %d (parent %d turns): %s, nodes %d" % (extra, JL + extra, "node limit hit, no verdict" if nodes > LIMIT else "impossible (search complete)", nodes)); sys.stdout.flush()
