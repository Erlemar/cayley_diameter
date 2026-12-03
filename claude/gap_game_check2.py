"""Compare the abstract right-jump game (gap_game.game) with the exact cost of the same lift (typed_all.exe)
for random crossing-free lifts near the top at n = 18.   usage: gap_game_check.py samples seed [maxe]"""
import os, random, subprocess, sys
sys.path.insert(0, "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20")
import gap_game as gg
import gap_game2 as g2
EXE = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/typed_all.exe"
N, A, B = 18, 9, 9
gg.N, gg.A, gg.B = N, A, B

def main():
    samples, seed = int(sys.argv[1]), int(sys.argv[2])
    maxe = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    rng = random.Random(seed)
    tab = {}; shown = 0; done = 0
    while done < samples:
        pos = sorted(rng.sample(range(N - 1), B))
        word = "".join("L" if p in pos else "R" for p in range(N - 1)) + "R"
        rpos = [p for p in range(N) if word[p] == "R"]
        h = [rng.choice((0, 0, 1, 1, 2)) for _ in range(A)]
        e = sum(h)
        if e % 2 or e == 0 or e > maxe:
            continue
        res = gg.build(word, h)
        if res is None:
            continue
        arr, pi = res
        if gg.lmin(arr) != A * B - e:
            continue
        gaps_after = [(rpos[(i + 1) % A] - rpos[i] - 1) % N for i in range(A)]
        nu = [(B - hh) % 3 for hh in h]
        val = g2.game(nu, [g % 3 for g in gaps_after], sum(g // 3 for g in gaps_after), e + 6)
        env = dict(os.environ); env["TYPING"] = word
        out = subprocess.run([EXE, str(N), ",".join(map(str, arr)), "3000000", "8"], capture_output=True, text=True, env=env).stdout
        if "W(lift)=" not in out:
            continue
        Wl = int(out.split("W(lift)=")[1].split()[0])
        done += 1
        key = ("game %s" % ("none" if val is None else ("=W" if val == Wl else (">W" if val > Wl else "<W"))), "W<=e" if Wl <= e else "W>e")
        tab[key] = tab.get(key, 0) + 1
        if (val is None or val != Wl) and shown < 14:
            shown += 1
            print("   %s h=%s e=%d W(lift)=%d game=%s" % (word, h, e, Wl, val), flush=True)
    for k in sorted(tab):
        print(k, tab[k])

main()
