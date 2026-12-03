"""Compare profauto (single word mode) with the exact least number of moves of segcost on random tight words.
usage: profauto_check.py length count seed MR GMAX"""
import sys, random, subprocess
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
L, count, seed, MR, GMAX = map(int, sys.argv[1:6]); rng = random.Random(seed)


def rand_word(L):
    while True:
        w = []; hp = 1; hpp = 0; ok = True
        for k in range(L):
            cands = []
            for l in range(6):
                h, g = l // 3 + 1, l % 3
                if not (g <= hp <= g + h):
                    continue
                if len(w) >= 2 and w[-1] % 3 == 0 and (w[-1] // 3 + 1) == (w[-2] // 3 + 1) and g == 0 and h == (w[-1] // 3 + 1):
                    continue
                cands.append(l)
            if not cands:
                ok = False; break
            l = rng.choice(cands); w.append(l); hp = l // 3 + 1
        if ok:
            return "".join(map(str, w))


less = more = same = 0; shown = 0
for _ in range(count):
    w = rand_word(L)
    out = subprocess.run([W + "segcost2.exe", "one", "3", "1", "0", w], capture_output=True, text=True, timeout=600).stdout
    if "least number of moves" not in out:
        continue
    ex = int(out.split("least number of moves ")[1].split(",")[0]); cross = int(out.split("crossings ")[1].split(",")[0])
    out2 = subprocess.run([W + "profauto.exe", "word", str(MR), str(GMAX), w], capture_output=True, text=True, timeout=600).stdout
    last = out2.split("letter:")[1].split("(")[0].split()[-1]
    pa = None if last == "-" else int(last)
    if ex < 0 and pa is None:
        same += 1; continue
    if pa is not None and (ex < 0 or pa < ex):
        less += 1
        if shown < 8:
            shown += 1; print("profauto BELOW exact: word %s crossings %d exact %d profauto %s" % (w, cross, ex, pa))
    elif pa is None or pa > ex:
        more += 1
    else:
        same += 1
print("length %d: equal %d, profauto above exact %d, profauto below exact (a bug) %d" % (L, same, more, less))
