"""Width 5, letters (1;1) and (2;1): does a long flat stretch reset the function?  For several prefixes P the word
P + (1;1)^k is read; the functions after 30..41 flat letters are compared with the six periodic functions of the pure
flat word.  usage: flat_reset.py"""
import subprocess, os, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
env = dict(os.environ, SEG_T="5", PROF_VLOAN="30", PROF_MACRO=W + "macro_table.txt", OMP_NUM_THREADS="4")


def functions(word, tag=""):
    f = W + "_wdump_tmp%s.txt" % tag
    e = dict(env, PROF_WDUMP=f, PROF_WORD=word)
    subprocess.run([W + "profauto9.exe", "16", "10", "5", "30", "4"], env=e, capture_output=True, text=True)
    out = {}
    for l in open(f, encoding="utf-8"):
        parts = l.rstrip("\n").split(" ", 3)
        if len(parts) < 4:
            continue
        out[int(parts[2])] = parts[3]      # states and values (without tag, context and depth)
    return out


base = functions("1" * 48)
periodic = {}
for N in range(30, 42):
    periodic.setdefault(base[N], []).append(N)
print("pure flat word: distinct functions after 30..41 letters:", len(periodic))
rng = random.Random(1)
prefixes = ["4", "44", "414", "4414", "44144", "4114414", "444", "4144414414"] + ["".join(rng.choice("14") for _ in range(rng.randint(5, 14))) for _ in range(12)]
bad = 0
for P in prefixes:
    fn = functions(P + "1" * 42)
    res = []
    for k in range(30, 42):
        key = fn.get(len(P) + k)
        res.append("dead" if key is None else ("=" if key in periodic else "x"))
    if any(r != "=" for r in res):
        bad += 1
    print("prefix %-16s after 30..41 flat letters: %s" % (P, "".join(res)), flush=True)
print("prefixes with a function that is not one of the periodic ones:", bad, "of", len(prefixes))
