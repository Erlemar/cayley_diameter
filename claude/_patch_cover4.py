W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
c = open(W + "cover_check4.py", encoding="utf-8").read()
def repc(old, new, cnt=1):
    global c
    assert c.count(old) == cnt, (c.count(old), old[:100])
    c = c.replace(old, new)
if "ALLOWED" not in c:
    repc("TT = int(sys.argv[5]) if len(sys.argv) > 5 else 4\n", "TT = int(sys.argv[5]) if len(sys.argv) > 5 else 4\nALLOWED = None      # optional: only closed walks through these windows (one window of digits per line)\nif len(sys.argv) > 6 and sys.argv[6] != \"-\":\n    ALLOWED = set(tuple(int(ch) for ch in l.strip()) for l in open(sys.argv[6], encoding=\"utf-8\") if l.strip())\nOUTFILE = sys.argv[7] if len(sys.argv) > 7 else None      # the bad windows on closed walks are written here\n")
    repc("bad = [tuple(w) for w in words if not good_place(w)]\n", "bad = [tuple(w) for w in words if (ALLOWED is None or tuple(w) in ALLOWED) and not good_place(w)]\n")
    repc("print(\"bad words on a closed walk: %d\" % len(alive))\n", "print(\"bad words on a closed walk: %d\" % len(alive))\nif OUTFILE:\n    with open(OUTFILE, \"w\", encoding=\"utf-8\") as fo:\n        for w in sorted(alive):\n            fo.write(\"\".join(str(x) for x in w) + chr(10))\n")
    open(W + "cover_check4.py", "w", encoding="utf-8").write(c)
    print("cover_check4.py: allowed windows and output of the bad closed walks")
