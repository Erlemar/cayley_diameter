W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "seam_verify.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep('limit for each line).  usage: seam_verify.py tablefile alphabetmask a b count seed [seconds=30] [maxK=6]"""',
    'limit for each line).\nseam_verify3: the same for both widths (b = 1 or 2 mod 3) and for tables with guard rows (seamtest5, seamtest6).\nusage: seam_verify3.py tablefile alphabetmask a b count seed [seconds=30] [maxK=6] [guard=0]"""')
rep("import seam_lib2\n", "import seam_lib3 as seam_lib2\n")
rep("TL = int(sys.argv[7]) if len(sys.argv) > 7 else 30; MAXK = int(sys.argv[8]) if len(sys.argv) > 8 else 6\nassert b % 3 == 1\n",
    "TL = int(sys.argv[7]) if len(sys.argv) > 7 else 30; MAXK = int(sys.argv[8]) if len(sys.argv) > 8 else 6\nGUARD = int(sys.argv[9]) if len(sys.argv) > 9 else 0\nassert b % 3 in (1, 2)\nTT = 4 if b % 3 == 1 else 5\nseam_lib2.T = TT\n")
rep("n = a + b; p = (b - 4) // 3; budget = (a * b + 4) // 3 - p * a", "n = a + b; p = (b - TT) // 3; budget = (a * b + 4) // 3 - p * a")
rep("        for off in range(4):\n            reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK)\n            if reg is None or reg[\"K\"] + 2 > a:\n                continue\n            key = (ga, hq, gq, \"\".join(str(let[(q + m) % a]) for m in range(1, reg[\"K\"] + 1)), off)",
    "        if TT - (let[(q - 1) % a] // 3 + 1) > 3:\n            continue      # the row of the right-mover before the block must fit into the block\n        for off in range(TT):\n            reg = seam_lib2.closing_region(ga, hq, gq, rest, off, maxK=MAXK)\n            if reg is None or reg[\"K\"] + GUARD + 2 > a:\n                continue\n            key = (ga, hq, gq, \"\".join(str(let[(q + m) % a]) for m in range(1, reg[\"K\"] + GUARD + 1)), off)")
open(W + "seam_verify3.py", "w", encoding="utf-8").write(s)
print("written seam_verify3.py")
