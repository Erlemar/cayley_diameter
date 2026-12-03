W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"
s = open(W + "cover_check.py", encoding="utf-8").read()
def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (s.count(old), old[:100])
    s = s.replace(old, new)
rep('usage: cover_check.py tablefile alphabetmask [maxK=6]"""', 'cover_check3: the same for the line of width T (4 or 5).  For width 5 the right-mover before rho* must have need 2.\n\nusage: cover_check3.py tablefile alphabetmask [maxK=6] [guard=0] [T=4]"""')
rep("import seam_lib2\n", "import seam_lib3 as seam_lib2\n")
rep("GUARD = int(sys.argv[4]) if len(sys.argv) > 4 else 0      # further rows that every closing part contains\n",
    "GUARD = int(sys.argv[4]) if len(sys.argv) > 4 else 0      # further rows that every closing part contains\nTT = int(sys.argv[5]) if len(sys.argv) > 5 else 4\nseam_lib2.T = TT\n")
rep("    ga = win[0] % 3\n", "    ga = win[0] % 3\n    if TT - (win[0] // 3 + 1) > 3:\n        return False      # the row of the right-mover before the block must fit into the block\n")
rep("    for off in range(0, 4):\n", "    for off in range(0, TT):\n")
open(W + "cover_check3.py", "w", encoding="utf-8").write(s)
print("written cover_check3.py")
