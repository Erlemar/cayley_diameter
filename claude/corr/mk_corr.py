"""Corrected closing tools: the triple (three right-movers with equal skip and no left-mover between the first two
pairs) is admitted when SEAM_BLOCKS=1.  Writes seamtest8b.cpp, cover_check4b.py, cover_ctx_b.py into this folder."""
import sys
D = sys.argv[1]
def sub(text, old, new, name):
    if text.count(old) != 1:
        raise SystemExit("%s: pattern found %d times" % (name, text.count(old)))
    return text.replace(old, new)
t = open(D + "/seamtest8.cpp", encoding="utf-8").read()
t = sub(t, "if (let.size() >= 1) { int h2 =", "if (!getenv(\"SEAM_BLOCKS\") && let.size() >= 1) { int h2 =", "seamtest8")
open(D + "/corr/seamtest8b.cpp", "w", encoding="utf-8", newline="\n").write(t)
t = open(D + "/corr/cover_check4_vm.py", encoding="utf-8").read()
t = sub(t, "def blockfree(w):\n", "def blockfree(w):\n    if os.environ.get(\"SEAM_BLOCKS\"): return True\n", "cover_check4")
t = sub(t, "import sys, itertools\n", "import sys, itertools, os\n", "cover_check4 import")
open(D + "/corr/cover_check4b.py", "w", encoding="utf-8", newline="\n").write(t)
t = open(D + "/_vm_cover_ctx.py", encoding="utf-8").read()
t = sub(t, "    if prev2 is not None and G(prev2) == 0", "    if not os.environ.get(\"SEAM_BLOCKS\") and prev2 is not None and G(prev2) == 0", "cover_ctx")
t = sub(t, "import sys, collections\n", "import sys, collections, os\n", "cover_ctx import")
open(D + "/corr/cover_ctx_b.py", "w", encoding="utf-8", newline="\n").write(t)
print("written")
