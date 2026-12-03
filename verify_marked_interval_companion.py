"""Prove charge bounds for cyclic mixtures with six fixed marks, at every length."""

from functools import cache
from pathlib import Path
import subprocess
import sys
import tempfile

from verify_pair_triple_charts import seed_prices


ROOT = Path(__file__).resolve().parent
DUAL = str.maketrans("BC", "CB")


class Companion:
    def __init__(self, directory, alphabet):
        self.alphabet = alphabet
        self.leaves = {}
        self.hist = {}
        for line in (directory / (alphabet + ".txt")).read_text().splitlines():
            tag, *fields = line.split()
            if tag == "L":
                self.leaves[fields[0]] = tuple(map(int, fields[1:]))
            else:
                assert tag == "H" and len(fields) == 15
                self.hist[int(fields[0]), int(fields[1])] = tuple(map(int, fields[2:]))
        assert len(self.hist) == 74*7

    @cache
    def long(self, minimum, marks, t):
        # Every row after 74 is bounded by the row six steps earlier.
        assert 1 <= minimum <= 18
        return max(self.hist[m,marks][6+t] for m in range(minimum,75))

    def exterior(self, a, b, cap, minimum=None, count=None, mark_offset=3):
        """Successful linear factors, using actual dimensions for a short circle."""
        good = set()
        for word, prices in self.leaves.items():
            fixed = word.count("M")
            moving = len(word) - fixed
            quota = moving + word.count("B") + word.count("D")
            width = len(prices)-1
            for e in range(b%3, width+1, 3):
                t = mark_offset + quota - e
                if abs(t)>6:
                    continue
                other = a - (width-e)
                residue = other*e % 3
                if count is None:
                    # The opposite band of the remainder has at least
                    # minimum + (6-fixed) - t sites, hence at least two.
                    assert minimum + 6-fixed-t >= 2
                    toll = 2*residue + 6*(e == 1 and residue != 0)
                    bound = self.long(minimum,6-fixed,t)
                else:
                    rem = count-moving
                    if rem < 1 or other < 0 or b < e:
                        continue
                    toll = 14 if other == e == 1 else 2*residue+6*(min(other,e)==1 and residue!=0)
                    bound = self.hist[rem,6-fixed][6+t]
                # Some short lengths have no companion with this mark count and residue.
                if bound == -999:
                    continue
                if bound < 200 and prices[e] + toll + bound <= cap:
                    good.add(word)
                    break
        return good

    def surviving_edges(self, a, b, cap, mark_offset=3, **length):
        good = self.exterior(a,b,cap,mark_offset=mark_offset,**length)
        good.update(word.translate(DUAL) for word in self.exterior(b,a,cap,mark_offset=6-mark_offset,**length))
        allowed = {""}
        for _ in range(7):
            children = (prefix+c for prefix in allowed for c in self.alphabet + "M")
            allowed = {s for s in children if all(s[j:] not in good for j in range(len(s)))}
        # A failing circle gives a closed walk on its successive six-letter windows.
        edges = allowed
        while edges:
            vertices = {s[:-1] for s in edges} & {s[1:] for s in edges}
            shorter = {s for s in edges if s[:-1] in vertices and s[1:] in vertices}
            if shorter == edges:
                break
            edges = shorter
        return edges


def check(directory):
    abc = Companion(directory,"ABC")
    assert abc.long(8,6,3) == 24 and abc.long(8,5,2) == 21
    assert abc.leaves["B"][2] == -2 and abc.leaves["M"][1] == 0
    # When d>=11, charge 31 always fits. At d=10 either a band is aligned,
    # or b=2 and a=1 modulo three and the single B exterior has zero toll.
    for d in range(10,19):
        for b in range(3):
            a = (b-d)%3
            alpha = a*b%3
            cap = 3*((alpha+d*d//4+4)//3)-alpha
            if a==0 or b==0:
                price = 24
            elif b==2:
                price = 24-2+2*((a-1)*2%3)
            else:
                price = 21+2*a+6
            assert price <= cap
    assert 3*((19*19//4+4)//3)-2 >= 31
    # For m >= 15, removing at most seven letters leaves m_X >= 8.
    for r, expected in enumerate((0,128,159)):
        cap = 24 if r==0 else 23
        edges = abc.surviving_edges(r,r,cap,minimum=8)
        assert len(edges)==expected and all("M" not in s for s in edges)
    small = 0
    for m in range(9,15):
        for nc in range((m-9)//2+1):
            nb = nc+9
            a, b = 3+m+nc, 3+m+nb
            alpha = a*b%3
            cap = 3*((alpha+20+4)//3)-alpha
            assert not abc.surviving_edges(a,b,cap,count=m)
            small += 1
    assert small == 12
    print("ABC with six marked sites meets the diameter cap whenever |#B-#C| >= 9.")

    bcd = Companion(directory,"BCD")
    assert bcd.long(18,6,3) <= 0
    # For m >= 18, the companion retains at least eleven nonmark letters.
    assert not bcd.surviving_edges(1,2,4,minimum=11)
    edges = bcd.surviving_edges(2,2,2,minimum=11)
    assert len(edges)==812 and all("D" not in s for s in edges)
    assert not bcd.surviving_edges(1,1,8,minimum=11)
    # This exterior test alone permits words with both a mark and a quadruple
    # at charge two. The surviving graph does not give a distance lower bound.
    edges = bcd.surviving_edges(1,1,2,minimum=11)
    assert len(edges)==2165 and any("D" in s and "M" in s for s in edges)
    print("BCD, m >= 18: only a=b=1 modulo 3 with |#B-#C|=0 or 3 remains open here.")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        cmd = ["c++","-std=c++17","-O3","-Wall","-Wextra","-Werror"]
        if sys.platform=="darwin":
            sdk = Path(subprocess.check_output(["xcrun","--show-sdk-path"],text=True).strip())
            compiler = sdk.parent.parent/"usr"/"bin"/"clang++"
            cmd[0] = str(compiler) if compiler.is_file() else subprocess.check_output(
                ["xcrun","--find","clang++"],text=True).strip()
            cmd.extend(["-isysroot",str(sdk)])
        binary = directory/"companion"
        subprocess.run(cmd+[str(ROOT/"marked_interval_companion.cpp"),"-o",str(binary)],check=True)
        prices, _ = seed_prices()
        seeds = "".join(f"{s} {e} {c}\n" for (s,e),c in sorted(prices.items()))
        subprocess.run([str(binary),str(directory)],input=seeds,text=True,check=True)
        check(directory)


if __name__=="__main__":
    main()
