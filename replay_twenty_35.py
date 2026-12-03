"""Cold reconstruction of the twenty-site cap-35 cover from the base route tables.

Create the seven child, gathering, ordered and routing tables using the first
commands in twenty_certificate.txt. This monotone replay runs the lower caps
first so their strongest conclusions are available at every higher-cap step.
"""

import argparse
from pathlib import Path
import subprocess


def replay(binary, tables, threads):
    def run(action, cap, *args):
        subprocess.run([binary, action, str(tables), str(cap), *map(str,args)], check=True)

    for offset in range(7):
        run("conditional",offset)
    run("conditional-audit",10000)
    run("nine-audit",10000)
    current = {}
    stage = {33:0,34:0,35:0}

    def begin(cap, passes):
        run("language",cap,threads,passes)
        current[cap] = "language"

    def output(cap):
        stage[cap] += 1
        # The input is read before the other alternating work file is saved.
        return f"replay35_{stage[cap] % 2}"

    def refine(cap, rounds=8):
        dest = output(cap)
        run("refine",cap,rounds,threads,current[cap],dest)
        current[cap] = dest

    def classes(cap, tail, ordered=False):
        dest = output(cap)
        flags = ["ordered","dual"] if ordered else ["dual"]
        run("classes",cap,tail,threads,current[cap],dest,*flags)
        current[cap] = dest

    def neighbors(cap):
        for mode in ("neighbors","extensions"):
            dest = output(cap)
            run(mode,cap,current[cap],current[cap-1],dest,threads)
            current[cap] = dest
            refine(cap)

    def nine(cap):
        dest = output(cap)
        run("nine",cap,current[cap],current[cap-1],dest,6,threads,"square")
        current[cap] = dest
        refine(cap)

    begin(33,0)
    classes(33,11)
    classes(33,280,ordered=True)
    refine(33)

    begin(34,0)
    classes(34,11)
    classes(34,280)
    refine(34)
    classes(34,1055)
    classes(34,280,ordered=True)
    refine(34)
    neighbors(34)
    classes(34,1055,ordered=True)
    refine(34)
    neighbors(34)
    classes(34,12951,ordered=True)
    refine(34)
    nine(34)

    begin(35,2)
    neighbors(35)
    classes(35,280,ordered=True)
    refine(35)
    classes(35,12951)
    refine(35)
    neighbors(35)
    nine(35)
    nine(35)
    classes(35,61818)
    refine(35)
    classes(35,1055,ordered=True)
    nine(35)
    classes(35,222502)
    refine(35)
    nine(35)
    nine(35)
    classes(35,1974833)
    nine(35)
    nine(35)
    classes(35,5152167)
    refine(35)
    nine(35)
    classes(35,9916435)
    refine(35)
    run("cover",35,threads,-1,current[35])
    run("csp",35,threads,2,current[35])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("tables",type=Path)
    parser.add_argument("--threads",type=int,default=6)
    args = parser.parse_args()
    replay(str(args.binary.resolve()),args.tables.resolve(),args.threads)
