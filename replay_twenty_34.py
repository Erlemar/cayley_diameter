"""Reconstruct the twenty-site diameter certificate from the audited base routes.

For a full proof, run the base commands in twenty_certificate.txt and then
run this program with no mode flag. With --final-only it verifies the shipped
window table and repeats both final enumerations, reusing the base routes.
Intermediate tables are large. Use a separate working directory for a cold run.
"""

import argparse
import gzip
import hashlib
from pathlib import Path
import re
import subprocess
import tempfile

FINAL = "earlynineninecore"
REFERENCE_HASH = "01e22af4de8eaed2bdb3776578b9e3bbe0e62f0e5846c0c0f8c0116889a8a4a9"
REFERENCE_SIZE = 1562803200
REFERENCE_COUNTS = (1873076, 146858005)
# The stages below are topologically ordered. T is the number of worker threads.
# Joined samples choose candidate route pairs; the full lists certify exclusions.
STAGES = """
language 34 T 0
classes 34 11 T language tiny
classes 34 280 T tiny low
refine 34 1 T low lowcore
classes 34 1055 T lowcore medium
classes 34 280 T lowcore exactlow ordered
merge 34 medium 34 exactlow joint
refine 34 2 T joint jointcore
classes 34 12951 T jointcore second
language 33 T 0
classes 33 11 T language tiny
neighbors 34 jointcore tiny lower T
extensions 34 lower tiny lowerext T
refine 34 2 T lowerext lowercore
classes 33 280 T tiny low
classes 34 1055 T lowercore deep2 ordered dual
refine 34 3 T deep2 deepcore
refine 33 2 T low lowcore
neighbors 34 lowercore lowcore neighbors2 T
extensions 34 neighbors2 lowcore ext2 T
merge 34 ext2 34 deepcore combined2
refine 34 4 T combined2 joined2
merge 34 second 34 joined2 fullsecond
refine 34 4 T fullsecond fullsecondcore
classes 34 61818 T fullsecondcore third dual
refine 34 6 T third thirdcore
nine 34 thirdcore lowcore thirdnine 4 T square
refine 34 6 T thirdnine thirdninecore
classes 34 222502 T thirdninecore fourth dual
refine 34 8 T fourth fourthcore
nine 34 fourthcore lowcore fourthnine 5 T square
refine 34 8 T fourthnine fourthninecore
classes 34 61818 T fourthninecore ordered4 dual ordered
refine 34 8 T ordered4 ordered4core
nine 34 ordered4core lowcore ordered4nine 5 T square
refine 34 8 T ordered4nine ordered4ninecore
classes 34 222502 T ordered4ninecore orderfourb dual ordered
joined 34 1974833 15000 50000 120 T ordered4ninecore firstjoined
refine 34 1 T firstjoined firstjoinedcore
nine 34 firstjoinedcore lowcore firstjoinednine 5 T square
refine 34 1 T firstjoinednine firstjoinedninecore
joined 34 1974833 40000 250000 1600 T firstjoinedninecore widerjoined
refine 34 6 T widerjoined widerjoinedcore
nine 34 widerjoinedcore lowcore widerjoinednine 5 T square
refine 34 6 T widerjoinednine widerjoinedninecore
merge 34 orderfourb 34 widerjoinedninecore mergedfive
refine 34 7 T mergedfive mergedfivecore
nine 34 mergedfivecore lowcore mergedfivenine 6 T square
refine 34 6 T mergedfivenine mergedfiveninecore
classes 34 805159 T mergedfiveninecore earlyfive dual ordered inverse-prefixes
refine 34 10 T earlyfive earlyfivecore
nine 34 earlyfivecore lowcore earlyfivenine 6 T square
refine 34 7 T earlyfivenine earlyfiveninecore
classes 34 1974833 T earlyfiveninecore earlysix dual ordered inverse-prefixes
refine 34 24 T earlysix earlysixcore
nine 34 earlysixcore lowcore earlysixnine 8 T square
refine 34 24 T earlysixnine earlysixninecore
classes 34 5152167 T earlysixninecore earlyseven ordered dual inverse-prefixes
refine 34 28 T earlyseven earlysevencore
nine 34 earlysevencore lowcore earlysevennine 8 T square
refine 34 28 T earlysevennine earlysevenninecore
classes 34 9916435 T earlysevenninecore earlyeight ordered dual inverse-prefixes
refine 34 28 T earlyeight earlyeightcore
nine 34 earlyeightcore lowcore earlyeightnine 8 T square
refine 34 28 T earlyeightnine earlyeightninecore
classes 34 20746989 T earlyeightninecore earlynine ordered dual inverse-prefixes
refine 34 28 T earlynine earlyninecore
nine 34 earlyninecore lowcore earlyninenine 8 T square
refine 34 28 T earlyninenine earlynineninecore
"""


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(4 << 20), b""):
            result.update(block)
    return result.hexdigest()


def load_reference(tables):
    name = f"w4_twenty_{FINAL}_34.bin"
    dest = tables / name
    if dest.exists():
        if dest.stat().st_size != REFERENCE_SIZE or digest(dest) != REFERENCE_HASH:
            raise ValueError(f"Different existing window table at {dest}")
        return
    archive = Path(__file__).with_name("twenty_cap34_windows.bin.gz")
    with tempfile.NamedTemporaryFile(dir=tables, delete=False) as tmp:
        part = Path(tmp.name)
    try:
        with gzip.open(archive, "rb") as src, part.open("wb") as out:
            for block in iter(lambda: src.read(4 << 20), b""):
                out.write(block)
        if part.stat().st_size != REFERENCE_SIZE or digest(part) != REFERENCE_HASH:
            raise ValueError("Damaged window table")
        # Concurrent replays write the same verified file.
        part.replace(dest)
    finally:
        part.unlink(missing_ok=True)


def traversal(binary, tables, action, threads):
    mode = "-1" if action == "cover" else "2"
    output = subprocess.check_output(
        [binary, action, tables, "34", str(threads), mode, FINAL], text=True
    )
    print(output, end="", flush=True)
    match = re.search(r"orbits (\d+) orbit sum (\d+) unresolved (\d+)", output)
    if not match or int(match[3]):
        raise RuntimeError(f"Incomplete {action} traversal")
    return int(match[1]), int(match[2])


def replay(binary, tables, threads, final_only):
    def run(action, *args):
        print(action, *args, flush=True)
        subprocess.run([binary, action, tables, *map(str, args)], check=True)

    if final_only:
        load_reference(tables)
    else:
        run("raw", 0)
        for offset in range(7):
            run("conditional", offset)
        run("conditional-audit", 10000)
        run("nine-audit", 10000)
        for line in STAGES.strip().splitlines():
            action, *arguments = line.split()
            run(action, *(threads if arg == "T" else arg for arg in arguments))
    counts = traversal(binary, tables, "cover", threads)
    if traversal(binary, tables, "csp", threads) != counts:
        raise RuntimeError("The two traversals disagree")
    if final_only and counts != REFERENCE_COUNTS:
        raise RuntimeError("Compressed reference traversal differs")
    print("Verified the cap of 33 for odd inputs and 34 for all inputs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("--threads", type=int, choices=range(1,33), default=6, metavar="1..32")
    parser.add_argument("--final-only", action="store_true")
    args = parser.parse_args()
    replay(args.binary.resolve(), args.tables.resolve(), args.threads, args.final_only)
