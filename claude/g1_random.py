"""Random rings of the family "every gap is 1": h in {1,2}^a with even sum, a divisible by 3.
Prints rings "h0 1 h1 1 ...".   usage: g1_random.py a count seed"""
import random, sys
a = int(sys.argv[1]); count = int(sys.argv[2]); rng = random.Random(int(sys.argv[3]))
n = 0
while n < count:
    h = [rng.choice((1, 2)) for _ in range(a)]
    if sum(h) % 2:
        continue
    print(" ".join("%d 1" % x for x in h)); n += 1
