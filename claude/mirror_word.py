"""Mirror of a ring word.  A ring word is a list of letters (h; g) in reading order (letter k stands on the left of
letter k-1, g_k = left-movers between them, each right-mover skips the h left-movers just behind it).  The mirror
exchanges left and right: the old left-movers become the right-movers of a ring of type (b, a).  The mirror word
lists, for every old left-mover, h' = number of old right-movers that skip it and g' = number of old right-movers
between it and the next old left-mover in the new reading direction.
usage: mirror_word.py a b count seed      statistics for random tight block-free rings"""
import sys, random
W = "C:/Users/USER/cayley/research/wrapped4/claude_2026_11_20/"


def mirror(w):
    a = len(w)
    # position order: R_(a-1) [g_(a-1) L's] R_(a-2) ... R_0 [g_0 L's]
    seq = []
    for k in range(a - 1, -1, -1):
        seq.append(("R", w[k][0])); seq.extend([("L", 0)] * w[k][1])
    n = len(seq)
    skipped = [0] * n
    for p in range(n):
        if seq[p][0] == "R":
            h = seq[p][1]; cnt = 0; q = p
            while cnt < h:
                q = (q - 1) % n
                if seq[q][0] == "L":
                    skipped[q] += 1; cnt += 1
    # mirror: reverse the positions; the old L's are the new right-movers.  New position order = old order reversed.
    # In the new ring a right-mover (old L) skips the new left-movers (old R's) just behind it in the NEW orientation,
    # that is the old R's just after it in the old orientation: these are exactly the old R's that skip it (they
    # stand on its right in the old order).  The new reading order goes from right to left in the new orientation,
    # which is from left to right in the old one.
    Lpos = [p for p in range(n) if seq[p][0] == "L"]
    out = []
    for i, p in enumerate(Lpos):
        # new letter of this old L: h' = skipped[p]; g' = old R's between it and the previous old L (old order,
        # cyclically): in the new orientation these stand between it and the right-mover on its right.
        prev = Lpos[i - 1]
        gp = ((p - prev) % n or n) - 1
        out.append((skipped[p], gp))
    return out            # in the new reading order (old left to right)


def tight(w):
    a = len(w)
    for k in range(a):
        h, g = w[k]; hp = w[k - 1][0]
        if not (1 <= h <= 2 and 0 <= g <= 2 and g <= hp <= g + h):
            return False
    return True


def valid_ring(w):
    a = len(w)
    return all(w[k - 1][0] <= w[k][1] + w[k][0] for k in range(a))


if __name__ == "__main__":
    a, b, count, seed = map(int, sys.argv[1:5]); rng = random.Random(seed)
    src3 = open(W + "exact3.py", encoding="utf-8").read(); ns3 = {"__name__": "exact3"}; exec(compile(src3, "exact3", "exec"), ns3)
    rr = ns3["ns"]["random_ring"]
    st = {}
    for it in range(count):
        w = rr(a, b, rng)
        m = mirror(w)
        has12 = any(t == (1, 2) for t in w); hasg0 = any(t[1] == 0 for t in w)
        mt = tight(m); mv = valid_ring(m)
        m12 = any(t == (1, 2) for t in m)
        key = ("word has (1;2) and a letter with g = 0" if has12 and hasg0 else "word has (1;2), no g = 0" if has12 else "word without (1;2)",
               "mirror tight" if mt else "mirror not tight", "mirror has (1;2)" if m12 else "mirror without (1;2)", "max h' %d" % max(t[0] for t in m))
        st[key] = st.get(key, 0) + 1
        if it < 3:
            print("word  ", " ".join("%d;%d" % t for t in w)); print("mirror", " ".join("%d;%d" % t for t in m), "valid ring" if mv else "NOT a valid ring word")
    for k in sorted(st):
        print("%5d  %s" % (st[k], " | ".join(k)))
