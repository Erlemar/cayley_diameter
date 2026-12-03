"""Transport affine sorting words through downward transpositions of inverted labels."""

from collections import Counter
from random import Random

from wrapped4_bridge import apply_affine, compatible_word, source_from_code
from wrapped4_contract_triples import value
from wrapped4_general import insert_left, minimum_lift, outgoing_counts, shifted
from wrapped4_one_residue import above, mixed_layer, paid_before_last, templates


# One six-site window. In the middle four sites, swap the pivot with its
# neighbor at the indicated distance, then perform the indicated original turn.
PATCH = {
    (1,1): (-1,-2,1,1), (1,2): (-1,3,1,-3), (1,3): (3,3,-2,-3),
    (-1,1): (3,2,3,3), (-1,2): (-1,3,1,-3), (-1,3): (1,1,2,1),
}


def repair(lift, word, large, small):
    """Swap the specified translates of an inverted pair and sort the result."""
    n = len(lift)
    if n < 6 or large <= small or (large-small) % n == 0:
        raise ValueError("Use an inverted pair belonging to distinct residue labels")
    swapped = [v+small-large if (v-large) % n == 0 else
               v+large-small if (v-small) % n == 0 else v for v in lift]
    state = list(lift)
    for j,letter in enumerate(word):
        start = abs(letter)-1
        sign = 1 if letter > 0 else -1
        pivot = start if sign > 0 else start+3
        a = value(state,pivot)
        for distance in (1,2,3):
            b = value(state,pivot+sign*distance)
            if ((a-large) % n == 0 and a-large == b-small or
                (b-large) % n == 0 and b-large == a-small):
                replacement = list(shifted(PATCH[sign,distance],start-1,n))
                return swapped,word[:j]+replacement+word[j+1:]
        state = apply_affine(state,[letter])
    raise ValueError("The word contains no crossing of the specified integer pair")


def decrease(lift, word, i):
    """Reduce the outgoing count at site i by one, keeping all others unchanged."""
    n = len(lift)
    x = lift[i]
    least_displacement = min(v-j for j,v in enumerate(lift))
    candidates = (value(lift,j) for j in range(i+1,x-least_displacement))
    y = max((v for v in candidates if v < x),default=None)
    if y is None:
        raise ValueError("Cannot reduce a zero outgoing count")
    return repair(lift,word,x,y)


def rounded_word(code):
    """Sort an arbitrary nonnegative code with three zeros by rounding and repairs."""
    if len(code) < 6 or code.count(0) < 3 or min(code) < 0:
        raise ValueError("Need six sites and three zero rows")
    rounded = [3*((v+2)//3) for v in code]
    lift = source_from_code(rounded)
    word,stages = compatible_word(rounded,templates())
    for i,(high,low) in enumerate(zip(rounded,code)):
        for _ in range(high-low):
            lift,word = decrease(lift,word,i)
    return lift,word,stages


def minimum_word(code):
    """Return a fixed-affine word and an explicit threefold length allowance."""
    n,z = len(code),code.count(0)
    if n < 12 or not z or min(code) < 0:
        raise ValueError("Expected a minimum affine code of period at least twelve")
    if z >= 3:
        _,word,_ = rounded_word(code)
        units = sum((-v) % 3 for v in code)
        return word,10*units+6*(1+paid_before_last(n,z))
    if z == 1:
        if max(code) != 1:
            raise ValueError("A minimum lift with just one zero has maximum one")
        return insert_left(code.index(0)-n+1,n-1,n),14
    special = next(i for i,v in enumerate(code) if v in (1,2))
    raised = [3*((v+2)//3) for v in code]
    raised[special] = code[special]
    first = mixed_layer([min(v,3) for v in raised])
    last,_ = compatible_word(above(raised,3),templates())
    lift = source_from_code(raised)
    word = first+last
    for i,(high,low) in enumerate(zip(raised,code)):
        for _ in range(high-low):
            lift,word = decrease(lift,word,i)
    units = sum((-v) % 3 for v in code)
    return word,10*units+30+6*paid_before_last(n,3)


def verify():
    for (sign,distance),word in PATCH.items():
        sample = list(range(6))
        i = 1 if sign > 0 else 4
        j = i+sign*distance
        sample[i],sample[j] = sample[j],sample[i]
        assert apply_affine(sample,[2*sign]) == apply_affine(range(6),word)
    rng = Random(108853)
    counts = Counter()
    for n in range(6,52):
        for _ in range(12):
            code = [rng.randrange(2*n+1) for _ in range(n)]
            for i in rng.sample(range(n),rng.randint(3,max(3,n//2))):
                code[i] = 0
            original,word,stages = rounded_word(code)
            assert original == source_from_code(code)
            assert outgoing_counts(original) == code
            assert apply_affine(original,word) == list(range(n))
            units = sum((-v) % 3 for v in code)
            assert 3*len(word) == sum(code)+10*units+3*sum(extra for _,extra in stages)
            counts['words'] += 1
            counts['turns'] += len(word)
            counts['repairs'] += units
    for n in range(12,47):
        p = list(range(n))
        for trial in range(9):
            if trial < 4:
                w = source_from_code([1]*trial+[0]+[1]*(n-trial-1))
            elif trial < 7:
                k = n//2
                p = list(range(k-1,-1,-1))+list(range(n-1,k-1,-1))
                if trial == 5:
                    p = [-p[-i % n] % n for i in range(n)]
                w = minimum_lift(p)
            else:
                rng.shuffle(p)
                w = minimum_lift(p)
            code = outgoing_counts(w)
            word,price = minimum_word(code)
            assert apply_affine(w,word) == list(range(n))
            assert 3*len(word) <= sum(code)+price
            counts['minimum words'] += 1
            counts['minimum turns'] += len(word)
    print(dict(counts))


if __name__ == "__main__":
    verify()
