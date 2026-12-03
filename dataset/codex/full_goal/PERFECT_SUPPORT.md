# Perfect support reductions with one shared packet

These are general affine word lemmas. They do not supply a packet or
an admissible support pattern for every compatible source.

## Two consecutive divisible support gaps

Let a degree-zero compatible affine source have three consecutive zero
vertices, with positive support-run lengths a and b between them.
Assume a,b are nonnegative multiples of three, a+b>=3, and their displayed
span a+b+3 consists of distinct cells. Then the height-three clipping
factor has a perfect word; substituting it lowers every positive height
by three, with the usual cyclic shift, and spends zero waste.

For the binary factor, write the displayed code as
`Z R^a Z R^b Z`, with R=3. Move the middle zero left through a heads,
using a/3 perfect left jumps. Then move the right zero left through
all a+b heads, using (a+b)/3 perfect left jumps. This gives a zero
triple followed by the protected block `1^a 2^b`.

Sweep that packet backwards around the compatible complementary arc;
every outside head of code three vanishes in one perfect right jump.
The packet reaches the block's right. One complete left pass through
the block clears the a-part and lowers the b-part to one. A second
left pass through just the b-part clears it. Each block length is
three-divisible, so every pass uses only perfect four-cell jumps.

The two gathering passes cost (2a+b)/3, the closing passes cost
(a+2b)/3, and the complement costs p-a-b, where p is the number of
original positive entries. The total is p=ell(factor)/3.

The proved clipping factorization makes the substituted endpoint
`c_i'=max(c_(i-3)-3,0)` at arbitrary compatible heights. Its length drop
is exactly 3p; since every move drops length by at most three, every
substituted move is perfect. Minimum displacement range, when assumed,
is preserved. This extends the earlier single-run/double-zero criterion.

## Arbitrarily many uniform charged blocks

Let a degree-zero affine source have disjoint protected positive blocks
of lengths 3k and uniform heights h, with arbitrary h>=1. Assume every
complement code is divisible by three, and an actual disjoint zero
triple is available. Then the entire chosen lift sorts perfectly.

Move the packet backwards through the complement until its predecessor
is the tail of a protected block. A complete zero-left pass through
that block decrements every height by one and shifts the block one cell
right. If h>3, three such passes lower h by three, shift the block by
three, and restore the packet at the old block start. The shifted block
uses the previous packet cells, so it remains disjoint from every other
protected block.

If h is one, two or three, perform h passes. The block vanishes, and
its length at least three supplies a new packet at its old start.
Remove its protection. Repeat with whichever block the backwards
packet next encounters. All actual jumps are perfect; every block
event strictly decreases total affine length, so the procedure terminates.
Finally all codes are compatible with a packet, and the perfect right
finisher reaches affine identity. The full move count is ell(source)/3.

The construction works for adjacent protected blocks, arbitrary cyclic
cuts, different heights, and any number of blocks. No global minimum
assumption is needed for the affine identity. If the initial range is
at most n, all intermediate perfect moves preserve that condition.

## Implementations and evidence

`perfect_support.py` exports `perfect_two_gap_clipping` and
`uniform_blocks_word`. Every move is checked against both its local code
update and the actual affine rotation; endpoints are checked literally.
The independent verifier uses separate periodic inversion counts and
four-cell rotations, and verifies the exact clipped remainder or identity.

`perfect_support_verification.json` records 120 two-gap prefixes and
96 complete multiblock words, 6,712 literal moves, 731 wrapped moves and
96 minimum-source checks. Arbitrary mixed outside heights and up to four
uniform blocks of varying heights are exercised. These checks guard the
implementation; the arguments above establish the unbounded quantifiers.

General binary and compatible support coverage remains open.
