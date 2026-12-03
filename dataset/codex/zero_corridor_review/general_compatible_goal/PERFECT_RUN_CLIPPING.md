# A zero-cost general compatible reduction from a support run

Let `w` be an arbitrary degree-zero compatible affine lift, and mark
its positive outgoing codes by `R` and its zeros by `Z`. Suppose its
support has a maximal positive run of length `3k`, `k>=1`, with at
least two consecutive zeros immediately before or immediately after
that run. At least one zero is also present on the other side.

Then the height-three clipping factor `v_3` has a perfect four-cycle
word of length `p`, where `p` is the number of positive entries of
`w`. Applying that word to `w` is also perfect and gives the exact
compatible remainder

\[
c_i(w_3)=\max(c_{i-3}(w)-3,0).
\]

Its maximum code drops by three. A minimum source remains minimum.
This is an all-height reduction under a support criterion; it is not
universal compatible-source coverage.

## Perfectly sorting the binary factor

The factor has code three on every `R` and zero on every `Z`.
A left jump across three positive entries and a zero moves that
zero three cells left and decrements each positive code by one.

If the double zero precedes the run, move its right-hand bounding
zero backwards through the `3k` heads with `k` perfect left jumps.
It joins the double zero and creates a packet of three zeros. The
protected `3k`-cell block now consists entirely of code two.

If the double zero follows the run, move both following zeros
backwards through the block, using `2k` perfect left jumps. They
join its preceding zero and create the packet. The protected block
now consists entirely of code one.

In either case, move the packet backwards around the complementary
arc while protecting the block. Each outside code-three head makes
one perfect right jump across the packet and vanishes; a zero
predecessor just shifts its designation. The packet ends immediately
after the protected block.

A full single-zero left pass through a `3k`-cell positive block uses
`k` perfect jumps, from its rightmost triple to its leftmost triple.
Use two such passes on a code-two block, or one on a code-one block.
All protected entries then vanish. Every outside entry has already
vanished, so the literal affine endpoint is identity.

The block costs `3k` perfect moves in total, regardless of which
neighbor supplied the double zero. The complement costs `p-3k`
perfect moves. Thus the binary word has exactly `p` moves.

## Why the same word is perfect at arbitrary heights

The clipping theorem proves
`ell(w)=ell(v_3)+ell(w_3)` and identifies the position action of any
word sorting `v_3` as `v_3^{-1}`. The word above has `p=ell(v_3)/3`
moves. Its endpoint on `w` is exactly `w_3`, so the sum of its length
changes is `-ell(v_3)=-3p`.

Each four-cycle changes affine length by at least minus three.
Therefore every one of these `p` moves has drop exactly three on
`w` too. No comparison-order assumption on the arbitrary positive
heights is needed. The reduction preserves the chosen fixed lift
and minimum range.

`perfect_run_clipping.py` exports
`binary_run_word(code,start,length)` and
`perfect_run_clipping(w,start,length)`.
The latter returns an explicit perfect prefix and its actual affine
remainder, rather than asserting that a closed binary word lifts
under a change of period.

The independent audit checks 120 explicit prefixes, including
arbitrary mixed positive heights, with 2,070 literal moves and 213
wrapped moves. Sixty sources satisfy minimum range. Both double-zero
sides are covered, through run length 36 and period 49. The report is
`perfect_run_clipping_verification.json`.

## Why a long positive run alone does not suffice

For every `n>=10` with `3` not dividing `n`, put zeros at cells
`0,3,6` and code three at every other cell. This is a minimum lift
of the physical rotation by three: its displacements are `3` on
positive cells and `-(n-3)` on zero cells. Its affine length is
`3(n-3)` and its displacement range is exactly `n`.

It has a positive run of length `n-7`, but no perfect fixed-lift
word. Every inversion is from an original positive token to an
original zero token. Before the first perfect right jump, the only
possible perfect moves are left jumps of original zeros; a positive
token has incoming zero, and a zero token has outgoing zero.

Each zero has incoming code `n-3`, so it can make at most
`floor((n-3)/3)` such left jumps. Its possible locations before the
first right jump are

`z-3a mod n`, `z in {0,3,6}`, `0<=a<=floor((n-3)/3)`.

Their union contains `0,3,6` and some locations congruent to `n`
modulo three, beginning at four or five. It contains no three
consecutive cyclic cells. Yet a perfect right jump of a code-three
original positive token must cross all three original zero tokens.
So there can be no first perfect right jump.

A word consisting only of perfect left jumps also cannot sort:
it decreases each original zero's incoming count only in multiples
of three, whereas `n-3` is not divisible by three. This proves the
obstruction for all such periods.

This is a failure of the stronger perfect-factor hypothesis, not a
counterexample to waste six or to physical diameter. The physical
rotation can choose a different minimum lift with a zero packet.
The original universal fixed-lift waste-six target remains open.
