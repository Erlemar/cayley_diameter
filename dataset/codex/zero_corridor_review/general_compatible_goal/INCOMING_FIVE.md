# Every minimum compatible source with incoming at most five has waste at most six

Let `w` be a degree-zero affine permutation of period `n>=6`, with
minimum displacement range at most `n`, all outgoing codes divisible
by three, and maximum incoming code at most five. Then

\[
J(w)\le\ell(w)/3+2.
\]

The initial positive heights are unrestricted. This theorem extends
the reviewed incoming-four result; it does not prove the general
incoming-unbounded compatible theorem or the diameter upper bound.

## Normalize the right jumps

An initial zero packet sorts perfectly. Otherwise make perfect right
jumps while they exist. They preserve compatibility and minimum
range and do not increase incoming capacity. In their terminal form
each maximum-code cell has another maximum within the next three
cells. Maximum incoming five therefore gives `M<=10`; compatibility
leaves `M=3,6,9`.

At `M=9`, the normalized quotient incoming bound is
`floor((10-9+1)/3)=0`, so the source is binary `{0,9}`. Its positive/
zero ratio is at most `5/9<1`. Packet-free code has no adjacent zero
gap counts. If no isolated positive preceded a double zero, pairing
each zero gap with its preceding gap at least two would force ratio
at least one. Thus `(0,9,0,0,9)` occurs and the ordered pair compiler
sorts with waste six.

At `M=6`, the complete normalized mixed theorem is
`NORMALIZED_M6_INCOMING_FIVE.md`. It covers every layout, including
long runs and arbitrary quotient-star counts.

## Complete the binary height-three case

List its zero tokens in cyclic order and let `h_j` count positives
between zero `j` and zero `j+1`. Every positive code is three and
inverts the first three zeros to its right, so incoming capacity is
exactly the maximum of the three-gap sums. Thus

`h_{j-1}+h_j+h_{j+1}<=5`.

There are no adjacent empty gaps without a zero packet.
A gap at least five would force two following empty gaps and hence
a packet. Therefore all positive runs have length at most four.

If a four-gap has a preceding empty gap, that empty gap's predecessor
must be one: the three-gap bound gives at most one, while packet
absence gives at least one. The old `(0,3,0,0,3)` pair seed occurs.
Otherwise the four-gap's following gap is empty, and the next gap
is exactly one. This gives the eight-cell source motif

`(0,3,3,3,3,0,0,3)`.

Its prefix `R_4 L_1 L_2` has waste two and creates a zero packet and
the active five-cell core `(1,1,1,4,1)`. The protected shared-packet
closure `L_1 R_4 R_1 L_0` has waste four. The full source word has
waste six. This closes the `(4,0,1)` family that refuted the earlier
stronger inference that every four-gap gives the old pair seed.

For a three-gap with an empty neighbor, the positive run length
three is adjacent to a double zero, and the entire binary source
has the perfect run word. Otherwise both neighboring gaps are one.
Its next-next gap is at most one. If that is zero, the old pair seed
occurs; if it is one, the source contains

`(0,3,3,3,0,3,0,3,0)`.

The independently reviewed `P311` prefix `L_1 R_5 L_2` has waste
two and creates the protected six-cell core `(1,1,1,4,0,1)` and a
zero packet. After its backwards compatible sweep, the closure at
core offsets `L_2 R_4 R_2 L_0` has waste four. The complete word
has waste six, with arbitrary compatible outside heights.

If no run has size three or four, the complete binary run-two
grammar supplies the word. These alternatives exhaust all cyclic
zero-gap words of incoming capacity five.

## The eight-cell P311 boundary

The nine-cell motif compiler needs nine distinct cells. At period
eight, an incoming-five minimum height-three source has exactly
three zeros and five positives. The sole unhandled cyclic gap type
above is `(3,1,1)`, with code `(0,3,3,3,0,3,0,3)`.

For its unique degree-zero source
`(-5,4,5,6,-1,8,1,10)`, the explicit word

`R_1 R_2 L_3 R_1 R_7 R_5 L_3`

has drops `+1,-1,-3,-3,-3,-3,-3` and reaches affine identity.
It has waste six. A cyclic translate conjugates all starts by its
anchor. Periods six and seven already belong to the incoming-four
domain by minimum range, so no small-period gap remains.

## Concrete implementation and dependencies

`incoming_five_sorter.py` exports `incoming_five_word(w)`. It checks
the full theorem hypotheses, constructs a perfect right prefix, and
selects one literal terminal word. It replays/checks the whole fixed
affine endpoint. The incoming-four, mixed-M6, pair and core modules
are local checked dependencies.

The `P311` dependency is read-only team code:
`../../general_induction_goal/strict_source_goal/periodic_incoming_five.py`,
function `incoming_five_motif_word(w,start)`. Its independent report
checks 119 complete words, 5,849 literal moves, 483 wrapped moves,
arbitrary compatible outside codes and all `P311^k`, `k=2..30`.

`verify_incoming_five_sorter.py` independently reconstructs/replays
every tested source, including all minimum binary cyclic classes
of incoming at most five from period six through sixteen, mixed
normal forms, arbitrary initial heights, both height-three periodic
families and the explicit eight-cell boundary. The mathematical
case split above supplies the theorem's all-size coverage; finite
checks are implementation guards.

The completed assembled audit checks 4,708 minimum sources, including
all 4,640 binary cyclic classes in its incoming-five domain from
period six through sixteen. It replays 31,662 literal moves and
9,477 wrapped moves, exercises every terminal compiler, and includes
initial maximum code 90. The report is
`incoming_five_sorter_verification.json`, with source/word examples
in `incoming_five_sorter_examples.json`.

The remaining general compatible-source obligation lies above
incoming five, with the additional all-height normalized star-capacity
strip handled separately. No universal completion is claimed.
