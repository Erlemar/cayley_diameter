# The run-four branch has an eight-cell waste-six motif

For any degree-zero compatible source, period `n>=8`, the eight
consecutive outgoing codes

`(0,3,3,3,3,0,0,3)`

have a complete fixed-lift word of waste six. All outside codes may
be arbitrary nonnegative multiples of three. No minimum assumption
is needed for the word theorem.

Relative to the first displayed cell, the prefix `R_4 L_1 L_2`
has drops `-1,-3,-3` and waste two. Its exact code output is

`(0,0,0,1,1,1,4,1)`.

Protect the five active cells `(1,1,1,4,1)` and move the zero packet
backwards through the compatible complement until it is immediately
on their right. Each positive predecessor makes the perfect packet
jump; a zero shifts its designation without a move.

For a more general five-cell core `(1,1,1,H,1)`, `H>=4=1 mod3`,
and a disjoint right-hand zero packet, the terminal word

`L_1 R_4 R_1 L_0`

has drops `+1,-3,-3,-3`, total waste four. Its output on the eight
cells consisting of the core and packet is

`(0,0,0,0,0,0,0,H-4)`.

The exact intermediate output after `L_1` is
`(1,3,1,1,H-1,0,0,0)`. The right jump at offset four perfectly
advances the compatible code `H-1` across the packet. The jump at
one converts `(3,1,1,0)` to `(1,1,0,0)`, and the final left jump
kills `(1,1,1,0)` perfectly. A zero packet survives at the front,
and every outgoing code is compatible. The perfect finisher closes
the whole affine word with no additional waste.

The active core has length five, not six: its following zero belongs
to the packet. Consequently the source motif and compiler are valid
at period eight, including the cyclic endpoint at its first cell.
Adding an unnecessary sixth protected cell would incorrectly rule
out that period.

For code `(0,3,3,3,3,0,0,3)^k`, `k>=1`, the source length is `15k`
and the explicit word has `5k+2` moves. This is a word-length formula,
not a claim of physical or fixed-lift optimality for every `k`.

Implementation: `incoming_five_run_four.py` exports
`five_core_word(w,core,packet)` and
`incoming_five_run_four_word(w,start=0)`.

This closes the static zero-gap pattern `(4,0,1)` missed by the
incorrect stronger inference that every four-positive run forces
the old `1 -> 0` pair seed. When a four-gap has a preceding zero,
its previous gap is indeed one and that old pair seed applies.
Otherwise the outgoing-four gap is followed by `0,1`, giving this
eight-cell motif. Combined with the separately proved `P311` nine-cell
motif and the reviewed incoming-four/M6 reductions, it completes the
normal-form cases needed for the incoming-five theorem.

The universal incoming-unbounded compatible source theorem remains
open. The local kernel above has no such unrestricted coverage claim.

The completed independent audit replays 71 words (50 variable-header
cores, 12 source motifs, and nine periodic instances), 2,056 literal
moves and 319 wrapped moves. Report:
`incoming_five_run_four_verification.json`.
