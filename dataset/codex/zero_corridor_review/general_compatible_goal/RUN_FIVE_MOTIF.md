# An all-height nine-cell run-five motif

For any degree-zero compatible source of period `n>=9`, the code

`(M,M,M,M,M,0,0,M,0)`, positive `M=0 mod3`,

has a full word of waste six, with arbitrary compatible code outside.
The identity was derived by root and independently checked here.

The prefix `L_2 R_5 L_2 L_4` has changes
`-3,-1,-1,-3`, waste four, and exact code output

`(M,M,1,0,0,M-3,M-3,M,M-3)`.

The first five cells now have the residue-one terminal shape
`(M,M,1,0,0)`. Use `L_0 R_1 R_1`, with changes `-3,-1,-3`
and waste two. It only needs those two following zeros; no initial
three-zero packet is assumed. Its output is

`(0,0,0,M-3,M-3,M-3,M-3,M,M-3)`.

Every code is compatible and the first three cells form a packet.
The perfect finisher closes the entire lift without further waste.
All identities hold at `M=3`, when the five `M-3` entries vanish,
and at every larger compatible height. Each window has distinct
cyclic cells at `n>=9`.

`run_five_motif.py::run_five_word(w,start=0)` returns the complete
literal affine word. The independent report is
`run_five_motif_verification.json`.

This adds a generic all-height motif to the gathering vocabulary.
It does not assert coverage of every compatible source.
