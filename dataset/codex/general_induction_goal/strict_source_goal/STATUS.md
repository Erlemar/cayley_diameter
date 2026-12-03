# Strict-source branch: completed interfaces and remaining compiler

The full arbitrary-input diameter goal remains active. No actual
`D(n)` counterexample was found, and no universal strict-source
four-cycle compiler has been proved.

## General proved interfaces

- Maximum-row deletion of a strict minimum source has quotient
  displacement range `[1-r,M-1]`, width at most `m-2`, incoming
  maximum at most `r-1`, and exact deficit `q=Mr-E_c>=M`.
- Ordinary inflation of the child has length `E_c+2I`, where
  `I=sum gap_i K_i` is its flux across the removed vertices.
  The factorization `w=B composed U` is exact, but sorting the
  factors independently spends the additional `2I` crossings.
  A high-length 20-cell example proves that this can exceed the
  actual diameter cap even though the parent sorts perfectly.
- Every reduced adjacent child word has a joint parent expansion
  using only inversions: move its lower marker left through the
  intervening headers and its higher neighbor. Header incoming
  zero is preserved. The exact parent prefix length is `E_c+L`,
  leaving an ordered two-class source of length `pM-L`.
- One perfect child right four-cell move has a zero-waste parent
  compiler for every one of the 27 internal gap-residue profiles,
  when its preceding gap supplies at most six dominating headers.
  Unwrapped padding gives an exact order-preserving word.
- The independent incoming-four compatible proof passes audit.
  Its packing argument also gives the general normalized-child
  incoming contraction `a_child<=floor((2a-M+1)/3)`.
- A compatible nine-cell motif `(0,3,3,3,0,3,0,3,0)` has a shared
  packet word of waste six with arbitrary compatible outside
  heights. It gives the five-perfect-move eight-cell stream and
  an explicit all-k `5k+2` word for the incoming-five periodic
  sources `(0,3,3,3,0,3,0,3)^k`, `k>=2`.

Proofs are in `MAXIMUM_ROW_COMPILER_INTERFACE.md`,
`JOINT_REDUCED_ADJACENT_COMPILER.md`, `PADDED_RIGHT_COMPILER.md`
and `THIN_INCOMING_REVIEW.md`.
The new motif/stream proof is `PERIODIC_INCOMING_FIVE.md`; its
public APIs are in `periodic_incoming_five.py`.

## Exact obstructions and positive gates

The stronger rectangle-area fixed-source bound `W<=q+4` is false
in the already solved low-length region. At n9, the strict source
`(-7,1,3,4,5,6,7,8,9)` has `E7,q1` but fixed distance five and
waste eight. A complete affine radius-three ball of 3,709 states
excludes the proposed three-move cap. Its physical permutation
has a checked three-move word of lift length nine; the actual
diameter bound holds. See `RECTANGLE_BOUND_COUNTEREXAMPLE.md`.

The actual-cap branch uses `D(n)` with permutation parity, and
focuses on `E>=n,n>=15` after the established bases. The gates
are finite evidence, not general coverage:

- n9/11..14: 797 highest-length cyclic binary layouts and 600
  sampled mixed ordinal sources, all found within the stronger
  near-central cap; 18,495 replayed moves.
- n15: 429 cyclic binary layouts and 429 cyclic noncrossing
  matching sources with one maximum vertex, all length 49 and
  deficit seven, all found within the actual odd cap 19.
- Alternating strict sources: n16 has a checked 22-word; n20 a
  checked 32-word of waste six; n22 a checked 40-word at its
  actual even cap 40.
- n24 at fixed cap48 remains unresolved: the unpruned search
  capped at10M states; the valid bucket/symmetry search capped
  at5M. The physical permutation already has an old verified
  48-word from a different lift, of length136.

The new exact-search lower bounds were compared against the
original unpruned solver on 1,584 complete small searches, with
no caps or disagreements. Affine bucket potentials are used only
when the period is divisible by three and decrease by at most
two per permitted move. `strict_solver_validation.json` records
that separate gate.

The general interface checks have 23 source factorizations,
43 joint adjacent compilers (905 child swaps,1,052 parent swaps,
65 cyclic child swaps), and 324 padded right words (1,620 perfect
moves across all 27 profiles).
The new motif/stream has 119 independent literal checks,5,849
moves and483 wrapped moves, including all periodic k2..30 and
arbitrary outside heights. The original and exact-symmetry k2
searches both found the12-word, with no cap.

The proposed alternate h4 seven-core local closure on ten cells
was rigorously rejected: its radius-two nonwrapping balls from
source and identity each contain166 states and are disjoint,
so no four-move local word exists. This is only a local-method
failure; the sibling supplied a different five-cell h4 core.

## Sharp remaining obligation

The adjacent compiler is general, but its inverted runs have
arbitrary residues modulo three. A complete four-cycle argument
must combine their phases with unfinished header crossings,
preserve enough preceding inventory/target dominance at later
steps, and handle nonperfect child moves or choose another word.
For `r=1` it must also solve the untouched binary maximum layer.

The exact budget is the original parent's
`3(D-((D-E) mod2))-E`. Repeated independent cleanup costs,
unrestricted ordinary inflation, and a perfect low-residue sweep
do not supply that budget invariant. The old
`PERFECT_SWEEP_FAILURE.md` already rules out the last shortcut.

All new files are under this directory. Parent and Claude files
were read without editing.
