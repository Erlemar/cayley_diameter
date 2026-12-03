# Compatible-code waste-six investigation

Candidate, not proved:

\[
J(w)\le\ell(w)/3+2
\]

for every degree-zero affine lift of period at least six with all
outgoing codes divisible by three and displacement range at most its
period. The latter condition supplies minimum physical cyclic-adjacent
length. Fixed-lift and physical distances are kept distinct throughout.

The previously disproved middle-band waste-six claims in
`MIDDLE_EXCESS.md` concern different source residues. The nine-cell
gathering obstruction concerns arbitrary local label orders and does not
directly decide this compatible-code candidate.

## Necessary zero inventory

Let `z` be the number of zero outgoing entries and `p=n-z` the number
of positive entries in a nonidentity compatible source. Then

\[
\boxed{z\ge3}
\]

is necessary for minimum displacement range at most `n`.

Proof. If `i<j` is an inversion, the outgoing inversion set of `j`,
together with `j` itself, is contained in the outgoing inversion set
of `i`. Thus `c_i>=c_j+1`. Following positive-code inversion neighbors
strictly decreases the code and reaches a positive vertex all of whose
outgoing neighbors have code zero. That terminal vertex has at least
three such neighbors, all also inverted against the original ancestor.
Every positive vertex therefore contributes at least three inversions
entering zero-code vertices. Some zero vertex receives at least
`ceil(3p/z)`. The exact capacity theorem gives `max d_i=M=max c_i`,
while a zero-code vertex has displacement `-t_i`. The range is at least

\[
M+\lceil3p/z\rceil\ge3+3p/z=3n/z.
\]

For `z<3` this exceeds `n`, proving the claim. This is a necessary
inventory lemma; it does not prove a waste-six way to bring those zeros
together.

More generally, if `mu` is the least positive source code, the same
inversion-set argument gives the necessary inequality
`M+ceil(mu*p/z)<=n` for a minimum source.
The full proof and the constant-level criterion are in
`ZERO_INVENTORY.md`.

## Exact minimum criterion for a constant positive level

Suppose every source code is either zero or a fixed positive integer
`M`, and both types occur. Then its decoded degree-zero affine lift has
minimum range at most `n` exactly when `z>=M`.

Every positive token crosses `M` original zeros before becoming zero;
the positive and zero cyclic orders remain fixed. If `z<M`, the
incoming average on zeros gives range at least
`M+Mp/z=Mn/z>n`. If `z>=M`, no positive token meets the same original
zero twice, so every zero receives at most `p` crossings. The range
is then at most `M+p<=n`. This verifies the minimum hypothesis for
the balanced alternating rotation targets without assuming their
fixed-lift distance bound.

## Completed finite probes

- Every nonidentity `0/3` source at periods six through ten, modulo
  cyclic rotation: 204 minimum classes, all with explicit words inside
  the proposed bound; no caps or exhausted failures.
- Every nonidentity `0/3/6` source at periods six through eight:
  64 minimum classes, all positive; no caps or exhausted failures.
- The additional `0/3/6` domain at periods nine and ten has 729 minimum
  classes, all positive; no caps or exhausted failures.

These domains overlap. They are finite positive evidence, not a proof
of the candidate. The original native solver is compiled with all
optional component/color/perfect pruning disabled. Its only exclusions
are the affine length bound, exact cyclic-state memoization and a
reported node cap. Every positive word is replayed on literal lifted
labels. A cap remains inconclusive.

The mixed periodic plateau `(0,6,3)^r` is minimum for `3r>=13` and
has no perfect first move. Checked words at `r=5,6,8` have length
`3r+2`, attaining waste six. The period-18 source `(0,9,3)^6` also
has a checked 26-move word at length 72. Its period-24 counterpart
initially reached a one-million-state cap. The retry now has a literally
verified 34-move word; its lack of a perfect first move proves that this
fixed-lift distance is exactly 34.

The parent can use a proved waste-six result on compatible ordinary
sources with nonzero ordinal deficit: their positive compatible total
charge is at least three, so the actual global allowance is at least
six after its residue constraint. This budget implication is valid;
the universal fixed-lift waste-six premise is still open.
