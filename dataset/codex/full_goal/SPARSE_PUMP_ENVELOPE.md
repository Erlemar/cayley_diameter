# A far-offset sparse pumping envelope for two to four marked points

Let p=rho_b sigma have m in {2,3,4} marked points, ordinal derangement
tau, and cyclic background gaps g_i>=8. Put n=m+sum g_i and a=n-b.
Assume neither a nor b is divisible by three. Define

`g_i^0=8+((g_i-8) mod3)`,  `n0=m+sum g_i^0`.

If an integer b0 satisfies

`b0=b mod3`, `|n0-2b0|<=3`, `b0<=b`, `n0-b0<=a`,

then the target has an explicit minimum-lift word of length
`g(ab-q(tau))`, hence within D(n). In particular the simple sufficient
condition `min(a,b)>=ceil(11m/2)+1` gives thresholds 12,18,23 for
m=2,3,4. Smaller offsets are included whenever the exact b0 test holds.

This closes part of the sparse far-offset gap in the coverage audit.
It does not cover every far offset or the general dense configuration.

## The offset-free part of the corridor pumping proof

The independently refereed G8 construction supplies every reduced base:
m=2..4, gaps in {8,9,10}, both offset sides nonaligned, and
|n0-2b0|<=3. The finite base counts are 14,96,1,188 respectively.
The plan fixes its picture, carrier/charge choices, phases, core positions
and hop shift, with a concrete feasible corridor arrangement.

The preservation argument in G's Lemma P uses the following facts.
Adding three background cells to one corridor and increasing either b
or a by three preserves every residue: beta, marked and cycle charges,
phases, hop recursions, lambda, run residues and ell mod3. For an L
triple, add it to that corridor's allowed L end block (or to its three
pre-corridor sweepers); for an R triple, add it to its R run. All interval
constraints and existing packet room persist. In a core corridor the
exact maximum-code inequality is valid at every offset, so re-deriving
its header dominance does not require a near-central inequality.

No preservation step in these constraints uses |n-2b|<=3. That bound
was used in the published statement to choose and reach near-central
bases. Once a base plan is fixed, its explicit constraints remain valid
under either kind of insertion, with arbitrary intermediate imbalance.
The source and word are rebuilt from the same plan and enlarged runs.
Affine waste remains exactly `2(ell mod3)`.

The mirrored picture is kept fixed as well. An original gap insertion
uses its corresponding reversed mirror gap; adding to b in the original
adds to the R side in the mirror, and vice versa. Both residue classes
remain unchanged throughout.

## Reach every target in the stated envelope

Write `k_i=(g_i-g_i^0)/3`, so the total number of added triples is
`K=sum k_i=(n-n0)/3`. The required L count is
`T=(b-b0)/3`. The hypotheses give `0<=T<=K`.
Choose integers L_i in [0,k_i] summing to T; these intervals cover every
integer from zero to K, so a greedy allocation suffices. Add L_i L
triples and k_i-L_i R triples in each corridor. The fixed plan reaches
exactly the original gap vector and offset, with unchanged waste.

The ordinary source remains feasible because a and b never decrease
from their feasible base values. Its displacements stay in [-a,b],
its degree is zero, and its affine length is `ab-q(tau)`. The exact
core and packet construction sorts that chosen source. Since q>=1
and ab<=floor(n^2/4), the usual three-residue integer/parity inequality
puts `g(ab-q)` within D(n).

For the simple sufficient threshold, every residue class has a b0 in
the near-central integer interval, with both b0 and n0-b0 at most
ceil(n0/2)+1. Since n0<=11m, the stated condition puts both base sides
below their target sides.

## Concrete example and checks

The coverage audit's uncovered example n=100, b=47, sigma=(0 50) has
gaps (49,49). Its reduced base is n0=22,b0=11,gaps(10,10).
Add twelve L triples and fourteen R triples. The resulting actual
source length is 47*53-1=2490, and the constructor returns 830 moves,
within D(100)=834. The near-central restriction on this target is absent.
The other example n=21,b=8 is outside this envelope and remains a
separate obligation.

`far_sparse_pump.py` chooses one certified base picture and plan, then
reuses that exact discrete choice at the target. It makes no target-plan
search. The reviewed corridor helpers are bundled in far_sparse_helpers,
with original and relocated-import hashes; the function code is unchanged.
The reviewed G8 proof, referee report and base reports are retained there.

`verify_far_sparse_pump.py` checks the physical target independently,
counts actual periodic source inversions, verifies degree and minimum
range, and replays every four-cell rotation to affine identity. Its
37 noncentral words contain 10,553 moves and 272 wrapped moves through
period100. They include the named coverage counterexample and every
ordinal derangement at m=2,3,4. These checks guard the extension;
the interval-preservation and base theorem give its full quantifiers.

The generalized pumping statement is sent back to Claude's G/H branch
for independent review and inclusion in the coverage audit. The full
upper-proof goal remains open.
