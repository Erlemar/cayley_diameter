# Uniform code clipping is a reduced minimum-lift factorization

Let `w` be any degree-zero affine permutation of period `n`, with
outgoing code `c`, and let `t>=1` be an integer. There is a unique
degree-zero affine lift `v_t` with code

\[
c_i(v_t)=\min(c_i(w),t).
\]

Put `w_t=w o v_t^{-1}`, with composition acting from right to left.
Then

\[
c_i(w_t)=\max(c_{i-t}(w)-t,0),\qquad
\ell(w)=\ell(v_t)+\ell(w_t).
\tag{1}
\]

Every periodic inversion of `v_t`, identified by its original cell
pair, is also an inversion of `w`. If `w` has displacement range at
most `n`, both `v_t` and `w_t` do too. In fact

\[
\operatorname{range}(w_t)
\le \operatorname{range}(w)-\min(t,\max c(w)).
\tag{2}
\]

This is a structural theorem. It does not assume a four-cycle upper
bound for the clipped factor.

## Identical reduced passes

A reduced adjacent zero-bank pass starts at a zero, visits the
preceding `n-1` cells backwards, and swaps precisely each positive
head with its right-hand zero bank. Such a swap has code rule
`(C,0)->(0,C-1)`. The pass's position action depends only on which
original entries are positive. The full resulting code is

\[
c'_i=\max(c_{i-1}-1,0).
\]

Before pass `k+1`, for `0<=k<t`, the two sources `w` and `v_t` have
codes respectively

`max(c_{i-k}-k,0)` and `max(min(c_{i-k},t)-k,0)`.

Their zeros are identical. Choose the same initial zero. The pass
visits every original positive-code token exactly once; a newly
created zero on its right is in the already visited part and cannot
alter later decisions. Consequently the reduced adjacent actions
of the two sources agree. These `t` passes sort `v_t`; passes after
its maximum vanishes are empty.

Let `Q` be the resulting periodic position action, so the new source
is `w o Q`. Since `v_t o Q=id`, `Q=v_t^{-1}`. The standard pass code
formula gives (1). Each adjacent swap drops length by one, and there
are exactly `sum min(c_i,t)` swaps, proving length additivity.

## Inversion inclusion and minimum range

The identical adjacent word is reduced on both sources. Follow
periodic token identities, including their winding. Every inversion
pair of `v_t` crosses in its reduced sorting word. When those same
two original tokens cross on `w`, the swap is also reduced, so the
pair was an original inversion of `w`. This proves inversion-set
inclusion, not merely an inequality of total lengths. Therefore the
incoming code at each original cell of `v_t` is at most that of `w`.

Write `b=max c(w)=max displacement(w)` and
`a=max incoming(w)=-min displacement(w)`, using the exact affine
code-capacity theorem. Then

\[
\operatorname{range}(v_t)
=\max c(v_t)+\max incoming(v_t)
\le\min(b,t)+a\le b+a.
\]

Every reduced adjacent swap also preserves the original displacement
bounds: for inverted neighboring targets the two displacements
satisfy `d_head>=d_tail+2`, and change to `d_head-1,d_tail+1`.
The remainder's maximum displacement equals its maximum code,
`max(b-t,0)`, while its minimum displacement never decreases.
This proves (2). A minimum source therefore has two minimum factors.

## Exact four-cycle substitution

Any word sorting the fixed lift `v_t` has periodic position action
`v_t^{-1}`. The same word applied to `w` has endpoint exactly `w_t`,
independent of its intermediate target comparisons. Its waste on `w`
is exactly

\[
3\,|\text{word}|+\ell(w_t)-\ell(w)
=3\,|\text{word}|-\ell(v_t).
\tag{3}
\]

Thus a factor's proved waste budget transfers unchanged. One must
provide a word for its actual fixed lift; a word for a different
lift of the same physical permutation does not suffice.

## Consequences and the remaining budget

For a minimum compatible source, clipping at three produces a
minimum binary `{0,3}` factor and a minimum compatible remainder
whose maximum code drops by three. Repeating gives `M/3` binary
factors, where `M=max c(w)`.

If every minimum binary `{0,3}` factor had a word of waste at most
six, (3) would imply

\[
J(w)\le\ell(w)/3+2M/3,\qquad W(w)\le2M.
\tag{4}
\]

This implication is now exact, but its binary premise is still open,
and (4) is larger than the target universal waste six. The factors
would have to share their bootstrap allowance, or the physical
source construction would have to supply the larger allowance.

For a binary `{0,M}` source, height-six clipping remains binary
`{0,6}`. Conditional waste-six sorters at heights three and six
would give waste at most `M` when `M=0 mod6`, and at most `M+3` when
`M=3 mod6`. This follows by using `M/6` height-six factors, or
`(M-3)/6` such factors followed by one height-three factor.
It is a conditional composition bound, not a proof of either base
sorter or of the full physical diameter allowance.

`clipping_factor.py` exports `clipping_factor(w,height)` and
`substitute_factor_word(w,height,word)`. The independent verifier
checks literal periodic inversion inclusion, both reduced routes,
the affine composition endpoint, and minimum range. It also reuses
previously checked finite binary words to test (3); that reuse adds
no universal word-existence claim.

The completed audit checks 300 sources (120 minimum compatible,
120 minimum mixed-code, and 60 nonminimum), 1,981 clipping heights,
79,175 literal adjacent moves/inversion-inclusion edges, and 3,436
wrapped adjacent moves. Reusing the finite binary certificates checks
111 exact four-cycle factor substitutions and 233 literal moves.
The report and sample factors are `clipping_factor_verification.json`
and `clipping_factor_examples.json`.
