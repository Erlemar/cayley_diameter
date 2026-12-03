# A uniform upper word for all unit-and-double-gap forward cycles

Let `m>=6` be divisible by three, `n=2m`, and let `sigma` be a forward
cycle on `m` marked cells. In circular order starting at zero, their
background gaps satisfy

\[
g_i\in\{0,1,2\},\qquad \sum_i g_i=m.
\]

Put `p=rho_m sigma`. The ordinary background quota is one L token.
Write

\[
L=m^2-m+1,\qquad G=\frac{m^2-m+3}{3}.
\]

**Theorem.** Every permutation in this class has an explicit word with
at most `G+2` moves, sorting an actual ordinary minimum lift:

\[
\boxed{G\le d_4(p)\le G+2\le D(2m).}
\tag{1}
\]

In particular `d_4(p)` is either `G` or `G+2`. If the gap profile is all
one, or contains a consecutive `(1,2)`, the construction attains `G`
and the distance is exactly `G`.

The result extends the completed all-gap-one construction to every
profile in the displayed class. It requires no finite sorting atlas.

## Actual ordinary sources and their minimum length

Let the marked positions be

\[
P_0=0,\qquad P_{i+1}=P_i+g_i+1.
\]

Choose one background cell `t` as L. The source is

\[
w_{P_i}=\begin{cases}P_{i+1}-m,&i<m-1,\\m,&i=m-1,\end{cases}
\quad
w_t=t-m,
\quad
w_x=x+m\text{ for all other backgrounds}.
\tag{2}
\]

It has degree zero, projects to `p`, and has displacement range exactly
`2m=n`. Its outgoing code is `m` on every R background, zero on the L
background, one on the marked point whose following gap contains `t`,
and zero on all other marked points. Consequently its affine length is
`m(m-1)+1=L`, independent of the chosen background cell.

Every marked token has circular distance `m-g_i-1`, and every background
token has distance `m`. The total required token movement is therefore

\[
\sum_i(m-g_i-1)+m^2=2m(m-1).
\]

The permutation is odd: the half rotation has sign `(-1)^m`, while its
marked `m`-cycle has sign `(-1)^(m-1)`. Cyclic adjacent swaps supply two
unit movements, so movement and parity imply a lower bound
`m(m-1)+1=L`. This is attained by the affine adjacent zero-bank sorter
on (2), making the chosen source minimum.

A wrapped four-cell cycle supplies six unit token movements. Thus its
word length is at least `m(m-1)/3`. That integer is even, since
`m(m-1)` is divisible by six. The odd sign forces at least one additional
move, proving the lower bound `G` in (1).

## A local pattern always exists

The gap sum gives

\[
\#\{g_i=0\}=\#\{g_i=2\}.
\tag{3}
\]

If no gap is two, every gap is one, and the earlier
[LOW_SUPPLY_FORWARD.md](../LOW_SUPPLY_FORWARD.md) gives an exact `G` word.

Otherwise some gap two either has a positive preceding gap, or has
exactly one zero immediately before it and a positive gap before that.
For if every two had two immediately preceding zeros, these zero pairs
would be disjoint: two twos cannot be adjacent or two places apart under
that condition. There would be at least twice as many zeros as twos,
contradicting (3).

The following three cases therefore cover every nonconstant profile.
All code windows are cyclic and use at most six distinct cells, well
within `n>=12`.

## Case A: a gap two preceded by a gap one

Let `p_0` be the marked point before the chosen gap two, and put its L
background in that gap's second cell. Its outgoing code is one. Write
`j=p_0-1`. The six source codes starting at `j-1` are

\[
(0,m,1,m,0,0).
\]

Apply a perfect left jump at `j` and then a right jump at `j+1`:

\[
(0,m,1,m,0,0)
\longmapsto(0,0,m-1,0,m-1,0)
\longmapsto(0,0,0,m,0,m-3).
\tag{4}
\]

The first jump is perfect because its zero-code jumper crosses three
positive codes. The second crosses a zero inverted, `m-1` non-inverted,
and a zero inverted. Its length change is `-1`.

All final codes are divisible by three, and the first three cells give
a zero packet. The prefix changes length by `-3,-1` and wastes two
crossings. The perfect finisher gives a total

\[
2+(L-4)/3=(L+2)/3=G
\]

moves. This proves exact distance whenever a `(1,2)` occurs.

## Case B: a gap two preceded by a gap two

Use the same L placement. The source window now is

\[
(m,m,1,m,0,0).
\]

The same two moves yield `(m,0,0,m,0,m-3)`. Apply a left jump to its
first four cells:

\[
(m,0,0,m,0,m-3)
\longmapsto(m+3,m,0,0,0,m-3).
\tag{5}
\]

The last `m` passes the zeros and the first `m` non-inverted; the exact
adjacent code update raises its code by three and leaves the passive
codes unchanged. Its length change is `+3` and its waste is six.

The three-move prefix has changes `-3,-1,+3`, hence total waste eight.
Its final middle three zero codes supply a packet, and all codes are
divisible by three. The full word has

\[
3+(L-1)/3=(L+8)/3=G+2
\]

moves.

## Case C: a gap two after exactly one zero gap

Suppose the gap before the chosen two is zero and the preceding gap is
positive. Choose the first cell of the gap two as the L background.
Let `p_0` be its marked point and `j=p_0-2`. The last R background before
the previous marked point gives the six-cell source code

\[
(m,0,1,0,m,0).
\]

Use the four moves

\[
(j+1,-),\quad(j,+),\quad(j,+),\quad(j+1,-).
\]

Their exact code table is

\[
\begin{aligned}
(m,0,1,0,m,0)
&\longmapsto(m,m+3,0,1,0,0)\\
&\longmapsto(m+4,0,1,m-2,0,0)\\
&\longmapsto(0,1,m-2,m+1,0,0)\\
&\longmapsto(0,0,0,m-3,m,0).
\end{aligned}
\tag{6}
\]

The first left jump is entirely non-inverted: its `m`-code jumper passes
`0,1,0`. Its change is `+3`. The second jump has one non-inverted pass
followed by two inverted passes, with change `-1`. The third is perfect
because `m+4` exceeds `0,1,m-2` by the required successive code offsets.
The last is perfect because its zero-code jumper passes three positive
codes `1,m-2,m+1`. Positivity follows from `m>=6`.

Thus the changes are `+3,-1,-3,-3`; the prefix wastes eight crossings
and creates a leading zero packet. Its complete word uses

\[
4+(L-4)/3=G+2
\]

moves.

## Endpoint and diameter budget

The exact code updates in (4)-(6) leave every outside code unchanged;
those outside codes are zero or `m`. Every resulting code is divisible
by three and a packet exists. The proved perfect right-jump finisher
therefore reaches affine identity, with the source windings in (2)
explicitly retained. This supplies an actual word for `p`.

Since `3|m`,

\[
D(2m)=m^2/3+1,
\qquad D(2m)-(G+2)=m/3-2\ge0.
\]

This proves the last inequality in (1). All generators and `p` are odd,
so the lower and upper bounds leave only the two possible distances
`G` and `G+2`.

For a word returned with waste eight, this proof supplies the upper
`G+2`; it does not decide whether another word attains `G`. Classifying
the remaining exact distances requires a separate lower obstruction or
a shorter word. Other minimum lifts and affordable nonminimum lifts are
not enumerated by this constructor.

## Independent finite checks

`profiles_upper.py` implements the case selection, actual source,
explicit local word, and perfect tail. It preserves the completed
all-gap-one implementation.

`verify_profiles_upper.py` enumerates the full small domains, checks
their counts against an independent polynomial coefficient calculation,
and replays every full word on literal periodic labels. It checks every
prefix length change and final code vector, every tail jump's perfection,
the affine identity endpoint, the physical movement/parity lower bound,
and an explicit minimum cyclic-adjacent sorting word.

The completed domains are all 141 profiles at `m=6` and all 3,139 profiles
at `m=9`. Thirty additional balanced profiles were checked at
`m=12,15,18,24,30,45,60`, through 120 cells.

In total there are 3,310 full words, 88,240 wrapped-cycle moves and
253,528 cyclic-adjacent swaps. The case counts are 2,546 Case A words,
670 Case B words, 92 Case C words, and the two all-one profiles.

The report is `profile_upper_verification.json`. Every selected source
and full word is frozen in `profile_upper_words.jsonl`, with digest

`f724b87bdfc3fbc5511b7907eab11b77a4cfaedb49ca7dd852c3f7ad205d612f`.

The all-size conclusion follows from the balance lemma and exact local
code tables, rather than extrapolation from these finite domains.
General ordinal defect patterns and the full middle-length range remain
outstanding.
