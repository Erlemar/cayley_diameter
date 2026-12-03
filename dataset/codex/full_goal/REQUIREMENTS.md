# Full upper-bound goal

Active objective: reach the full proof of

\[
\forall n\in\{9\}\cup\{11,12,\ldots\},\quad
\forall p\in S_n,\quad
d_4(p)\le D(n)=\left\lceil\frac{\lfloor n^2/4\rfloor+2}{3}\right\rceil.
\]

Generators rotate four consecutive cyclic cells by one step in either
direction. Neither arbitrary four-cycles nor comparison-query algorithms
are the same graph.

The existing finite bases are n=9,11,12,13,14. The remaining general
argument begins at n=15. Known general lemmas cover L(p)<n, physical
deficit at most three, the low-height three-pass range, and sufficiently
large deficit. Further exact families cover additional inputs. These
results do not establish the displayed universal statement.

Completion requires an all-input construction or covering theorem,
all finite gates actually used by it, correct generator semantics,
an exact move budget, and a requirement-by-requirement proof audit.

For an affine source of actual length E, a normalization prefix with
waste W followed by a perfect tail gives (E+W)/3 moves. Its required
budget is W<=3D-E. The deterministic affordable source selector is not
universally usable: a known n=12 output needs at least14 fixed-lift moves
although another lift of the same permutation has12. Source and word
selection must therefore be joint, or the proof must use another method.

Current general branches:

- Universal compatible-code sorting with waste at most six.
- Full cyclic I/A/B/C closure with expanded banks or new transfer rules;
  the old frozen language has a proved cyclic counterexample.
- A general balanced six-vertex induction/decomposition.
- Claude's nonlocal charge routing and bad-offset construction.
- Parent investigation of global source/word mechanisms and literature.

New completed general results are the protected-core sorter with one
shared zero packet, the all-m gap-eight sparse routing theorem with exact
source quotas, and the conditional six-cell growth/parity budget. These
components do not cover arbitrary dense or promoted configurations.
A strict-source maximum-row compilation branch is active; its finite
gates are progress only.

Success of any restricted family, finite sample, or capped computation
is progress only. The goal remains active until the universal proof is
established and audited.
