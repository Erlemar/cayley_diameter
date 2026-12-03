# Incoming capacity contracts under normalized maximum deletion

Let `w` be a nonidentity minimum degree-zero compatible affine lift.
Assume it has no perfect right jump, and let `M=max c(w)`,
`a=max incoming(w)`. Delete its maximum-code cells by the proved
maximum-deletion theorem, obtaining the strict minimum quotient `u`.
Then

\[
\boxed{\max incoming(u)
\le\left\lfloor\frac{2a-M+1}{3}\right\rfloor.}
\]

This is an all-size source reduction, not a budget-preserving lift
of a child sorting word.

No perfect right jump means that two successive maximum-code cells
are separated by at most two surviving `U` cells. Let `alpha`
increasingly enumerate those surviving cells. For a quotient zero
at ordinal `j` with incoming `s`, the exact source identity gives

\[
t_{\alpha(j)}(w)
=s+\#R\cap\bigl(\alpha(j-M-s),\alpha(j)\bigr).
\]

The interval endpoints span `M+s+1` consecutive `U` vertices.
At most two of them fit between neighboring `R` vertices. Thus its
open interval contains at least
`ceil((M+s-1)/2)` maximum vertices. Consequently

\[
s+\left\lceil\frac{M+s-1}{2}\right\rceil\le a,
\qquad M+3s-1\le2a.
\]

The maximum incoming count in any degree-zero affine lift is attained
at a zero-code vertex, by the exact code-capacity theorem. This proves
the boxed inequality. For `M>=3` it strictly lowers any positive
incoming capacity. If the right side is zero the quotient is identity.

For example, at `a=5`, normalized `M=9` forces an identity quotient
and a binary source. Normalized `M=6` allows only quotient incoming
one. Its positive code-three vertices are disjoint stars followed
by three consecutive quotient zero cells. That normalized height-six
branch is now closed by `NORMALIZED_M6_INCOMING_FIVE.md`; the original
height-three branch at incoming five still requires additional layouts.

The argument was independently hand-reviewed by the capacity agent.
The earlier incoming-four theorem's finite guard additionally checks
3,033 mixed cyclic normal forms of periods six through eleven:
none has incoming below five. That finite guard does not prove the
boxed all-size statement or a general sorting-word lift.
