
### 22.6 Stream games for one lap with bumps: no online strategy at the rate that is needed

`thin4.cpp` plays the remainder `z_4` (laps of right jumps removed, `b = 1 mod 3`; codes 3 and 2) as a game. The
ring is read leftwards; a letter puts its right-mover and its gap left-movers at the left end of a window of real
tokens with target ranks. A move takes one token over the next three and must lower the number of inversions by
3 or by 1. A token at the right end above the right-mover read last is finished and leaves (no later token has to
pass it, by tightness). A letter brings `CR` units of credit, a move costs 3. The value of a configuration is the
least credit from which the player survives for ever (value iteration from below).

| adversary | `CR` | window | configurations | result |
|---|---|---|---|---|
| one periodic word (25 words tried, among them `(1;1)`, `(2;1)`, `(2;0)`, `(2;1)(1;1)(1;1)`, `(2;2)(1;2)(2;1)`) | 4 | 11 | up to 67,016 safe | the player survives, start value 0 |
| all tight words | 9 | 10 | 2.4 million | the player survives, start value 0 |
| all tight words | 6 | 10 | 2.4 million | the player survives, start value 0 |
| all tight words | 5 | 10 | 2.4 million | no safe configuration |
| all tight words | 4 | 10, 11 | 2.4 and 13.6 million | no safe configuration |
| block-free words, credit `4 + lambda (1 - g)`, `lambda = 0..4` | 4 | 10 | 2.4 million | no safe configuration |

So for a single word the model finds a schedule with 4/3 moves for each right-mover from the empty credit, and
against an adversary an online strategy exists with 2 moves for each right-mover but not with 5/3. Online play
loses between one third and two thirds of a move for each letter; the bound T4 leaves one third. The window
(up to 11 tokens, about four letters of delay) is not the limit at `CR = 6`.

`thin4r.cpp` reads the ring rightwards (new tokens at the right end, right-movers wait for left-movers that are
not read yet). It has no safe configuration at all, even with 3 moves for each letter: the right-mover at the
left end depends on right-movers that are read later, and the adversary extends that chain for ever. The
configurations it reports as safe are dead ends of the block rule. Reading leftwards is the right direction.

Consequence: T4 needs lookahead of more than the window allows, or a method that is not a game: the subset
construction on the thin model, or seams and potentials as in Theorem 21 on a deterministic family of
strategies. The thin model has 2.4 million configurations at window 10, which is too many for a plain subset
construction; the next attempt should compress the window (finished parts, symmetry of the two kinds of pending
pairs) before trying it.
