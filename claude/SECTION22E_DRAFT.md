
### 22.9 Correction: `tight2.exe` is exact only when 3 divides `n` (2026-11-22, later)

`tight2.exe` prunes with the class-flow bound `PhiStar`. That bound uses the classes of the positions modulo 3 and
is a lower bound only when `3 | n`; the source says so in its first line. For other `n` the search can cut off a
shortest word, so a distance reported by `tight2.exe` is then only an **upper bound** (the word it prints is always
a real word). Seen on two cases: three rotations of one permutation of 11 tokens gave 10, 10 and 8; the tight ring
`11,11,10,21,21,12,11` with `n = 14` was reported with `d = 16`, and has `d = 14`.

`tight3.exe` (`tight3.cpp`, wrapper `exact3.py`) is the same search with the class-flow bound switched off when
`n` is not divisible by 3; only `f(L)` and the parity are used there, which are valid for every `n`.

What this changes in these notes:

* Every statement of the form "within the budget", "`W` at most ..." that came from `tight2.exe` stays true.
* Every statement that needs the reported value to be the exact distance, for `n` not divisible by 3, has to be
  checked again with `tight3.exe`. Checked again and unchanged: the flat rings with `a = 4, 5, 7, 8, 10`
  (`W = 6, 4, 6, 4, 6`), the ring `((1;1)(1;1)(2;1))^k (1;1)` with `a = 7, 10` (`d = 16, 31`), and the thin
  remainders `z_4` of the rings with `a = 7` and `a = 10` in 22.5 and 22.7 (`9, 9, 13, 12, 13`).
  Not yet checked again: the values for 26 tokens (`d(z_4) = 17` and `d = 54` at `a = 13`), the value
  `d(y_5) = 20` for the flat ring with 22 tokens, and the complete tables for `(7,7)`, `(7,8)`, `(8,7)`.
* The token deletion test of `deletion_test.py` (delete three neighbouring right-movers from a ring and compare
  `d(x)` with `d(y) + b`) fails for the flat ring with `a = 7`: the smaller ring is perfect (`d = 8`) and
  `d(x) = 16 = 8 + 7 + 1`. For 12 random tight rings of type (7,7) some triple satisfies it in every ring. So
  removing three tokens at the exact price of the budget is not a general rule.
