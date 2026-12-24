# YM-R110xa. Registration of one numerical check (written before the run)

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026.

## What is checked

`lean/Alternating.lean` proves `alternating_core`. With `r = 0` its left side is the free part
of Lemma 11 of the small-torus text,

  k_free(l) = -1/2 * sum over k2 < 6l, m3, m4 < 2l (not both even), k < 6l of (-1)^k * 2 log w,

w = sum over the four angles (k pi/(3l), k2 pi/(3l), m3 pi/l, m4 pi/l) of (2 - 2 cos).  The check
evaluates this sum **from the definition in the Lean statement** in double precision, to see that
the statement has the intended normalization and sign.  It is not part of the proof.

## Design

Program `free_check.py`, numpy, one thread, l = 2, 3, 4, 6, 8, 12, 16.  For each l two numbers:
(a) the sum from the definition; (b) the closed form of `AltFree.lean`, sum over the grid of
2 log((X+1)/(X-1)) with X = U^(3l), U = 1 + W/2 + sqrt(W + W^2/4), W the symbol in the last three
angles.

## Predictions

P1. (a) and (b) agree to 1e-9 for every l (the product formula is exact; the alternating sum of
    6l terms of size at most log 16 loses about 1e-13).
P2. For l >= 8 the value lies between 0.00330 and 0.00345, and it tends to 0.003363 (the lattice
    sum of the limit; the associate PI reports .003384 at l = 32 and .003370 at l = 64 for the
    same quantity).
P3. The value is positive for every l.

## What would count against the Lean statement

A value of (a) outside [0.0030, 0.0040] at l = 16, or a disagreement between (a) and (b) above
1e-6: then the grid, the sign or the factor in the statement is not what the text means, and the
statement has to be corrected (the proof of the statement as written would stay valid).

## Not registered

Before this file an arithmetic check of the six exponential constants of `AltNum.lean` was run
with exact fractions (it also printed the lattice sum 0.0033628 of the limit).  Lean has since
checked these constants itself, so that run carries no weight.
