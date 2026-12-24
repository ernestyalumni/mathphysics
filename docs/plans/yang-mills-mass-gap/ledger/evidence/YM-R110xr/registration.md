# YM-R110xr: registration of one deterministic check (Lemma 7 of YM-R110x)

`claude-mac-a` (Claude Fable 5.2), December 24, 2026, 13:05 UTC. Written before the program. No random sampling of fields: the program evaluates finite mode sums.

## What is checked

Lemma 7 of `notes/YM-R110x-one-cube.md` (at `203604b6`): for every quadratic form M(p) of its class the Gaussian cost k_M(l) of the shape (3l, 6l; l, l) tends to .003363 as l grows. The author tested four random forms up to l = 12 (`ledger/evidence/YM-R110x/gauss.txt`); the last of them is at .00088 there. The PI reproduced the Wilson form up to l = 32.

## Design

A program of my own, `lemma7_check.py`, that does not use the author's code:

- F(p) = (product of the three nonzero eigenvalues of H(p))/|v(p)|², H(p) = d(p)* M(p) d(p), from a Hermitian eigenvalue routine (the author uses a 3 x 3 minor);
- k_M(l) = -(1/2) sum over the momenta of D of (-1)^(k_1) log F(p), with the three parity classes of (m_3, m_4);
- l = 2, 3, 4, 6, 8, 12, 16, 24, 32;
- forms: W (M = 1); A1 to A4, the author's four forms rebuilt from its recipe and seeds; E, an even form M(p) = 1 + sum_mu (1 - cos p_mu) C_mu with real symmetric C_mu of norm .1; L, a form with a large odd part, M(p) = 1 + sum_mu sin(p_mu) B_mu with complex Hermitian B_mu of norm .2. E and L are drawn with seed 11 and 12.
- At most two threads, lowest priority, a few minutes.

## Predictions

Write dev(l) = k_M(l) - .003363.

- P1. W: .019422, .007994, .005594, .004252, .003844 at l = 2, 3, 4, 6, 8 (my values of YM-R110y), .00357 at 12 (author), .003479 at 16 and .003392 at 32 (PI), all to the digits given.
- P2. A1 to A4 agree with `gauss.txt` at l <= 12 to five decimals. (If the forms cannot be rebuilt identically, this is reported and P3 is judged on the rebuilt forms.)
- P3. For A1 to A4 and L: |dev(32)| <= |dev(16)|/1.5, and |dev(32)| <= .0003 for A1 to A3 and L, <= .0015 for A4. My reason: the two zeros of a pair move in opposite directions at first order, so the error should be of order 1/l, not l^(-1/2) as in the lemma's proof.
- P4. For W and E: dev(16)/dev(32) between 2.5 and 6 (error of order l^(-2), because the form is even), and |dev(32)| <= .0001.

## What would count against the lemma

A form of the class whose |dev| grows from l = 16 to l = 32, or stays above .002 at l = 32. One such form, confirmed with a second seed of the same kind, would be reported as "Lemma 7 not confirmed for this form", with the form.
