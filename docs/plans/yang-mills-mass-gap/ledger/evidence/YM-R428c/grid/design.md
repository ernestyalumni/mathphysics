# L4a. Coupling grid on the open spatial cube

## Question and scope

The discrete L3d test at equal beta four leaves all
intermediate couplings open. For positive temporal t,
the temporal multiplier D(t) increases with t as a diagonal
operator. The shifted magnetic V(s) decreases with s.
Interchanging the two products of an operator and its
adjoint makes these two monotonicities available separately
for every ordered eigenvalue. L4 will test **whole coupling
intervals** on the same spatial cube. It does not vary the
spatial volume or the lattice spacing. The limiting rank-one
case t=0 is only a control.

This first registration freezes the new low matrices Z,
before the separate preregistration of any interval reductions.
The exact sorted grid, divided by 10000, is

    5000 7500 10000 12500 15000 17500 20000 22500 23898 25000 27500 30000 31000 32000 33000 34000 35000 36000 37000 37500 38000 38500 39000 39250 39500 39750 40000

It includes all ten L2b couplings. The intended next test
uses upper comparisons at t equal to the right endpoint and
s at or below the left endpoint, and lower comparisons at
t equal to the left endpoint and s at the right endpoint.
Earlier spatial comparison points can improve the upper
*certificate* if the estimated path cost grows too quickly.
The true eigenvalue itself remains monotone.

## Inputs

Start from the two independent L2b R=32 CSR inputs at
57b5eb6a. Require their accepted SHA-256 checksums,
including the separate orbit files. Restrict only the
external starts and observed rows to degree at most 16,
preserving order. This includes all 1922 words there
and max twice-spin 4 by L2c. Retain **all** 798849
internal and exterior states in F and the original
R=32 exit groups. The evolution is unchanged through
step 81 with Q=2^60. Use the L1a Poisson rule at each
of the 27 spatial couplings and append zero as in L2b.
Require a second exact weight calculation with a
different construction to agree including every bit.
Check all old weights independently against the input.
The extra observation points and fewer starts leave the
per-column error constants c=400, h=560 and z=40000
valid. Require the same tail and rounding checks.

## Protocol and gates

Use a single selected RTX 3060, RTX 3070, and one
niced ARM64 CPU with the independent Kimi L2b reader.
Use fresh private directories and separate claims.
First three seed columns as pilot, then all orbits.
Require exact matches of every byte on all three hosts
at each stage, the full files to start with the pilot,
and old exit pairs and all ten old restricted low
blocks to match the saved L2b data, including the pilot.
Check L2b magnitude, boundary, locality, stabilizer and
transpose-asymmetry conditions on the new grid.
At least one strict improvement O<48 F is required.
Predict no mismatch, and maximum transpose asymmetry
below 20 grid units (a diagnostic, hard ceiling 80000).
Any hard failure stops the corresponding use. Document
software corrections separately, preserving the first
attempt. No eigenvalue decision uses these files yet.
The anticipated later test is a ratio below one on
the whole interval 0<beta<=4, with the upper end the
hardest. No uncharged truncation or continuum inference.
