# YM-R468a. Exact Gaussian Gram and energy matrix control

Use the ordered basis P of ten polynomials in G:
1, G11, G22, G33, G12, G13, G23, G11-G22, (tr G)^2, det G.
The ten polynomials form a testing list; linear dependence is
allowed for arithmetic verification. For alpha=2 and 5/2
build matrices in three cases: d3e, d3o, d5e. Each function
is P(G)e^(-alpha tr G/2) in an even case. Multiply by det X
in d3o. Entries S,T,V are the unnormalized-over-trial
overlap, kinetic form with K=-Delta/2, and potential form
for 2 sum of 2 by 2 principal minors of G, all divided by
the integral of the squared plain Gaussian in dimension d.
Use exact rational arithmetic.

Emit 330 upper-triangular rows
GRAM ALPHA CASE I J S T V
in alpha order 2 then 5/2, case order d3e,d3o,d5e and
zero-based index order I ascending then J>=I.
Each entry is a reduced Fraction string. Require independent
exact agreement. In all three matrices d3o entries must equal
3/(4 alpha^3) times the corresponding d5e entries, verifying
the determinant dimension-shift factor. R468's scalar and
traceless even Rayleigh entries and scalar-to-traceless zero
offdiagonal should agree exactly. Require separate invariant
moment and direct-coordinate Gaussian implementations.

Freeze both sources prior to computation. One niced desktop
and one niced ARM or laptop CPU, up to five minutes and
1 GiB per reader. No CUDA is necessary for this small exact
case and no gauge continuum or prior raw measurements enter it.
