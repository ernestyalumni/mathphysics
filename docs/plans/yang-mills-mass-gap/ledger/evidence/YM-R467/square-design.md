# YM-R467a. One-plaquette weak-coupling spin-cap calibration

Use the four-link open SU(2) square with exact vertex gauge
projection. In the orthonormal character basis n=0,1,2,...
the positive shifted rotor is the half-infinite Jacobi matrix
with diagonal 2n(n+2)+u and adjacent entries -u/2. On a finite
cap J retain exactly n=0..J. The known one-plaquette
Mathieu solution and lattice truncation appear in
*A new basis for Hamiltonian SU(2) simulations*,
Phys. Rev. D 109 (2024), 074501, arXiv:2307.11829, §IV D.
This test compares electric-spin Ritz enclosures in the
same normalization as R467.

Set u=b^4 for b=2,4,8,16,32,64. At each b use caps
J=b,2b,3b,4b,6b,24b. Compute closed energy intervals
normalized by b^2 for each of the first three ordered levels
j=0,1,2. Also compute a two-sided interval for the full
untruncated square via the terminal Schur comparison below.
Emit 126 canonical rows LEV B CAP LEVEL LO HI in order
B, caps in that order then F, and LEVEL 0..2. The finite CAP
field is its integer J and F denotes the full square.
LO and HI are integers at scale 10^10 on the normalized energies.
Use directed bisection on the grid, including any exact equality.

For the full enclosure set the remote cap M=24b and
Emax=16b^2, and put d=u+2(M+1)(M+3)-Emax. For E≤Emax the
omitted Jacobi tail minus E is bounded below in form by the
constant half-line matrix with diagonal d and offdiagonal -u/2.
Its surface resolvent is 2(d-sqrt(d^2-u^2))/u^2.
It follows that the terminal Schur correction to the Mth
diagonal is between zero and
C=(d-isqrt(d^2-u^2))/2, where isqrt floors the square root.
The two comparison matrices are the remote Ritz matrix
and that same matrix with C subtracted from its last diagonal.
Inertia gives the enclosure for each full eigenvalue when
the corresponding upper Ritz endpoint is below Emax.
For finite caps bracket energies in [0,128b^2].
Validate tail domain and endpoint inertia for every output.
Independent implementations may use sign continuants or
directed rational pivot recurrence. Require exact 126-row
agreement or prove overlap for an adjacent grid endpoint
straddled by distinct conventions.

Predict that at b≥16 the full normalized levels each lie
within 0.05 of the corresponding half-oscillator values
3,7,11. At those same b predict the b cap raises the
ground level by at least one normalized unit, while
the 6b cap agrees with each full level to within 1e-7.
For any fixed case check the nonincreasing order of Ritz
eigenvalues as J grows. The half-oscillator values are the
odd levels of -d²/dx²/2+2x² with a Dirichlet endpoint.
No exact Mathieu values are required as input.

Freeze both arithmetic sources before running. One niced CPU
per reader and at most five minutes, no GPU and no production
data. No conclusion for a nonlinear larger graph or continuum
limit follows from this control.
