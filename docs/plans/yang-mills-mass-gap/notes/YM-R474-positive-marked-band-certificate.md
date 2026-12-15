# YM-R474. Positive tensor contractions for marked energy bands

The marked transition test R471a requires an upper enclosure for
the thermal weight of a given band outside selected low regions.
The construction below supplies an enclosure at a fixed regulator
using positive contractions.

## Spectral variables and positive binomial effects

Use \(H,A,d\) from R471. Let \(g=P-2\sigma-d>0\) and define
the vector \(B=e^{-dH/2}A e^{-gH/2}/\sqrt{Z(P)}\) in
Hilbert–Schmidt space. Fix a physical time \(\delta>0\)
compatible with the mesh and let \(S=e^{-\delta H}\).
Its right and left actions on \(B\) commute. Their spectral
variables \(x=e^{-\delta E_i}\) and \(y=e^{-\delta E_j}\)
have exactly the joint weights of R471 equation (2) at \(d\).
The band \(a\le E_j-E_i\le b\) is the wedge
\(e^{-\delta b}x\le y\le e^{-\delta a}x\). A low-low cut
adds \(x,y\ge e^{-\delta\Lambda}\).

Smooth each contraction by the known affine map
\(s\mapsto\eta+(1-2\eta)s\) with \(0<\eta<1/2\). Denote
the smoothed left and right actions by \(L,R\). The variables
are now in \([\eta,1-\eta]\), and the band tests use the
inverse affine map. For \(i=0,\ldots,n\) define
\(\mathcal B_{n,i}(D)=\binom ni D^i(I-D)^{n-i}\). The
nonnegative weights
\[
       w_{ij}=\langle B,\mathcal B_{n,i}(R)
                           \mathcal B_{n,j}(L) B\rangle    \tag{1}
\]
sum to \(\|B\|_2^2\). Expanding into powers would use mixed
reflected moments with two independently varied gaps.
Formula (1) keeps the positive transfer and complement.

For a closed target \(F\) in the smoothed square, sum
\(w_{ij}\) whose grid points lie in the \(r\)-neighborhood of
\(F\) in supremum norm. Conditionally on the spectral
variables the grid point is the mean of \(n\) independent
Bernoulli trials in each coordinate. The union of the two
Hoeffding bounds gives escape probability at most
\(\varepsilon_n=4e^{-2nr^2}\) from an \(r\)-box about its
mean. The spectral mass of \(F\) is at most the enlarged
sum divided by \(1-\varepsilon_n\) when \(\varepsilon_n<1\).
A lower bound uses the sum over grid points at distance
greater than \(r\) from the complement of \(F\), minus
\(\varepsilon_n\|B\|_2^2\). These statements apply to
the finite unions and differences of strips for marked
energy bands. The nonzero width explicitly accounts for
spectrum at the edges of the strips.

## Operator error with positive instruments

Suppose the actual contraction is approximated by a
positive contraction \(\widetilde S\) on the same space,
padding a compression by zero if needed. Suppose
\(\|S-\widetilde S\|\le e\) and
\(\|B-\widetilde B\|_2\le f\). Use the same \(\eta\)
in both models. For each smoothed effect \(D\), use the
isometry
\[
 \mathcal V_D\psi=|0\rangle\otimes\sqrt{I-D}\psi
                  +|1\rangle\otimes\sqrt D\psi .
\]
After \(n\) repetitions, the squared norm assigned to
a given number of ones is the binomial effect in (1).
Use \(n\) repetitions on each of the two commuting
directions. This realizes each finite union of count
outcomes by an orthogonal projection.

For \(A,A'\ge\eta I\), solving the Sylvester equation
for their square-root difference by integration gives
\[
 \sqrt A-\sqrt {A'}=
 \int_0^\infty e^{-t\sqrt A}(A-A')\,e^{-t\sqrt {A'}}\,dt,
 \qquad
 \|\sqrt A-\sqrt {A'}\|\le \|A-A'\|/(2\sqrt\eta).
\]
Apply it to the smoothed effect and its complement.
Thus \(\|\mathcal V_D-\mathcal V_{\widetilde D}\|
\le c_\eta e\), where \(c_\eta=(1-2\eta)/\sqrt{2\eta}\).
Telescoping \(2n\) isometries gives a bound \(2nc_\eta e\)
on their difference. For any count event the unnormalized
weight changes by at most
\[
       (\|B\|_2+\|\widetilde B\|_2)
               (f+2n c_\eta e\|\widetilde B\|_2).             \tag{2}
\]
In the upper band enclosure, add (2) to the approximate
enlarged count sum before dividing by \(1-\varepsilon_n\).
All quantities here refer to the full transfer and
unnormalized marked norm relative to the same reference
partition.

As one way to certify the marked vector norm, take
\(\widetilde B=P_{\mathrm{out}}B P_{\mathrm{in}}\) for
arbitrary orthogonal projections. This is an orthogonal
projection in Hilbert–Schmidt space. A rigorous upper
bound on \(\|B\|_2^2\) and lower bound on the retained
\(\|\widetilde B\|_2^2\) give \(f^2\) by subtraction.
An additional error is needed if the retained matrix is
also approximated. A full bound on \(e\), including the
complement of the transferred subspace, remains necessary.

**Status.** Author proof of a finite certificate and its
stability. Smoothing the effect away from both endpoints gives the linear
operator-error estimate. No efficiency
bound or continuum input is established on full Wilson tori.

## R474a exact finite-field control

All three executions agreed on 9,576 records. The same deterministic
CUDA positive-effect reader ran on both RTX GPUs. The independent
Kimi mixed-power expansion ran on the Mac. Each record agrees in
four prime fields. The shared canonical SHA-256 is
`5f1fe3e9570916a964185cb783b1b42e875bb439cd3eed41d8b02df47f062b2d`.
The diagonal-electric scalar calculation, total binomial weight,
equal-heat symmetry and unequal-heat asymmetry checks passed all
registered cases. The largest physical strip in this calibration
has 32 states. This validates the modular contraction arithmetic.
It does not certify a full Wilson compression error or the
physical marked concentration premise of R471a.
