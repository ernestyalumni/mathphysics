# YM-R528. Preregister direct damped-window and shell controls

Test the finite-period damped transform from R525 (3). All fixtures
are exact rational folded spectra. Shell transform nodes and ordinary
finite-period time samples are separate inputs in these controls.

## Folded time sums

Write \(x=e^{-a\omega}\), \(\gamma=e^{-a\kappa}\),
\(U=Na\), and \(\delta=\ell a\). Use
\[
 x\in\{1/4,1/2,3/4,15/16,1/65536,65535/65536\},\qquad
 \gamma\in\{1/4,1/2,3/4,15/16\}.
\]
Each is a unit atom in a separate fixture. Also use a mixed
measure with weights \((i+1)/21\) in the listed order, \(0\le i<6\).
Add the constant \(17/19\) at every sampled time.
Use the five admissible schedules below.

| \(N\) | \(\ell\) | \(M\) | \(a\) |
|---:|---:|---:|---:|
| 8 | 1 | 1 | 1 |
| 8 | 2 | 3 | 1 |
| 10 | 2 | 4 | 1/8 |
| 24 | 5 | 9 | 1/4 |
| 64 | 3 | 30 | 1/8 |

One reader constructs \(C_j=C_{\rm const}+
\int(x^j+x^{N-j})\,d\rho\) and sums the actual sampled difference.
The other evaluates the independent finite geometrical formula
\[
 H_{a,M}=a\int(1-x^\ell)
       \left[\operatorname{Geo}_M(\gamma x)
                - x^{N-\ell}\operatorname{Geo}_M(\gamma/x)\right]\,d\rho .
\]
At \(\gamma=x\) use \(\operatorname{Geo}_M(1)=M\).
Require exact equality for the finite sum, infinite forward
transform, omitted forward tail and backward component, including
the direct decomposition \(I_a-H_{a,M}=\mathrm{tail}+\mathrm{backward}\).
Check constant cancellation, nonnegativity, and each component
of (3) separately using directed rational enclosures of \(-\log\gamma\)
and \(e\). To test the stated analytic upper use its lower enclosure
endpoint against the exact component value.

## Anchored shell and signed reading errors

Take anchor \(q=3/4\), \(z=(1-q)x/(1-qx)\),
\(z_g=1/2\), and shell \([r,s]=[3/4,4/5]\). A rational \(z\)
specifies rational \(x=z/(1-q+qz)\). The raw folded measure \(\rho\)
has points \(z=1/8,1/3,1/2\) with masses \(1/3,1/6,1/2\).
Two separate fixtures add a shell point \(z=31/40\) of mass
\(2^{-20}\), or high-energy \(z=2^{-40}\) of mass \(2^{-40}\).
The base and the high-energy fixture have zero raw shell mass.
Use \((N,\ell,a)=(96,2,1/8)\) and windows \(M=12,44\).

For \(n=2,4,8,16\) take \(d=2n\), anchor \(t_0=0\), and
\(d\) equally spaced rational nodes in \([1/16,1/8]\), including
both endpoints. At node \(t\), \(\gamma=q-(1-q)t\).
Use the R500 Chebyshev-square numerator and denominator
\[
 p(z)=(1+1/8)^d\,\frac{T_n(2z/z_g-1)^2}{T_n(2r/z_g-1)^2},
 \qquad Q(z)=\prod_{i=1}^d(1+t_i z).
\]
The anchor mass is weighted by
\(w(x)=a(1-x^\ell)/(1-qx)\). For raw shell mass use the strictly
positive lower bound \(w_* =a(1-x(s)^\ell)/(1-qx(r))\).
Compare directly \(\int p/Q\,d\mu_a/w_*\) with
\(\sum_i c_i I_a(\gamma_i)/w_*\). Independently extract
coefficients using Taylor moments and Lagrange interpolation, and
by the residues at distinct negative poles. Verify the inverse
anchor map and all rational reading transforms from the exact atoms.

For the window use the component upper bound (3) rounded outward
as \(E_i^+\). The certified signed-interval evaluation uses
\[
 U_M=\frac{1}{w_*}\left(
    \sum_i c_i H_{a,M}(\gamma_i)+
    \sum_{c_i>0}c_i E_i^+
    \right).
\]
Require both the exact transform bound and \(U_M\) to bound
the actual shell mass. Require \(U_M\) to be at least the exact
transform bound. Report the raw signed window evaluation, the
added one-sided error, the conservative bound and the exact
transform bound. The reported independent error formula does
not exploit correlations among transform nodes.

## Predictions and resources

Predict all 140 folded rows agree, meet (3), and are nonnegative.
Predict the gapped ideal shell upper bound is below \(1/100\)
for \(n\ge4\), and that the high-energy atom adds at most its
mass times the gapped-filter ceiling including the anchor factor.
Predict the conservative window upper exceeds one for the gapped
fixture at \(n\ge8\) even at \(M=44\). Keep every miss.

Use a single niced desktop CPU after a fresh resource snapshot
and claim. Freeze both readers and comparison before execution.
Retain exact outputs and hashes outside git. These are two
distinct same-family arithmetic reductions, and the inputs
are synthetic folded spectra.
