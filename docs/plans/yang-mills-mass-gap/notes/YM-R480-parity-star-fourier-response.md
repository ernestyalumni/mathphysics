# YM-R480. Fourier matching of one exact parity-star elimination

On an even periodic Wilson torus, eliminate a single
coordinate-wise parity class of vertices as in R479b.
The resulting skeleton action is the untouched
plaquette action plus the exact central integrals.
At the all-identity field its quadratic response to
a fine transverse Fourier variation is explicit.
This gives a local renormalization coefficient for one
partial elimination.

## A plaquette-centered mode

Let the fine link perturbation be the real form of
\(u_a e^{\mathrm{i}k\cdot(x+\hat a/2)}\).
Use the Hermitian extension of the real Hessian to compute
one mode. Put \(s_a=\sin(k_a/2)\), \(c_a=\cos(k_a/2)\)
and \(f_{ab}=2\mathrm{i}(s_a u_b-s_bu_a)\).
The oriented central face at star \(x\) in directions
\(a\sigma,b\tau\) has amplitude
\[
          \sigma\tau\, e^{\mathrm{i}k\cdot x}
             e^{\mathrm{i}(\sigma k_a+\tau k_b)/2} f_{ab}.
\]
The connector excludes the two central radial link
terms. Those terms constitute a graph gradient, killed
by the center Hessian. Also the nonlinear path product
does not alter the quadratic pullback at flat boundary,
because the connector action has zero first derivative
there.

Omit the common phase at one star. The raw R479
coefficients are
\[
  A_{ab}=-s_as_b f_{ab},\qquad
  B_{ab}=\mathrm{i}c_a s_b f_{ab},\qquad
  C_{ab}=c_a c_b f_{ab}.
\]
Expansion of the signed phases gives these four sign
coefficients directly, including the term \(-\tau B_{ba}\).
Project \(A\) by subtracting the gradient \(v_a-v_b\),
where \(v_a=d^{-1}\sum_b A_{ab}\). Project \(B\)
by subtracting its row mean over \(b\ne a\).
Write the projected arrays as \(A^0,B^0\).
The \(C\) coefficients already have zero vertex divergence.

## Exact one-mode quadratic form

There are \(V/2^d\) eliminated stars. Each touches
four central plaquettes per unordered axis pair, and
no plaquette touches two stars of this class. The
fraction removed in every orientation is \(2^{2-d}\).
The exact Hessian divided by \(V\) is therefore
\[
 \begin{split}
 Q_\beta/V={}&(1-2^{2-d})\beta\sum_{a<b}|f_{ab}|^2\\
 &+2^{2-d}\left[
   \lambda_A\sum_{a<b}|A^0_{ab}|^2+
   \lambda_B\sum_{a\ne b}|B^0_{ab}|^2+
   \lambda_C\sum_{a<b}|C_{ab}|^2\right] .                   \tag{1}
 \end{split}
\]
The norm of the representative edge array is four times
the three coefficient norms, accounting for the factor
in the second line. The operator is in general only
invariant under even translations. In the full mode
basis it couples aliases whose components differ by
multiples of \(\pi\). Equation (1) is a self-quadratic
form. For fields supported in a single open half
Brillouin cube, summing this diagonal form gives the
complete restriction because no two of their momenta
alias. An exact gauge mode has \(f=0\).

## Long-wavelength matching

For small \(k\), \(A^0=O_d(|k|^2 |f|)\),
\(B^0=O_d(|k||f|)\), and
\(\sum|C|^2=(1+O_d(|k|^2))\sum|f|^2\).
The statement about \(C\) is a uniform relative bound
on its summed norm. The stiffness coefficients satisfy
\(0<\lambda_j\le\beta\) on each nonempty cycle sector
by R479. Thus the coefficient of \(\sum|f|^2\) at
zero momentum in (1) is
\[
                     (1-2^{2-d})\beta+2^{2-d}\lambda_C ,
\]
with \(O_d(\beta |k|^2)\) relative-to-\(|f|^2\) corrections.
This is a limit through nonzero modes. An exactly
constant periodic one-form has no linear curl and is
not a constant-curvature probe.

The classical spin minimization at the eliminated stars
gives the same formula with \(\lambda_A=\lambda_B=\lambda_C
=\beta\). Subtract this star Schur Hessian before
extracting the first fluctuation correction. R479c makes
the remaining sector coefficients \(O_d(1)\), and in
dimension four gives
\[
   \frac{Q_\beta-Q_{\rm classical}}{V}
       = -\frac{71}{576}\sum_{a<b}|f_{ab}|^2
         + O\!\left((|k|^2+\beta^{-1})\sum_{a<b}|f_{ab}|^2\right).
\]
The factor \(1/4\) multiplying the \(C\) correction
is the actual fraction of central faces of each
orientation. This number is a contribution from one
partial star integration. It does not include
eliminating the remaining skeleton, changing the
lattice scale, or matching a renormalized coupling after
a full blocking step.

**Status.** Author Fourier calculation conditional on
the exact R479 center Hessian and the R479c large-beta
correction. The reference Schur term is massless. This
local fluctuation coefficient does not prove a screening
term in a continuum action.

## R480a exact Fourier audit

The two CUDA implementations of the direct oriented-face
reader and the independent Qwen-assisted analytic reader
on the Mac gave identical 26,112 records over both prime
fields. They cover every momentum and six amplitudes on
the side-four and side-eight four-tori. The direct
grounded projection, gauge-zero, zero-momentum, Walsh
norm and transverse gates passed. Canonical stream
SHA-256
`b840e4d819536126caf124d50c8f06a148d98cd4cd5d5063b9041758d5f06157`.
The artificial weights in this fixture check the
normalization and phase conventions of (1).
