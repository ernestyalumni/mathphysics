# YM-R469. Conditional weak-rotor thermal and tensor rank comparison

Fix a periodic SU(2) spatial rectangle and the ordinary rotor
of R466. Set h=u^-1/2, and let \(E_0(u)\) be the global
ground energy. Write \(\nu_j\) for the gauge-invariant
quartic levels of R466 with multiplicity, starting at j=0.
For \(b>0\) define
\[
 f_j(b)=e^{-b(\nu_j-\nu_0)},\qquad F_Q(b)=\sum_{j\ge0}f_j(b).
\]
Under the spectral reduction and localization estimates of
R466, at rotor heat period \(B=b u^{-1/3}\) each of the eight
electric sectors has limiting vacuum-normalized trace
\(F_Q(b)\). Summing gives \(8F_Q(b)\). The full physical
purity tends to
\[
             \frac{F_Q(2b)}{8 F_Q(b)^2},                     \tag{1}
\]
and the center-even purity tends to \(F_Q(2b)/F_Q(b)^2\).
These are fixed-spatial-regulator, weak-coupling limits.
The results are conditional on the refined rotor reduction.

## Spectral convergence and a common summable majorant

The electric character e just changes the coefficients of the
eight center-translated trials in R466 to their character
signs. The lower projected slow functions on the eight charts
also differ by these signs. Their squared norms and slow forms
still have a single identical common copy after the factor
\(\sqrt8\) on one chart. The gauge constraint for that copy
is the same adjoint invariance as in R466. Thus the fixed-index
spectral comparison there extends to every e with the same
\(\nu_j\).

The following argument strengthens fixed-index convergence to
heat traces. In the notation of R466 use shifted rescaled
energies
\[
 \epsilon_{j,e}(h)=h^{-4/3}(E_{j,e}(G_h)-h e_*).
\]
Take the fixed localization exponents \(\gamma,\rho\)
in the windows of R466 and choose
\(0<\delta<1/3-\gamma\). Let
\(\Lambda_h=h^{-\delta}\). All states with
\(\epsilon_{j,e}\le\Lambda_h\) have energy O(h) in G_h.
By \(G_h\ge h^2 K\), their total dimension is polynomially
bounded in \(h^{-1}\): apply the ordinary trace bound at
period \(h^{-1}\) for G_h and the compact link-manifold heat
trace bound for \(e^{-h K}\). On the entire low span the X
Agmon cutoff still produces exponentially small errors.
The per-eigenstate weighted estimate only loses the square
root of this polynomial dimension when applied to a linear
combination of eigenvectors.

Keep the baseline \(he_*\) on all IMS pieces as in the
revised proof. The fast orthogonal mass is at most
\(C(1+\Lambda_h)h^{1/3}\) and the Y-exterior mass at most
\(C(1+\Lambda_h)h^{1/3-\gamma}\). The fixed exterior term
gives a smaller loss. These bounds are uniform over unit
vectors in the stated low span. The map into the rescaled
slow space is consequently an asymptotic isometry there
in each character. The lower relative form estimate bounds
the quartic Rayleigh quotient on the image of each initial
j+1 dimensional span by
\[
             \nu_j\le(1+o(1))(\epsilon_{j,e}(h)+o(1)),        \tag{2}
\]
uniformly for \(\epsilon_{j,e}\le\Lambda_h\).
The scalar errors here depend on h and the fixed rectangle,
not on j in that window. This follows from the uniform norm
loss and the form coefficient in the localized quotient.
The reference quartic heat trace is finite at every b>0:
the retained kinetic part and linear confinement of R466
dominate a Schrödinger form with confining linear potential
whose heat trace is finite.

For modes above \(\Lambda_h\), apply the auxiliary rotor
period \(B_0=h\). Since
\(E_0(u)+u\#P=O(\sqrt u)\) and the shifted rotor dominates K,
\[
 \operatorname{Tr}e^{-B_0(H-E_0)}\le C\operatorname{Tr}e^{-hK}
                                                                  \tag{3}
\]
is polynomial in \(h^{-1}\). The rest of the heat period
\(B-B_0\) gives a factor at most
\(\exp[-b\Lambda_h/4]\) on the omitted modes for small h,
because the rescaled ground level stays bounded and
\(B_0=o(B)\). This high trace tends to zero. On the retained
modes (2) gives a summable quartic heat majorant, and fixed
j convergence now proves the trace convergence. The proof
also applies uniformly for b in any compact positive interval.

## Best rank and a repeated-compression trial

If \(R=8j+s\) with integer j and \(0\le s<8\), the
largest possible fraction of the full heat trace retained by
a rank-R projector tends to
\[
 \frac{8\sum_{k<j} f_k(b)+s f_j(b)}{8F_Q(b)} .              \tag{4}
\]
For center-even states use R ordinary quartic levels and the
single-sector denominator. The upper and lower optimal
projection bounds here follow by summing the ordered
positive eigenvalues. At subsequent \(b\to\infty\),
the full retained fraction tends to \(\min(R,8)/8\);
the full purity in (1) tends to \(1/8\).

The center-character extensions of the R466 localized
oscillator and quartic trials can attain (4) for each fixed
R. Choose trial slow functions that approximate the first
quartic eigenspaces in the form core. This gives a finite
orthonormal trial subspace with the desired Ritz energies
to arbitrary fixed accuracy at the scaled level. Take that
accuracy to zero after taking u large, or use diagonal
exhaustion at the fixed R. If P is its projector and the
time period is obtained by m repeated compressions of
\(e^{-B(H-E_0)/m}\), trace Jensen in a Ritz eigenbasis gives
\[
 \operatorname{Tr}\,(P e^{-B(H-E_0)/m}P)^m
              \ge \sum_{i=1}^R e^{-B(E_i(PHP)-E_0)} .
\]
Indeed the mth power Jensen step uses the positive compressed
transfer, and a second Jensen step uses each trial vector's
spectral measure under H. The upper bound is the sum of the
top R full heat weights by min-max interlacing of the
positive one-step operator before taking powers. Hence the
same optimal rank fraction is approached across any positive
integer choice of m. This assertion concerns the ideal
projector and repeated transfer. Implementation error or
cost of representing the trial states as spatial tensors
requires separate estimates. The local spin window of R467
is one possible ingredient but does not control contractive
tensor ranks.

Status: conditional deduction, pending independent review of
the growing-window norm and polynomial high-tail cutoff. It
addresses the order of limits in R466 and cannot be used as
a physical continuum seed.
