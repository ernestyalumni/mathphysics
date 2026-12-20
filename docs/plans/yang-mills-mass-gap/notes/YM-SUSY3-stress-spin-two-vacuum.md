# YM-SUSY3. A spin-two vacuum spectral target for the projected stress curl

Status: paper derivation, conditional on a positive-metric local continuum stress tensor with the standard Lorentz spectral decomposition. Await independent review. Related to SUSY2 (translation bootstrap) and Xu arXiv:2612.20720v2 §7 and Appendix D. See A. Cappelli, D. Friedan, J. I. Latorre, Nucl. Phys. B352 (1991) 616–670, spectral decomposition of the stress tensor, and D. Karateev, arXiv:2012.08538, equations (3.49)–(3.53), (4.13), (5.15) for the positive spin-two convention and conformal limit. The calculation below derives a specific projection and moment criterion; no novelty claim about the underlying spectral representation.

## 1. The stress curl sees the timelike spin-two channel

Use signature +---. Write \(k=(\omega,\mathbf p)\), \(s=k^2>0\), and use a positive spectral measure \(d\rho_2(s)\) multiplying \(s^2\) times the massive spin-two projector in the transverse symmetric tensor space, with the scalar mass-shell measure \(d^3p/(2\omega(2\pi)^3)\), \(\omega=\sqrt{s+|\mathbf p|^2}\). This is the spin-two normalization of Karateev (3.49)–(3.53), with metric sign changed. We allow a measure rather than only an absolutely continuous spectral density.

For the ordinary conserved stress tensor, the timelike spin-zero amplitude is a multiple of \(k_\mu k_\nu-sg_{\mu\nu}\). The antisymmetric first derivative of this is a multiple of the metric-trace tensor \(k_\alpha g_{\beta\gamma}-k_\beta g_{\alpha\gamma}\), so its trace-free antisymmetric projection vanishes. On transverse traceless spin two, the antisymmetric first derivative is already trace-free (by transversality and tracelessness) and has zero cyclic sum (by symmetry). Thus the projected stress curl equals
\[
 D_{\alpha\beta\gamma}=\tfrac i2(k_\alpha T_{\beta\gamma}-k_\beta T_{\alpha\gamma})
\]
on these amplitudes. Here we choose the antisymmetric projector with factor 1/2. Different fixed normalization multiplies the positive bounds by a constant. In particular a scalar stress improvement of the form \((\partial_\mu\partial_\nu-g_{\mu\nu}\Box)\phi\) vanishes under this projection.

We initially restrict all statements to the timelike spectral part. If the light-cone contribution is annihilated as in Xu Appendix D.1 (positive-metric finite tensor covariance on the nonzero null cone, with null-rotation invariant amplitudes and conservation), and the zero-momentum contribution is killed by the derivative, they apply to the full vacuum spectral measure. This null-cone step needs the stated continuum covariance and positivity; it is not a lattice statement.

## 2. Explicit energy weight

By a spatial rotation take \(k=(\omega,0,0,p)\). Choose a Lorentz-orthonormal spacelike transverse trio
\[
 e_1=(0,1,0,0),\quad e_2=(0,0,1,0),\quad
 e_3=(p/\sqrt{s},0,0,\omega/\sqrt{s}).
\]
The five spin-two polarizations are \(T^{\mu\nu}=e_i^\mu e_j^\nu Q_{ij}\) with Q an orthonormal real basis of symmetric traceless 3-by-3 matrices. The polarization sum satisfies \(\sum_Q |Q_{ij}|^2=(1+\delta_{ij})/2-\delta_{ij}/3\). Put \(K=\omega^2+p^2=2\omega^2-s\). The Euclidean squared lengths of e_i are \(1,1,K/s\); the bivectors \(k\wedge e_i\) are mutually Euclidean-orthogonal with ordered-index squared norms \(2K,2K,2s\). Indeed the longitudinal bivector norm uses \(K^2-4\omega^2p^2=s^2\). Hence summing over all ordered tensor components I and spin-two polarizations gives
\[
 \sum_{I,Q}|D_I(Q,k)|^2
 =\frac14\sum_{i,j}
     \|k\wedge e_i\|^2\|e_j\|^2
                    \bigl(\tfrac12+\tfrac16\delta_{ij}\bigr)
 = \tfrac32 K+\tfrac12s+\frac{K^2}{2s}.
\]
Multiplying by the chosen spin-two spectral normalization \(s^2\), the exact nonnegative weight in the vacuum spectral measure is
\[
 W(s,\omega)=\tfrac12s K^2+\tfrac32s^2 K+\tfrac12 s^3 .
\]
Spatial rotations preserve the summed component norm. Since \(s\le\omega^2\) and \(\omega^2\le K\le2\omega^2\), W is bounded above and below by absolute positive constants times \(s\omega^4\). At rest it is \(5s^3/2\). This calculation displays the extra factor s retained even at highly boosted, near-null timelike momenta.

Define \(V(E)=\sum_I\|P_E D_I(0)\Omega\|^2\), in the spectral energy-compressed convention, with the derivative killing the vacuum atom. For the timelike part the expression is
\[
 V_{\rm time}(E)=
 \int_{(0,E^2]} d\rho_2(s)
   \int_{|\mathbf p|\le\sqrt{E^2-s}}
    \frac{d^3p}{2\omega(2\pi)^3} W(s,\omega).
\]
There are constants \(c,C>0\), independent of e and the measure, with
\[
 cE^6\int_{(0,E^2/4]}s\,d\rho_2(s)
 \le V_{\rm time}(E)
 \le CE^6\int_{(0,E^2]}s\,d\rho_2(s).
\]
For the upper, use \(\omega\le E\), W≤CE^4 s, and the radial shell volume bounded by CE² since \(p^2/\sqrt{p^2+s}\le p\). For the lower at each \(s≤E²/4\), restrict \(p∈[E/4,E/2]\). Then \(\omega<E\), \(K\ge p²\), W≥c E^4s, and that band has measure at least cE². No regularity of the mass measure was assumed.

As a result, the strict **vacuum** low-energy scale in Xu (D.3) for D is exactly equivalent, under the stated null-cone condition, to
\[
 V(E)=o(E^{10})
 \quad\Longleftrightarrow\quad
 \int_{(0,u]}s\,d\rho_2(s)=o(u^2)\quad (u\downarrow0).
\]
The lower bound with E replaced by 2E proves necessity; the upper proves sufficiency. This is a weighted spectral moment, weaker than a literal gap of the spin-two spectral support. It covers singular positive mass measures. For a nontrivial four-dimensional conformal theory the spin-two density in this convention is a positive constant by Karateev (4.13), (5.15), so the weighted integral is proportional to u² and the strict condition fails. This agrees with SUSY2's explicit free scalar comparator.

## 3. A possible reflected-correlation target

For a fixed, correctly normalized local stress curl in the constructed continuum theory, define the time-only positive vacuum return
\[
 C_D(t)=\sum_I\langle D_I(0)\Omega,e^{-tH}D_I(0)\Omega\rangle
       =\int e^{-t\omega}\,dV(\omega),\quad t>0 .
\]
Here the expression is understood via the spectral/appropriate reflected Euclidean smearing limit, including time-index continuation factors. Assume polynomial high-energy growth and no vacuum atom. Then
\(V(E)\le e\,C_D(1/E)\), so \(C_D(t)=o(t^{-10})\) gives the required strict vacuum estimate. Conversely \(V(E)=o(E^{10})\) gives the return decay by \(C_D(t)=t\int_0^\infty e^{-tE}V(E)dE\), splitting at fixed small E and using polynomial growth for the tail. Thus this is an equivalent positive reflected observable target with the full four-dimensional point-field scaling. Fixed spatial smearing or unrenormalized lattice operators must have their own normalization/limit analysis.

The actual SU(2) continuum construction would need to produce a stress tensor with conserved Ward identities and the appropriate spectral normalization, then prove these strict low-energy estimates. Even proving the vacuum spectral condition above would leave SUSY2's key all-state bound \(B(E)=o(E^5)\) and the soft-transfer operator estimate \(\alpha>1\) open. No tensor finite-volume plateau or selected spin-two spectral measure implies a common mass gap.
