# YM-R428c F. A rank obstruction uniform in the Wilson coupling at short lattice times

## Result

Consider pure periodic four-dimensional SU(2) Wilson theory with even
spatial side \(L\ge4\), \(N=3L^3/4\), and isotropic coupling
\(1\le\beta<\infty\). Write T for its one-step transfer on the full
gauge-invariant Hilbert space and \(\lambda\) for the top eigenvalue.
The following paper argument gives an absolute \(\alpha_*>0\),
independent of L and beta, such that for every real \(p\ge1\),
\[
 \frac{\operatorname{Tr}T^p}{\lambda^p}\ \ge\
 \frac{\operatorname{Tr}_{\rm neutral}T^p}{\lambda^p}\ \ge\
 (1+\alpha_*^p)^N.                                               \tag{1}
\]
A separate elementary bound works at any fixed positive temporal
coupling, including below one. The constants here are deliberately
conservative. The point is the uniformity in the large bare coupling
and the volume dependence at fixed propagation time.

Thus a rank-R approximation by contractions on the two faces of
\(T^{p/2}\) can retain at most
\[
 \min\{1,R(1+\alpha_*^p)^{-N}\}
\]
of its squared Hilbert-Schmidt mass, even if the basis is adapted to
the exact vacuum. Also
\[
 \frac{\operatorname{Tr}T^{2p}}{(\operatorname{Tr}T^p)^2}
 \le (1+\alpha_*^p)^{-N}.                                      \tag{2}
\]
These conclusions hold also within the neutral sector. They concern
the **total rank on the spatial slice**. A network with fixed local
bond dimension and a growing number of cut legs may already have
exponentially growing total rank.

## Labels

**Conjectured.** This is a paper argument with a scoped internal
Codex Sol review of its two main estimates. An end-to-end proof audit
by a different model family and formal verification remain open.
No numerical prediction, simulation or empirical estimate enters
(1). **Inconclusive** for a continuum gap.

## Evidence

### 1. Physical space and conditional densities

Use probability Haar measure for all spatial links. Let
\(X(U)=\operatorname{ReTr}U/2\), \(h(U)^2=\exp(s\sum_P X(U_P))\)
and D be the tensor product of convolution kernels
\[
 K_t(U,V)=\frac{\exp(t X(U^{-1}V))}{c(t)},\quad
 c(t)=\int_{SU(2)}\exp(t X(U))\,dU,\qquad
 a_j(t)=I_{j+1}(t)/I_1(t) .
\]
The label j is twice the spin. Assume \(s\ge0,\ t>0\) until the
uniform argument sets \(s=t=\beta\). The eigenvalue of the single
kernel on every matrix coefficient of label j is \(a_j(t)\).
This is the character calculation in YM-R131 and R428c D.
The positive Bessel series gives trace class on a finite graph.
The positive self-adjoint operator
\(T_{\rm all}=h D h\) on *all* spatial link functions commutes with
vertex gauge and global seam-center transformations. As in YM-R129,
integration of the temporal link gauges inserts the orthogonal
gauge projector. On gauge-invariant functions the physical T therefore
acts as \(T_{\rm all}\). Uniform scalar normalizations cancel throughout.

The kernel of \(T_{\rm all}\) is continuous and strictly positive.
A maximizing eigenvector can be taken nonnegative by replacing it
by its absolute value in the Rayleigh quotient. The integral equation
makes it strictly positive. Any real eigenvector orthogonal to it
at the top eigenvalue would have to change sign, contradicting the
strict improvement under absolute value. Thus the normalized positive
eigenfunction \(\psi\) is unique and fixed by the two symmetries.
In particular the full and physical top eigenvalues coincide.
Use the full product D only in quadratic forms of physical functions.

Put \(u=h\psi\). The eigenvalue equation and two probability measures
used below are
\[
 \lambda\psi=h D u,\qquad
 d\nu=\psi^2\,dU,\qquad
 d\omega=\lambda^{-1}u(U)D(U,V)u(V)\,dU\,dV .                   \tag{3}
\]
Both marginals of \(\omega\) are \(\nu\). This follows by substituting
\(D u=\lambda\psi/h\).

For either measure, condition on every variable except a single link.
The conditional density in that link is a positive mixture of unit
quaternion tilts proportional to \(\exp(b\cdot q)\) on \(S^3\),
where
\[
 |b|\le 4s+2t.                                                 \tag{4}
\]
Indeed each of the four incident plaquettes contributes a linear
functional of norm s to the log of \(h^2\), even at reversed
orientations. For \(\psi^2=h^2(Du)^2/\lambda^2\), write the square
as two independent integrals over the other row, for two additional
linear functionals of norm t each. For \(\omega\) use
\(u=h^2D u/\lambda\). One electric tilt is inside this integral
and the other comes from the explicit D in (3). All remaining
weights are nonnegative. This argument is in product Haar coordinates.
No gauge fixing or conditioning on a gauge orbit is needed.
At fixed other links the holonomy of an elementary plaquette through
the chosen link is obtained by left and right multiplication and
possibly inversion. These operations preserve Haar measure and
are orthogonal on \(S^3\), so (4) holds in holonomy coordinates too.

### 2. Orthogonal functions made from plaquette signs

Choose edge-disjoint elementary spatial squares \(C_i\). At even L
the following lower-corner rules use every positive bond exactly once.

| Plane | Conditions on the origin |
|---|---|
| xy | x and y even |
| xz | x odd and z even |
| yz | y and z odd |

For example the xy family covers precisely the x-links starting
at even x and y-links starting at even y. The xz and yz families
use the remaining x and y links and split the z links by the parity
of z. There are \(3L^3/4\) squares. Shared vertices do not matter.
On odd tori restricting the even-lattice pattern to a nonwrapping
subbox gives \(3L^3/4-O(L^2)\) squares.

For each square choose a real function \(g_i\) of its class angle
\(\theta_i\) and let \(X_i={\bf1}_{g_i>0}\). The zero sets below
have Haar measure zero. Assume that for a pivot link in the square,
given every other link, either sign has probability at least
\(p_0>0\) under \(\nu\). Since earlier signs do not involve that
pivot, \(p_i=\nu(X_i=1\mid X_1,\ldots,X_{i-1})\) lies in
\([p_0,1-p_0]\). Define
\[
 d_i=\frac{X_i-p_i}{\sqrt{p_i(1-p_i)}},\qquad
 f_S=\prod_{i\in S}d_i,\qquad v_S=\psi f_S .                   \tag{5}
\]
Each \(d_i\) has conditional mean zero and conditional second
moment one given the previous signs. The \(2^N\) vectors \(v_S\)
are orthonormal. To check an inner product, integrate out the
largest index in the union using these conditional moments. A
common index contributes one and a differing index contributes
zero. Continue downward. Independence of the signs is unnecessary.

All these functions are gauge invariant and invariant under each
center seam, since every elementary square crosses a seam an even
number of times. Moreover d and g have the same sign on each
square, and \(|d_i|\ge\sqrt{p_0}\). The pointwise sign is important.
An estimate of the average of d alone would not give the following
lower bounds.

If for every S the Rayleigh quotient satisfies
\[
 \langle v_S,Tv_S\rangle\ge\lambda\,\alpha^{|S|},               \tag{6}
\]
convexity of \(x^p\) on the scalar spectral measure of each vector,
followed by summing over an orthonormal family, proves (1) with
\(\alpha\) in place of \(\alpha_*\). This is scalar Jensen for
each vector. It requires no operator convexity for \(p>2\).
The bound on compressed mass follows because every compressed
singular value of \(T^{p/2}\) is at most \(\lambda^{p/2}\).
For (2), \(\operatorname{Tr}T^{2p}\le\lambda^p\operatorname{Tr}T^p\).

### 3. An elementary version at fixed positive t

Here take \(g_i=\chi_1(U_{C_i})=2\cos\theta_i\).
For fixed other links the ratio of any two values of \(\psi\)
is at most \(R_\psi=e^{4s+2t}\) and for u at most
\(R_u=e^{8s+2t}\), by (3) and the four incident plaquettes.
Flipping one pivot by the center exchanges the two signs and
leaves past signs unchanged. The conditional odds are between
\(R_\psi^{-2}\) and \(R_\psi^2\), so
\(|d_i|\ge R_\psi^{-1}\).

Let \(n=|S|\), x the \(4n\) links of these squares and y all
remaining links. The function \(\Phi(x)=\prod_{i\in S}g_i\)
has norm one in x and is a \(D_x\) eigenvector of eigenvalue
\(a_1(t)^{4n}\). Positive spectral projection gives
\[
 \langle v_S,Tv_S\rangle
 \ge a_1(t)^{4n}\langle w,D_y w\rangle,\qquad
 w(y)=\int u(x,y)\Phi(x) f_S(x,y)\,dx .
\]
Put \(m(y)=\int u(x,y)\,dx\). First bound all \(|d_i|\)
pointwise. Then integrate one separate pivot per loop. The Haar
mean of the absolute fundamental trace is \(8/(3\pi)\), and the
conditional density proportional to u is bounded below by
\(1/R_u\) times uniform. Since removing one pivot factor leaves
every other loop factor independent of that pivot coordinate,
\[
 w(y)\ge [8/(3\pi R_\psi R_u)]^n m(y).
\]
This successive conditional estimate always uses the original
positive density proportional to u. The kernel of \(D_y\) is
pointwise nonnegative. Also \(\lambda=\langle u,D u\rangle
\le (e^t/c(t))^{4n}\langle m,D_y m\rangle\) by the pointwise
one-link upper bound. This proves (6) with
\[
 \alpha_{\rm fixed}=a_1(t)^4(c(t)e^{-t})^4
                  [8/(3\pi R_\psi R_u)]^2>0.                   \tag{7}
\]
This estimate deteriorates at large couplings. The next argument
changes both the observable and the comparison of electric kernels.

### 4. Uniform signs and moments at large coupling

Set \(s=t=\beta\ge1\) and
\[
 k=\max(3,\lceil2\sqrt\beta\rceil),\qquad g_i=\cos(k\theta_i).
\]
These are bounded class functions. Their angular frequency grows
on the scale of the inverse width of a single tilted link.
We give uniform constants for both sign probabilities under
\(\nu\) and for the absolute moment under \(\omega\).

Consider one tilt of radius \(\tau\le6\beta\) and direction v on
the unit three-sphere. In polar coordinates
\(q=(\cos\theta,\sin\theta\,n)\), send \(\theta\) toward
\(\pi/2\) by exactly d, allowing it to cross \(\pi/2\), with
\(0<d\le\pi/3\). Keep the axis n fixed. The resulting map F is
at most two-to-one off null sets and its Haar Jacobian on either
branch is at least \(\cos^2 d\), since the new sine is
\(\sin\theta\cos d+|\cos\theta|\sin d\).
At the shifted point the tilted density is at least the original
one times \(e^{-\Omega(q)}\), where
\[
 \Omega(q)=\tau d^2/2+\tau d\sqrt{1-(v\cdot q)^2}.
\]
Indeed \(Fq=q\cos d+e\sin d\) for a unit tangent e. The projection
of v into the tangent space has the stated length. If f is a
nonnegative observable with \(f(q)+f(Fq)\ge1\), change of variables
on the two branches gives
\[
 \mathbb E f\ge\frac{\cos^2 d}{2}
                \mathbb E[e^{-\Omega}f(Fq)] .
\]
The same inequality with \(f(q)\) on the right is immediate.
Adding and using Jensen gives
\[
 \mathbb E f\ge\frac{\cos^2d}{4}
   \exp[-\tau d^2/2-d\sqrt{3\tau}].                            \tag{8}
\]
For the last step, spherical integration by parts at
\(y=v\cdot q\) gives
\(\tau\,\mathbb E(1-y^2)=3\mathbb E y\le3\) since
\(\Delta y=-3y\) and \(|\nabla y|^2=1-y^2\).
The zero-tilt case follows directly.

With \(d=\pi/k\), each of the two sign indicators is exchanged
with its complement. With \(d=\pi/(2k)\), the two absolute values
are \(|\cos(k\theta)|\) and \(|\sin(k\theta)|\), whose sum is at
least one. By (4), (8), and \(k\ge2\sqrt{\beta}\), we can take
\[
 p_0=\frac1{16}\exp(-3\pi^2/4-3\pi/\sqrt2),\qquad
 \eta=\frac3{16}\exp(-3\pi^2/16-3\pi/(2\sqrt2)).              \tag{9}
\]
Here \(p_0\) bounds either conditional sign probability below,
and \(\eta\) bounds the conditional mean of \(|g_i|\) below.
The constants hold for each tilt and hence for each mixture.
The two calculations use the local law of one pivot given every
other link, including the other replica in the case of \(\omega\).

### 5. Moving a bounded angular multiplier through the electric kernel

For a subset S write \(G=\prod_{i\in S}g_i\), and write \(M_G\)
for multiplication by G. The \(4n\) selected links are the links
of these n squares. Let \(D'\) use coupling \(\beta/2\) on selected
links and \(\beta\) on the other links. We claim the two different
comparisons
\[
 M_G D'M_G\ \le\ R^{4n}D\quad\hbox{as quadratic forms},
 \qquad
 D'(U,V)\ \ge\ 2^{-6n}D(U,V)\quad\hbox{pointwise},             \tag{10}
\]
where \(R=\exp((k^2+2k)/\beta)\le e^{15}\).
Neither comparison replaces the other.

For the form comparison, \(M_G\) is a contraction. The identity
\(2\cos(k\theta)=\chi_k-\chi_{k-2}\) shows that its multiplication
raises each selected twice-spin by at most k. This follows by
the tensor product rule, or by viewing the two characters as
matrix coefficients on each bond of the loop with the indices
contracted around the square. The squares use distinct bonds.
For selected labels let \(P_{\bf a}\) project onto the simultaneous
cutoffs \(j_e\le a_e\). The positive contraction
\(M_G P_{\bf a} M_G\) has range in \(P_{{\bf a}+k}\), so is bounded
above by that projection. The coefficients \(a_j(b)\) decrease
to zero in j. On a single link, convolution is therefore the
positive sum of cutoff projections with weights
\(a_j(b)-a_{j+1}(b)\). Tensor these sums and shift the cutoffs
as just described. On an output label \(\ell\) the resulting
multiplier per selected bond is \(a_{(\ell-k)_+}(\beta/2)\).
Unselected factors commute with the multiplication.

For clarity, put \(r_j(b)=I_{j+1}(b)/I_j(b)\).
The Bessel recurrence and decrease of the ratios with j give
\[
 e^{-\operatorname{arsinh}((j+1)/b)}
 \le r_j(b)\le e^{-\operatorname{arsinh}(j/b)},\qquad j\ge1 .
\]
For the lower bound use \(1/r_j=2(j+1)/b+r_{j+1}\le
2(j+1)/b+r_j\). For the upper bound use
\(1/r_{j-1}=2j/b+r_j\le1/r_j\). The ratio comparison follows
from the Riccati first-crossing proof as in R428c D, including
\(r_0\). In particular \(a_j(b)=\prod_{i=1}^j r_i(b)\).
For \(\ell=m+k,\ m\ge0\) we have
\[
 \log\frac{a_m(\beta/2)}{a_{m+k}(\beta)}
 \le \sum_{i=1}^k \operatorname{arsinh}((i+1)/\beta)
 +\sum_{i=1}^{m}\big[\operatorname{arsinh}((i+k+1)/\beta)
                       -\operatorname{arsinh}(2i/\beta)\big].
\]
Only \(i\le k\) can contribute positively to the second sum.
The derivative of \(\operatorname{arsinh}\) is at most one.
Both sums together are bounded above by
\([(k^2+3k)+(k^2+k)]/(2\beta)\).
If \(\ell<k\), the first sum alone suffices. This proves the first
comparison in (10), since \(k\le3\sqrt{\beta}\).

For the second comparison, the distribution of the first coordinate
of a uniform quaternion gives
\[
 e^{-b}c(b)=\frac{2}{\pi}\int_0^2 e^{-by}\sqrt{y(2-y)}\,dy .
\]
Restrict the integral at b to \(0\le y\le1\) and set \(z=2y\).
It is at least \(2^{-3/2}\) times the integral at \(b/2\).
The minimum of \(K_{b/2}/K_b\) is attained when the two links
coincide, giving that same lower bound. Multiplication over the
\(4n\) links proves (10).

### 6. Uniform Rayleigh estimate and limitations

Use (10) first on the form and then on the pointwise nonnegative
function \(G f_S\). By (5) and (9),
\[
\begin{split}
 \langle v_S,Tv_S\rangle
 &=\langle u f_S,D u f_S\rangle\\
 &\ge R^{-4n}\langle u G f_S,D'u G f_S\rangle\\
 &\ge \lambda R^{-4n}2^{-6n}p_0^n
   \mathbb E_\omega\prod_{i\in S}|g_i(U)g_i(V)|\\
 &\ge \lambda\,[e^{-60}2^{-6}p_0\eta^2]^n .                   \tag{11}
\end{split}
\]
After the pointwise lower bound on the d factors, each remaining
absolute value has a pivot link present in no other remaining
factor. Condition under the original measure \(\omega\) to remove
one factor at a time, each contributing at least \(\eta\).
This yields (6) with the positive universal
\(\alpha_*=e^{-60}2^{-6}p_0\eta^2\), establishing (1).

If a rank-R retained fraction is to exceed \(1-\epsilon\), it
is necessary that
\[
 \log R\ge N\log(1+\alpha_*^p)+\log(1-\epsilon).
\]
For fixed p the required rank grows at least exponentially in the
spatial volume, even when beta varies arbitrarily in \([1,\infty)\).
For \(p\le c\log N\) with \(0<c<1/|\log\alpha_*|\),
\(N\log(1+\alpha_*^p)\) still diverges by
\(\log(1+x)\ge x/2\) on \([0,1]\).
Similarly the necessary condition for a purity cost at most d is
\(N\log(1+\alpha_*^p)\le d\). The constants are too small for
a useful quantitative exclusion on ordinary simulated sizes.

## Not done / not checked

The target Wilson family has short period p and spatial side \(2p\).
In this regime \(N\alpha_*^p\) tends to zero. This argument neither
excludes nor certifies its seed. It bounds aggregate spectral weight,
not the lowest excitation, and is compatible with positive, zero or
poorly resolved gaps in a limiting theory. It does not bound the
resources needed to approximate one eigenvector or the complexity
of a network representing many states implicitly. A reviewer should
check the physical projector in (3), the sign filtration in (5),
both inequalities in (10), and the order of conditioning in (11).
The fixed-coupling and uniform arguments have distinct constants.
The uniform argument does not use the finite-volume arithmetic in
R428c D or the O(3) estimates in R428c E.
