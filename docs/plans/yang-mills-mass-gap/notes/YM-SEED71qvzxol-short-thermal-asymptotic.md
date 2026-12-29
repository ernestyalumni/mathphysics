# YM-SEED71qvzxol. The short thermal count with its leading coefficient at arbitrary spatial size

## Result

Use ordinary periodic four-dimensional SU(2) links, unit quaternion price \(1-\operatorname{Re}U_f\), probability Haar and coupling t. Take the positive transfer \(T_B\) with the site projection, spatial triple B, \(V_B=\prod B_i\), and
\[
 z_B(h)=\log\operatorname{Tr}(T_B/\|T_B\|)^h,\qquad
 K(h;B)=2z_B(h)-z_B(2h).
\]
For \(p\in[-\pi,\pi]^3\) let
\[
 \rho(p)^2=4\sum_i\sin^2(p_i/2),\quad
 \omega(p)=2\operatorname{asinh}(\rho(p)/2),\quad
 F(h)=6\int-\log(1-e^{-h\omega(p)})\,\frac{d^3p}{(2\pi)^3}.
\]
Fix \(0<\delta<1/26\), \(A=4\lceil t^\delta/4\rceil\). The claim is a **two-sided** estimate on the original Wilson spectrum, with all multiplicities, uniformly over integer periods
\[
 \boxed{\quad
 \left|z_B(h)/V_B-F(h)\right|\le C_\delta\frac{\log t}{A^3}
           \qquad(B_i\ge A,\ h\ge3).
 \quad}                                                             \tag{1}
\]
In particular for \(h\to\infty,\ h^3\log t=o(A^3)\),
\[
 \frac{h^3z_B(h)}{V_B}\to\frac{\pi^2}{15},\qquad
 \frac{h^3K(h;B)}{V_B}\to\frac{\pi^2}{8}.                            \tag{2}
\]

The error for \(K/V_B\) about \(2F(h)-F(2h)\) is at most three times the error in (1). The same statement holds after taking an infinite-spatial-volume limit if it exists. The proof does not take that limit. At the native long time \(m\) with \(B_i=2m,\ \log m\asymp t\), the absolute error in (1) alone is too large to test the physical threshold. Section 6 uses (2) to fix the initial coefficient of a single-ring response test.

**Conjectured** paper estimate. **Source-claims** are the one-face comparison of SEED71qvzxd §1, the finite positive transfer of R388 and the elementary chart in SEED71qvzxok §§1–2 (OK). This proof does not require a bound on the thermal count at any other width. The last application uses SEED71qvzvg (VG).

**Evidence.**

~~~sh
git ls-tree -r --name-only 93c8521e7 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-(R388|SEED71qvz(vg|xd|xok))-'
~~~

### 1. Reduction to a flat determinant

First take spatial sides \(A/2\le B_i\le A\) and time \(3\le n\le A\), \(W=nV_B\), periods \(N=(n,B)\). Put \(g=\log Z\) for the log Wilson partition, including the constant in the price. The zero momentum in a sum over the full four-torus means the single ordinary zero, even after an angle shift. Put
\[
 D(p)=\sum_{\nu=0}^3|1-e^{\mathrm i p_\nu}|^2,\qquad
 \mathcal D_0=\prod_{p\ne0} D(p)^{-3}.
\]
We will show that for a scalar \(c_0(t)\) independent of shape,
\[
                    g=W c_0(t)+\log\mathcal D_0+O(\log t).           \tag{3}
\]

Use the co-closed mean-zero slice \(\mathscr V\), the pinned site frames and exactly the thresholds of OK (2), now at the A above. Write
\(U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\).
For clarity the proof of OK §§1–2 extends through this whole range. The only side constraints in the differential and uniqueness argument are the inverse frequency bound \(O(A)\), \(\sqrt W\le A^2\), paths of length \(O(A)\), the lower \(|1-e^{\mathrm i p_i}|\ge4/N_i\) when \(p_i\ne0\), and uniform invertibility of the exponential differential on the angle caps. All hold even at \(n=3\). For coverage use
\(\eta=Ct^{-1/2}\sqrt{\log t}\). The one-face estimate and a union bound give the all-chord bound \(\eta\) with probability at least \(1-t^{-20}\). The handle commutators, sorted paths and continuation of OK §2 give an initial distance \(O(\sqrt\eta)\) to collinear angles and a displacement \(O(A^7\eta)\) for the inverse. Both are \(o(A^{-6})\) since \(A^{13}\eta=o(1)\). Thus if \(Z_0\) is the mass in the identity-sign chart,
\[
                Z_0\le Z\le16 Z_0/(1-t^{-20}).
\]
No allocation of overlap between sign images is required.

For a within the caps write c for its nearest collinear projection as in OK, with the same individual bounds. Use a measurable choice in ties. Let \(J(a,v)\) be the volume Jacobian in ordinary round link and frame coordinates, counting Lebesgue measure on v and ordinary twelve-dimensional Lebesgue measure on a. Let \(Q_c\) be the Hessian of the price sum S on the slice at \((c,0)\). Then uniformly
\[
 \begin{split}
       \log J(a,v)&=\log J(c,0)+O(A^{-1}),\\
 S_a(0)+\tfrac12\langle v,(Q_c-C A^{-6}I)v\rangle
        &\le S_a(v)
         \le S_a(0)+\tfrac12\langle v,(Q_c+C A^{-6}I)v\rangle .
 \end{split}                                                        \tag{4}
\]
The first derivative of \(S_a\) at \(v=0\) is a constant array by translation and vanishes on the slice. The second line now follows from the local face Hessian and bounded incidence, with \(Q_c\succeq c_*D\) by OK. In particular we keep \(S_a(0)\) without expanding its product with t.

For the first line take **mean-zero** site velocities in the differential. To match the pinned one, subtract the value at the origin and add infinitesimal simultaneous conjugation by that value to both a and v. This preserves the slice. The change is triangular on velocities. Its determinant has modulus \(W^{3/2}\), since projection of pinned site vectors onto their mean-zero parts has determinant of modulus \(W^{-3/2}\) in counting metrics. Indeed for each real component the projection Gram on the free \(W-1\) coordinates is \(I-\mathbf1\mathbf1^*/W\). This factor is independent of v and a. With constant velocities measured in the metric \(W|da|^2\), the mean-zero inverse norm at \((c,0)\) is at most \(C A\) by OK §1 before repinning. The mean-zero differential changes by \(O(A^{-6})\) in operator norm, in the same trivializations. Taking the log determinant thus costs at most \(CWA^{-5}=O(A^{-1})\). The conversion of the constant velocities to ordinary Lebesgue measure is also independent of a and v.

The transverse dimension is \(9(W-1)\). Perturbing \(Q_c\) by \(\pm C A^{-6}I\) changes its log determinant by \(O(W A^{-4})=O(1)\), by its lower bound. Under either normalized Gaussian with the corresponding precision multiplied by t, each component variance is at most \(C A^2/t\). The fraction outside the cutoff is at most \(C W\exp(-c_* t/A^{14})=o(1)\). Equations (4) and Gaussian integration therefore give
\[
 Z_0=e^{O(1)}\,\mathcal V^{-3W-1}
       (2\pi/t)^{9(W-1)/2}
       \int_{\mathcal A}
        e^{-tS_a(0)}J(c,0)(\det Q_c)^{-1/2}\,da,                   \tag{5}
\]
where \(\mathcal V=2\pi^2\), \(\mathcal A\) is the angle domain of OK (2), and \(e^{O(1)}\) denotes two-sided bounds. Indeed the original \(4W\) round link volumes carry probability normalization and the \(W-1\) site volumes integrate out.

### 2. Cancellation at fixed commuting angles

Write \(c_\nu=\phi_\nu n_0\) for one unit imaginary axis \(n_0\). For any nonzero four-momentum p use the simultaneous complex color eigenbasis and \(s=0,\pm1\), with symbols
\[
      z_\nu=1-e^{\mathrm i p_\nu},\qquad
      B_\nu=1-e^{\mathrm i(p_\nu+2s\phi_\nu)} .
\]
The letter B in this computation is a four-symbol. The slice is \(z^\perp\). In the mean-zero frame differential its longitudinal Jacobian is \(|z^*B|/|z|\) after eliminating the transverse columns. On the slice the Maxwell form is
\(
 |B|^2 I-(P_{z^\perp}B)(P_{z^\perp}B)^*
\),
with determinant
\(
 |B|^4 |z^*B|^2/|z|^2
\).
Their ratio after inverse square root of the second is \(|B|^{-2}\). Complexification of real maps computes their real determinant in modulus, with all conjugate labels included exactly once. In particular the count is over the full momentum table, without additional doubling.

There are twelve constant link columns, with exponential determinant \(\prod_\nu {\rm sinc}^2(\phi_\nu)\) and metric conversion \(W^6\). The pinning factor of §1 divides by \(W^{3/2}\). Thus
\[
 J(c,0)(\det Q_c)^{-1/2}
    =W^{9/2}\left(\prod_\nu {\rm sinc}^2(\phi_\nu)\right)
               \prod_{s=0,\pm1}\prod_{p\ne0}D(p+2s\phi)^{-1}.       \tag{6}
\]
All sinc factors are bounded above and below by positive constants, also at zero.

### 3. The angular integral

We need an upper estimate on the determinant with one ordinary site mode removed. For \(|\sigma_\nu|\le1.1\pi/N_\nu\) put
\(H_\sigma(u)=\sum_p \exp[-uD(p+\sigma)]\).
One has \(H_\sigma\le H_0\). Indeed the heat kernel is the exponential series of the nearest-neighbor shifts with the phase of each step, multiplied by \(e^{-8u}\). The trace sums the contributions of returning walks. Removing their phases dominates the sum.

The log of the ratio of shifted to unshifted inverse determinants after deleting p zero is
\[
 \int_0^\infty
       [H_\sigma(u)-H_0(u)+1-e^{-uD(\sigma)}]\frac{du}{u}.
\]
Through \(A^2\) its upper cost is at most \(C(1+\log A)\) by \(\min(1,uD(\sigma))\). Above \(A^2\), retain the shifted terms with \(p\ne0\) only. For grid labels k of smallest absolute value,
\[
        D(p+\sigma)\ge c_*D(p)\ge c_*' |k|^2/A^2 ,
\]
by the longitudinal symbol bound, or the componentwise triangle inequality on nonzero coordinates. The integral of the resulting Gaussian sum on \(k\ne0\) is bounded. This proves an upper cost \(O(\log A)\) and does not assume diamagnetism for the deleted determinant.

For a lower bound restrict the twelve angles to \(|a|\le t^{-1}\), fully inside \(\mathcal A\). The sum \(tS_a(0)\le C t W|a|^4=o(1)\). In (6) the log price of the shifts relative to \(\mathcal D_0\) is at most \(C W A t^{-1}=o(1)\) by the nonzero frequency floor. The volume of the ball costs \(O(\log t)\). For the upper bound discard the nonnegative price, use bounded angular volume and the preceding determinant estimate. This gives (3), with
\[
                    c_0(t)=-3\log\mathcal V+
                                      \tfrac92\log(2\pi/t).
\]

### 4. A common pressure across the small spatial boxes

For the remainder B refers to the spatial triple. In each spatial frequency \(p\ne0\) on B,
\[
 \prod_{j=0}^{n-1} \big[4\sin^2(\pi j/n)+\rho(p)^2\big]
         = e^{n\omega(p)} (1-e^{-n\omega(p)})^2 .
\]
Use the squared modulus of \(1-e^{-\omega(p)+2\pi\mathrm i j/n}\) and the polynomial with roots of unity. For \(p=0\) remove \(j=0\), giving \(n^2\) by the derivative at one.

Set \(\langle\cdot\rangle\) for normalized integration on the three-dimensional frequency torus and \(\langle\cdot\rangle_B\) for its grid average. With \(f(u)=-\log(1-e^{-u})\), set \(f(n\omega(0))=0\) in the discrete sum. Then (3) gives
\[
 \frac{g(n,B)}{nV_B}
    =c_0(t)-3\langle\omega\rangle_B+
             \frac{6}{n}\langle f(n\omega)\rangle_B+
                        O\left(\frac{\log t}{nA^3}\right).
\]
The two needed grid error bounds are
\[
 \begin{split}
 |\langle\omega\rangle_B-\langle\omega\rangle|
                      &\le C A^{-4},\\
 |\langle f(n\omega)\rangle_B-\langle f(n\omega)\rangle|
                      &\le C A^{-3}(1+\log A).
 \end{split}                                                        \tag{7}
\]
To see this, resolve a punctured neighborhood of zero into smooth dyadic annuli of radius u, and include the smooth remainder at scale one. Derivatives of order j of the first symbol on such an annulus are \(O_j(u^{1-j})\), since \(\rho^2\) vanishes quadratically. Its localized Fourier coefficients at l are at most
\(C u^4(1+u|l|)^{-5}\)
by integration by parts. Summation yields \(C(1+|l|)^{-4}\). The absolute Fourier sum over all nonzero aliases \(l=(B_i k_i)_{i=1}^3\) is \(O(A^{-4})\).

For the second symbol first excise a smooth ball of radius \(1/A\) with transition out to \(2/A\), containing no nonzero grid point. The removed integral costs at most \(C A^{-3}(1+\log A)\) by \(n\ge3\).
On the remaining scales \(u\gtrsim1/A\) the derivative bounds are \(C_j u^{-j}(1+\log A)\). This follows by the chain rule, since \(x^j f^{(j)}(x)\) is bounded for every \(j\ge1\), and \(n\omega\gtrsim u\). On each annulus the alias sum therefore costs at most
\(C(1+\log A)u^3(Au)^{-5}\),
using absolute convergence of the differentiated bound. The geometric sum proves (7).

Write \(P(t)=c_0(t)-3\langle\omega\rangle\), a scalar independent of every period. We have proved
\[
 \frac{g(n,B)}{nV_B}=P(t)+F(n)/n+O\left(\frac{\log t}{nA^3}\right)
            \qquad(3\le n\le A,\ A/2\le B_i\le A).                  \tag{8}
\]

### 5. Spatial extension and removal of the actual vacuum

Fix the three other periods and vary one axis x. Write \(p(x)\) for the log partition per site, \(G(x)=xp(x)\). The transfer in this direction is positive. Its power sums give that p is decreasing by the monotonicity of sequence norms, and G is convex on the integers by Cauchy–Schwarz. For \(X\ge A\),
\[
      p(A)\ \ge\ p(X)\
          \ge\ p(A)+(1-A/X)[p(A)-p(A/2)]
          \ge 2p(A)-p(A/2) .                                       \tag{9}
\]
The middle bound is the slope inequality for G on the intervals from \(A/2\) to A and from A to X. This is a statement about all eigenvalues of the transfer taken in the varying direction.

If two input values are within \(\epsilon\) of one common number, every extended value is within \(3\epsilon\) of the same number. Apply (9) three times to (8) with fixed n. The error grows by at most 27 and (8) holds uniformly for \(B_i\ge A\).

We have
\[
 F(n)=\frac{\pi^2}{15 n^3}+O(n^{-5}).
\]
Indeed \(\omega\ge c|p|\) and \(|\omega-|p||\le C|p|^3\) on the principal cube. The integral of the replacement error is bounded by \(C\int_0^\infty n x^5/(e^{cnx}-1)\,dx=O(n^{-5})\), and the Euclidean integral outside the cube is exponentially small. The radial integral at \(n=1\) on \(\mathbb R^3\) has value
\(6(2\pi^2)^{-1}\int_0^\infty x^2f(x)\,dx=6\pi^{-2}\sum_{j\ge1}j^{-4}=\pi^2/15\)
by positive expansion. The last sum follows, for example, by Parseval on \(x^2\) on \([-\pi,\pi]\).

In particular the pressure at both \(n=A/2,A\) differs from \(P(t)\) by at most \(C\log t/A^4\). Now use (9) once in time and take that period to infinity at each fixed t and B. The resulting pressure is \(\Lambda_B/V_B\), with \(\Lambda_B=\log\|T_B\|\), by the same trace formula. Thus
\[
          |\Lambda_B/V_B-P(t)|\le C\log t/A^4.
\]
For \(h\le A\) subtract this pressure from (8) at \(n=h\), after spatial extension, and multiply by h to obtain (1). For \(h>A\) use \(0\le z_B(h)\le z_B(A)\) and \(0<F(h)\le F(A)\). This proves (1) and the two limits in (2). In the second limit the multiplier is \(2-2^{-3}=15/8\).

### 6. The starting constant on one terminal ring

Take integer m with \(\log m\asymp t\) and \(B_i=2m\). Let \(H=2\lfloor m/2\rfloor\). Fix \(0<\kappa<\delta<1/26\), and put
\[
 l=\left\lfloor\log_2\frac{H}{2t^\kappa}\right\rfloor,\quad
 b=\left\lfloor\frac{H}{2^{l+1}}\right\rfloor,\qquad a_i=2^i b.
\]
Then \(b\asymp t^\kappa,\ 2a_l\le H,\ 2a_l/H\to1\). There is no divisibility condition on the returned m. For the same single H-ring let \(\gamma_i\) be the exact spectral response VG (3) at each \(a_i,\ i<l\), equivalently OK §6. All observations use the true law.

Use VG (1),(5), retaining the exact prefactor in the latter. Then
\[
 \begin{aligned}
 z_B(m)
      &\le \frac{H-b}{H-3b}\ z_B(2b)\prod_{i<l}\gamma_i\\
      &\le \left(\frac{8\pi^2}{15}+o(1)\right)
                    \prod_{i<l}(8\gamma_i).                         \tag{10}
 \end{aligned}
\]
Indeed (2) applies at \(2b\) and the geometric multiplier in front of \(\pi^2/15\) is \((m/(2^l b))^3\to8\). One may improve (10) by the actual shorter-distance mutual information as in VG. The prefactor pertains to the indicated schedule.

For example the following is a sufficient test for the .061 threshold,
\[
 \liminf_{t\to\infty}\ \sum_{i<l}\log\frac{1}{8\gamma_i}
                     \ \ge\ \log\frac{8\pi^2}{15\cdot.030}.          \tag{11}
\]
A zero factor gives infinite gain. Under (11), (10) implies \(\limsup z_B(m)\le.030\) and \(\limsup K(m;B)\le.060\). The sum is signed and allows individual increases. The same implication holds if the product uses upper responses with vanishing total propagated additive error as in VG. A matching lower comparison at short time describes which states a computation must retain. For instance (2) gives \(\log\operatorname{Tr}(T_B/\|T_B\|)^{2b}\sim(\pi^2/15)(m/b)^3\). This is large even though its spatial density vanishes.

**Not done.** The short-width expansion leaves a volume-dependent error. The response test (11) on the rest of the terminal ring is unproved at physical coupling. No continuum conclusion follows without that or another physical input, the native return conditions, and the reconstruction hypotheses. All estimates here are paper arguments. No finite lattice counts have been measured.
