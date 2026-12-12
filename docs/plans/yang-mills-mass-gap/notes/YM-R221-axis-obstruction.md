# YM-R221 | A spatial obstruction to bounding the thermal trace by entropy decay

## Result

There is a single real scalar field with local, translation-invariant and hypercubic-invariant action in four dimensions, with positive transfers in every direction, for which all of the following hold at the same coupling on every spatial torus.

* The ordinary periodic and stationary block logarithmic Sobolev coefficients are at most \(M^2/t\) at \(t=a_0\log M\), for fixed \(a_0>0\).
* The stationary transfer satisfies the homogeneous norm improvements of the type in YM-R215 and YM-R217. The analog of the one-crossing pressure test of YM-R218 holds with **zero defect** at \(\alpha=4M\). The pressure proof in Section 3 allows arbitrary symmetric input probabilities, even for these unbounded spins.
* At every fixed positive integer \(b\) and \(m=bM\), the absolute reference cost satisfies
\[
     K_m=2\log Z(m,2m,2m,2m)-\log Z(2m,2m,2m,2m)
                        \asymp_b M .                               \tag{1}
\]
Thus the spatial cost density tends to zero, but no fixed physical multiplier gives a bounded absolute cost. The obstruction is a set of low-energy spatial momenta concentrated near the coordinate axes. The local dimension and interaction range are fixed. There is no choice of a new law when a side length is changed.

The scalar example uses a positive spatial matrix in each temporal coupling. Section 5 gives a link-field variant with an identity crossing on the spatial links. Section 6 gives two sufficient stiffness tests in the scalar class. Section 7 shows why the Wilson fixed-width bound would suffice in a larger Gaussian class with a special interpolation property. These comparisons concern the inference from entropy, locality and axis symmetry. They do not settle the reference bound for fundamental \(SU(2)\) Wilson theory.

## Labels

**conjectured**. Paper calculation awaiting independent review. The examples use Gaussian fields, Euclidean gradient energy, and no gauge projection. The transfer norms and pressure tests are established below in that setting. No measurements or formal replay.

## Evidence

### 1. A single local action at each coupling

On a rectangular four-torus let \(\Delta_i\) be the positive nearest-neighbor Laplacian in direction \(i\), of symbol \(\lambda_i=4\sin^2(k_i/2)\) for a wave angle \(k_i\). Put \(M\ge2\) integer, \(\mu=1/M\), \(t=a_0\log M\) with \(a_0>0\). Use one real variable per site, with centered Gaussian precision
\[
       Q=t\left(\mu^2 I+\frac{\mu^2}{4}\sum_i\Delta_i
                         +\frac1{64}\sum_{i<j}\Delta_i\Delta_j\right).
                                                                    \tag{2}
\]
The law has density proportional to \(\exp(-\langle x,Qx\rangle/2)\) against \(\prod dx/\sqrt{2\pi}\). We use this integral for \(Z\). Equivalently use independent centered Gaussian reference spins of variance \(1/(t\mu^2)\) and omit the mass term in the interaction. This multiplies \(Z\) by \((\sqrt t\,\mu)^{|\Lambda|}\) on lattice \(\Lambda\), leaving (1) and pressure differences unchanged. The remaining action is a nonnegative sum of squared first differences and squared mixed second differences on elementary squares. Its Hessian couples a site only to axial neighbors and two-axis diagonals. The parameter \(\mu=e^{-t/a_0}\) is independent of the periods. Axis permutations and reflections are exact symmetries for the corresponding rectangular integrals.

For a quantitative variant write \(c=1/64\), replace the first-difference coefficient \(\mu^2/4\) by \(c v\) and put
\[
                    v=W^2/M^2,\qquad 1\le W=W_M\le M^{1/4}.
\]
Equation (2) is \(W=4\), inside the stated range once \(M\ge256\). We prove for this family
\[
                     K_{bM}\asymp_b M W e^{-bW} .                   \tag{3}
\]
The two constants are independent of \(W,M\) in this range. In particular \(W=\beta\log M\) with \(\beta>0\) gives order \(M^{1-b\beta}\log M\). At \(W=(\log M+\log\log M)/b\) the cost has order one. In each case the function \(W_M\) is fixed for all volume comparisons at that \(t\).

Choose any one direction as time. Write \(S=\sum_{i=1}^3\lambda_i\) and \(E_2=\sum_{1\le i<j\le3}\lambda_i\lambda_j\) for the spatial frequencies. The precision divided by \(t\) has the form \(A+B\lambda_{\rm time}\) with commuting real symmetric spatial matrices whose symbols are
\[
           A=\mu^2+c v S+c E_2,\qquad B=c(v+S).
\]
For (2) itself use \(v=16\mu^2\) at any \(M\ge2\). In both cases \(A\ge\mu^2,\ 0<B\le1\). In matrix expressions we use the same letters for the matrices. The transfer kernel on two spatial slices is
\[
 D(x,y)=\exp\!\left(-\frac t4(x^\top Ax+y^\top Ay)
                         -\frac t2(x-y)^\top B(x-y)\right).
                                                                    \tag{4}
\]
The product around a time circle reproduces the action, including the spatial halves. This applies on all axes. In particular the positivity below is compatible with interchanging the axes at fixed coupling.

### 2. Normalizations, entropy and the stationary transfer

Diagonalize the spatial matrices orthogonally over the reals. The real multiplicities agree with counting all Fourier labels, including both members of a nonreal conjugate pair. In one coordinate let
\[
   d=t(B+A/2),\quad j=tB,\quad
   \theta=\sqrt{d^2-j^2},\qquad
   r=\frac{j}{d+\theta}=e^{-\omega},\qquad
        \cosh\omega=1+\frac{A}{2B}.
\]
The kernel is \(\exp[-d(x^2+y^2)/2+jxy]\) against \(dy/\sqrt{2\pi}\). Its normalized ground function is \((2\theta)^{1/4}e^{-\theta x^2/2}\), with eigenvalue \((d+\theta)^{-1/2}\) by a Gaussian integral. The ground transform has transition \(N(rx,1/(d+\theta))\) with stationary variance \(1/(2\theta)\), since \(1-r^2=2\theta/(d+\theta)\). For \(B=0\) in later comparisons, \(j=0,\ \theta=d=tA/2\). The kernel factors, the eigenvalue is \((tA)^{-1/2}\), and the ground transition draws an independent stationary sample. Use \(r=0,\ \omega=\infty\), giving zero cost in (5).

Write \(\lambda_0,\psi_0,P,\pi\) for the product ground eigenvalue, normalized ground function, transition and stationary probability, respectively. After normalizing each stationary coordinate to variance one, the Hermite generating function shows that the transition has eigenvalues \(r^k\) in degree \(k\) in that coordinate. Indeed the conditional average of \(\exp(uY-u^2/2)\) is \(\exp(urX-(ur)^2/2)\). The Hermite basis and tensor products give positive semidefiniteness and, for integer \(n\ge2\),
\[
 \begin{split}
      S_n&=\operatorname{Tr}P^n
        =Z(n,\text{spatial periods})/\lambda_0^n
        =\prod_{\rm modes}(1-e^{-n\omega})^{-1},\\
      2\log S_n-\log S_{2n}
        &=\sum_{\rm modes}
              \log\frac{1+e^{-n\omega}}{1-e^{-n\omega}} .           \tag{5}
 \end{split}
\]
The trace identity follows also by splitting the periodic kernel into two Hilbert–Schmidt factors. In particular (5) includes the multiplicities. All ground factors cancel in the cost.

For any time period the full precision is at least \(t\mu^2 I\), giving logarithmic Sobolev coefficient \(C=1/(t\mu^2)\) in the convention \(\operatorname{Ent}(f^2)\le2C\int|\nabla f|^2\). A finite stationary block has the same bound. Indeed at fixed spatial size each periodic covariance on that block tends to the stationary one. In one mode the periodic covariance at displacement \(0\le l\le N\) on a circle of length \(N\) is
\[
          \frac1{2\theta}\frac{r^l+r^{N-l}}{1-r^N},
\]
by summing the stationary covariance over images, or by the tridiagonal recurrence with diagonal \(2d\) and neighboring entries \(-j\). Thus every finite stationary covariance is bounded above by \(C I\). Adding a Gaussian observation of a slice adds a nonnegative matrix to the periodic precision, so the ordinary posterior Poincaré bound also holds at that same scale.

Here is the Gaussian entropy argument used for both logarithmic Sobolev and the transfer norms. For the standard normal law \(\gamma\) let \(U_s f(x)=\mathbb E f(e^{-s}x+\sqrt{1-e^{-2s}}G)\), \(G\sim\gamma\). Integration by parts gives, for a smooth bounded probability density \(f\) bounded away from zero and with bounded derivatives,
\[
  \operatorname{Ent}_\gamma f
       =\int_0^\infty \int \frac{|\nabla U_s f|^2}{U_s f}\,d\gamma\,ds .
\]
Indeed the generator is \(\Delta-x\cdot\nabla\) and the entropy tends to zero. Commuting a derivative through \(U_s\) and using Cauchy–Schwarz bounds the integrand after space integration by \(e^{-2s}\int|\nabla f|^2/f\,d\gamma\). Apply this to normalized squares, using positive regularization and truncation, to get coefficient one for \(\gamma\). A linear image with covariance bounded by \(C I\) gives the stated coefficient \(C\).

For the standardized stationary pair \(z=(X,Y)\) write its covariance as
\[
           \Sigma=\begin{pmatrix}I&R\\R&I\end{pmatrix},
       \qquad R=\operatorname{diag}(r),\qquad \rho=\|R\|<1 .
\]
Let \(\xi=\pi(dx)P(x,dy)\) in the original coordinates. For any probability \(\sigma\) on the pair with finite divergence,
\[
   D_{\rm KL}(\sigma_x\|\pi)+D_{\rm KL}(\sigma_y\|\pi)
                      \le (1+\rho)D_{\rm KL}(\sigma\|\xi).          \tag{6}
\]
To prove it write \(z=\Sigma^{1/2}U\), and let \(L_1,L_2\) be the two row blocks of \(\Sigma^{1/2}\), so \(L_i L_i^\top=I\). A density relative to standard Gaussian in \(U\) projects by averaging over the orthogonal complement of the rows of \(L_i\). Projection commutes with \(U_s\). By conditional Cauchy–Schwarz the marginal Fisher information of the projected smoothed density is bounded by \(\int |L_i\nabla U_s f|^2/(U_s f)\,d\gamma\). Sum the two estimates and use \(\sum_i L_i^\top L_i=\Sigma\le(1+\rho)I\), then integrate in \(s\). To pass from smooth positive bounded densities, truncate above and below and renormalize, which approximates both the density in \(L^1\) and its finite entropy. Smooth the truncations by \(U_s\) at small positive times. They stay bounded above and away from zero, with bounded derivatives, and converge as \(s\downarrow0\) in \(L^1\) and entropy. Lower semicontinuity of the two marginal divergences suffices.

The same proof at separation \(n\) replaces \(\rho\) by \(\rho^n\). Applying (6) to the normalized tilt by \(f(x)h(y)\) and using the Gibbs formula on the marginals gives
\[
           \langle f,P^n h\rangle_\pi
                  \le\|f\|_{1+\rho^n}\|h\|_{1+\rho^n}
\]
for positive bounded inputs bounded away from zero, then for nonnegative inputs by approximation. This is the corresponding hypercontractive estimate by duality. The row interpolation of YM-R215 Section 4 gives
\[
      \log S_{2l+n}\le\frac{2\rho^n}{1+\rho^n}\log S_{2l},
                            \qquad l,n\ge1 .
\]
Indeed the row density of \(P^l\) has first norm one and squared second norm equal to the \(P^{2l}\) diagonal. Use the pairing estimate on this row twice, interpolate between these norms and integrate in \(\pi\) by concavity. Gaussian rows are in \(L^2(\pi)\) at each starting point, also seen from their finite \(P^{2l}\) diagonal. Now
\[
       \rho\le e^{-2\,{\rm arsinh}(\mu/2)},\qquad
       1-\rho\ge\mu(\sqrt{1+\mu^2/4}-\mu/2)>\mu/2                  \tag{7}
\]
since \(A/B\ge\mu^2\) and \(0<\mu\le1\). This is uniform in the spatial periods. More precisely \(1/\rho\ge e^{2\,{\rm arsinh}(\mu/2)}\ge1+\mu\), so \(\rho^n\le1/(1+n\mu)\). This is at most the exponent increment \(b_*/(2n+b_*)\) of YM-R217 (3) for \(b_*=\sqrt{2/I}/\mu\), \(I=\pi/(6\sqrt3)<1/2\). For the family (3), the identity
\[
       \frac AB=v+\frac{64/M^2-v^2+E_2}{v+S}                       \tag{8}
\]
even gives (7) with \(W/M\) in place of \(\mu\), since \(v^2\le M^{-3}\).

### 3. A pressure test for unbounded spins

Use the crossing (4). For \(-1\le s\le1\) average with \(w(s)=1/2\) and use the observation
\[
            Z_s=\sqrt t\,B^{1/2}(e^s x+e^{-s} y)+G .
\]
The independent noise \(G\) is standard Gaussian in the slice dimension. The cross term from its likelihood cancels \(t x^\top B y\), so the original pair is conditionally independent given the observation. For an arbitrary symmetric input pair probability \(\nu\) write \(\nu_s,\xi_s\) for its output and the stationary output. Define the symmetric interaction
\[
    b_\nu(x,y)=\frac1\alpha\int_{-1}^1
          w(s)\,\mathbb E_G\log\frac{d\nu_s}{d\xi_s}(Z_s)\,ds .
\]
Here \(b_\nu\) denotes a perturbation and the integer \(b\) in (1) is a width multiplier. We prove the pressure bound of YM-R218 for this observation, with no restriction on the moments of \(\nu\),
\[
   p(b_\nu)=\lim_{N\to\infty}\frac1N
                 \log\frac{Z_N(b_\nu)}{Z_N(0)}\le0
                  \qquad\left(\alpha>\frac2{1-\rho}\right),       \tag{9}
\]
where \(e^{b_\nu}\) multiplies every temporal crossing and the spatial size and coupling are fixed in the limit. In particular the assertion \(\alpha=4M\) in the Result concerns (2), the fixed \(W=4\) choice. The separate bound \(\alpha=4M/W\) works for the family in (3) by (7)–(8).

We first justify that the perturbed partition functions, stationary pair and needed entropies exist. In standardized coordinates write \(Z_s=J_s z+G\) and \(\Gamma_s=I+J_s\Sigma J_s^\top\). The output density for any input is bounded by the maximum of the standard noise density. Comparing to the centered Gaussian output of covariance \(\Gamma_s\) gives
\[
     \log\frac{d\nu_s}{d\xi_s}(u)
                 \le\frac12\log\det\Gamma_s+\frac12 u^\top\Gamma_s^{-1}u .
\]
For a lower bound, the input gives positive mass to some finite ball, on which the shifts are bounded uniformly for \(|s|\le1\). The log ratio is thus bounded below by \(-C_\nu(1+|u|^2)\). Constants in these integrability arguments may depend on size and coupling. Since \(J_s^\top\Gamma_s^{-1}J_s\le\Sigma^{-1}\) by \(\Gamma_s\ge J_s\Sigma J_s^\top\), averaging over the noise gives
\[
      -C'_\nu(1+|z|^2)\le \alpha b_\nu(z)
                           \le C'+\tfrac12 z^\top\Sigma^{-1}z .
\]
Convolution of the log ratios with the Gaussian noise makes \(b_\nu\) smooth with polynomial growth of all derivatives at fixed parameters.

The kernel \(D/\lambda_0\) is the stationary pair density divided by the two ground functions, relative to the product of the original integration measures. As a function of \(z\) it is proportional to
\[
             \exp\!\left[-\tfrac12 z^\top
                                (\Sigma^{-1}-I/2)z\right].
\]
The matrix in parentheses is at least \((1-\rho)\Sigma^{-1}/2\) because \(\Sigma\le(1+\rho)I\). Thus (9)'s strict inequality on \(\alpha\) gives an integrable Gaussian upper envelope for \(D_b=e^{b_\nu}D\), as well as for its square. There is also a lower bound by a positive constant times \(\exp(-C''_\nu |z|^2)\).

The symmetric strictly positive Hilbert–Schmidt kernel has a simple dominant eigenvalue \(\lambda_b>0\) with a positive normalized eigenfunction \(\psi_b\). Indeed a sign-changing function has strictly smaller absolute quadratic form than the form on its absolute value. Compactness gives a maximizing eigenfunction, and strict positivity gives simplicity and excludes a negative eigenvalue of the same modulus. The eigenfunction equation and the Gaussian envelopes bound \(\psi_b\) above and below by positive Gaussian functions, using Cauchy–Schwarz for the upper bound and integration over a ball of positive mass for the lower bound. Consequently the tilted ground transform \(P_b\) has stationary pair \(\xi_b\) with Gaussian tails and finite log-density integrals against itself and against the original log densities. The periodic trace divided by \(\lambda_b^N\) tends to one by square summability of the eigenvalue ratios and strict dominance. Hence \(p(b_\nu)=\log(\lambda_b/\lambda_0)\).

Write \(\eta\) for the marginal of \(\xi_b\) and put \(H=D_{\rm KL}(\eta\|\pi)\), \(e=D_{\rm KL}(\xi_b\|\eta P)\). By the chain rule \(H+e=D_{\rm KL}(\xi_b\|\xi)\). Integrating the log transition ratio gives
\[
     e=\int b_\nu\,d\xi_b-p(b_\nu).
\]
The two terms from the log ground-function quotient cancel by equal marginals. On the other hand
\[
   \alpha\int b_\nu\,d\xi_b
        \le\int_{-1}^1 w(s)D_{\rm KL}((\xi_b)_s\|\xi_s)\,ds
        \le H+e\le\frac{2}{1-\rho}e .
\]
The first inequality subtracts output divergence to \(\nu_s\), the second is data processing, and the last is (6) on the symmetric pair. This proves (9). No existence of a maximizer over input pairs or compactness of the spin space was invoked.

The derivative version also holds with \(C=M^2/t\) for the perturbations in (9). The strict envelope margin persists when \(b_\nu\) is multiplied by a scalar \(u\) sufficiently near one. Differentiating the kernel in Hilbert–Schmidt norm and using the simple dominant eigenvalue gives
\[
       \left.\partial_u p(u b_\nu)\right|_{u=1}-p(b_\nu)
         = e\le \frac C2
           \left(\|\nabla_x b_\nu\|_{L^2(\xi_b)}
                      +\|\nabla_y b_\nu\|_{L^2(\xi_b)}\right)^2 .     \tag{10}
\]
For the derivative, one can squeeze the eigenvalue difference between quadratic forms of the kernel difference on the two normalized positive top eigenfunctions. These converge to the same vector by the isolated top eigenvalue and norm continuity. For the inequality apply the original periodic logarithmic Sobolev estimate to the normalized square root of the tilt \(\exp\sum b_\nu\) on \(N\) crossings. Gaussian tails and polynomial derivative bounds permit cutoff approximation in the energy and entropy. Divide by \(N\). The left side tends to \(\int b_\nu\,d\xi_b-p(b_\nu)\). Each slice derivative is a sum of the derivatives from its two incident crossings, so the \(L^2\) triangle inequality gives the right side. Convergence of the needed one-crossing averages follows by inserting the test times \(D_b\) against the normalized remaining transfer power, which converges to the ground projection in Hilbert–Schmidt norm. The inserted kernels are Hilbert–Schmidt by the Gaussian envelope. There is no gauge derivative term in this model. The proof of (9) at the shorter scale \(4M/W\) uses (6) directly and does not claim the smaller field coefficient \(M^2/(tW^2)\).

### 4. Counting the low momenta at the reference length

Take spatial periods \(2m\) and \(m=bM\). Use integer Fourier labels \(-m\le k_i<m\) in this section, with \(\lambda_i=4\sin^2(\pi k_i/(2m))\). Thus
\[
             4 k_i^2/m^2\le \lambda_i\le\pi^2 k_i^2/m^2 .
\]
Order \(\lambda_1\ge\lambda_2\ge\lambda_3\) at a cost of at most six choices of ordering. Write \(f(r)=2\,{\rm arsinh}(\sqrt r/2)\), so \(\omega=f(A/B)\). From (8), \(m\omega\ge m f(v)=b W+O_b(W^3/M^2)\). Indeed \(f(v)=\sqrt v+O(v^{3/2})\) for \(0\le v\le1\). Since \(W\ge1,\ W\le M^{1/4}\), this gives a uniform positive lower bound for all sufficiently large \(M\) at each fixed \(b\). The summands of (5) are then bounded above and below by fixed positive multiples of \(e^{-m\omega}\) by the logarithm series.

If \(\lambda_1\ge v\), then \(E_2/(v+S)\ge(\lambda_2+\lambda_3)/4\) and
\[
 \begin{split}
       m\omega &\ge m f(v)+
                    c_1 m\big(\sqrt{v+(\lambda_2+\lambda_3)/4}-\sqrt v\big)\\
                &\ge b W-O_b(W^3/M^2)+c_b\min(R^2/W,R),
                   \qquad R=\sqrt{k_2^2+k_3^2}.
 \end{split}
\]
Here \(c_1,c_b>0\) follow by bounding the derivative of \(2\,{\rm arsinh}(x/2)\) below on the bounded interval in the first line and rationalizing the square-root difference. The sum of \(\exp[-c_b\min(R^2/W,R)]\) over the two transverse labels is \(O_b(W)\). For \(R\le W\) bound by the full two-dimensional Gaussian sum, estimated by the product of two one-dimensional sums of order \(1+\sqrt W\). For \(R>W\) the full exponential sum is bounded. The largest label costs at most \(2m\) choices. If \(\lambda_1<v\), (8) gives \(A/B\ge 63/(4W^2)\), hence \(m\omega\ge c'_b M/W\). The total \(O_b(M^3 e^{-c'_b M/W})\) is negligible compared with \(M W e^{-bW}\) uniformly in the indicated range.

For a lower bound choose a fixed positive fraction of the first labels with \(\lambda_1\ge1\) and \(|k_2|,|k_3|\le\lfloor\sqrt W\rfloor\). There are at least \(c_b M W\) such triples. Equation (8) gives \(A/B\le v+C_b W/M^2\), so \(m\omega\le b\sqrt{W^2+C_b W}\le bW+C'_b\). These triples prove the other side of (3). Choosing \(W=4\) proves (1).

In (2) the spatial cost density at these sizes is \(O_b(M^{-2})\). At fixed time length \(n\ge2\) with spatial periods \(2n\), the \(3(2n-1)\) labels with exactly one active spatial frequency have \(A/B\sim (16+64/\lambda_i)/M^2\). The zero frequency has \(A/B=4\), and all remaining labels have positive limiting ratio \(E_2/S\). By (5) the fixed-box cost in (2) is therefore
\[
                      K_n=3(2n-1)\log M+O_n(1).
\] Thus the example does not reproduce the cold fixed-box Wilson asymptotics used conditionally in YM-R165.

### 5. A link variant with identity spatial crossing

Change to a vector field with one real coordinate \(x_{v,i}\) on each positively oriented link. Take independent centered Gaussian components with precisions
\[
                       Q_i=t\left(\mu^2 I+\sum_{j\ne i}\Delta_j\right).
\]
There is no longitudinal derivative. The simultaneous permutation of axes and link components, together with translations and reflections, preserves the rectangular family. For any choice of time axis the temporal component is independent between time layers. Its integration multiplies \(Z\) by a scalar per step, which cancels from the cost. The other three link components all have \(B=I\), so their crossing is exactly \(t x\cdot y\) in the exponential, with the same-time factors as in (4). The preceding entropy and pressure bounds hold on the spatial transfer. The full-field coefficient remains at most \(M^2/t\).

For each spatial link direction \(i\) the spatial frequency in that direction is unrestricted and does not change the energy. The two other spatial directions \(j,k\) give \(A=\mu^2+\lambda_j+\lambda_k\). At \(m=bM\), \(m\omega\ge c_b(1+|k_j|+|k_k|)\) by the same elementary frequency bounds, with \(k_j,k_k\) the two integer labels. The sum over them in (5) is bounded, and the two zero labels alone give a positive lower bound since \(m f(\mu^2)\le b\). Thus the free factor of \(2m\) gives \(K_{bM}\asymp_b M\). This vector example has additional independence across longitudinal layers. Neither the group-valued link constraint nor the Wilson gauge symmetry is present.

### 6. A stiffness test for scalar symbols

Consider more generally one scalar Gaussian field with precision \(t q_M(\lambda_0,\lambda_1,\lambda_2,\lambda_3)\) on every rectangular torus at that \(t\). Assume \(q_M\) is symmetric, affine in each variable separately, and has every coordinate slope between zero and one on \([0,4]^4\). The slopes are the crossing symbols \(B\) in the respective directions. These conditions can be imposed on all periodic frequency grids since their union is dense. Assume also \(q_M(0)\ge M^{-2}\), as follows from the indicated logarithmic Sobolev coefficient by linearizing on the constant spatial-temporal mode. A sufficient extra input for \(K_{bM}=O_b(1)\) is
\[
        \partial_{\lambda_i}q_M(0)\ge c_*>0
                  \quad\text{uniformly in }M .
\]
Indeed monotonicity and the pure spatial axes imply \(A\ge M^{-2}+c_*\lambda_{\max}\) with \(\lambda_{\max}=\max_{1\le i\le3}\lambda_i\). As \(B\le1\), the same lower bound holds for \(A/B\), treating a missing crossing as infinite energy. It follows that \(m\omega\ge c'_{b,c_*}(1+\max_i |k_i|)\) at \(m=bM\), by applying \(f\) to the bounded lower comparison. The three-dimensional sum in (5) is bounded. The bound depends on the uniform constants.

There is a weaker test using only corner values. Write \(\sigma_j=q_M(4,\ldots,4,0,\ldots,0)\) with \(j\) entries equal to four. It suffices that
\[
          \sigma_{j+1}-\sigma_j\le L\sigma_j\qquad(j=1,2,3)
\]
with \(L\ge0\) independent of \(M\). No comparison of \(\sigma_1\) to \(\sigma_0\) is required. For \(K\) a sum of three independent Bernoulli variables of parameters \(\lambda_i/4\), multiaffine interpolation gives
\[
       A=\mathbb E\sigma_K,\qquad
       B=\tfrac14\mathbb E(\sigma_{K+1}-\sigma_K)
                       \le (L A+\sigma_1)/4 .
\]
Since \(A\ge\sigma_1\Pr(K\ge1)\ge\sigma_1\lambda_{\max}/4\), we obtain \(A/B\ge\lambda_{\max}/(1+L)\) for \(\lambda_{\max}>0\). Also \(A/B\ge M^{-2}\) everywhere. Half the sum of these two lower bounds suffices as above. A uniform slope at zero implies the corner condition by \(\sigma_1\ge4c_*\) and \(\sigma_{j+1}-\sigma_j\le4\). This corner argument allows an overall stiffness tending to zero. It controls the relative cost of changing transverse momenta. In (2) the ratio \(\sigma_2/\sigma_1\) diverges.

### 7. What a cold box excludes by interpolation

A different extra input eliminates this obstruction throughout a class of scalar and matrix symbols. At each fixed coupling consider \(d_*\) real components per site, with \(d_*\) fixed, and the precision divided by \(t\) given in spatial Fourier coordinates by
\[
        A(\lambda_1,\lambda_2,\lambda_3)
                   +\lambda_{\rm time} B(\lambda_1,\lambda_2,\lambda_3) .
\]
Assume both real symmetric matrix functions are affine in each of the three arguments separately and \(A\) is positive definite, \(B\) positive semidefinite, throughout \([0,4]^3\). At a given coupling the symbols must be the same for all volumes. The comparison needs neither a uniform lower bound on \(A\) nor an entropy estimate.

Let \(K_n\le D_*\) at time length \(n\ge2\) with spatial lengths \(2n\). Then, at the same coupling, for every \(m\ge2\),
\[
         K_m\le d_* (2m)^3\log\coth\!\left(\frac{m e^{-D_*}}{n}\right).
                                                                    \tag{11}
\]
Indeed in each real spatial Fourier mode make the same linear change on every time slice, \(x=A^{-1/2}O u\), with \(O\) orthogonal diagonalizing \(A^{-1/2}BA^{-1/2}\). The Jacobian \((\det A)^{-1/2}\) per slice cancels from the cost. For an eigenvalue \(\beta\ge0\) of this matrix the normalized one-dimensional mode is Section 2 with \(A=1,\ B=\beta\). Thus its cost at time \(n\) is
\[
     \log\frac{1+r^n}{1-r^n}=\log\coth(n\omega/2),
           \qquad \omega=2\,{\rm arsinh}(1/(2\sqrt\beta))
                                  \quad(\beta>0).
\]
For \(\beta=0\) it is the independent transition and contributes zero. All terms are nonnegative. Each of the eight spatial corners \(\lambda_i\in\{0,4\}\) occurs on the original even spatial grid. At each corner every finite \(\omega\) therefore satisfies
\[
      e^{-D_*}\le \tanh(n\omega/2)\le n\omega/2,\qquad
                      \omega\ge\omega_*:=2e^{-D_*}/n .
\]
The final frequency bound is equivalent to the corner matrix inequality
\[
                   B\ \le\ \frac{1}{4\sinh^2(\omega_*/2)} A ,
\]
also on directions of zero crossing. To see the equivalence to the frequency bound, conjugate by \(A^{-1/2}\) and use \(\beta=1/(4\sinh^2(\omega/2))\) when \(\beta>0\). Multiaffine interpolation of the **two matrices** uses the same nonnegative corner weights, the probabilities of independent Bernoulli variables with parameters \(\lambda_i/4\). Hence the matrix inequality holds everywhere, even though the diagonalizing bases need not agree at different frequencies. Now (5) at time \(m\) gives (11).

In particular \(D_*=O(\log t)\) at a fixed \(n\), or even at \(2\le n\le t^p\) for fixed \(p>0\) with the same uniform cost hypothesis, implies \(K_{bM}\to0\) at \(t\sim a_0\log M\). The argument of \(\log\coth\) in (11) grows at least as a positive constant times \(M\) divided by a fixed power of \(t\). The exponential decay of the log cost then beats the volume factor. The comparison works because a low-energy disturbance at any momentum would force a low-energy disturbance on a fixed grid at the same coupling.

The **fixed** \(n\) cost hypothesis alone is elementary for the fundamental \(SU(2)\) Wilson integral. On the larger cube of side \(2n\) call the numbers of links and faces \(N_\ell\) and \(N_p\). For \(t\ge1\) restrict every link to round distance at most \(t^{-1/2}\) from the identity. The probability per link is at least \(c_0 t^{-3/2}\), \(c_0=8/(3\pi^3)\), from the unit three-sphere radial density \(2\sin^2 r/\pi\) and \(\sin r\ge2r/\pi\) for \(0\le r\le1\). By the bi-invariant triangle inequality a face product has distance at most \(4t^{-1/2}\). Its price is at most \(8/t\) by \(1-\cos r\le r^2/2\). As the smaller partition function is at most one,
\[
       K_n\le-\log Z_t(2n,2n,2n,2n)
              \le 8N_p+N_\ell\left(\tfrac32\log t+\log(1/c_0)\right).
\]
This is \(O_n(\log t)\). The constants here grow with \(n\). There is no deduction of (11) from this Haar estimate alone. The required interpolation of positive spatial quadratic forms has only been justified above for the Gaussian symbol class.

## Not done / not checked

GAP: the examples exclude a derivation of the absolute reference bound from the indicated Gaussian analogs of homogeneous entropy contraction, bounded local degrees, positivity and axis symmetry alone. The same fixed-coupling volume family realizes all those properties simultaneously. Comparing volumes without a surface loss would still require an additional input strong enough to exclude the low-energy momentum sectors counted here. These examples omit compactness, the Wilson plaquette structure and gauge projection. No Wilson counterexample, physical reference bound, continuum construction or mass gap is established.

## Resume here

Seek a Wilson-specific comparison that forces low-energy disturbances at arbitrary transverse momenta to cost something on smaller grids, or bounds their number directly. The scalar corner test illustrates a comparison that is distinct from improving the decay of every normalized vector. In a vector or constrained theory one would need to control the relevant physical polarizations.
