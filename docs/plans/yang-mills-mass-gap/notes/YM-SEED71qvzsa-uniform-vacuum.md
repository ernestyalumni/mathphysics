# YM-SEED71qvzsa. Uniform relative recovery of the Wilson vacuum

## Result

Use the fundamental SU(2) problem of SEED71qvzl on spatial side \(2m\), \(m\ge\beta\to\infty\), \(N=(2m)^3\), at one coupling. Use probability Haar on the spatial links. Let T be the physical transfer, optionally also projected onto even half translations. Write
\[
      \lambda=\|T\|,\qquad U=T/\lambda,\qquad
      T\varphi=\lambda\varphi,\quad\varphi>0,\quad\|\varphi\|_2=1 .
\]
The two sectors have the same \(\lambda,\varphi\). Put
\[
      W=\beta N,\qquad b=\left\lceil512\beta^{4/3}/\log\beta\right\rceil,
       \qquad D=\left\lceil\exp(N\beta^{-1/12}\log^2\beta)\right\rceil.
\]
This b is longer than in SEED71qvzl. Its ratio to m tends to zero at fixed physical comparison size on the running family of SEED71qvzt §7. The hypothesis \(m\ge\beta\) alone does not imply that ratio.

Using ordinary Wilson cylinders of lengths at most \(2b+2\) we obtain a kernel A of rank at most \(2D=\exp(o(N))\) with
\[
   0\preceq A\preceq T^b,\qquad
       \sup_{x,y}|A(x,y)-T^b(x,y)|\le \lambda^b e^{-220W},\qquad
       \sup_{x,y}|A(x,y)/T^b(x,y)-1|\le e^{-190W}.                  \tag{1}
\]
The positivity in operator order and the pointwise relative bound are separate. Write \(\rho=\|A\|\), and let w be its positive unit top eigenfunction. One additional application of T gives a positive trial \(v=Tw/\rho^{1/b}\) with
\[
   \|\log(v/\varphi)\|_\infty+
   \sup_x|\nabla\log(v/\varphi)(x)|+
   \sup_x\left|\log\frac{Tv(x)}{\rho^{1/b}v(x)}\right|
                                               \le e^{-150W}.       \tag{2}
\]
The derivative array uses unit left generators and Euclidean norm. The true stationary law, all trial transitions on paths of length \(O(m)\), and the pair measures used for diffusion are consequently comparable in relative density. The matrix construction and its cost are specified below. It does not use a lower bound on a physical mass.

**Scope.** There is a deterministic rule using maximization of a residual diagonal. Alternatively D Gaussian product inputs suffice with probability \(1-e^{-N}\) or better. Both use exact Wilson integrals and real arithmetic. The result controls the normalization and metric errors of the trial uniformly, including the rare parts of the configuration space. It leaves the actual thermal sum open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the short-period Wilson trace estimate in SEED71qvzl and its dependencies. The finite ridge selection, relative precision and forward thermal comparison benefited from independent reader calculations. This is a paper calculation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzl-short-cylinder SEED71qvzp-pair-heat SEED71qvzr-observed-heat SEED71qvzs-midpoint-return SEED71qvzt-seven-spin SEED71qvzu-two-cut-window
do
    git show 6d62e02e0:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The absolute precision needed for a relative statement

Write \(T(x,y)=a(x)a(y)K(x,y)\) with magnetic half weight a. Each slice has \(3N\) squares and there are \(3N\) electric faces. Each price is between zero and two. The average over site gauges and optional half translation is positive and preserves these bounds. Thus
\[
     e^{-3W}\le a\le1,\quad e^{-6W}\le K\le1,\quad
                        e^{-12W}\le T\le1
\]
pointwise. Also \(\beta^{-12N}\le\lambda\le1\) by SEED71qvzl (5) and invariance of the simple top state. For integer \(h\ge2\),
\[
   U^h(x,y)\ge e^{-24W}\lambda^{-2}
                  \langle1,U^{h-2}1\rangle\ge e^{-24W}.
                                                                    \tag{3}
\]
Here \(\int\varphi\ge\sqrt\lambda\) follows from \(T\le1\) pointwise. Similarly \(\varphi\ge e^{-12W}\), \(\|\varphi\|_\infty\le\lambda^{-1}\), and \(\|U^h\|_{2\to\infty}\le\lambda^{-1}\) for integer \(h\ge1\).

A crude lower bound for the one-step spectral gap is enough. Indeed the transition with density \(T(x,y)\varphi(y)/(\lambda\varphi(x))\) is the normalization of \(K(x,y)a(y)\varphi(y)\) in y. Hence it minorizes \(e^{-6W}\) times the probability proportional to \(a(y)\varphi(y)\), independently of x. The oscillation of every bounded function contracts by at least this fraction. Apply this to the ratios with \(\varphi\) of all excited eigenmodes, continuous after one application of T at nonzero eigenvalue, to get
\[
                 1-\lambda_2(T)/\lambda\ge e^{-6W}.
\]
Its exponent contains the spatial volume. It has no useful continuum size by itself.

### 2. Selection at relative precision

Let \(a_*=N\beta^{-1/3}\log\beta\). By SEED71qvzl (3)–(4), the number of \(u_i=\lambda_i(T)/\lambda\ge e^{-a_*}\) is \(d\le D\), and the same estimates hold after restricting to the even sector. For \(r=b,b-2\),
\[
            \sum_{i>d}u_i^r\le
 e^{-(r-h)a_*}\operatorname{Tr}U^h\le e^{-500W},
          \qquad h=\lceil20\beta^{1/4}\rceil .                      \tag{4}
\]
Here \(ba_*\ge512W\), and the h terms are \(o(W)\). Also \(1\le M_b=\operatorname{Tr}U^b\le e^{o(W)}\). All little-oh estimates are uniform for \(m\ge\beta\).

**Residual diagonals with a ridge.** Use \(K_b=T^b/\operatorname{Tr}T^b\), ridge \(\eta=e^{-480W}\), and target \(\tau=e^{-225W}\). For the chosen points let \(G=(K_b(x_i,x_j))\), \(k_x=(K_b(x_i,x))\) and define
\[
        B(x,y)=k_x^T(G+\eta I)^{-1}k_y .
\]
Starting empty, add a point whose current diagonal residual \(K_b(x,x)-B(x,x)\) exceeds \(\tau/2\) until the maximum is at most \(\tau\). For instance choose a maximizer whenever the maximum exceeds \(\tau\). The positive Gram feature for \(K_b\) is
\(M_b^{-1/2}U^{(b-2)/2} U(x,\cdot)\).
The fitted kernel acts by a positive contraction in the feature space, so the residual is positive semidefinite as a kernel. Its maximum absolute entry is its maximum diagonal entry.

Each accepted point increases \(\log\det(I+G/\eta)\) by at least \(\log(1+\tau/(2\eta))\), by the scalar Schur complement. At k points the first d feature directions contribute rank at most D, the whole Gram has trace at most \(k\lambda^{-2}\), and the tail Gram has trace at most \(k\lambda^{-2}e^{-(b-2)a_*}\). Hence
\[
   k\log(1+\tau/(2\eta))
       \le D\log(1+k\lambda^{-2}/\eta)
                  + k\lambda^{-2} e^{-(b-2)a_*}/\eta .
\]
At \(k=2D\) the left side is \((510+o(1))WD\), the right at most \((480+o(1))WD\). Selection therefore stops earlier. For \(A=(\operatorname{Tr}T^b)B\) this proves (1), by (3).

The stopping margin allows finite precision in the **normalized queries**. For example, entry errors at most \(e^{-1300W}\) uniformly in the queried points give Gram operator error \(e^{-(1300-o(1))W}\) by \(k\le2D\), inverse error at most twice that bound times \(\eta^{-2}\), and absolute residual error \(o(\tau)\) by the same norm bounds. The values of \(k_x\) have norm at most \(\sqrt{k}\lambda^{-2}\). A global upper and an attained lower on the diagonal maximum to error \(\tau/10\) suffice for the two tests. No cheap search for the maximum is assumed.

**Product inputs.** Alternatively take the D independent product Gaussian columns \(\Omega\) of SEED71qvzl §3 with real spherical harmonics through degree \(m^5\) on each raw link. Use
\[
  c=b-2,\quad G=\Omega^*T^c\Omega,\quad
  \nu=\beta^{-12cN} e^{-300W},\quad
  A=T^{c+1}\Omega(G+\nu I)^{-1}\Omega^*T^{c+1}.                     \tag{5}
\]
The two outside T factors will give a uniform kernel bound. Write \(A_0\) for the analogous inner approximation with \(T^c\) in place of each \(T^{c+1}\). In the squared-error formula SEED71qvzl (9) for \(T^c-A_0\), the first d projected columns again have inverse of norm at most \(\sqrt d\,e^{12N}\) except with probability at most \(e^{-2N}\). This estimate there uses only \(a_*,D,\lambda\) and the kernel Taylor bound in a single raw link. Averaging the kernel over the optional translation at one seam preserves the Taylor bound, since it only permutes the incidences in each term. The same proof therefore applies in either sector.

The squared Hilbert–Schmidt norm of the filtered tail of those columns has expectation at most \(d e^{-500W}\) by isotropy and (4). Except with probability \(d e^{-100W}\), it is at most \(e^{-400W}\). Testing by the inverse on the d-dimensional space as in that least-squares formula now gives
\[
    0\preceq A_0\preceq T^c,\quad
    \lambda^{-c}\operatorname{Tr}(T^c-A_0)
       \le e^{-500W}+d e^{24N-400W}+d^2 e^{24N-300W}
       \le e^{-275W}.
\]
Since \(A=T A_0 T\) and \(\|T(x,\cdot)\|_2\le1\), the pointwise error at scale \(\lambda^b\) is at most \(\lambda^{-2} e^{-275W}\). This proves (1) on both good events. Their joint probability is at least \(1-e^{-N}\).

For either construction write \(A=VHV^*\) with H the positive coefficient matrix. The top eigenpair comes from the matrix \(H^{1/2}V^*VH^{1/2}\), and applying \(VH^{1/2}/\sqrt\rho\) to its top unit vector gives w up to sign. The required contractions for the matrices use powers no longer than \(2b\). Sign can be fixed by positive integral. Evaluation of v and Tv uses at most \(b+2\), and evaluating their inner products needs at most \(2b+4\) if requested in addition. This is a count of external states and cylinder lengths. A product input uses \(O(Nm^{15})\) scalar coefficients. The original cylinder integrals and global optimization can still be very expensive.

### 3. Relative Perron and score estimates

Set \(E=e^{-220W}\). The operator error at scale \(\lambda^b\) is at most E, and \(1-E\le\rho/\lambda^b\le1\). Strict pointwise positivity in (1) makes the unit top state of A simple and strictly positive. Pairwise gauge invariance and the optional independent half translations of the outside T kernels ensure that it lies in the chosen sector. Project its eigenvalue equation off \(\varphi\). The distance of the approximate top eigenvalue at this scale to the remaining spectrum of \(U^b\) is at least \(e^{-6W}-E\). Therefore
\[
          \|w-\varphi\|_2\le3Ee^{6W},\qquad
          \|w-\varphi\|_\infty\le 5\lambda^{-1} E e^{6W}.
\]
The second inequality follows by writing \(w-\varphi=U^b(w-\varphi)+(A/\lambda^b-U^b)w+(1-\rho/\lambda^b)w\) and using \(\|w\|_\infty\le(\lambda^{-1}+E)/(1-E)\), with the slightly stronger \(2Ee^{6W}\) in second norm available for large W by the orthogonal projection and positive sign. In particular \(\|\log(w/\varphi)\|_\infty\le e^{-195W}\) by (3) and the one-row lower bound. All suppressed losses of \(\lambda^{-1}\) cost only \(e^{o(W)}\).

Applying the positive kernel T preserves the two-sided comparison, up to scaling by the eigenvalue. This proves both scalar bounds in (2) with slack. For the derivative, \(\nabla_x\log T(x,y)\) has norm bounded by \(C\beta\sqrt N\) uniformly. Before averaging, a unit variation of one link meets one electric face and four magnetic halves. Differentiation of the log of the positive average preserves the same directional bounds. Thus \(\nabla\log v,\nabla\log\varphi\) are averages of the same score using rows tilted by w and \(\varphi\), respectively. Their normalized densities differ in ratio by at most \(e^{2\|\log(w/\varphi)\|_\infty}\) in either direction. This proves (2). The same reasoning gives relative control of \(\nabla_x^j(Tw)/(Tw)\) compared to \(\nabla_x^j(T\varphi)/(T\varphi)\) in **absolute difference** for each fixed derivative order j, since the product-rule cost is polynomial in \(\beta,N\).

In particular \(L^m=1+O(me^{-150W})\) with \(\ell=\rho^{1/b}\) and \(L=\sup(Tv/v)/\ell\). Here \(\ell\le\lambda\) follows from positive operator order and \(L\ge1\) by testing against \(\varphi\).

### 4. What passes through the normalization

For positive functions write \(f\asymp_\delta g\) if the pointwise ratio is in \([e^{-\delta},e^\delta]\), using densities against the same base measure for probability laws. Take \(\delta=e^{-150W}\). We have \(v\asymp_\delta\varphi\). In particular, for the aligned pair on the two spatial slices in SEED71qvzp,
\[
              \rho_v\asymp_{4\delta}\rho_\varphi .
\]
Each normalized trial transition is within \(2\delta\) in log ratio of the true one at each x. This applies both before and after the gauge projection. Thus a path with j transitions and its stationary starting law costs at most \((4+2j)\delta\) in log ratio. Any probability kernel common to both path laws and any common observation preserve a two-sided relative estimate by integration. For example the two-cut experiment of SEED71qvzu with the same actual starting ring and k trial steps from **each** cut differs in observed joint density from its version with true stationary transitions by at most \(4k\delta\) in log ratio, with \(2k\delta\) for either marginal. Thus one plus the corresponding chi-square differs by at most \(12k\delta\) in log ratio. This concerns each of the four positive integrals separately. The cancellation in a mixed difference would need an additive budget when these integrals are large.

For an \(h\)-step stationary test with \(2h=m\), write \(P_v\) for the projected Markov step of SEED71qvzp and \(\pi_v\) for its invariant law. With the genuine stationary **pair**, a single chi-square has an exact trace formula.
\[
     1+\chi^2(\pi_\varphi P_\varphi^h\Vert\pi_\varphi^{\otimes2})
            =\operatorname{Tr}P_\varphi^{2h}=M_m.
\]
It is the Hilbert–Schmidt norm squared of the h-step transition on its invariant probability space. Replacing the entire experiment by the v-stationary version changes the left side by at most \((16+4h)\delta\) in log ratio. This is a stationary two-time reading. The two cuts on the period-m ring in SEED71qvzu have a different density.

For the scalar form in SEED71qvzt (8), the conditional seven-spin laws and the diffusion coefficients are **identical** for the two trials and the base laws are within \(4\delta\) in log ratio. The pair form of SEED71qvzp with the same chosen coupling of the gradients also has this comparison. Min–max of the Rayleigh quotients then gives, in either case, for the respective heat traces
\[
             F_\varphi(e^{8\delta}s)\le F_v(s)
                                    \le F_\varphi(e^{-8\delta}s).    \tag{6}
\]
This bound keeps the small time rescaling. Normalizing the trial in second norm alone would not justify it.

A microscopic variation in time can also be removed at the physical end. At \(s=m/(2\beta),\ \gamma=1/4\), the density ratio of the full aligned pair to its Haar reference has oscillation ratio at most \(e^{CW}\), by the one-row upper and lower bounds on \(\varphi\). The base marginal inherits this bound. In the scalar form all coefficients are at least \(e^{-CW}\) by SEED71qvzt (6),(8). Comparing to product Haar spectra by min–max, the full heat trace at \(s/2\) has log at most \(CWN\) in either problem. Indeed compare to unrestricted Haar on \(O(N)\) spheres at time at least \(e^{-CW}/4\) using their one-sphere spectrum. The same coarse bound holds for v.
Use (6) and convexity of \(\log F(t)\) to get
\[
                      |\log F_v(s)-\log F_\varphi(s)|
                                              \le C\delta W N .
\]
For instance interpolate \(e^{-8\delta}s\) between s and \(s/2\), and then exchange the trials for the reverse comparison. This shows agreement of the **normalized free energies** at the same heat time without assuming either trace is small.

### 5. The forward thermal check

The vertical cutoff in SEED71qvzt (11) permits a test on the other side of the physical time. Assume \(12\mid m\) as in that result. With cutoff A there satisfying \(m\log L\le A\), write \(C=L^m[F(s)-1]\), and use the certified upper
\(\Lambda=\sup(Tv/v)\) or any certified larger value. By (2) one can take \(\Lambda=\rho^{1/b}e^{\delta}\). For integer \(h>0\) set
\[
        z_h=\frac{1-\operatorname{Tr}(T^{m+h})/
                               (\Lambda^h\operatorname{Tr}T^m)}
                          {1-e^{-hA/m}} .
\]
Then
\[
                 z_h<1\quad\Longrightarrow\quad
            S_m^{\mathcal G}\le\frac{C/(1-e^{-A})+z_h}{1-z_h}.     \tag{7}
\]
Indeed at energies \(E=-m\log u_i\), the cited proof bounds
\(\sum_{i>1}(e^{-E_i}-e^{-A})_+\le C\). For \(E\in[0,A]\) use convexity of \(e^{E-A}\) and concavity of \(1-e^{-hE/m}\), and for \(E\ge A\) monotonicity, to get
\[
        \min(1,e^{E-A})\le e^{-A}+
               (1-e^{-A})\frac{1-e^{-hE/m}}{1-e^{-hA/m}}.
\]
Sum over excited levels with weight \(e^{-E_i}\). The last part is at most \((1-e^{-A})z_h(1+S_m^{\mathcal G})\) since \(\Lambda\ge\lambda\). Adding C and rearranging proves (7).

For instance take \(h=2\lceil m^{3/4}\rceil\) under the scaling of SEED71qvzt §7. Then \(hA/m\to\infty\). A vanishing numerator of \(z_h\) pays this thermal loss and **also** the upper omission of SEED71qvzu (B) with \(k=h/2\), by using \(L=\Lambda/\ell,\ \ell=\rho^{1/b}\) as a certified upper and \((\ell/\lambda)^h\to1\). The new datum is the forward trace ratio. It probes the hot fraction without requiring a count at a fixed fraction of m.

When \(m\ge b\), every trace at \(t=m,m+h\) here can use the eigenvalues of the finite A alone up to an absolute error on log scale tending to zero. Indeed compare \(\operatorname{Tr}U^t\) with \(\operatorname{Tr}(A/\lambda^b)^{t/b}\). The ordered normalized eigenvalues at power b are in \([0,1]\), with the latter smaller coordinatewise, and their total difference is at most \(e^{-220W}\) by (1). Powering thus costs at most \((t/b)e^{-220W}\) by the scalar derivative bound, while \(\operatorname{Tr}U^t\ge1\). Restoring the ratio of powers of \(\lambda\) gives the log comparison for \(\operatorname{Tr}T^t\) and \(\operatorname{Tr}A^{t/b}\) whenever \(t=O(m)\). This is a spectral statement with no requirement that t be a multiple of b.

### 6. Recovering arbitrary long cylinders from A

At every integer \(j\ge3b\) with \(j=O(m)\), the same matrix gives
\[
 \sup_{x,y}\left|\frac{A^{j/b}(x,y)}{T^j(x,y)}-1\right|
                                                \le e^{-190W}.       \tag{8}
\]
There is no divisibility loss. In general the transfer and approximation need not commute.

Here are details to control the scale of the fractional power. Set \(B=A/\lambda^b,\ X=U^b\), positive contractions. In operator norm, for \(t\ge1\),
\[
               \|B^t-X^t\|\le C(1+t)E .
\]
The integer powers telescope. At exponent \(1+a,\ 0<a<1\), use the scalar identity
\[
 u^{1+a}=c_a\int_0^\infty s^{a-1}u^2/(s+u)\,ds,\qquad
 c_a^{-1}=\int_0^\infty s^{a-1}/(1+s)\,ds .
\]
For \(s\le1\) expand \(u^2/(s+u)=u-s+s^2/(u+s)\) and use the resolvent identity for a norm difference at most \(2E\). For \(s\ge1\) the product rule for the difference gives \(3E/s\). Integrating with this normalizer costs an absolute constant. Splitting off the remaining integer part proves the assertion.

Take \(t=j/b-2\) and evaluate the outside factors as rows in the two kernels \(B B^t B\) and \(X X^t X\). Their respective row norms are at most \(\lambda^{-1}+E\), and the two rows at the same point differ by at most E in second norm by (1). Telescope the three factors. The uniform error at scale \(\lambda^j\) is at most \(C(1+j)\lambda^{-2}E\), so (3) proves (8). Only eigenpairs of the same positive matrix and evaluations of its exterior functions are needed. Each kernel in (8) is positive pointwise. This conclusion has not been shown for shorter fractional powers.

### 7. Relative comparison on rare thermal events

Take the scalar problem of SEED71qvzt (4),(8), with its spatial divisibility condition \(12\mid m\). Let \(H_v,H_\varphi\) be its nonnegative operators in the two respective probability measures. Denote the common matrix of coefficients in (8) there by G. For a nonnegative bounded weight w on the base and a common symmetry projection P onto the invariant functions write
\[
       J_v(s,w)=\operatorname{Tr}\big[wP e^{-sH_v}\big].
\]
For fixed \(0<\gamma\le1/4\) and \(s>0\) one has, on setting \(\epsilon=e^{-140W}\),
\[
       e^{-\epsilon s}J_\varphi(s,w)\le J_v(s,w)
                                  \le e^{\epsilon s}J_\varphi(s,w).  \tag{9}
\]
Thus the normalized thermal probabilities of any common event compare within \(2\epsilon s\) in log ratio whenever positive. In particular, the weight can depend on exceptionally small conditional gaps.

Indeed the log density change \(r=\log(d\mu_v/d\mu_\varphi)\) is a constant plus the sum of \(\log(v/\varphi)\) on X and on \(Y_0\) of SEED71qvzt (4). The derivatives through order two have absolute bounds \(\operatorname{poly}(\beta,N)\delta\) by §3 and the explicit product coordinates. The first derivatives of \(\log\mu_\varphi\) relative to Haar are polynomially bounded by the row bounds and by differentiating the fixed-size normalizers. The coefficients G are Lipschitz with polynomial bound. Indeed moving a single cell parameter a distance u changes its log conditional density by at most \(C\beta u\) uniformly. Comparing the two unnormalized energies and the two variances minimized over constants bounds the log gap change by \(2C\beta u\). Truncation and the explicit inverse powers and sums in (8) there preserve an \(O(\beta)\) bound for the log coefficient Lipschitz constant. The coefficients themselves are bounded above by an absolute constant.

Conjugate \(H_v\) to \(L^2(\mu_\varphi)\) by multiplication by \(e^{r/2}\). Integration by parts in the closed forms gives \(H_\varphi+V\) with
\[
 V=\tfrac12\operatorname{div}_{\mu_\varphi}(G\nabla r)
                    +\tfrac14|\nabla r|_G^2,\qquad
 \|V\|_\infty\le\operatorname{poly}(\beta,N)\delta\le\epsilon .
\]
Here divergence uses the density of \(\mu_\varphi\), and Lipschitz coefficients allow weak first derivatives. The conjugation intertwines both multiplication by w and the symmetry projection.

For nonnegative input the perturbed heat at time \(s/2\) is squeezed between the unperturbed heats multiplied by \(e^{\pm s\epsilon/2}\). This follows by the bounded potential product formula and positivity of the scalar heat, or by the two Duhamel identities with the constant potentials. Averaging by P preserves both inequalities. The projected half-time kernels are Hilbert–Schmidt, so the comparison on rectangle indicators gives the same inequalities between their nonnegative kernels almost everywhere. Square and integrate with w at the output. This proves (9) without evaluating a kernel on a null diagonal.

## Not done

**GAP.** The uniform approximation removes the freedom to hide a large pointwise defect in a small set when constructing this particular trial. It supplies neither a physical upper on the principal heat trace nor a bound on the remaining excited weights or the forward loss in (7). It also gives no low-cost way of doing the Wilson integrals in (5). A continuum conclusion still requires genuine threshold estimates on the issued returns and the source and reconstruction hypotheses.
