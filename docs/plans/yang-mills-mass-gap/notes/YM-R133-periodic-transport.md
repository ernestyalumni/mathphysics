# From conditioned end slices to a full periodic Wilson trace

## Result

Take four-dimensional \(SU(2)\) Wilson weights \(\exp(\beta\,\operatorname{ReTr}U_p/2)\) with magnetic and electric couplings \(\beta_s\ge0,\ \beta_t>0\), respectively, on a periodic spatial cube of side \(L\ge4\). Write \(E=3L^3,\ k_s=\beta_s/4,\ k_t=\beta_t/4\). Choose \(\theta>1\) with
\[
                 12k_s+k_t(\theta+\theta^{-1})\le1.                   \tag{1}
\]
For the **physical** time-\(m\) partition \(Z_m\) on this fixed slice, with one-step top eigenvalue \(\lambda_0\), we obtain for every integer \(m\ge1\)
\[
 1\le Z_m/\lambda_0^m\le\exp(4\beta_t E\theta^{1-m}),\qquad
 0\le 2\log Z_m-\log Z_{2m}\le8\beta_t E\theta^{1-m}.                   \tag{2}
\]
Every subleading eigenvalue has ratio at most \(1/\theta\). The isotropic range is \(0<\beta<2/7\). The exponent on the right of (2) uses the full end-to-end distance up to one link. There is no time-volume prefactor.

## Labels

Paper estimate under the chordal theorem of YM-R136. See the independent paper review YM-R133r. It controls a growing slice at fixed coupling. The allowed range is bounded and does not reach the physical continuum trajectory.

## Evidence

### The auxiliary kernel

Use the temporal-gauge representation of YM-R96. Let \(X,Y\) be the spatial links on two consecutive slices, in unit quaternion coordinates. With product probability Haar measure \(\mu\), set
\[
 h(X)=\exp\left(\frac{\beta_s}{2}\sum_{p\ {\rm spatial}}\tau(X_p)\right),
 \qquad A(X,Y)=h(X)h(Y)\exp\left(\beta_t\sum_e X_e\cdot Y_e\right)
\]
where \(\tau=\operatorname{ReTr}/2\). The continuous kernel is strictly positive pointwise and positive semidefinite. Indeed, the electric factor has the Gram expansion into tensor powers of the concatenated link vector with weights \(\beta_t^j/j!\). Multiplying those features by \(h\) gives an integrable squared feature norm \(A(X,X)\). Thus the feature map factors the integral operator as \(B^*B\) with \(B\) Hilbert–Schmidt, including the diagonal trace identity at time one. For higher powers the cyclic integral follows by kernel composition and the Hilbert–Schmidt trace formula.

Let \(P\) be site gauge averaging. Simultaneously transforming \(X,Y\) preserves each electric scalar product and the magnetic action, so \(AP=PA\). Integration over the temporal links in each layer instead of setting them to identity gives exactly \(AP\). Therefore \(Z_m=\operatorname{Tr}(PA^m)\). In particular the time-one trace includes the temporal links. Expanding the squared norm of the gauge-averaged feature and combining the two Haar averages by simultaneous gauge invariance gives
\[
 \operatorname{Tr}(PA)=\operatorname{Tr}(P B^*B P)=\|BP\|_{\rm HS}^2
 =\iint A(X,X^g)\,d\mu(X)\,dg.
\]
This is precisely the Wilson integral for a single time layer.

The positive top eigenfunction \(\phi\) of \(A\), normalized by \(\int\phi^2\,d\mu=1\), is continuous and simple. Indeed taking the absolute value strictly improves the top Rayleigh quotient of any sign-changing real vector, and application of the kernel makes a nonnegative nonzero eigenfunction strictly positive everywhere. Uniqueness makes \(\phi\) gauge invariant. Thus \(\lambda_0\) is common to the two transfers and
\[
             \lambda_0^m\le Z_m\le\operatorname{Tr}A^m.                 \tag{3}
\]
An additive constant in each plaquette price only rescales the one-step transfer. This leaves both normalized comparisons unchanged.

### Influence from just one end

Let \(K_m\) denote the kernel of \(A^m\). For now \(m\ge2\). Fix end slices \(X,Y\), and in the interior integrate with the Gibbs law of the strip from time 0 to \(m\). We may allow terminal \(Y_e\) anywhere in the closed unit ball by removing the factor \(h(Y)\) and retaining just its electric interaction. The density remains continuous and strictly positive. The same terminal field is used for the two initial slices \(X,X'\).

Each interior spatial link has a tilted \(S^3\) conditional law. A magnetic staple is the product of three unit quaternions, with inversion and orientation as appropriate. Each of its arguments has chord Lipschitz constant one. There are four spatial staples of three other links each, and two electric neighbors of one link each. R136 (2) therefore bounds the influence matrix \(D\) between interior links by \(k_s\) per spatial occurrence and \(k_t\) per electric occurrence. Count incidences with multiplicity. Changing the initial slice contributes a vector \(b_i=2k_t\) on the first interior layer, zero elsewhere, since \(|X_e-X'_e|\le2\). The bound is uniform in the common terminal field.

Here is a finite proof of the comparison. For a separately Lipschitz function \(F\) on the interior, let \(\delta_i(F)\) be its coordinate Lipschitz constants. Let \(H,H'\) be random single-link conditional averaging for the two strips, with stationary laws \(\nu,\nu'\). For \(s=E(m-1)\), put \(B=(1-1/s)I+D/s\), with \(D_{ij}\) measuring the effect of changing \(j\) when resampling \(i\). A single replacement gives the componentwise inequalities
\[
 \delta(HF)\le B^\top\delta(F),\qquad
 \|(H-H')F\|_\infty\le b^\top\delta(F)/s.
\]
Indeed when the changed coordinate itself is refreshed its old value is forgotten. Otherwise one pays the direct change and the Wasserstein change of the refreshed value. By (1), \(12k_s+2k_t<1\). Hence \(B\) has maximum row sum strictly less than one, and the oscillation of \(H^j F\) tends to zero by the first inequality and the diameter bound on each link. Telescope \((\nu-\nu')F\) using stationarity, or sum \(\nu'(H-H')H^jF\) in absolute value. This yields
\[
             |(\nu-\nu')F|\le \delta(F)^\top (I-D)^{-1}b .
\]
The vector on layer \(\ell\) with every coordinate \(2\theta^{-\ell}\) dominates \(D\) times itself plus \(b\), by (1). At the left boundary the term from layer zero is exactly the allowed initial perturbation. At the right boundary the missing perturbation is zero. This also covers \(m=2\). The nonnegative Neumann series now bounds the conditional mean difference of each penultimate link in Euclidean norm by \(2\theta^{1-m}\), by testing every unit linear functional.

### A mixed ratio without boundary weights

Join \(Y\) to \(Y'\) by the ambient line segment \(Y(s)\), \(0\le s\le1\). Drop both endpoint factors from the kernel before interpolating. Differentiating its logarithm gives \(\beta_t\) times the pairing of the terminal displacement with the conditional mean at time \(m-1\). Boundedness justifies differentiation under the finite integral. Take the difference for \(X,X'\), use \(|Y_e-Y'_e|\le2\), sum over the \(E\) links and integrate. Restoring the endpoint factors yields
\[
 \left|\log\frac{K_m(X,Y)K_m(X',Y')}{K_m(X,Y')K_m(X',Y)}\right|
       \le\Delta_m=4\beta_t E\theta^{1-m}.                             \tag{4}
\]
For \(m=1\) the left side is the absolute value of
\(\beta_t\sum_e(X_e-X'_e)\cdot(Y_e-Y'_e)\), so (4) holds directly.

Normalize \(p(X,Y)=K_m(X,Y)/(\lambda_0^m\phi(X)\phi(Y))\) against probability \(\phi^2\,d\mu\). Each row and column integrates to one. The factors cancel in (4). Integrate
\(p(X,Y)p(X',Y')\le e^{\Delta_m}p(X,Y')p(X',Y)\)
over the two independent primed variables. This gives \(p(X,Y)\le e^{\Delta_m}\), including the diagonal. Its diagonal integral is \(\operatorname{Tr} A^m/\lambda_0^m\), so (3) proves the first bound of (2). Its second bound uses \(Z_{2m}\ge\lambda_0^{2m}\) and the nonnegative physical spectrum. For each other eigenvalue of \(A\), \((\lambda/\lambda_0)^m\le e^{\Delta_m}-1\). Take \(m\)-th roots at **fixed** \(L\) and let \(m\to\infty\). This bounds the ratio on the auxiliary transfer first. The nonzero physical spectrum is a submultiset, with the same leading eigenvalue.

### One explicit growing box

At \(\beta_s=\beta_t=1/4\), choose \(\theta=7/2\). Indeed \(12+7/2+2/7<16\). On \(L=2m\) the second quantity in (2), the collision cost, is bounded by \(48m^3(2/7)^{m-1}\). Already \(80\cdot48\cdot14^3\cdot2^{13}<7^{13}\), and the successive ratio for \(m\ge14\) is at most \((15/14)^3(2/7)<1\). Thus the full cost is below \(1/80\) for every \(m\ge14\) at this fixed coupling. This is a direct bound for the growing family. Other fixed-coupling certificates can give better endpoints.

### A two-spin consequence

In a separate two-site model let the density be proportional to
\(\exp(a\cdot x+b\cdot y+t\,x\cdot Oy)\) on two copies of \(S^{d-1}\) with \(O\) orthogonal. The maximal correlation of the two single-site variables is at most \(\min(1,|t|/d)\), uniformly in both fields. To see this, write \(Kf=\mathbb E[f(Y)\mid X]\) with adjoint \(K^*g=\mathbb E[g(X)\mid Y]\) in the marginal spaces. Both map Lipschitz functions to functions with Lipschitz constants multiplied by at most \(|t|/d\), by R136. They are compact and take square-integrable functions to Lipschitz functions since the conditional kernels relative to the marginal laws are smooth on compact spaces with positive denominators. If the norm on centered functions is positive, its square is attained by a nonconstant eigenfunction of \(K^*K\). Take its Lipschitz representative and compare Lipschitz constants, using full support to pass from almost everywhere to everywhere. The factor is squared, giving the asserted bound. No joint independence of different bonds in the full lattice is inferred.

### Source checks

The normalization and the earlier strip comparison can be read from the plan directory with

```sh
sed -n '15,27p;48,65p' notes/YM-R96-temporal-gauge-cylinder.md
sed -n '11,15p' notes/YM-G02-C23-codex-2026-11-30.md
sed -n '1,19p;68,102p' notes/YM-R136-ball-transport.md
```

## Not done / not checked

The result has not been formalized. Condition (1) becomes impossible at sufficiently large isotropic coupling. It does not justify changing the physical sequence of couplings. Proving a physical seed along that sequence remains a separate problem.
