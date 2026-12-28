# YM-SEED28. Conditional Bochner bounds for one-step Wilson propagation

## Result

Use the original prediction of SEED18. Two choices of potential g on the earlier skin give one-step lower bounds on the loss. We bound their quadratic costs by transporting the variation toward the observed outer skin, with linear taper along each normal. This gives the Wilson inequality (7). The coefficient on the ordinary normal contribution is \((1+1/k)\beta\) for a collar of k steps. The tangential plaquettes, the excluded edges and the Hessian of the potential remain separate costs. The calculation uses the same observation history, with the conditional score covariance subtracted.

At \(k=16\) the normal coefficient leaves a positive margin in the open Gaussian tile. With the Poisson potential the scaled quadratic cost has leading comparison coefficient \((17/16)(30/\pi^4)<1/3\). With the prediction itself as potential, the corresponding loss coefficient is \(15/4>3\). The second trial needs no inverse of the earlier weighted Laplacian. The Gaussian checks do not bound the remaining Wilson costs. Equation (12) states a sufficient weighted budget over **single steps**.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED18, SEED18b, SEED19 and their earlier inputs. The PI supplied the integrated conditional Bochner sign check. Same-family collaborators checked the normal transport, analytic identities and Gaussian coefficients. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R158s-interior-divergence SEED18-ibp SEED18b-doubling \
    SEED19-field SEED27-mixture
do
    git show b7a61503e:"$N/YM-$f.md" | grep -n '^###\|^## '
done
~~~

### 1. Two trials on the same marginal

Use the periodic four-dimensional SU(2) Wilson law proportional to \(\exp(-\beta\mathcal A)\), \(\mathcal A=\sum_p(1-\operatorname{Re}U_p)\) in quaternion coordinates, with periods \(4s,8s,8s,8s\). Keep the one-anchor skins \(\partial_i\) of SEED18 §1 on the boundary of \([-i,s-1+i]^4\). Write \(j=\lceil3s/4\rceil,\ D=j-\lfloor s/4\rfloor,\ Y=\partial_j,\ R_h=\partial_{j-h}\). Keep
\[
 \begin{split}
 \bar Y&=(B_Y,C(Y)),\quad Z_t=\sqrt t\,U+G,\quad
 \mathcal D=(t,\bar Y,Z_t),\quad
 \sigma^2=E[|U-E[U\mid\mathcal D]|^2\mid\mathcal D],\\
 V&=(U-E[U\mid\mathcal D])/\sigma,\quad
 F_h=E[V\mid\mathcal D,R_h],\qquad
 [z]=\tfrac12\int_0^T E[\sigma^2 z]\,dt,\qquad W_h=[|F_h|^2].
 \end{split}
\]
Here U is the remaining raw Y vector, G is independent standard Gaussian, and use zero at zero scale. The early links and bins are fixed as maps at all widths. V in this note denotes the normalized input, as in SEED18.

Write \(R=R_h,\ S=R_l\) with \(2\le h<l<D\). Let \(p,\rho\) be the densities of R given \(\mathcal D\) and given \((\mathcal D,S)\) respectively, against probability Haar. Put \(\mathcal E=(\mathcal D,R)\), \(K_R=-\beta\nabla_R\mathcal A\), and define
\(\mathscr L_p=-p^{-1}\operatorname{div}(p\nabla)\)
and likewise for \(\rho\), with the product unit round metric. For vector-valued g at \(\mathcal E\) use the generator componentwise, and sum the squared gradient and covariant Hessian norms over the rows. Use the zero-mean solution f of \(\mathscr L_p f=F_h\) from SEED19 and the second choice \(g=F_h\). Both precede S.

Define
\[
      C_g=[\nabla F_h:\nabla g],\qquad
      D_g=[|\mathscr L_\rho g|^2],\qquad
      E_g=[|\nabla g|^2],\qquad H_g=[|\nabla^2g|^2].
\]
For any deterministic scalar u, SEED18 (6) with field \(-u\nabla g\) gives
\[
 \begin{split}
 W_h-W_l&=2u C_g-u^2D_g
               +[|F_h-F_l-u\mathscr L_\rho g|^2],\\
 C_f&=W_h,\quad C_{F_h}=E_{F_h},\quad
                       D_f=W_h+B_{h,l}.                            \tag{1}
 \end{split}
\]
The first equality uses integration by parts and the complete separation at R. For the last, \(\mathscr L_\rho f=F_h+v_0\xi\) with \(v_0=-\nabla f\) and \(\xi=E[K_R\mid\mathcal E,S]-E[K_R\mid\mathcal E]\). The cross term vanishes **after** conditioning down to \(\mathcal E\). Here \(B_{h,l}=[|v_0\xi|^2]\), keeping the full price of SEED19.

### 2. The signed cost and observation time

Use the integrated weighted Bochner identity at fixed \((\mathcal D,S)\). It follows by applying \(\Delta+\nabla\log\rho\cdot\nabla\) to half the gradient square, integrating to zero, and moving the remaining gradient of the generator onto g. Commuting the derivatives gives Ricci tensor \(2I\) as in R158s §2. Differentiating the conditional integral for \(\rho\) twice gives the Hessian of its negative log as the conditional mean of \(\beta\nabla_R^2\mathcal A\) **minus** the conditional covariance of \(K_R\). This uses the off-R reference disintegration of SEED18 (4). The recorded bins do not change with R. Consequently
\[
 \begin{split}
 D_g&= H_g+2E_g+
   [\langle\nabla g,\mathcal K\nabla g\rangle],\\
 \mathcal K&=\beta E[\nabla_R^2\mathcal A\mid\mathcal E]
        -E[\operatorname{Cov}(K_R\mid\mathcal E,S)\mid\mathcal E].
 \end{split}                                                       \tag{2}
\]
The quadratic form sums over rows. Replacing the last term by \(-\operatorname{Cov}(K_R\mid\mathcal E)\) would instead give the cost for p. The difference of the two costs is \([|(\nabla g)\xi|^2]\). In particular the Poisson left side of (2) is \(W_h+B_{h,l}\).

There is a finite endpoint formula for the prediction gradient,
\[
 E_{F_h}=\tfrac12 E\,|E[K_R\mid R,\bar Y,Z_T]
                             -E[K_R\mid R,\bar Y]|^2 .              \tag{3}
\]
At infinity replace the first conditional mean by \(E[K_R\mid R,Y]\). Indeed \(\sigma\nabla F_h=\operatorname{Cov}(U,K_R\mid\mathcal E)\) by differentiation. For any bounded real array A of raw fields let \(M_t=E[A\mid R,\bar Y,Z_t]\). Couple the observations at positive t by \(tU+B_t\) with standard Brownian motion independent of the field, dividing by \(\sqrt t\) to obtain the required individual laws. The density of the signal paths relative to Brownian paths given U is \(\exp(U\cdot(tU+B_t)-t|U|^2/2)\) evaluated at the observed endpoint, by multiplying Gaussian increment densities. Hence that endpoint is sufficient. Applying the quotient rule of Itô calculus to the two conditional integrals with this exponential weight gives
\[
 dM_t=\operatorname{Cov}(A,U\mid\mathcal E)\,
       (d(tU+B_t)-E[U\mid\mathcal E]dt).
\]
Use the filtration generated by \(R,\bar Y\) and the observation path. The increment in parentheses is a martingale differential with identity quadratic variation, by conditioning the drift and using independent Brownian increments. Take the square isometry and \(A=K_R\) to get (3). At infinity the observations recover U by division by t and the remaining independent noise adds no information.

All quantities have the required integrability even for \(T=\infty\) at each fixed lattice. For \(g=F_h\), put \(k=E[K_R\mid\mathcal E]\). For a fixed row of U the covariant Hessian of its posterior mean equals
\[
 \operatorname{Cov}(U_r,\nabla_R K_R+K_R\otimes K_R\mid\mathcal E)
    - \operatorname{Cov}(U_r,K_R\mid\mathcal E)\otimes k
    - k\otimes\operatorname{Cov}(U_r,K_R\mid\mathcal E).
\]
This is \(\sigma\nabla^2 F_{h,r}\) by the quotient rule in a normal frame. Apply the same square isometry to the bounded raw tensors to control \(H_{F_h}\), using bounded k. For f use SEED19 §1 for \(E_f\) and \(W_h\), then (2) for p and the bounded conditional curvature at fixed lattice to control \(H_f\). One can first integrate on bounded observation intervals. These integrability arguments supply no uniform constants as the lattice grows.

### 3. Extend a variation along the actual outward links

Take \(1\le k<h\). Call a positive edge of R a core edge if it lies tangent to a facet with both endpoints at least four lattice steps from every rim of that facet. All other R edges are called remaining edges. At the base R write one row of \(\nabla g\) as an R tangent vector with tail-frame imaginary quaternions \(X_e=\dot U_e U_e^{-1}\). The path at R is \(U_e(t')=\exp(t'X_e)U_e\), with \(t'\) the variation parameter. Hold the X values fixed along this path.

The R normal links incident to the ends of a core edge have zero velocity whenever they belong to R. On the positive facet these are outgoing outward links. On the negative facet they point into the cube. The opposite endpoints have a single attachment to the R graph by the margin. Gauge rotations there fix every other R edge and all Y readings since \(h\ge2\). The R marginal p and \(F_h\) are invariant under those rotations. For f this follows by invariance of the equation under the isometries and uniqueness with zero mean. This argument is for the field chosen **before** S is observed. It need not hold for a field refitted at a fixed S.

For each core edge e translate it along the outward normal in layers \(a=0,\ldots,k\), with link \(U_a\) and oriented normal connectors \(N_a,N'_a\) at the tail and head between layers a and \(a+1\). On a negative facet these connectors are inverse positive links. Transport the generator by
\[
 X_0=X_e,\qquad X_{a+1}=\operatorname{Ad}_{N_a^{-1}}X_a,\qquad
 U_a(t')=\exp(t'\alpha_a X_a)U_a,\qquad \alpha_a=1-a/k .
\]
Only layers \(1,\ldots,k-1\) add moved links. The connectors used in this formula are unchanged. The margin ensures different outward facets have disjoint translated columns, and no connector is another moving tangent. This follows also in coordinates since a translated anchor lies strictly outside the original cube in just the normal coordinate, with the other coordinates inside the rim margins. The columns fit between R and Y and stay off every observed variable.

In the off-R integral computing \(\rho\) use these hidden multiplications as a change of variables. Condition on all unmoved links in the reference. The affected hidden links are independent Haar there. The normal transports are frozen and independent of the moved coordinates in this change. The action is evaluated along simultaneous product geodesics, without derivatives of the chosen vector field. With primes denoting derivatives at zero of the entire moved action,
\[
 \nabla^2(-\log\rho)(X,X)
    =\beta E[\mathcal A''\mid\mathcal E,S]
                  -\beta^2\operatorname{Var}(\mathcal A'\mid\mathcal E,S).
                                                                    \tag{4}
\]
The equality follows by differentiating the integral along the R geodesic. The same extension is legal without S. After averaging the second variations in (4) cancel in the difference of the two quadratic costs. In particular \([|(\nabla g)\xi|^2]\) equals \(\beta^2\) times the integrated variance of \(E[\mathcal A'\mid\mathcal E,S]\) conditional on \(\mathcal E\), summed over rows. Dropping the unconditioned Hessian with an assumed sign would have no such justification.

### 4. The Wilson face costs

On the outward vertical square \(W=U_a N'_a U_{a+1}^{-1} N_a^{-1}\), the moved product is
\(\exp(t'\alpha_a X_a) W\exp(-t'\alpha_{a+1}X_a)\).
Thus the cost \(1-\operatorname{Re}W\) has second derivative
\((\alpha_a-\alpha_{a+1})^2|X_e|^2\operatorname{Re}W\).
Summing the k terms costs at most \(|X_e|^2/k\). The inward square at the base has just the one moving edge and costs at most \(|X_e|^2\), even when it touches S. These vertical squares have no additional moving normal edges by §3.

Consider each remaining square touching a core or translated moving column, counting it once. It lies in a parallel layer, including the base, because a tangent edge has only the two vertical incidences in the normal direction. On the base such a square can also contain remaining R edges. For any face product W transport every oriented left increment around its prefix to the starting vertex, giving \(a_i\) for the four occurrences. For a reversed link use \(-\operatorname{Ad}_{U^{-1}}X\) before prefix transport. Include the taper in these increments, and use zero for unchanged links. Then the moved product is \(\prod_i\exp(t'a_i)W\). Its cost satisfies
\[
 \begin{split}
 c''&=\operatorname{Re}W\,\left|\sum_i a_i\right|^2+
            \left\langle\sum_{i<j}[a_i,a_j],\operatorname{Im}W\right\rangle\\
    &\le \left|\sum_i a_i\right|^2+
                3\sqrt{2c(W)}\sum_i|a_i|^2 .                      \tag{5}
 \end{split}
\]
Expand to second order and use the quaternion commutator bound \(2|a_i||a_j|\). Let \(\mathcal T_k(g)\) be the sum of the upper estimates in (5) on these parallel faces over all rows. The rotations are those of the actual configuration. No ordinary differences of generators in unrelated frames are used.

Any still uncounted varying face uses only remaining R edges. Twice differentiating a product of four unit factors bounds its cost above by \((\sum |a_i|)^2\le4\sum |a_i|^2\). Each edge enters at most six faces. Let \(E_g^{\rm rem}\) be the bracket of the squared norm on remaining R edges, summed over rows. These counts and (4) give
\[
 \begin{split}
 \mathscr U_g(k)&= H_g+2 E_g+
       \beta\{(1+1/k)E_g+24 E_g^{\rm rem}+[\mathcal T_k(g)]\},\\
 R_g(k)&=\beta^2\left[\sum_{\rm rows}
            \operatorname{Var}(\mathcal A'\mid\mathcal E,S)\right].
 \end{split}                                                       \tag{6}
\]
We have replaced the core norm by the whole norm in the first term in braces. Consequently
\[
 \boxed{\displaystyle
        D_g\le\mathscr U_g(k)-R_g(k)\le\mathscr U_g(k),\qquad
        W_h-W_l\ge C_g^2/\mathscr U_g(k).}                           \tag{7}
\]
Optimize over u in (1) and use a zero quotient at zero cost. The signed first line of (5) or the actual cosines on the vertical squares may be retained for sharper comparisons. For the dyadic Poisson choice, (7) bounds \(W_h+B_{h,2h}\), so an upper bound \(8W_h/7\) for that total would give the undisturbed SEED19 test. A bound on \(B_{h,2h}\) alone must still subtract \(W_h\). For one-step propagation the target is different.

### 5. A local comparison for the prediction gradient

There is also a direct version of (7) at any \(\beta>0\) with no Poisson solve. Use \(g=F_h,\ u=1/\beta\). Then
\[
 W_h-W_l\ \ge\
  (1-1/k)\frac{E_{F_h}}{\beta}-
  \frac{H_{F_h}+2 E_{F_h}}{\beta^2}
  -\frac{24 E_{F_h}^{\rm rem}+[\mathcal T_k(F_h)]}{\beta}.           \tag{8}
\]
For example at \(k=16,\ l=h+1,\ h>16\), if
\(E_{F_h}/\beta\ge4 W_h/h\), the combined last two nonnegative costs may be as large as \(3W_h/(4h)\) while still giving \(3 W_h/h\) loss. This is a sufficient comparison only. An alternative that tolerates a smaller leading value is to use the actual excess in §7. For cube side m the remaining links include many normal links, but all except \(O(m^2)\) of the remaining links have zero gradient by the leaf argument. A tangential edge outside the core lies in a strip of fixed width, and multiply attached normal tips occur only near intersections. The count alone cannot establish that their force-weighted cost is small.

### 6. Checking the coefficient at one step

Use SEED18 §7 and SEED18b §§1–4 in the open Gaussian comparison tile with the b-grid walls and no nonlinear label. Here b is fixed, H is the comparison window, the tile side is \(R_{\rm tile}=H^{10}\), \(4\le h<H\), and h tends to infinity. Use scaled coordinates with unit quadratic action. In the original tangent units multiplied by \(\sqrt\beta\), an original gradient square divided by \(\beta\) is a scaled gradient square. For the Poisson potential \(\beta E_f\) is the corresponding scaled energy, since the positive generator gains a factor \(\beta\) before solving for f. The information is unchanged by rescaling the observation time at infinite T. Below all costs are in scaled units and the integrated estimates include all three colors. Write \(W=n(h)\) for the tile prediction square.

Use the transverse subspace only, with projection \(\Pi\), dispersion \(\omega\), precision \(f_*=2\sinh\omega\) and injection of the holes J. The letter J in this section denotes that injection. Put
\[
 Q=J^* f_*\Pi J,\quad M=JQ^{-1}J^*,\qquad
 S_h=\frac{f_*\Pi}{e^{2h\omega}-1},\quad A_h=e^{-h\omega}\Pi J .
\]
The uniform floor \(Q\succeq c_b I\) is the SEED14 input to SEED18b. Write
\[
 C_t=(Q+tI)^{-1},\quad R_h^0=f_*^{-1}(1-e^{-2h\omega}),\qquad
                  \Sigma=R_h^0+A_h C_t A_h^* .
\]
This is the earlier plane covariance given the walls and noise. The next plane is the earlier one times \(e^{-\omega}\) plus independent innovation with covariance \(R_1^0\), up to known offsets. It adds precision
\(S_1=e^{-\omega}\Pi\).
In particular the conditional precision is \(P=\Sigma^{-1}+S_1\). The change from \(S_h\) at a doubling to \(S_1\) here is important.

**Poisson potential.** By the linear solution in SEED19 §5 its negative gradient in raw observation units is \(-C_t A_h^*\). Integrating \(C_t^2\) gives \(Q^{-1}\), so
\[
 E_f^{\rm tile}=\tfrac32\operatorname{tr}(M e^{-2h\omega}\Pi),
 \qquad B_{h,h+1}^{\rm tile}
    =\tfrac32\operatorname{tr}(M e^{-(2h+1)\omega}\Pi).
\]
The conditional quadratic cost is \(W+B_{h,h+1}^{\rm tile}\), also directly from the precision P since the potential is linear. Both displayed traces with their prefactors have the leading value
\[
             (30/\pi^4)\,h W\,[1+O_b(1/h)] .                       \tag{9}
\]
To see this use SEED18b (5) and (7)–(9). The scalar multipliers \(e^{-(2h+j)\omega}\), \(j=0,1\), are bounded by \(C e^{-c h|k|}\) with gradients at most \(C h e^{-c h|k|}\) off zero. Thus the commutator error relative to the main scalar sum is \(O_b(1/h)\), the nonidentity reflection error \(O_b(\sqrt{h/R_{\rm tile}})\) by the same Cauchy and frequency count as there, and mesh error \(O(h/R_{\rm tile})\). The radial integral in units \(d^3k/(2\pi)^3\) of \(e^{-2h|k|}\) is \(1/(8\pi^2 h^3)\). The extra unit of time costs relative \(O(1/h)\), and the dispersion replacement relative \(O(1/h^2)\). Divide by \(\pi^2/(240h^4)\) for \(S_h\), since the static compression factor and transverse multiplicities agree. This proves (9).

The unscaled Poisson direction with unit multiplier therefore has too large a price for a one-step gain, while the optimized scalar gives
\(W^2/(W+B_{h,h+1}^{\rm tile})\sim(\pi^4/30) W/h\).
The normal budget alone at \(k=16\) in (6), namely \((17/16)E_f^{\rm tile}\), has leading ratio \(510/(16\pi^4)<1/3\) to \(hW\). This compares the leading constants. For (7) to work with that budget, all the other costs combined, or their net after the variance subtraction, must fit the remaining margin.

**Prediction gradient.** In raw observation units its matrix at the earlier plane is
\[
 U_h^0=\frac{f_*\Pi}{2\sinh(h\omega)},\qquad
 D_t=(Q+J^*S_hJ+tI)^{-1}J^* U_h^0.
\]
Here \(D_t\) denotes a matrix of regression coefficients as in SEED18 §7, distinct from the scalar quadratic cost \(D_g\). Inverting \(\Sigma\) by the finite matrix inversion lemma gives on the transverse space
\[
 P=e^\omega+S_h-
       U_h^0 J(Q+J^*S_hJ+tI)^{-1}J^* U_h^0 .
\]
Indeed \(f_*+e^{-\omega}=e^\omega\). The subtracted term has norm \(O_b(h^{-2})\), using \(\|U_h^0\|\le C/h\), and \(P^{-1}\) is uniformly bounded since \(P\succeq e^{-\omega}\). The observable is linear. At u equal to one in these units the square error in (1) is
\[
        \frac32\int_0^\infty
              \|D_t(P-I)P^{-1/2}\|_{\rm HS}^2\,dt
                    \le C_b R_{\rm tile}^3 h^{-7}.                 \tag{10}
\]
Indeed the true centered difference is \(D_t\) on the earlier innovation conditional on the next plane and the proposed generator gives \(D_t P\) on that innovation. The norm of the left inverse factor in \(D_t\) is \(O_b((1+t)^{-1})\). On the frequency grid,
\(\|U_h^0\|_{\rm HS}^2\le C R_{\rm tile}^3 h^{-5}\) and
\(\|U_h^0(e^\omega-I)\|_{\rm HS}^2\le C R_{\rm tile}^3 h^{-7}\)
by the bound \(C h^{-1}e^{-c h|k|}\) and \(e^\omega-1\le C |k|\) respectively. Also \(\|S_h\|\le C/h\). These estimates prove (10) without assuming P is close to identity in operator norm on all modes.

By the same bounds and Cauchy,
\(\int |\operatorname{tr}(D_t(P-I)D_t^*)|dt=O_b(R_{\rm tile}^3 h^{-6})\).
This is the unnormalized difference between the quadratic and gradient costs up to the common factor \(3/2\). Using (1), (10) and the tile differences in SEED18b gives
\[
    E_{F_h}^{\rm tile}=\tfrac32\int\|D_t\|_{\rm HS}^2dt
                =(4+O_b(1/h))\, W/h .
\]
Thus the normal part of the lower estimate (8) is \((15/4+o(1)) W/h\) at \(k=16\). These tile calculations calibrate the allowed constants. The Wilson information asymptotic in SEED18b concerns the true loss. It alone does not transfer these particular witness values to Wilson.

### 7. Single-step budget and the missing input

At each \(H\le h<D-1\) use \(l=h+1\). Let \(J_h\) be any of the certified lower bounds on \(W_h-W_{h+1}\), including zero, or their maximum. Use the same histories and prediction maps at every step. Set
\[
        \alpha_h=1-(h/(h+1))^3,\qquad e_h=(\alpha_h W_h-J_h)_+ .
\]
Then \((h+1)^3W_{h+1}\le h^3 W_h+(h+1)^3 e_h\). Projecting the last full skin onto the prescribed endpoint through the Wilson transition and charging the observation tail once gives
\[
 I(\bar X;Y\mid\bar Y)
 \le \left(\frac H{D-1}\right)^3 W_H
       +\sum_{h=H}^{D-2}\left(\frac{h+1}{D-1}\right)^3 e_h
       +9\beta m/T,                                                \tag{11}
\]
with m the number of remaining Y links. Here \(\bar X=(B_X,A(X))\) is the original compressed reading. The last term vanishes at infinite T. Use the SEED18 §5 starting conditions \(2\le b\le H,\ s\ge(10H^{10})^4,\ \beta\ge(10H^{10})^{80}\), with \(b\log(2b)=o(H)\), and \(\beta m/T=o(1)\). The first term tends to zero under its stated inputs. The additional sufficient test for this term of the first mask is
\[
            \boxed{\displaystyle
           \sum_{h=H}^{D-2}((h+1)/s)^3
                   (\alpha_h W_h-J_h)_+=o(1).}                     \tag{12}
\]
For the Poisson trial a pointwise sufficient inequality is
\(\mathscr U_f(k)\le h W_h/3\) by (7) and \(\alpha_h\le3/h\), with the same conclusion if the sharper denominator in (7) meets this bound. If an earlier Poisson response is estimated through an intermediate J as in SEED27, one must still pay the incoming \(V/W_h\) of that note. This single-step comparison uses the full quadratic cost instead and never assigns an unproved value to that ratio.

## Not done / not checked

**GAP:** The Wilson gradient energies, Hessian costs, excluded-edge contributions and tangential terms in (6) have not been controlled at the sizes required in (12). Transporting only the normal part cannot settle this. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) use the issued fits with cutoff first at fixed outer index, followed by the same prescribed outer returns. No conclusion about the other terms in SEED16 (15), the other masks or the continuum mass gap follows.

## Resume here

For \(g=F_h\), estimate the first term of (8) using the endpoint force difference (3). The other terms must be evaluated on those same directions. In particular an estimate for the parallel plaquette derivatives in (5) should compare variation across tangential edges to curvature on the sampled collar under the actual history.
