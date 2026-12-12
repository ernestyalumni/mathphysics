# YM-R265 | Good stretches, sparse exterior costs and a deterministic entropy allowance

## Result

Use one fixed periodic or open packing of YM-R256 for the untwisted fundamental \(SU(2)\) Wilson law on \((m,2m,2m,2m)\), even \(m\ge8\), \(V=8m^4\). Use probability Haar, unit round metrics and face price \(t(1-\operatorname{ReTr}(U_p)/2)\). The original blocks and the original exterior marginal \(\rho\) remain unchanged throughout. We mark a set of bonds depending only on this exterior.

* Given the spins at the marked bonds and the costly private groups specified in Section 1, all remaining stretches together have Poincaré coefficient at most \(A/t\) for \(t\ge t_0\), with absolute \(A,t_0\). This holds uniformly in their lengths, including an entire unmarked cycle, and for arbitrary values of the conditioned spins.
* If \((\log t)/m\le D_0\), then any specified \(k\) distinct bonds, including adjacent bonds, are all marked with probability at most
\[
                   \exp[(66C_{\sigma,D_0}-7\sigma t/20)k]
                     \quad(0<\sigma<1).                              \tag{1}
\]
On cycles alone one may replace 66 by 54. Isolated blocks have their own single mark test.
* Partition the marks of each original block into clusters across gaps of order \(\log(2+mt)\), as in Section 4. Write \(k_b\) for the total number of marks in block \(b\). Let \(K_b\) be the largest number of marks in one cluster, or zero for an unmarked block. For \(t\ge t_0\), with \(\Lambda_b\) a whole-block logarithmic Sobolev coefficient, the exterior derivative argument gives two new diagonal forms
\[
 \begin{aligned}
    (B^{\rm all}_e)^{-1}&=1+C t^2\sum_b\Lambda_b(1+K_b)n_{be},\\
    (B^{\rm loc}_e)^{-1}&=A_0+A_1t^2\sum_b\Lambda_b K_b r_{be}.
 \end{aligned}                                                       \tag{2}
\]
The first applies to conditional averages of arbitrary smooth positive likelihoods. The second applies to those satisfying (14) below, including the indicated full-field optimizers eventually. Here \(n_{be}\) counts the faces assigned to \(b\) through exterior link \(e\), and \(0\le r_{be}\le n_{be}\) counts them with exponentially decreasing weights away from marked bonds. All displayed prefactors are absolute. Both forms are derived here. The literal diagonal in YM-R256 (9) with uniform block constants has no such marking rule.
* Along \(m=LM,\ t\sim a\log M\), for fixed multiplier \(L\), put
\[
 \beta=\tfrac{18}{7}(1-2/\pi),\qquad r=a(4+\beta)<2,\qquad
 \omega=7a/20,\qquad 0<a<2/(4+\beta).
\]
For any fixed \(\epsilon>0\) one may use the deterministic coefficient
\[
                     B^{\rm det}=M^{-r-\epsilon} I                   \tag{3}
\]
in the exterior entropy test on the distance list of YM-R238, at the same times and at an additive cost smaller than every inverse power of \(M\). This holds for all the open lengths and for the full cycles in YM-R256. In particular the shortest entropy time multiplied by the coefficient diverges even on full cycles if \(\epsilon<2-r\). The replacement by (3) is made at the full-field optimizer before the exterior supremum. The absolute size of that supremum remains open.

## Labels

**conjectured**. Paper calculation using the matching and chain geometry of YM-R256, the one-site weighted Bochner calculation of YM-R239, the private price estimate of YM-R261, the joint moment of YM-R174 and the entropy applications of YM-R238, YM-R252 and YM-R256. The analytic ingredients beyond elementary sphere calculus are the usual compact elliptic spectral theorem and integration by parts, as in YM-R239. All constants below are independent of the exterior and the lengths unless a dependence is specified. No measurements or formal replay.

## Evidence

### 1. Marking a bond using the original faces

Each center \(x_i\) has six selected neighbors. Its \(l_i\) private neighbors are not shared with another center, so \(l_i=4\) in a cycle or the interior of a path, five at an end and six in an isolated star. A private selected spin has field \(v+O x_i\), \(|v|\le5\), and a shared selected spin at a bond \(j=(i,i')\) has field \(v_j+O_{ji}x_i+O_{ji'}x_{i'}\), \(|v_j|\le4\). The matrices are orthogonal and the fields here omit the factor \(t\). Each selected spin \(y\) contributes its inner product with that field to the exponent divided by \(t\), up to an additive constant. The six corresponding faces have total price without \(t\) equal to six minus that inner product. These are the original link variables.

Define the private price at a center by
\[
 P_i(x)=6l_i-\sum_{\nu=1}^{l_i}|b_{i\nu}+x|,\qquad
 b_{i\nu}=O_{i\nu}^*v_{i\nu},\qquad d_i=\min_{x\in S^3}P_i(x).
\]
For \(d_i\le7/10\) the minimizer \(a_i\) is unique, with
\[
 P_i(x)-d_i\ge\frac{\kappa_{l_i}(d_i)}2|x-a_i|^2,\qquad
 \kappa_l(d)=l-d-(l-1)/6-1/(6-d).
                                                                    \tag{4}
\]
Indeed at a minimizer let \(\delta_\nu=6-|b_{i\nu}+a_i|\). The \(\delta_\nu\) sum to \(d_i\). In the concave extension of the sum of lengths, using the affine radicands \(1+|b|^2+2b\cdot x\), the ambient gradient at \(a_i\) is radial. Its component along \(a_i\) is at least \(l_i-d_i-\sum_\nu1/(6-\delta_\nu)\), because \((a_i+b)\cdot a_i/|a_i+b|\ge1-\delta_\nu\). Convexity bounds the reciprocal sum by \((l_i-1)/6+1/(6-d_i)\). The supporting plane proves (4) and uniqueness since \(\kappa_l(d)>13/5\) here.

Mark a bond if either \(d_i\) or \(d_{i'}\) exceeds \(7/10\). Otherwise mark it if
\[
     c_j=6-|v_j+O_{ji}a_i+O_{ji'}a_{i'}|>3/5 .
\]
A one-center star has a single mark if \(d_i>7/10\). A singleton selected spin without a center has a single mark if \(6-|v|>7/10\). These tests are measurable and gauge invariant by uniqueness where the minimizing directions are used and by the invariant face prices.

For the proof condition on the **core** consisting of the shared selected spins at marked bonds, each center with \(d_i>7/10\) together with its private spins, and every marked singleton. All remaining centers have \(d_i\le7/10\). Their intact bonds have \(c_j\le3/5\). At each cut a fixed shared spin contributes one linear tilt of length one to the adjacent remaining center. There may be two arbitrary such tilts at the same center. The remaining groups are independent given the core. An empty core or an empty remainder is allowed. None of this changes which variables are averaged to form the exterior likelihood.

Let \(U_i\) be the actual sum of the private face prices without \(t\) at the current configuration, and \(T_j\) the corresponding sum for the shared selected spin. A marked bond forces
\[
                (U_i+U_{i'})/2+T_j>7/20 .                           \tag{5}
\]
Indeed \(U_i\ge P_i(x_i)\). If the left side is at most \(7/20\), both targets exist. Using the actual shared spin \(y\) in the target price upper bounds \(c_j\). In the shared sum the two prices involving centers are half squared distances from \(y\) to their rotated spins. The other four prices stay fixed and nonnegative. The triangle inequality for the square root of this sum gives
\[
 \sqrt{c_j}\le \sqrt{T_j}
       +\sqrt{(|x_i-a_i|^2+|x_{i'}-a_{i'}|^2)/2}.
\]
By (4) and Cauchy,
\[
 c_j\le (1+2/\kappa)\left(T_j+(U_i+U_{i'}-d_i-d_{i'})/2\right)
\]
for \(\kappa\) the smaller of the two stiffnesses in (4). If \(\max(d_i,d_{i'})\le1/10\), then \(\kappa\ge3\) and the result is at most \(7/12<3/5\). Otherwise the second factor is at most \(3/10\), and \(\kappa>13/5\) suffices. The bond is unmarked. The isolated tests force more than \(7/20\) on their own faces.

In a list of distinct marked bonds the private sums are charged at most twice at weight one half. The shared sums are each charged once. The sum in (5) over any such list is bounded by the actual prices on its union of faces, including for adjacent bonds. The union has at most \(6(5+5+1)k=66k\) faces, or \(54k\) on cycles, and the isolated tests use at most 36 faces each. Applying YM-R174 (4) to that deterministic union proves (1).

### 2. Site gaps and a length-uniform coefficient

Integrate the remaining selected spins first. Write the center log density as \(t\Psi_t\) up to a constant. Each private or intact shared factor contributes
\[
       t^{-1}\log j(tR),\qquad
       j(s)=\int_{S^3}e^{s y_1}d\sigma(y),
\]
to \(\Psi_t\), with \(R\) its field length. Include the linear tilts at the cuts. For private factors \(R\ge4-\delta_\nu\ge33/10\) at all spins. For intact bonds \(|v_j|\ge4-c_j\), so \(R\ge2-c_j\ge7/5\) throughout. Uniformly on these ranges the displayed function of \(R\) converges in \(C^2\) to \(R\). Indeed under the \(s\)-tilt, the \(q\)-th moment of \(1-y_1\) is \(O((1+s)^{-q})\) for \(q=1,2\). Use the radial Haar integral with \(\sin^2 u\le u^2\), \(1-\cos u\ge2u^2/\pi^2\) and the lower cap bound \(j(s)\ge c e^s(1+s)^{-3/2}\). Differentiation gives the tilted mean and \(t\) times the variance of \(y_1\). All errors below are uniform for fixed one-site or edge derivatives, since each involves boundedly many terms.

Fix one center with \(l\) private factors, \(s\in\{0,1,2\}\) intact neighbors and \(6-l-s\) arbitrary tilts. Denote by \(v\) the ambient one-site gradient of the limiting sum of lengths and tilts, and by \(A\) the negative ambient Hessian, using affine radicands for that site with neighbors fixed. Then \(A\succeq0\), and
\[
 \begin{aligned}
  a_i\cdot v&\ge D=\frac{10}3-\frac{147}{200}-2+s+\frac{11}6(l-4),\\
  {\rm tr}_{T_{x_i}} A
      &\le T=\frac34+\frac{10}{33}+\frac{5s}{7}+\frac{l-4}4 .
 \end{aligned}                                                       \tag{6}
\]
For a private vector \(a_i\cdot b\ge5-6\delta_\nu+\delta_\nu^2/2>0\), so its contribution is at least \(5/6-\delta_\nu\), even stronger than \(5/6-21\delta_\nu/20\) used in (6). For an intact bond put \(u=O_{ji}a_i\). The inequality \(|v_j+u|\ge5-c_j\) implies \(u\cdot v_j\ge4-5c_j+c_j^2/2\). Thus \(u\cdot(v_j+O_{ji'}x_{i'})\ge3-5c_j+c_j^2/2\ge0\) for every neighbor. Each arbitrary tilt costs at most one. For the trace, a field \(b+x\) contributes the squared length of the tangential projection of \(b\) divided by \(|b+x|^3\), at most \(1/|b+x|\). Use convexity to bound the private sum by \((l-1)/4+1/(4-d_i)\). This proves (6).

For all sufficiently large \(t\) a lower bound for the conditional scalar gap of this center is
\[
                         t g_s,\qquad g_s=1/10+5s/7 .               \tag{7}
\]
We spell out the uniformity. At a limiting one-site critical point \(v=\lambda x_i\), one has \(|\lambda|\ge D\). The negative intrinsic Hessian there is \(A|_{T}+\lambda I\), and the Laplacian is \(-{\rm tr}_{T} A-3\lambda\). Apply YM-R239 (4) with log density \(t\Psi_t\). That tensor is
\[
  2I-t\,{\rm Hess}\,\Psi_t+
  \left[t b\Delta\Psi_t+t\langle db,d\Psi_t\rangle
                         +t^2 b(1-b)|d\Psi_t|^2\right] I .
\]
Use a smooth multiplier \(b\in[\varepsilon,1-\varepsilon]\), equal to \(\varepsilon\) for \(v\cdot x_i\ge1/2\), equal to \(1-\varepsilon\) for \(v\cdot x_i\le-1/2\), with a fixed interpolation. At limiting critical points the terms of order \(t\), divided by \(t\), have minimum eigenvalue at least \(\min(D,2D-T)-O(\varepsilon)\), using the negative sign of \(\lambda\) on the second branch. From (6), \(D\ge359/600+s\) and \(2D-T\ge 2(359/600)-3/4-10/33+(2-5/7)s\). Both exceed \(g_s\) by more than \(1/25\). Choose \(\varepsilon\) small. Uniform convergence and compactness give the required bound near the limiting critical set. Away from it the positive quadratic term dominates the uniformly bounded terms of order \(t\). The parameter sets here are compact, including all targets realizing the indicated closed constraints. The one-site tensors therefore prove (7) with the same threshold at every length.

For distinct sites the mixed Hessian of \(t\Psi_t\) vanishes except on intact bonds. There its operator norm is at most \(t h_0\), \(h_0=5/7+1/100\), eventually. Indeed the ordinary Euclidean mixed derivative of \(|v_j+Ox+O'x'|\) is the transverse projection between the orthogonal factors divided by \(R\). The \(C^2\) convergence gives the indicated slack.

Let \(L_i\) be the nonnegative conditional weighted Laplacian in center \(i\) and \(L=\sum_i L_i\) for the integrated center law. For a smooth real \(u\), put \(z_i=\|d_i u\|_2\), now using \(d_i\) as a derivative when applied to a function. By (7), \(\|L_i u\|_2^2\ge t g_{s_i} z_i^2\), first for fixed other spins and then integrated. For \(i\ne j\) two integrations by parts give
\[
 \langle L_i u,L_j u\rangle
    =\|d_i d_j u\|_2^2-\int {\rm Hess}_{ij}(t\Psi_t)(d_i u,d_j u).
\]
Indeed differentiate \(L_j u\) in factor \(i\), where the ordinary Laplacian and derivatives in \(j\) commute with \(d_i\) in the product metric. The derivative of the drift gives the indicated mixed Hessian. Consequently
\[
 \|Lu\|_2^2\ge t\sum_i(g_{s_i}-s_i h_0)z_i^2
              \ge (2t/25)\sum_i z_i^2 .
\]
This gives coefficient \(25/(2t)\) on every product of remaining center stretches via the first nonconstant eigenfunction. The scalar gap is used for each conditional law. No separate gap on one-forms is required.

Given the remaining centers the selected spins are independent, with tilt length at least \(7t/5\). YM-R239 (5) gives conditional coefficient \(15/(14t)\). The directional score variance in a unit center tangent \(\xi\) is at most
\[
 \frac{15t}{14}\sum_j\left|\sum_{i\sim j} O_{ji}\xi_i\right|^2
        \le\frac{90t}{7}.
\]
Use the conditional coefficient on the linear function of the selected spins and the degrees two and six. The variance descent of YM-R239 (3) gives a joint coefficient at most
\[
       \frac{15}{14t}+\frac{25}{2t}
              \left(1+\frac{15}{14}\frac{90}{7}\right)
                       \le\frac{200}{t}.                             \tag{8}
\]
This also covers any remaining singleton, by its field length at least \(53/10\), and all independent products by tensorization.

### 3. Dependence on the conditioned spins

Work first on the integrated center law in Section 2. Given smooth \(f\) on a nonempty center product, solve \(Lu=f-\mathbb E f\) with \(\mathbb E u=0\). This uses the smooth positive density and compact connected product of spheres at the fixed parameters. The compact elliptic spectral theorem, or the usual mean-zero Poisson equation, yields a smooth solution. Applying the preceding integration by parts in just row \(i\) gives
\[
       t g_{s_i} z_i\le \|d_i f\|_2+t h_0\sum_{j\sim i} z_j ,
\]
including the trivial case \(z_i=0\). Here adjacency means an intact bond. The matrix with entries \(h_0/g_{s_i}\) on row \(i\)'s intact neighbors has row sums at most \(\chi=24/25\), since \(s_i\le2\). Iterating this nonnegative inequality gives, for any set \(I_f\) containing the support of the coordinate derivatives of \(f\),
\[
   z_i\le \frac{10}{t(1-\chi)}\chi^{{\rm dist}(i,I_f)}
                                      \max_j\|d_j f\|_2.            \tag{9}
\]
The distance counts intact bonds. Set \(\chi^\infty=0\). Terms before the first possible connecting path vanish, and the remainder goes to zero at each fixed length. This proves uniformity without taking any limit of chains.

Fix an exterior tangent \(\xi\) and one original block \(b\). Its log score \(s=s_{b,\xi}\) is a sum of one derivative \(s_p\) for each assigned face \(p\). Use the unnormalized weight before any coordinate changes. Write
\[
 u_p=\sum_{e\in p\cap{\rm ext}}|\xi_e|,\qquad
 L_b(\xi)=\sum_e n_{be}|\xi_e|^2,\qquad
 \sum_p u_p^2\le3 L_b(\xi).
\]
Each \(|s_p|\le t u_p\), and every single internal derivative of \(s_p\) has the same bound, by the unit quaternion products. Let \(\bar s_p\) be its conditional mean given the core, and write \(\bar s=\sum_p\bar s_p\).

Assign weight \(w_p=1\) to every face of a marked shared spin, a costly private group or a marked singleton. For a remaining face take the centers adjacent to its selected spin, one or two centers forming a set \(I_p\). Set
\[
              w_p=\chi^{{\rm dist}(I_p,\partial)}
\]
where \(\partial\) is the set of remaining centers incident to a cut, with distances measured on the intact graph. Take zero for an unmarked singleton or a component with no cut. The weights are measurable functions of the exterior. Then, for an absolute constant \(C\),
\[
 {\rm osc}_{\rm core}\bar s_p\le C t\,u_p w_p,\qquad
                       \sum_p w_p\le C k_b .                         \tag{10}
\]
The first bound at weight one follows directly. On other faces integrate the selected spin of that face given the centers. The result \(f\) depends only on \(I_p\), and \(\|d_i f\|_\infty\le C t u_p\) in each such coordinate. Indeed the direct derivative costs at most \(t u_p\). For the covariance with the linear tilt derivative, apply the conditional coefficient \(15/(14t)\) to each factor with respective gradient bounds \(t u_p,t\). No other conditional spin enters this average. The remaining dependence on the core comes through the linear boundary tilts in the integrated center law. A unit change of a boundary spin gives a derivative of the mean equal to a covariance with a linear term \(t v\cdot x_i\), \(|v|\le1\), for each end it touches. This covariance is \(\langle du,d(t v\cdot x_i)\rangle\) from the equation in (9), hence at most \(t z_i\). At most two boundary incidences affect the component, even when they use the same spin on a cycle. Integrate along shortest spherical paths of length at most \(\pi\) and apply (9). This proves the oscillation estimate. For the sum, every marked bond has two endpoint incidences and six shared faces. Each costly center is incident to a mark or has its own isolated mark. Each endpoint reaches at most two sites at any given distance on its component, with at most six groups of six faces per site. The geometric series proves the second bound, including marked isolated blocks.

Define
\[
                 r_{be}=\sum_{p\in F_b:e\in p} w_p ,
\]
where \(F_b\) is the set of assigned faces. By (10) and weighted Cauchy,
\[
 ({\rm osc}_{\rm core}\bar s)^2
    \le C t^2 \left(\sum_p w_p u_p\right)^2
    \le C t^2 k_b\sum_e r_{be}|\xi_e|^2 .                            \tag{11}
\]
In particular all dependence on the core has a coefficient proportional to the number of marks. We do not assert independence between different marked regions.

### 4. Weak interaction across long stretches

Fix an integer \(R\ge2\), to be chosen of order \(\log(2+mt)\). In a path or cycle order the marked bonds as they occur. Join successive marks when there are fewer than \(R\) centers between their cuts, counting all the centers on that interval. Use cyclic order on a cycle. A cluster is a connected component of these joins, including an isolated mark. A marked singleton or isolated star is one cluster. Write \(K_b\) for the maximum cluster size in marks, or zero if none. Put the costly private groups in the cluster of their incident marks. If a costly center is between two marks then those marks are consecutive and separated by just that center, so the assignment is unambiguous.

Integrate the good stretches to obtain the marginal law \(\nu\) of the core. A stretch of \(\ell\ge R\) centers between distinct marks contains no costly center. It contributes a factor \(Z(y,y')\) to the density on the two boundary spins. All terms belonging just to the core may be kept separately, so \(Z\) uses only the two linear tilts at the ends and the original good factors. In particular its mixed log derivative in unit boundary directions is
\[
 d_y d_{y'}\log Z=t^2\,{\rm Cov}(v\cdot x_1,v'\cdot x_\ell),
                           \qquad |v|,|v'|\le1 .
\]
By (9) on the integrated center law this has norm at most \(C t\chi^{\ell-1}\), uniformly in both ends. For any fixed \(y_*,y'_*\) replace \(Z\) by
\[
                 \widehat Z(y,y')=
             Z(y,y'_*)Z(y_*,y')/Z(y_*,y'_*) .
\]
Integration on shortest paths gives \(|\log(Z/\widehat Z)|\le C\pi^2 t\chi^{\ell-1}\). The replacement only needs to be made between different clusters. Every remaining factor then belongs to one cluster. In particular a stretch on an open end contributes a one-boundary factor, and a stretch with both ends at the same mark needs no replacement. The product law \(\nu_0\) on the clusters, obtained by normalizing, satisfies
\[
             \tfrac12\le d\nu/d\nu_0\le2                             \tag{12}
\]
if \(2C\pi^2 mt\chi^{R-1}\le\log2\), since there are at most \(m\) replacements. Fix such an \(R\) with \(R=O(\log(2+mt))\). The auxiliary law is used only for bounds at a fixed exterior. The core law in the derivative and entropy calculations is unchanged.

Vary the variables of one cluster \(D\) at a time. For \(F=\bar s\), let \(\Delta_D\) be a uniform upper bound on this change. One may take the sum of the bounds in (10) over faces whose conditional means can depend on \(D\). Each such mean depends on at most two clusters. Indeed a face involving a good center can use its entire stretch through the conditional integral, including both end spins. This applies also to a face of a marked shared spin involving a good center. A face contained in the core and exterior with no remaining center uses at most one cluster. Each cluster with \(|D|\) marks touches at most \(2|D|\) good stretches. On any one stretch the sum of weights in (10) is bounded by a constant from its two ends, including the at most twelve boundary faces. The directly attached costly groups use at most a constant times \(|D|\) further faces. Thus the sum of weights for the faces affected by \(D\) is at most \(C|D|\). Weighted Cauchy followed by summation over clusters yields
\[
                \sum_D\Delta_D^2\le
                  C t^2 K_b\sum_e r_{be}|\xi_e|^2 .                 \tag{13}
\]
This argument replaces the total mark count in (11) by the maximum cluster size for a concentration estimate.

For clarity, under the product law \(\nu_0\), expose the clusters one by one. The conditional expectations of \(F\) form a martingale whose increments have conditional range at most \(\Delta_D\). Any centered variable of range at most \(b\) has exponential moment at parameter \(\lambda\) at most \(e^{\lambda^2 b^2/2}\), by Jensen with an independent copy, symmetry and \(\cosh u\le e^{u^2/2}\). Apply this conditionally and iterate. With \(A=\sum_D\Delta_D^2\), two independent copies under \(\nu_0\) have \(\mathbb E\cosh(\lambda(F-F'))\le e^{\lambda^2 A}\). Under the actual law, Jensen and (12) on the nonnegative function \(\cosh-1\) give
\[
  \mathbb E_\nu e^{\lambda(F-\mathbb E_\nu F)}
    \le\mathbb E_{\nu\otimes\nu}\cosh(\lambda(F-F'))
    \le 1+4(e^{\lambda^2 A}-1)\le e^{4\lambda^2 A}.
\]
This preserves centering at the original mean without an additive constant in the logarithm.

### 5. Two estimates for the remaining part of the score

Let \(h>0\) be a smooth full-field likelihood, fixing the exterior and the variables in other blocks when estimating one block. Write \(E_G\) for the conditional expectation over the remaining spins given the core and \(s_0=s-\bar s\).

**An estimate for all likelihoods.** We claim
\[
                 E_G e^{\lambda s_0}\le e^{C\lambda^2t^2 L_b(\xi)}
                         \quad(\lambda\in\mathbb R).
\]
Expose the intact shared spins of the good stretches one by one in a fixed order. Then expose the remaining independent stars one at a time, or the unmarked singleton. Consider the martingale of conditional means of \(s\). At any step fixing an additional shared spin creates one further cut with arbitrary end tilts. Sections 2 and 3 apply to all the remaining centers with exactly the same constants, including the case of two such tilts on a single center. If the current bond is \(j\), the change in the conditional mean of \(s_p\) as its value varies is at most
\[
                       C t u_p\chi^{d(j,p)}
\]
where \(d(j,p)\) is the distance in the original uncut chain from a center at bond \(j\) to a center adjacent to the selected spin of \(p\), taking the minimum over those centers. For a face of \(j\) use the direct bound of \(2t u_p\). For any other face first integrate its selected spin if still free, as in (10). If that spin was fixed in an earlier step or in the core, the score on its face is constant or a function of just one remaining center with derivative bounded by \(t u_p\). All remaining dependence on \(j\) enters via the new linear tilts. Apply (9) to those ends. The distances on the newly cut graph can only increase relative to the uncut distances. Faces fixed throughout contribute no change.

Thus each of these increments has conditional range at most \(C t\sum_p u_p\chi^{d(j,p)}\). Both row sums and column sums of the array \(\chi^{d(j,p)}\) are bounded by a constant, by one-dimensional distance counting and the bounded number of faces at a center. Cauchy with these weights gives a sum of squared ranges at most \(C t^2\sum_p u_p^2\). In the final independent-star steps each remaining face involves at most one such star, and each star touches at most 36 faces. The same squared-range bound follows directly. The conditional martingale exponential estimate of Section 4 proves the claim, including an unmarked cycle.

**A stronger estimate with a log derivative bound.** Suppose uniformly in all variables that
\[
                        (200/t)\sup |d_b\log h|^2\le1/2              \tag{14}
\]
for each block \(b\). This is a bound for the norm of all block derivatives together. Put \(G=200/t\). From (8) and (14),
\[
 {\rm Var}_G h\le G E_G |d_G h|^2\le\tfrac12 E_G h^2,
                 \qquad E_G h^2\le2(E_G h)^2 .
\]
Here \(d_G\) differentiates the remaining links. By YM-R256 (8), \(|d_Gs|^2\le36t^2L_b(\xi)=D_s\). This estimate counts original face derivatives, using at most six faces per internal link, three exterior links per face and two internal links per face. Applying (8) here first to \(s\), then to \(s_0^2\), gives
\[
 E_G s_0^2\le G D_s,\qquad
 E_G s_0^4\le (E_G s_0^2)^2+4 G D_s E_G s_0^2\le5G^2 D_s^2 .
\]
Write \(H=\sqrt h\). The identity \(E_G h s_0=E_G[(H-E_G H)(H+E_G H)s_0]\) and Cauchy imply
\[
 \begin{aligned}
 |E_G h s_0|
 &\le \sqrt{G E_G|d_G H|^2}
          \left[(E_G h s_0^2)^{1/2}+(E_G H)(E_G s_0^2)^{1/2}\right]\\
 &\le (1+10^{1/4})G\sqrt{D_s E_G h\, E_G |d_G H|^2}.
 \end{aligned}
\]
Thus the conditional part, averaged over the core by Cauchy, costs a constant times \(\sqrt{L_b(\xi)\mathbb E_b h\,\mathbb E_b|d_b H|^2}\).

### 6. From the two score estimates to exterior forms

Assume whole-block logarithmic Sobolev coefficients \(\Lambda_b\) in the convention \({\rm Ent}_b f^2\le\Lambda_b\mathbb E_b|d_b f|^2\). For \(H=\sqrt h\), if a centered observable \(U\) has \(\log\mathbb E_b e^{\lambda U}\le\lambda^2 A\) for all real \(\lambda\), Jensen applied in the probability with density \(h/\mathbb E_b h\) gives
\[
 \lambda\mathbb E_b(hU)\le {\rm Ent}_b h+\lambda^2 A\mathbb E_b h,\qquad
 |\mathbb E_b(hU)|^2\le4 A\Lambda_b\mathbb E_b h\,\mathbb E_b |d_b H|^2 .
\]
The latter follows by optimizing and using the whole-block inequality. In particular for \(\bar s-\mathbb E_b s\) we may use \(A=4\sum_D\Delta_D^2\) by Section 4, since its law is under the original core marginal.

For the full centered score, multiply the conditional exponential bound in Section 5 by the exponential of the centered core mean, then average over the core. Alternatively, for (14) apply the last estimate of Section 5 directly to \(s_0\) and use the entropy bound only on the centered core mean. The two approaches give
\[
 |{\rm Cov}_b(h,s)|^2
       \le R_b(\xi)\,\mathbb E_b h\,\mathbb E_b|d_b H|^2,            \tag{15}
\]
where the following choices have absolute prefactors.
\[
 \begin{aligned}
 R_b^{\rm all}(\xi)&=C t^2\Lambda_b(1+K_b)L_b(\xi)
                         &&\text{for every smooth positive }h,\\
 R_b^{\rm loc}(\xi)&=C\left[L_b(\xi)+
              t^2\Lambda_b K_b\sum_e r_{be}|\xi_e|^2\right]
                         &&\text{under (14)} .
 \end{aligned}
\]
No cut, target or cluster-dependent reference law was differentiated with respect to an exterior variable.

Let \(g=\mathbb E[h\mid{\rm ext}]\), using all original blocks. As in YM-R238 (7), differentiate the full integral. Conditional block independence and Cauchy on the other blocks bound each covariance by the square root from (15) with full conditional expectations in place of \(\mathbb E_b\). Dividing by \(2\sqrt g\) for the derivative of \(\sqrt g\), adding the direct term and applying Cauchy again gives
\[
 |d\sqrt g[\xi]|^2\le
  \left(|\xi|^2+\tfrac12\sum_b R_b(\xi)\right)
     \mathbb E\!\left[ |d_{\rm ext}H|^2+\tfrac12|d_Y H|^2
                                      \ \middle|\ {\rm ext}\right] .
\]
Here \(Y\) consists of all original internal links. Use \(\sum_b n_{be}=6\). Taking the supremum in \(\xi\) and integrating proves the derivative estimate of YM-R238 with the corresponding diagonal coefficient in (2) for suitable absolute \(A_0\ge1,A_1>0\).

### 7. Entropy and replacement on rare exteriors

For this application import the original block coefficients from YM-R256 (6), including the condition
\[
              (e^{2t}-1)(1-e^{-2t})^{m/2-1}\le1/100
\]
for full cycles. Open groups do not require it. For the convention
\({\rm Ent}_b f^2\le\Lambda_b\mathbb E_b|d_b f|^2\), the whole-block coefficients \(\Lambda_b\) are bounded by a fixed polynomial in \(1+t\) times \(e^{(4+\beta)t}\). For singletons take the bounds stated there. These whole-block estimates hold before conditioning any marks.

Consider the full-field likelihood ensembles of YM-R238 Section 5, with \(\theta=\alpha^2/(32t)\), \(\theta\ge 2\max_b\Lambda_b\), and take \(B=B^{\rm all}\) for arbitrary smooth positive labels, or \(B=B^{\rm loc}\) if (14) holds on each label. Write \(\bar D,\bar E\) for prior averages of entropy and square-root energy, \(\bar E_{\rho,B}\) for the exterior square-root energy with (2), and \(g_i=\mathbb E[h_i\mid{\rm ext}]\). Conditional entropy tensorization over the original blocks and the derivative estimate give
\[
         \bar D_\mu
          \le \theta\bar E_\mu+\bar D_\rho-\theta\bar E_{\rho,B}.
                                                                    \tag{16}
\]
Indeed the conditional entropy costs at most \((\theta/2)\) times the internal energy. The other half was reserved in Section 6. The conditioned core was used to estimate derivatives only. Gauge invariance and the pointwise prior mean one are preserved by the original conditional average.

On the list in YM-R238 Section 5 the full-field optimizers satisfy \(|d_e\log h_i|\le72t/\alpha\), with \(\alpha\gtrsim M/\log M\) at fixed multiplier. Since each block has \(O(M)\) links, the left side of (14) is \(O(Mt/\alpha^2)=o(1)\). The logarithmic trajectories in the Result make the cycle condition automatic eventually by \(a<1/2\). The shortest \(\theta\gtrsim M^2/(\log M)^3\) absorbs \(2\max_b\Lambda_b\le M^{r+o(1)}\). Thus (16) applies simultaneously on this list for large \(M\).

For a fixed \(0<\sigma<1\), put
\[
           p_t=\exp(66C_{\sigma,D_0}-7\sigma t/20)
                     =M^{-\sigma\omega+o(1)} .
\]
For every integer \(k\ge1\),
\[
           \Pr\{\max_b K_b\ge k\}
                \le C V p_t (R p_t)^{k-1}.                          \tag{17}
\]
Indeed a cluster with that many marks contains \(k\) consecutive distinct marks in chain order with each gap smaller than \(R\). There are \(O(V)\) first positions and at most \(R\) choices per subsequent step along the oriented path or cycle. This also covers a wrapped cluster. Include the isolated positions for \(k=1\). For each such list use (1). The list need only consist of marked bonds, without any conditions on the unlisted variables. Since \(R=O(\log M)\), the right side is at most \(M^{4-k\sigma\omega+o(1)}\) for fixed \(k\).

In particular with probability \(1-O_D(M^{-D})\) for every fixed \(D>0\), all \(K_b\le\lceil\log M\rceil\). On this event (2) and \(\sum_b r_{be}\le6\) give \(B\succeq B^{\rm det}\) simultaneously for either of the two forms for sufficiently large \(M\). To replace \(B\) in (16) we bound the loss **at the full-field optimizer**. Differentiating the conditional integral at exterior link \(e\) gives
\[
            |d_e\log g_i|\le72t/\alpha+12t .
\]
Indeed the unnormalized full score for that direction has norm at most \(6t\) from six original faces. The biased and ordinary conditional means of that score differ by at most \(12t\). Hence, with priors \(\pi_i\),
\[
    \sum_i\pi_i |d_e\sqrt{g_i}|^2
             \le\tfrac14(72t/\alpha+12t)^2\sum_i\pi_i g_i
             =\tfrac14(72t/\alpha+12t)^2 .
\]
This pointwise estimate permits arbitrary finite numbers of labels. Multiply by the probability that the cluster cap fails, by the \(O(M^4)\) exterior links and by \(\theta=O(M^2)\). Since the deterministic coefficient is at most one, the resulting error is \(O_D(M^{-D})\) for every \(D>0\). Thus
\[
 \bar D_\mu\le\theta\bar E_\mu+
              \Gamma_{\rho,B^{\rm det}}(\theta)+O_D(M^{-D}),          \tag{18}
\]
with \(\Gamma\) the supremum of the exterior prior mean entropy minus \(\theta\) times the exterior mean square-root energy over the invariant normalized ensembles of YM-R238. The rare-event argument precedes taking the exterior supremum. It gives no comparison of the two suprema for arbitrary exterior ensembles.

Using the optimizer energy estimate and the projection and restart of YM-R238, for a step from \(v_0\) to \(v_1\) on that list with \(\alpha=q(v_1-v_0)\),
\[
 I_{v_1}\le q I_{v_0}
       +2(1-q)\Gamma_{\rho,B^{\rm det}}(\theta)+O_D(M^{-D}).
\]
All constants for the error are uniform over the indicated distance list at that fixed \(L\), so this error remains smaller than every inverse power in its weighted sum. This proves the deterministic allowance in the Result.

A fixed bounded cluster threshold also works for any specified polynomial error. Given \(D>0\), choose an integer \(k\) with \(k\sigma\omega>D+11\). On \(\max K_b<k\) both diagonal coefficients dominate
\[
                 \frac{I}{A_*+C_* k t^2\max_b\Lambda_b}
\]
for suitable absolute \(A_*,C_*\ge1\). By (17) the complement costs at most \(M^{10-k\sigma\omega+o(1)}\) in (16) using the same optimizer estimate. This gives the restart at that coefficient with error \(O(M^{-D})\) even though \(k\) is independent of \(M\).

### 8. The part of the localized form lost in a uniform comparison

For \(B^{\rm loc}\) only, and any fixed \(\epsilon>0\), up to an event of probability \(O_D(M^{-D})\) for every \(D>0\),
\[
     \#\{e:(B^{\rm loc}_e)^{-1}>A_0+1\}\le M^{4-\omega+\epsilon}.     \tag{19}
\]
Indeed let \(n=O(M^4)\) count all possible marks in this packing. For \(k\le n\) the probability of at least \(k\) marks is at most \({n\choose k}p_t^k\le(enp_t/k)^k\) by (1). Choose \((1-\sigma)\omega<\epsilon/4\) and \(k=\lfloor M^{4-\omega+\epsilon/2}\rfloor+1\). The base tends to zero as a power of \(M\), and if \(k>n\) the event is empty. Each mark has at most \(C(1+R')\) incident faces within graph distance \(R'\), by the counting in (10). Count at most three exterior links per face. Outside the union of these neighborhoods every \(r_{be}\) is bounded by \(n_{be}\chi^{R'}\). Take \(R'=\lceil C'\log M\rceil\) with \(C'\) so large that \(M^{r+1+o(1)}\chi^{R'}\to0\). The deterministic \(K_b=O(M)\), the whole-block cap and (2) then give (19).

An averaged version follows as well. The weight of any face is bounded by a sum of mark indicators with coefficients summing to an absolute constant. For a chain use \(\chi\) to the distance from the face's adjacent centers to the endpoints of each possible bond on the original path or cycle. Ignoring cuts can only decrease distances. A costly private group or marked bond has distance zero to an actual mark. The isolated tests are immediate. Thus \(\mathbb E_\rho r_{be}\le C n_{be} p_t\). Choose a fixed integer \(k\) with \((k-1)\sigma\omega>5\). By (17), \(O(M)\Pr(\max_b K_b\ge k)=o(p_t)\). Splitting at this \(k\), using \(K_b=O(M)\) and \(r_{be}\le n_{be}\) on the second event, gives
\[
       \mathbb E_\rho[K_b r_{be}]\le C n_{be} p_t,\qquad
       \sup_e\mathbb E_\rho[(B^{\rm loc}_e)^{-1}-A_0]
                          \le M^{r-\sigma\omega+o(1)} .
\]
Here constants may depend on \(\sigma,a,L,D_0\). The last estimate need not be bounded as \(M\) increases. Neither this average nor (19) is asserted for \(B^{\rm all}\) or for the diagonal of YM-R256 (9) with uniform constants.

## Not done / not checked

GAP: no absolute exterior entropy profile is proved. The exceptional links in (19) depend on the same field as the functions in the supremum. High probability of a small exceptional fraction does not justify discarding the corresponding gradients. The replacement by (3) controls the much rarer failure of a cluster-size bound using the actual optimizer. The whole-block logarithmic Sobolev coefficient still enters near marks in (2). No physical seed, continuum construction or mass gap is proved.

## Resume here

Try to replace the whole-block entropy coefficient on an individual marked cluster by a price-dependent estimate using the actual core law. For a short cluster the boundary factors include the contributions of the neighboring good stretches. A bare isolated-star estimate would have to control these contributions before it could be used here.
