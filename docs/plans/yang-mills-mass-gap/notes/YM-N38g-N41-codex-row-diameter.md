# YM-N38g/N41. Independent normalized-row diameter bound

Paper-only derivation on the reviewed N41 line at 4034e03d0. The abstract claim was supplied by the PI before the independent derivation. No concurrent proposed derivation or numerical acquisition was used.

## Result

1. Let \(\lambda\) be a probability, F a single common nonnegative density with \(E_\lambda F=1\), \(\|F-1\|_2^2\le a\), and each nonnegative row p have \(E_\lambda p=1\), \(\|p-1\|_2^2\le b\). If \(ab<1\), the probability rows \(d\nu_p=Fp\,d\lambda/E_\lambda(Fp)\) have diameter
   \[
   \sup_{p,p'}\|\nu_p-\nu_{p'}\|_{\rm TV}
   \le \min\left\{1,\frac{\sqrt b(1+a)}{1-ab}\right\}.
   \tag{1}
   \]
   In particular for a=b=e<1, the proposed \(v(e)=\sqrt e/(1-e)\) is valid. It is sharp for an interval of positive e including \(1/8\) and \(581/5000\). A varying F can violate the estimate.
2. The actual pinned Wilson ring provides a common complementary-arc profile in each direction separately, with a=b=e as in N38g. Forward and reverse diameters \(v_f,v_r\) imply a centered terminal Gram bound \(K_1\le v_fv_r I\), by bounded-test spectral moments without compactness or bounded eigenfunctions.
3. With e common in both directions, \(q\ge e/(1-3e+e^2)\) suffices for N35 when \(e<(3-\sqrt5)/2\). Exact thresholds: \(e\le5/24\) passes \(q=1/2\), \(e\le1/8\) passes \(q=1/5\), and \(e\le581/5000=0.1162\) passes \(q=9/50\), all with strict sufficient margins.
4. Using the earlier N38g and reviewed N41 row inputs, the existing three-face bound at \(|\beta_s|\le0.3\) supplies \(q=0.2\), and the ordinary connected two-face isotropic result at beta=11949/5000 supplies \(q=0.18\). The old N38g electric envelope also yields a larger conditional three-face weak-magnetic window \(|\beta_s|\le0.4\) at \(q=0.5\), by the paper arithmetic below.
5. These conclusions concern the actual specified finite graphs and temporal pins. No full double-corner sign, arbitrary endpoint tilt, spatial-volume-uniform estimate or continuum conclusion follows.

## Labels

**Conjectured**, natural-language proof and exact symbolic/rational controls, with same-family independent derivation. The three-face electric envelope and two-face all-spin e bound are inherited conditional inputs from N38g and N41, respectively. Their numerical or all-spin calculations have not been replayed.

## Evidence

### 1. Ellipsoid proof in the real L2 space

Write \(E=E_\lambda\), \(f=F-1\), \(s=\|f\|_2^2\le a\), and work on the centered Hilbert space \(H_0\). By Cauchy--Schwarz,
\[
Z_p=E(Fp)=1+\langle f,p-1\rangle\ge1-\sqrt{sb}>0.
\]
Thus all normalized rows are probabilities. Define \(h=p/Z_p\) and \(u=h-Eh\in H_0\). Since \(E(Fh)=1\),
\[
Eh=1-\langle f,u\rangle,\qquad
\|u\|_2^2=\frac{\|p-1\|_2^2}{Z_p^2}
\le b(1-\langle f,u\rangle)^2.
\tag{2}
\]
Put \(A=I-b|f\rangle\langle f|\) on \(H_0\), positive definite since \(bs<1\). Completing the square in (2) gives
\[
\left\|u+\frac{bf}{1-bs}\right\|_A^2\le\frac b{1-bs},
\qquad \|d\|_A^2=\langle d,Ad\rangle.
\tag{3}
\]
Indeed the linear term of the completed square is \(2b\langle f,u\rangle\), since \(Af=(1-bs)f\), and its translated constant is \(b^2s/(1-bs)\). All admissible u belong to the same translated Hilbert-space ellipsoid. In particular
\[
\|u-u'\|_A\le2\sqrt{b/(1-bs)}.
\]
Using \(h-h'=u-u'-\langle f,u-u'\rangle\cdot1\) and orthogonality to constants,
\[
\begin{split}
\|h-h'\|_2^2&=\|u-u'\|_2^2+|\langle f,u-u'\rangle|^2\\
&\le\frac{1+s}{1-bs}\|u-u'\|_A^2
\le\frac{4b(1+s)}{(1-bs)^2}.
\end{split}
\]
For the middle inequality decompose d along f and its orthogonal complement. The respective ratios of \(\|d\|_2^2+|\langle f,d\rangle|^2\) to \(\|d\|_A^2\) are \((1+s)/(1-bs)\) and 1. If f=0 only the latter occurs.

Finally total variation between the normalized nonnegative rows is
\[
\begin{split}
\|\nu_p-\nu_{p'}\|_{\rm TV}
 &=\tfrac12 E[F|h-h'|]\\
 &\le\tfrac12\sqrt{1+s}\|h-h'\|_2\\
 &\le\frac{\sqrt b(1+s)}{1-bs}
 \le\frac{\sqrt b(1+a)}{1-ab}.
\end{split}
\]
The last function is increasing in s on the stated domain. The probability bound 1 gives the clamp in (1). F, lambda and the ellipsoid center must be fixed throughout one row family. No bound on \(\|Fp\|_2\), fourth moments or boundedness of F or p is required. At b=0 every p is one. The proof covers a=b=e all the way to e<1, including the range where the probability clamp is stronger.

### 2. Sharpness and necessary hypotheses

**Sharpness for common F.** For \(0<e\le(\sqrt2-1)^2\), let \(r=\sqrt e\) and choose a two-point probability on which f takes the values
\[
f_+=\frac{e+r}{1-r},\qquad
f_-=\frac{e-r}{1+r},
\]
with probabilities making Ef=0. Their product is -e, hence \(Ef^2=e\). The stated range ensures \(-1<f_-<0<f_+\le1\). Thus F=1+f and the two rows \(p_\pm=1\pm f\) are nonnegative with mean one and centered norm squared e. They are strictly positive below the stated endpoint. Their normalizers are \(1\pm e\). Because \(|f-e|=r(1+f)\) at each atom,
\[
\|\nu_{p_+}-\nu_{p_-}\|_{\rm TV}
=\frac{E[F|f-e|]}{1-e^2}
=\frac{r(1+e)}{1-e^2}
=\frac{\sqrt e}{1-e}.
\]
The symmetric bound cannot be universally improved over this range, which includes e=1/8 and e=581/5000. Sharpness beyond this range is not asserted.

**Counterexample without common F.** On a fair sign \(X=\pm1\), take \(F_\pm=p_\pm=1\pm\sqrt e X\) for \(0<e<1/3\). All four functions have centered squared L2 norm e and are strictly positive. Their respective row densities after normalization are \(1\pm2\sqrt e X/(1+e)\). Their diameter is \(2\sqrt e/(1+e)>\sqrt e/(1-e)\). This violates the proposed estimate because the two F profiles differ within the same family. Comparing rows with different early pins or opposing directions is not the common-profile lemma's subject.

**Counterexample to squaring only one directional diameter.** Let X be a fair bit, with \(P(Y=1\mid X=1)=\eta\), \(P(Y=1\mid X=0)=\eta^2\), where \(0<\eta<1\). The forward diameter is \(\alpha=\eta-\eta^2\). The reverse diameter is \(\beta=|1/(1+\eta)-(1-\eta)/(2-\eta-\eta^2)|\), tending to 1/2 with eta tending to zero. In this positive binary law the centered Gram eigenvalue is exactly alpha beta by the product of the two conditional expectation slopes. For small eta it exceeds alpha squared. Both directional bounds are required when deducing the squared common diameter.

### 3. Actual finite pinned Wilson return

N38g (YM-N38g-true-return-row-variance.md lines 13--25) and N41 (YM-N41-connected-corner.md lines 125--172 at 31f73df21) provide the right common-profile hypothesis. Recheck it directly on the original ring.

Let m be the probability chord Haar reference, D the symmetric positive ordinary electric density, h the magnetic half-weight and \(T(x,y)=h(x)D(x,y)h(y)\) the one-step transfer. For early pin b at time zero, queried \(x=X_{t-1},y=X_t\), and \(2\le t\le P-1\), the actual joint conditional density relative to m(dx)m(dy) is proportional to
\[
T^{t-1}(b,x)\,T(x,y)\,T^{P-t}(y,b).
\]
For \(k=P-t\ge1\), the outgoing arc is
\[
T^k(y,b)=h(y)\int D(y,z)\,\pi(dz).
\]
Here \(\pi(dz)=h(z)T^{k-1}(z,b)m(dz)\) for k>1, while \(\pi=h(b)\delta_b\) for k=1. After conditioning on x the opposite arc and the factor h(x) cancel. The remaining row is proportional to
\[
D(x,y)F_0(y)\lambda(dy),\qquad
F_0(y)=\int D(y,z)\pi(dz),\qquad
\lambda(dy)=\frac{h(y)^2m(dy)}{\int h^2dm}.
\]
Both magnetic half-weights of y are retained. The profile F_0 depends on the pin and the remaining arc, not on x. The reverse conditional has the same representation with left arc \(T^{t-1}(x,b)\) by symmetry and its own positive pi. There is at least one edge in that arc because t>=2. Each direction has exactly one common profile. The conditional kernels are taken relative to the actual marginals of the pinned ring. The magnetic lambda serves as an L2 reference and need not equal either marginal.

If \(\mu(z)=\int D(z,y)\lambda(dy)>0\) and \(p_z=D(z,\cdot)/\mu(z)\), symmetry implies
\[
F=\frac{F_0}{E_\lambda F_0}
=\int p_z\,\frac{\mu(z)\pi(dz)}{\int\mu\,d\pi}.
\]
The mixture weights are positive and sum to one. If \(e=\sup_z\|p_z-1\|_{L^2(\lambda)}^2<1\), Jensen gives \(\|F-1\|_2^2\le e\) in each direction. The actual normalized conditional density is \(Fp_x/E(Fp_x)\). Apply (1) with a=b=e. This is valid on the three-chord reference of N38g and the two-loop shared-edge magnetic reference of N41 (its lines 44--65). The common-edge electric kernel is used as defined there, with no factorization into independent loop kernels. No unproved row variance estimate or arbitrary endpoint tilt on a larger graph is supplied by this representation.

### 4. Two-direction Gram comparison and exact thresholds

N35 (YM-N35-conditional-angle-tensor-certificate.md lines 12--34) defines \(L_{1,b}f(x)=E[f(Y)\mid b,X=x]\) from the actual terminal to the actual nearer ancestor marginal. Its adjoint is the reverse conditional \(L_{1,b}^*g(y)=E[g(X)\mid b,Y=y]\). Both preserve constants and means. If their row diameters are respectively \(v_f,v_r\), the definition of TV gives
\[
\operatorname{osc}(L_1f)\le v_f\operatorname{osc}f,\qquad
\operatorname{osc}(L_1^*g)\le v_r\operatorname{osc}g
\]
for bounded real tests. Indeed subtract a constant and rescale to [0,1]; the row expectation difference is at most the TV distance. Thus the positive self-adjoint Markov Gram \(K_1=L_1^*L_1\) preserves constants and contracts oscillation by \(A=v_fv_r\).

The centered operator bound does not require the compactness/eigenfunction argument in N38g/N41. For bounded centered f and each n>=1,
\[
\|K_1^nf\|_2^2\le (A^n\operatorname{osc}f)^2/4
\]
by the variance-range inequality. The spectral measure of f for the positive contraction K_1 has moment \(\int t^{2n}d\mu_f(t)=\|K_1^nf\|^2\) on [0,1]. If \(A<1\) and there were positive mass above A, then for some \(A<z\le1\), that mass at t>=z would force a lower bound proportional to \(z^{2n}\), contradicting the moment bound as n tends to infinity. At A=0 the bound for n=1 suffices; A=1 is the ordinary contraction. Bounded centered functions are dense, hence \(K_1\le AI\) on the centered subspace. This argument also works for noncompact probability laws whenever both conditional diameter and adjoint hypotheses hold.

The same pin and terminal marginal are used by K_1 and K_2. The latter is positive and fixes the constant, including when t=2 and the older ancestor is the pin (then K_2 is the projection onto constants). The constant eigenvalue of \((1+q)K_1-K_2\) is q and there are no cross terms between constants and centered functions. N35's all-functions comparison
\[
(1+q)K_1-K_2\le qI
\]
therefore follows from \((1+q)A\le q\) since \(K_2\ge0\). This yields q>=A/(1-A) for A<1. If forward and reverse have asymmetric bounds from (1), take \(v_i=\min(1,\sqrt{b_i}(1+a_i)/(1-a_i b_i))\) for \(a_i b_i<1\) and insert their product (or 1 for a direction with no suitable estimate).

With common e,
\[
v^2=\frac{e}{(1-e)^2},\qquad q_{\min}=\frac{e}{1-3e+e^2}.
\]
The unclamped v<1 exactly for \(e<(3-\sqrt5)/2\). Beyond this threshold the common-diameter test alone gives no finite q. Both expressions increase in e in this range. At e=0 any positive q passes. For q=1/2 the exact permitted e is \(e\le(5-\sqrt{21})/2\). The following rational endpoints suffice:

| Uniform row e upper bound | v^2 upper bound | q_min upper bound | Passing q |
|---|---:|---:|---:|
| 5/24 | 120/361 | 120/241 | 1/2 |
| 1/8 | 8/49 | 8/41 | 1/5 |
| 581/5000 | 2905000/19527561 | 2905000/16622561 | 9/50 |

The respective strict comparisons are \(240<241\), \(40<41\), and \(50\cdot2905000=145250000<9\cdot16622561=149603049\). The last denominator follows from \(4419^2=19527561\). These are exact rational arithmetic checks, not numerical Gram calculations.

### 5. Consequences for the existing finite-graph bounds

The N38g input at \(\beta_t=11949/5000\) gives e<1/8 uniformly at \(|\beta_s|\le0.3\), conditional on the earlier directed electric envelope (N38g lines 27--32). Thus the actual-ring comparison on that finite graph at stride one now has q=1/5 instead of q=1/2. The N41 two-square shared-edge note and its independent review at 4034e03d0 give e<581/5000 at \(\beta_t=\beta_s=11949/5000\). The last row of the table supplies q=9/50 instead of q=21/50, with the same stride, every early pin and permitted terminal time on the ordinary finite two-face graph. This leaves the N41 full double-corner joined-moment and variance budget open.

**Additional three-face magnetic interval.** From N38g (2), on that graph at the same temporal coupling, \(e_2<0.045\) is inherited from the earlier electric envelope. With magnetic s=beta_s,
\[
\mu(x)\ge1-\sqrt{e_2(\int w^2dm-1)},\qquad
\operatorname{Var}_\lambda D(x,\cdot)\le \|w\|_\infty e_2.
\]
The source's normalized magnetic density satisfies \(\|w\|_\infty\le \exp(3|s|)\) and
\[
\log\int w^2dm\le 3s^2/4+3s^4/64.
\]
The latter follows from \(1+s^2/8\le Z(s)\le\exp(s^2/8)\), \(\int w^2dm=[Z(2s)/Z(s)^2]^3\), and \(\log(1+t)\ge t-t^2/2\) for t>=0. For \(|s|\le2/5\), \(\|w\|_\infty<17/5=3.4\) and the logarithm is at most 0.1212. To check the exponential upper without floating point, summing the first five terms of \(\exp(6/5)\) gives 3.2944. The tail starts at 0.020736 with successive ratios at most 1/5, hence totals at most 0.02592. For \(0\le x\le0.1212\) the exponential series gives \(e^x-1\le x/(1-x)<0.14\), the final comparison following from \(0.1212<0.14(0.8788)\). Consequently \(\mu(x)>0.92\) since \(0.045(0.14)=0.0063<0.08^2\), and
\[
e<\frac{0.045\cdot3.4}{0.92^2}=\frac{765}{4232}<\frac5{24}
\]
(the last cross products are 18360 and 21160). The first rational threshold proves the conditional q=1/2 comparison at stride one on this three-face graph throughout \(|\beta_s|\le0.4\), for both signs of the magnetic coupling. It depends on the same earlier electric-envelope input and makes no claim at the isotropic three-face point.

## Not done / not checked

No new spin sum, tail cutoff, numerical acquisition, arbitrary-tilt estimate, joined double-corner computation, or spatial-volume/continuum result. The actual two-direction diameter proof does not replace the row-variance budget e on any new graph. All referenced finite e bounds retain their pre-existing proof and review status. No master edits or push.

## Resume here

The sharper common-profile row estimate and its exact conditional thresholds are available for the original N38g/N41 finite-ring procedure. Any later graph may use them only after establishing the uniform electric-row variance budget on its actual magnetic reference and verifying both complementary arc profiles. The full double-corner problem still requires the joined row moment and a valid uniform e bound.

## Literature provenance addendum

The Dobrushin coefficient (the total variation diameter of conditional rows), its oscillation contraction property, contraction under composition, and the associated strong data-processing and maximal-correlation framework are classical. Background includes Y. Polyanskiy and Y. Wu, *Strong data-processing inequalities for channels and Bayesian networks*, arXiv:1508.06025. Del Moral's 2018 notes, Section 4.4.1, are an additional pointer to the coefficient and oscillation argument. See also the earlier bibliography in YM-R173-moving-cuts.md. [Polyanskiy and Wu](https://arxiv.org/abs/1508.06025)

The normalized common reweighting in Section 1 lies within the broader subject of posterior stability. B. Sprungk, *Inverse Problems* 36 (2020), 055015, studies local stability of Bayesian posteriors, including stability estimates using bounded likelihoods and Lp norms. [Sprungk](https://doi.org/10.1088/1361-6420/ab6f43)

The PI inspected the literature pointers supplied for this addendum. This reviewer checked the existing program bibliography and did not independently inspect the external papers. Whether those works or earlier sources contain the exact asymmetric common-profile bound (1), or its sharp symmetric specialization, remains unresolved. The contribution of this note is a self-contained derivation of that explicit bound and its use with both actual Wilson return profiles in the specified finite graphs. The broader contraction framework is established machinery. No novelty or priority claim is made for the bound, its proof or its finite Wilson application.
