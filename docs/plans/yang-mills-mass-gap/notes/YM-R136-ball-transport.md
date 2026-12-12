# The local chordal transport norm of a tilted sphere

## Result

Let \(\mu_h\) be probability surface measure on \(S^{d-1}\subset\mathbb R^d\), \(d\ge2\), tilted by \(\exp(h\cdot x)\) and renormalized. Use **chord distance** \(|x-y|\). Put \(k=|h|\), \(e=h/k\) when \(k>0\), and \(m=\mathbb E_h(e\cdot X)\). Define \(a(k)=m/k\) with \(a(0)=1/d\). Then for any chordally 1-Lipschitz real \(G\) and vector \(v\),
\[
 \boxed{\quad |\operatorname{Cov}_h(G(X),v\cdot X)|^2
       \le a(k)\operatorname{Var}_h(v\cdot X)
       \le a(k)^2 |v|^2.\quad}                                        \tag{1}
\]
The largest derivative over unit field directions and such functions is exactly \(a(k)\), attained by a transverse linear function. Consequently
\[
 W_1(\mu_h,\mu_{h'})\le
 |h'-h|\int_0^1 a(|(1-s)h+sh'|)\,ds\le |h'-h|/d.                       \tag{2}
\]
For \(d=4\) this gives the sharp constant \(1/4\) already stated in the literature. The proof below uses one weighted divergence-free field and a one-dimensional integration by parts. No Bessel-function bounds enter.

## Labels

Paper derivation with independent review in YM-R133r. The last uniform inequality for \(d=4\) is a prior result. No priority claim is made for the remaining formulations. The Wilson application here concerns a single conditional distribution and the fixed-background slab.

## Evidence

### Boundary flux and the transverse directions

Work first at \(k>0\) and set \(p=d-1\). In the unit ball write \(x=te+y,\ y\perp e,\ q=1-t^2\) and \(H=\exp(kt)\). Let \(Z=\int_{\partial B}H\,dS\) and \(J=\int_B H\,dx\), with unnormalized area and volume. The divergence theorem applied to \(He\) gives \(J/Z=m/k=a(k)\). For a unit \(u\perp e\) the same theorem applied to \(H(u\cdot x)u\) gives \(\mathbb E_h(u\cdot X)^2=J/Z\). The transverse means vanish by reflection. Thus \(pa(k)=1-\mathbb E_h t^2\). The expectation of \(t^2\) after tilting is at least its uniform value \(1/d\), since the even weight \(\cosh(kt)\) and \(t^2\) are increasing functions of \(|t|\). This follows by integrating the product of their differences at two independent uniform points. For \(k>0\) both functions are strictly increasing on the support of a nonconstant random variable, so the covariance is positive. Hence \(a(k)\le1/d\), strictly for \(k>0\).

For transverse \(u\), the divergence-free field \(Hu\) has normal component \(H(u\cdot x)\) at the sphere. We seek a comparable field for the longitudinal centered coordinate \(t-m\).

### The longitudinal field

The density of \(t\) on the tilted sphere is proportional to \(H q^{p/2-1}\). On the tilted ball it is proportional to \(Hq^{p/2}\). Define
\[
 f(t)=\frac{p\int_t^1 (s-m)e^{ks}(1-s^2)^{p/2-1}\,ds}
                  {Hq^{p/2}},
 \qquad
 g(t)=-\frac{f'(t)+k f(t)}p .                                         \tag{3}
\]
The numerator also equals \(-p\int_{-1}^t (s-m)e^{ks}(1-s^2)^{p/2-1}\,ds\). Thus \(f\) is smooth up to both endpoints, including \(p=1\). For instance at 1 substitute \(s=1-z(1-t)\). The factor \((1-t)^{p/2}\) cancels and the remaining integrand and its derivatives are bounded near that endpoint by constants times \(z^{p/2-1}\) on \([0,1]\). Use the other integral at \(-1\).

Differentiation yields
\[
 q f'+(kq-pt)f=-p(t-m),\qquad
                 tf+qg=t-m .                                        \tag{4}
\]
Therefore \(H(f e+g y)\) has zero divergence throughout the ball and has normal component \(H(t-m)\) on the sphere. We next bound its weighted energy.

### A square completion

Write \(\mathbb E\) for expectation with density \(H/J\) on the ball. Set
\[
 A=\mathbb E[q(f')^2],\quad B_2=\mathbb E f^2,\quad C=\mathbb E f,\quad
 R=k\mathbb E[t f^2].
\]
Testing the longitudinal flux against the coordinate \(t\) gives \(a(k)C=\operatorname{Var}_h(t)\). Differentiate (4) to obtain
\[
 q f''+(kq-(p+2)t)f'-(p+2kt)f=-p .
\]
The derivative part is \((Hq^{p/2})^{-1}(Hq^{p/2+1}f')'\). Multiply by \(f\) and integrate, obtaining
\[
                         A+pB_2+2R=pC.                                 \tag{5}
\]
All boundary terms vanish by the endpoint regularity. For any real \(b\), another integration by parts gives
\[
 \mathbb E[q(f'+bkf)^2]
     = A+b(p+2)R-b(1-b)k^2\mathbb E[q f^2].                           \tag{6}
\]
At \(b=2/(p+2)\in(0,1)\), (6) implies \(A+2R\ge0\). Hence \(C^2\le B_2\le C\) by (5), so \(0\le C\le1\).

Given \(t\), \(y\) is uniform in the \(p\)-ball of radius \(\sqrt q\). Thus \(\mathbb E(|y|^2\mid t)=pq/(p+2)\). Apply (6) at \(b=1\), and then (5), to get the energy identity
\[
 \begin{split}
 \mathbb E|f e+g y|^2
 &=B_2+\frac{A+(p+2)R}{p(p+2)}\\
 &=\frac{B_2+C}{2}-\frac{A}{2(p+2)}
 \ \le C.                                                            \tag{7}
 \end{split}
\]

### All directions and equality

Write \(v=u+\alpha e\) with \(u\perp e\) and set \(V=u+\alpha(f e+g y)\). The field \(HV\) is divergence-free with outward flux \(H(v\cdot x-\alpha m)\). The mixed term in its weighted energy vanishes because the sections are centered. By (7),
\[
                \mathbb E |V|^2\le |u|^2+\alpha^2 C
                      =\operatorname{Var}_h(v\cdot X)/a(k).
\]
Extend \(G\) to Euclidean space with the same Lipschitz constant by the infimum of \(G(z)+|x-z|\) over \(z\) on the sphere. Smooth by convolution with a nonnegative compactly supported approximate identity. The smoothed functions converge uniformly on the closed ball and have gradient norm at most one. For each smooth approximant the flux identity and Cauchy–Schwarz give
\[
   |\operatorname{Cov}_h(G,v\cdot X)|
   =a(k)|\mathbb E(\nabla G\cdot V)|
   \le a(k)\sqrt{\mathbb E|V|^2}.
\]
Pass to the limit on the boundary. This proves (1). At zero field use the constant vector \(V=v\) directly, or take \(k\downarrow0\). For transverse unit \(u\), \(G=u\cdot x\) and \(v=u\) give equality. The derivative of \(\mathbb E_h G\) in direction \(v\) is exactly the covariance in (1). The ratio \(J/Z\) is continuous at zero by dominated convergence, with value \(1/d\). The segment may therefore cross the origin. Integrating the derivative on the segment and applying Kantorovich–Rubinstein duality gives (2). Taking \(h=0,\ h'=\varepsilon v\) and the linear test along \(v\) proves sharpness at zero.

### Fixed-background application and sources

For the SU(2) spatial spin system of R132, left and right unit quaternion multiplication are orthogonal. Changing one of six neighbors by chord length \(\delta\) changes the conditional field by \(\beta_W\delta\). Thus the transport coefficient is at most \(\beta_W/4\). The same pinned-site coupling argument of R132 contracts whenever \(6\beta_W/4<1\), namely \(\beta_W<2/3\). This concerns correlations in one conditioned slab with fixed link fields.

Bhattacharjee, Bhattacharya and Lockwood, *Mass Gap of Four-Dimensional Lattice Yang–Mills Theory for Every Compact Simple Group*, Hexagon Math 2610.00341v4, Appendix I, Theorem 125, Lemma 126 and Sections 5–9 (PDF pp. 63–66), state the uniform chordal quarter in dimension four and use extension through the ball followed by a harmonic-energy calculation. The ball extension and flux viewpoint here were motivated by that argument. The interior density \(H\), longitudinal field (3) and estimate (7) provide a separate derivation. This citation identifies the overlap. No step here assumes the rest of that preprint. The identifier belongs to Hexagon Math.

The prior in-program comparison and the earlier one-site constant can be inspected from the plan directory with

```sh
sed -n '1,11p;25,44p' notes/YM-R132-conditional-slab.md
```

## Not done / not checked

The proof is for the ambient chord cost. It gives no such statement for intrinsic geodesic distance. No claim about uniform control at diverging bare coupling or a physical mass gap follows from the conditioned slab estimate.
