# YM-R244 | Uniform comparison on the central sphere and connected Wilson blocks

## Result

Let \(\sigma\) be probability Haar on the unit round \(S^3\), let \(t>0\), and put
\[
 j(s)=\int_{S^3} e^{s y_1}d\sigma(y),\qquad
 F(x)=\sum_{i=1}^n\log j(t|b_i+x|),\qquad n\le6,\quad b_i\in\mathbb R^4 .
\]
This includes every central marginal of YM-R238, even when some \(b_i=0\), some \(|b_i|=1\) or the directions disagree. Define
\[
 \beta=\frac{18}{7}\left(1-\frac{2}{\pi}\right)<\frac{72}{77}<0.936,
 \qquad
 C_0=e^2\left(1+\pi\,19^6\sqrt{3\pi^3/8}\right)^2 .
\]
The following are upper bounds on Poincaré coefficients in the product of unit round metrics.
\[
 \boxed{\begin{aligned}
 C_X(t)&=C_0(1+3t)^2 e^{\beta t}
           &&\text{for the central density proportional to }e^F,\\
 C_{\rm block}(t)&=\tfrac13+(1+t^2/2)C_X(t)
           &&\text{for the joint density proportional to }
                  \exp\!\left(t\sum_i y_i\cdot(b_i+x)\right).
 \end{aligned}}                                                     \tag{1}
\]
The exponential rate improves the uniform \(3t\) allowance in YM-R238. The prefactor is deliberately large. One can always take the smaller of available bounds on the same law.

A connected group with \(\ell\) residual centers and \(5\ell+1\) selected neighbors as in Section 5, with transverse period strictly greater than \(2\ell\), admits the uniform coefficient
\[
 C_\ell(t)=\min\left\{
 e^{2(\ell-1)t}C_{\rm block}(t),\
 \tfrac13+2\ell(1+t^2)e^{4t} C_X(t)
 \right\}.
\]
At \(t\sim a\log M\), these conditional costs fit the shortest stride of YM-R238 for fixed \(\ell\) if
\[
                  0<a<\frac{2}{\min(2(\ell-1),4)+\beta}.
\]
Thus 13-link blocks fit the whole earlier range \(a<2/3\), and these connected blocks of every fixed length fit \(a<77/190\). The entropy cost of the exterior still needs a separate estimate. Section 6 gives an abstract six-vector example with a strictly positive necessary exponential rate.

## Labels

**conjectured**. Paper calculation. We use the single-spin gap and tilted covariance in YM-R201 (1) and YM-R190 Section 3 for the joint bound in (1), with the earlier sources discussed in YM-R211. The path estimate for the central law is given below. The conditional entropy application uses the ensemble and energy calculation of YM-R238. The example in Section 6 was suggested in an Opus reading. No numerical tests or formal replay.

## Evidence

### 1. A family of paths through two prescribed points

For distinct \(x_+,x_-\in S^3\) put
\[
 p=(x_++x_-)/2,\qquad R=|x_+-x_-|/2,\qquad e=(x_+-x_-)/(2R).
\]
Choose a two-dimensional linear subspace \(P\) perpendicular to \(e\) and \(p\), also when \(p=0\). For a unit \(v\in P\), write
\[
             x(\theta)=p+R(e\cos\theta+v\sin\theta),
                    \qquad 0\le\theta\le\pi .
\]
This is a semicircle of radius \(R\le1\) in \(S^3\). We will show that for some \(v\),
\[
          F(x(\theta))\ge\min(F(x_+),F(x_-))-\beta t-12\log19
                  \quad\text{for all }\theta .                    \tag{2}
\]

First consider one vector \(b_i\). If \(p+b_i=0\), its length along the path is constant. Otherwise put
\[
 \lambda=\min(R,|p+b_i|),\qquad r=\max(R,|p+b_i|)/\lambda\ge1,
 \qquad n_0=(p+b_i)/|p+b_i| .
\]
Thus \(\lambda\le1\). With \(a=r n_0\cdot e,\ w=r n_0\cdot v,\ H=1+r^2\),
\[
 |b_i+x(\theta)|=\lambda\,d(\theta),\qquad
 d(\theta)=\sqrt{H+2a\cos\theta+2w\sin\theta}.
\]
Write \(A+B=\sqrt{H+2a}\), \(A-B=\sqrt{H-2a}\), so \(B\) is signed. Define \(L=\sqrt{a^2+w^2}\) and
\[
 A'=\tfrac12(\sqrt{H+2L}+\sqrt{H-2L}),\qquad S=L/A'.
\]
Then
\[
 A^2+B^2=A'^2+S^2=H,\quad AB=a,\quad
 A\ge A'\ge r\ge1,\quad |B|\le S\le1 .
\]
Set \(\Delta=A-A'\) and \(u=1-B^2\), so \(A=\sqrt{r^2+u}\).
Use the polar angle \(\phi\) of \(v\) relative to the projection of \(n_0\) into \(P\), with any fixed origin if this projection vanishes. Write \(z=|\sin\phi|\). Then \(w^2\le(r^2-a^2)(1-z^2)\).

For \(w\ne0\) the loss \(\Delta\) satisfies
\[
       \Delta\le
        \frac{2u(r^2-B^2)}{(r^2-B^2+u)(A+r)}(1-z).                 \tag{3}
\]
Indeed \(r^2-a^2=(r^2-B^2)u\). The convex function
\(P_0(s)=\sqrt{(r^2-1)^2+4(r^2-a^2)s^2}\)
satisfies \(P_0(1)=A^2-B^2=r^2-B^2+u\) and \(P_0(z)\le A'^2-S^2\). Hence
\[
 2(A^2-A'^2)\le P_0(1)-P_0(z)
                  \le\frac{4(r^2-a^2)}{P_0(1)}(1-z).
\]
Divide by \(2(A+A')\), using \(A'\ge r\). When \(w=0\), \(\Delta=0\) and no such division is needed.

### 2. An affine lower bound with the prescribed cosine coefficient

We claim that there is a real \(h(v)\) odd under \(v\mapsto-v\) such that
\[
     d(\theta)\ge A+B\cos\theta+h(v)\sin\theta-\tfrac37(1-z).       \tag{4}
\]
At \(w=0\) use concavity of the square root in \(\cos\theta\) with \(h=0\). Otherwise work in the two coordinates of \(l=(\cos\theta,\sin\theta)\) and put
\(q=(a,w)/L,\ q^\perp=(-w,a)/L\). Write \(c=q\cdot l,\ s=q^\perp\cdot l\). Then
\[
 d^2=(A'+Sc)^2+S^2s^2,\qquad
 d\ge A'+Sc+\frac{S^2 s^2}{2(A'+S)} .
\]
For the inequality, multiply the difference \(d-A'-Sc\) by \(d+A'+Sc\), which is nonnegative and at most \(2(A'+S)\). A zero denominator has \(s=0\) and satisfies the inequality as well.

The cosine coefficient of \(Sc\) is \(a/A'\). To obtain \(B=a/A\) instead, use
\[
 \tau=\frac{B\Delta S}{w},\qquad
 \frac{S^2s^2}{2(A'+S)}\ge\tau s-\frac{(A'+S)\tau^2}{2S^2}.
\]
Indeed \(a/A'-\tau w/L=B\). The sine coefficient \(h(v)=w/A'+\tau a/L\) is odd. The loss from \(A\) is
\[
 \begin{split}
 \Delta+\frac{(A'+S)\tau^2}{2S^2}
   &=\Delta\left(1+\frac{(A'+S)B^2}
                           {2(A+A')(A'^2-B^2)}\right)\\
   &\le\Delta\left(1+\frac{B^2}{2(r^2-B^2)}\right) .
 \end{split}
\]
Here \(w^2=(A^2-A'^2)(A'^2-B^2)\), and \(w\ne0\) ensures positive denominators. For the upper bound we also used \(A'+S\le A'+A\) from \(S\le1\le A\).

By (3), the coefficient of \(1-z\) in the last bound is at most
\[
 \frac{u(2r^2-1+u)}{(r^2-1+2u)(\sqrt{r^2+u}+r)}
       \le\frac{2r^2}{(r^2+1)(\sqrt{r^2+1}+r)} .
\]
Both \(u/(r^2-1+2u)\) and \((2r^2-1+u)/(\sqrt{r^2+u}+r)\) are nondecreasing for \(0<u\le1\), the latter by differentiation. For the last bound set \(y=r/\sqrt{r^2+1}\). It becomes \(2y^2\sqrt{(1-y)/(1+y)}\), whose maximum for \(0\le y\le1\) is at \(y_*=(\sqrt{17}-1)/4\) by differentiation. Its square there is \((38-47y_*)/(4(1+y_*))\), using \(2y_*^2+y_*=2\). This is below \(9/49\), since \(y_*>7807/10000>1826/2339\) by direct substitution. This proves (4).

### 3. Keeping the exact spin integral

For one factor put \(T=t\lambda\), \(J(s)=\log j(Ts)\) for \(s\ge0\). It is increasing and convex and has derivative at most \(T\). We use
\[
              0\le T-J'(s)\le 2/s\qquad(s>0).
\]
To check the second bound let \(b(r)=(\log j)'(r)\). The tilted coordinate \(y_1\) has density proportional to \(e^{r y_1}\sqrt{1-y_1^2}\). Integration by parts gives \(3b=r(1-b^2-b')\). The ratio \(b/r=\mathbb E_r(1-y_1^2)/3\) is nonincreasing, since increasing the tilt reweights \(|y_1|\) by an increasing likelihood ratio of hyperbolic cosines. Thus \(0\le b'\le b/r\), and \(r(1-b)\le4b/(1+b)\le2\).

Let \(\mathcal I_\theta J\) denote linear interpolation in \(\cos\theta\) of the two values \(J(A+B)\) and \(J(A-B)\), with weights \((1+\cos\theta)/2\) and \((1-\cos\theta)/2\). We show that for a sine coefficient \(h_J(v)\) odd in \(v\),
\[
 J(d(\theta))\ge \mathcal I_\theta J+h_J(v)\sin\theta
                     -\tfrac37 T(1-z)-2\log19 .                    \tag{5}
\]

First let \(|B|\le9A/10\). The line in the length variable through \(A-|B|,A+|B|\) on the graph of \(J\) has slope \(m_0\) in \([0,T]\), using the tangent if \(B=0\). It lies below \(J\) outside that interval by convexity. Inside the interval its excess over \(J\) is at most
\[
  (T-m_0)\,2|B|
       \le 2\log\frac{A+|B|}{A-|B|}\le2\log19
\]
by the derivative estimate. Indeed for \(z_0\) in that interval the excess is \(\int_{z_0}^{A+|B|}(J'(s)-m_0)\,ds\le(T-m_0)2|B|\), and the latter equals \(\int_{A-|B|}^{A+|B|}(T-J'(s))\,ds\). The zero-width case has zero excess. Evaluating this line at \(d(\theta)\) and using (4) gives (5) with \(h_J=m_0h\).

For \(|B|>9A/10\), use a chord in the projected argument \(q_0=a\cos\theta+w\sin\theta\) instead. Both
\[
  J(\sqrt{H+2q_0}),\qquad
  T\sqrt{H+2q_0}-J(\sqrt{H+2q_0})
\]
are concave functions of \(q_0\) on \([-L,L]\). The first uses the decrease of \(b(r)/r\). The second uses monotonicity and concavity of \(Ts-J(s)\), followed by composition with the square root. Thus the excess of the first function over its chord is between zero and \(T\) times the corresponding excess for the length itself. The chord for the length is \(A'+q_0/A'\). At either endpoint \(q_0=\pm a\) the length excess is at most \(\Delta(1+|B|/A')\). This is at most \(2u(1-z)\) by (3), also for \(w=0\) by \(\Delta=0\). Here \(2u<38/100<3/7\), since \(A\ge1\). For the chord \(l_0(q_0)\) of the first function, \(l_0(a\cos\theta+w\sin\theta)\) is the cosine interpolation of \(l_0(a),l_0(-a)\) plus \(l_0' w\sin\theta\). The slope depends on \(L\) and hence is even in \(v\). Replacing those two chord values by the actual endpoint values with the loss just bounded proves (5), even without its last term.

Average the sum of the \(T(1-z)\) over uniform \(v\) on the unit circle of \(P\). Each \(z\) has mean \(2/\pi\), and the sum of the \(T\)'s is at most \(6t\). Choose a direction attaining at most this average, and choose its sign so the sum of the sine coefficients is nonnegative. The loss bound is unchanged by that choice of sign and \(\sin\theta\ge0\) throughout the path. Summing (5) proves (2). We used \(\pi<22/7\) in the rational upper bound on \(\beta\).

### 4. From paths to a variance bound

Write \(\mu=p_0\,d\sigma\) with \(p_0=e^F/\int e^F d\sigma\) on the central sphere. We have \({\rm Lip}(\log p_0)\le6t\) in geodesic distance since each length is 1-Lipschitz and \((\log j)'\le1\). Let \(f\) be smooth, \(E=\int|\nabla f|^2d\mu\), and let \(f_\delta(x)\) be its probability Haar average in the geodesic ball of radius \(0<\delta\le1\) about \(x\). Its Haar volume is
\[
 v_\delta=\frac2\pi\int_0^\delta\sin^2s\,ds\ge\frac{8\delta^3}{3\pi^3}.
\]
Using multiplication on the unit quaternions,
\[
 \|f-f_\delta\|_{L^2(\mu)}^2\le \delta^2 e^{6t\delta} E,\qquad
 |\nabla f_\delta(x)|^2\le
         \frac1{v_\delta}\int_{B(x,\delta)}|\nabla f|^2d\sigma .
\]
For the first, average the difference from \(x\) to \(xg\) over \(g\) in the identity ball and integrate the derivative along \(xg^u\), \(0\le u\le1\), using the shortest arc. The speed is at most \(\delta\), right translation preserves Haar, and the density ratio is at most \(e^{6t\delta}\). Apply Cauchy and Jensen. For the second, differentiate \(f(xg)\) in \(x\) and use that right translation is an isometry.

Let \(\Gamma\) be a semicircle satisfying (2) for two prescribed points. Its length is at most \(\pi\), and each ball of radius \(\delta\) meets a set of arclength at most \(\pi\delta\) along \(\Gamma\). Indeed two points in that ball have chord distance at most \(2\delta\), and chord distance on a semicircle is at least \(2/\pi\) times arclength separation. Throughout the \(\delta\)-neighborhood of \(\Gamma\),
\[
        p_0\ge\min(p_0(x_+),p_0(x_-))
                          \exp(-\beta t-12\log19-6t\delta).
\]
Integrate the gradient estimate along \(\Gamma\), use the arclength bound inside the Haar integral, and apply Cauchy along the path. This gives
\[
 |f_\delta(x_+)-f_\delta(x_-)|^2
 \le \frac{\pi^2\delta}{v_\delta}
       \frac{\exp(\beta t+12\log19+6t\delta)}{\min(p_0(x_+),p_0(x_-))} E .
\]
This inequality holds separately for each pair. Integrating it involves no selection of a measurable family of paths. In the two-copy formula for variance the density divided by the minimum equals the maximum of the two densities, whose integral is at most two. Thus
\[
 \sqrt{{\rm Var}_\mu f}
   \le e^{3t\delta}\left(\delta+
       \pi\sqrt{\delta/v_\delta}\,19^6 e^{\beta t/2}\right)\sqrt E .
\]
Taking \(\delta=(1+3t)^{-1}\) proves the first bound in (1). The argument also allows a linear tilt \(t a_0\cdot x\) in \(F\). Along the same circle it contributes only the endpoint interpolation and an odd sine coefficient, so one chooses the sign after including that coefficient. For this version use \(6+|a_0|\) in place of six in the Lipschitz bound and \(\delta=(1+(6+|a_0|)t/2)^{-1}\), so that \((6+|a_0|)t\delta/2\le1\).

Under the joint law the \(y_i\) at fixed \(x\) are independent spherical tilts. YM-R201 (1) and product variance bound their joint coefficient by \(1/3\). Each covariance has radial entry \(b'(r)\) and transverse entries \(\mathbb E_r(1-y_1^2)/3=b(r)/r\) by rotation symmetry. Thus it is at most \(I/4\), since \(b'(r)\le b(r)/r\le1/4\) with the limit at zero. Differentiating a conditional mean in a unit \(x\)-direction \(v\) gives the mean of the derivative plus a covariance with \(t\sum_i y_i\cdot v\), whose variance is at most \(6t^2/4\). Cauchy therefore bounds the squared norm of the derivative of the mean by \(1+t^2/2\) times the conditional mean of the squared full gradient. Decomposing variance gives the second bound in (1). Orthogonal changes of the selected spins fixed by the exterior preserve these block estimates.

### 5. Larger conditional blocks on the periodic field

Take the periodic fundamental \(SU(2)\) Wilson law of YM-R238 on even sides \(m,2m,2m,2m\), \(m\ge8\), with price \(t(1-\operatorname{ReTr}(U_p)/2)\) on each face. In the parity matching every face has one selected link. Each residual link occurs in six lists of transports around distinct selected neighbors. For a selected link \(e\) along an axis \(\mu\) and a perpendicular unit lattice step \(\nu\) of period greater than \(2\ell\), take the \(\ell\) centers
\[
                    e+(2j-1)\nu,\qquad 1\le j\le\ell .
\]
Here translation keeps the axis and orientation. The even translates \(e+2j\nu\) are selected by parity, so the odd ones are residual by the one-selected-link property. Include all selected neighbors of the centers.

Consecutive centers have exactly one common selected neighbor, the even translate between them. Indeed the vertices of any face through the \(j\)-th center lie in the transverse layers \(2j-2,2j-1,2j\) relative to \(e\). For two successive centers only layer \(2j\) is common. The only face of each reaching that layer is its face toward the other center, and the common link is precisely \(e+2j\nu\). Nonconsecutive centers have no common neighbor. The period assumption avoids wraparound identifications. There are \(6\ell-(\ell-1)=5\ell+1\) selected neighbors and \(6\ell+1\) internal links. Every face through the block contains one of its selected links and at most one center. The \(30\ell+6\) assigned faces are distinct.

Delete one face for each common neighbor, choosing the face containing that neighbor and the preceding center. The remaining conditional law at fixed exterior factors into ordinary stars, each with at most six selected neighbors. In each retained face group containing a center the one route through that center is \(O_i x\), and the remaining transports sum to a vector of norm at most five. If a face was removed the sum has one fewer term. The orthogonal map \(O_i\) is fixed at the exterior because other centers never occur on that same face. This verifies the product reduction used in (1).

By tensorization the coefficient before restoration is at most \(C_{\rm block}(t)\). The log density change on restoring the \(\ell-1\) faces has oscillation at most \(2(\ell-1)t\). Comparing variance by its infimum over constants, and comparing energy in the reverse direction, gives the first bound in \(C_\ell(t)\). No independence across the restored faces is required.

A second bound is useful for longer chains. Integrate every selected link in the intact group. Writing \(X=(x_1,\ldots,x_\ell)\) for the center spins, the remaining probability \(\pi_X\) has a product of one-site weights and one factor per consecutive pair,
\[
       V_i(x_i,x_{i+1})=j(t|b+O x_i+O' x_{i+1}|).
\]
The two routes belong to different faces, so \(O,O'\) are fixed orthogonal maps and \(|b|\le4\). The log oscillation in either argument alone is at most \(2t\). Given all the other centers, a center still has six factors as in (1), since each neighboring center adds just a fixed vector to a transport sum.

At a cut after \(i\), let \(\pi^{(i)}\) be the product of the prefix and suffix marginals of \(\pi_X\). At the two end cuts this is \(\pi_X\). At an interior cut delete \(V_i\) to obtain a product \(P\otimes Q\), where \(P,Q\) are probabilities on the two sides. Write \(V=V_i\), \(Z=\int V\,dP\,dQ\), and \(u,v\) for the two sides. Then
\[
 \frac{d\pi^{(i)}}{d\pi_X}(u,v)=
 \frac{\int V(u,v')\,dQ(v')\int V(u',v)\,dP(u')}{Z V(u,v)}
 \le e^{4t}.
\]
Indeed \(V(u,v')V(u',v)\le e^{4t}V(u,v)V(u',v')\), by using the oscillation of the second argument twice.

For an independent copy \(X'\), let \(Z_i\) have the first \(i\) coordinates of \(X'\) and the rest of \(X\), so \(Z_i\) has law \(\pi^{(i)}\). For a real test \(h\) let \(h_i\) be its conditional mean under \(\pi_X\) given all centers except \(i\). The two adjacent states have the same \(h_i\). Hence
\[
 \begin{split}
 {\rm Var}_{\pi_X}h
  &\le\frac{\ell}{2}\sum_{i=1}^\ell\mathbb E|h(Z_i)-h(Z_{i-1})|^2\\
  &\le 2\ell e^{4t}\sum_i\int|h-h_i|^2d\pi_X
   \le 2\ell e^{4t} C_X(t)\int |dh|^2d\pi_X .
 \end{split}                                                       \tag{6}
\]
For the second step use twice the sum of the two squared deviations from \(h_i\) and compare each cut law to \(\pi_X\). This step uses conditional means under the intact center law throughout.

At fixed \(X\) the selected spins are independent spherical tilts. For a tangent \(v=(v_i)\) at \(X\), the tilt derivative is a sum over selected spins of terms \(t y\cdot\sum_{i\sim y} O_{yi}v_i\), with at most two summands in each inner sum and each \(i\) occurring six times. Its conditional variance is at most \(t^2(2\cdot6)|v|^2/4=3t^2|v|^2\). Applying the derivative calculation of Section 4 with selected-spin coefficient \(1/3\) gives the second bound in \(C_\ell(t)\) by (6).

Here is a packing bound uniform in volume. All translations by even coordinate vectors preserve the construction. With \(V_4\) sites there are \(V_4/16\) candidate translations, counting translations even if some shapes were identical. Each positive link is covered by at most \(6\ell+1\) candidates, since for each link of the original shape there is at most one translation carrying it to that link. Also, the positive link bases of the original shape have offsets from \(e\) in \([0,2\ell]\) in direction \(\nu\), and in \([-1,1]\) on each other axis. Two intersecting candidates therefore have translation differences represented by even vectors in \([-2\ell,2\ell]\times[-2,2]^3\) in these coordinates. There are at most \(27(2\ell+1)\) such differences even if some coincide modulo the periods. Keeping a candidate and removing all that intersect it gives at least
\[
              \frac{V_4}{16\min((6\ell+1)^2,27(2\ell+1))}
\]
disjoint groups by the greedy procedure. This removes a positive density of centers uniformly in the permitted lengths. No face couples two retained groups because every face meeting a center contains a selected neighbor of that center. Other selected links are singletons, and the remaining residual links are the exterior. This lower bound on the number of groups makes no optimal packing claim.

For clarity the derivative and entropy allowances in this application are as follows. For a block with \(f_b\) assigned faces, let \(n_{be}\) count those containing exterior link \(e\), and let \(L_b(v)=\sum_e n_{be}|v_e|^2\) for exterior velocity \(v\). In the original link coordinates the derivative \(s_{b,v}\) of the unnormalized log weight and its internal gradient satisfy
\[
         |s_{b,v}|^2\le3 f_b t^2 L_b(v),\qquad
         |d_b s_{b,v}|^2\le36t^2 L_b(v).
\]
Indeed at most three exterior links enter a face. A mixed face derivative costs at most \(t\) times the two tangent norms. At an internal link there are at most six faces, and summing their squared estimates counts each face at most twice over internal links. Thus the diagonal coefficient of YM-R238 (5) uses \(\min(3f_b,36 C_b)\) instead of \(\min(108,36 C_b)\), with \(C_b=C_\ell(t)\) or \(1/3\) for a singleton. The tensor \(W^{-1}=I+4\sum_b C_b\,{\rm Var}_b(s_{b,\cdot})\) and the proof of YM-R238 (6)–(8) use the unchanged conditional product structure.

For the weight \(1/2\) on \([-1,1]\), the optimizing ensembles in YM-R238 Section 5 have single-link log derivative at most \(72t/\alpha\). Thus \(\alpha\ge400(6\ell+1)t\) gives log oscillation below \(\log2\) on every block. Require also \(\theta=\alpha^2/(32t)\ge16C_\ell(t)\). For \(q=1/64\) and the shortest distance on the list there, \(\alpha\) is at least a constant times \(m/\log m\). At fixed multiplier \(m=LM\), \(t\sim a\log M\), and fixed \(\ell\), we have \(C_\ell(t)\le M^{a(\min(2(\ell-1),4)+\beta)+o(1)}\). Hence both requirements hold eventually under the strict slope restriction of the Result. More generally for \(\ell=O(M^\gamma)\) with \(0\le\gamma<1\) they hold if \(\gamma+a(4+\beta)<2\), by the second bound. At fixed \(L>0\) every period is at least \(LM\), so \(2\ell/(LM)\to0\) for these growing lengths. This checks the conditional charge and preserves the need for the absolute cost of the exterior ensemble. It supplies no automatic estimate for an overlapping family of blocks.

### 6. A positive barrier in the abstract class

Take \(b_i=\pm e_j\) for \(1\le j\le3\) in an orthonormal basis of \(\mathbb R^4\), one copy of each sign. Let \(G(x)=\sum_i|x+b_i|\). The leading exponent is \(G\), since \(F/t\to G\) uniformly. Indeed \(\log j(s)\le s\), and integrating on an angular cap of radius \((1+s)^{-1/2}\) gives \(j(s)\ge c e^s(1+s)^{-3/2}\) by the ball-volume bound of Section 4 and \(1-\cos\theta\le\theta^2/2\). Here all lengths are at most two.

Now
\[
 G(x)=2\sum_{j=1}^3\sqrt{1+\sqrt{1-x_j^2}} .
\]
Its maximum \(6\sqrt2\) occurs at \(\pm e_4\). At \(x_4=0\), concavity in the squared coordinates bounds it by \(6\sqrt{1+\sqrt{2/3}}\), attained for the three equal squared coordinates. Every continuous path between the two maxima meets this equator. The path with \(x_j=\sin\theta/\sqrt3\) for \(1\le j\le3\) and \(x_4=\cos\theta\) attains this minimum along the path.

Write \(C_{\rm opt}(t)\) for the optimal central coefficient for this example. For \(0<\epsilon<1/2\) take the Lipschitz test obtained by clipping \(x_4/\epsilon\) to \([-1,1]\). It has mean zero by reflection, squared value one near either maximum, and squared gradient at most \(\epsilon^{-2}\) supported in \(|x_4|\le\epsilon\). Smooth approximation gives the same variational bound. In the quotient of its variance by its energy the normalizer cancels. Restrict the numerator to a fixed small neighborhood of a maximum and use the supremum of \(G\) in the indicated band for the denominator. By uniform convergence, shrinking the neighborhood after taking the lower limit and then sending \(\epsilon\) to zero gives
\[
       \liminf_{t\to\infty}t^{-1}\log C_{\rm opt}(t)
             \ge 6\left(\sqrt2-\sqrt{1+\sqrt{2/3}}\right)>0 .
\]
The same lower bound holds for the joint coefficient by testing functions of the center alone. This rules out a polynomial uniform bound over the abstract vectors. The separate realization problem for Wilson exteriors is addressed in YM-R250.

## Not done / not checked

GAP: the two exponential rates leave a quantitative interval. The connected construction gives conditional coefficients at fixed exteriors. No estimate of the remaining interacting entropy cost, physical seed, continuum theory or mass gap follows. The obstruction uses free choices of the six vectors and does not impose consistency of the underlying plaquette transports.

## Resume here

Use YM-R250 for the test of the matching constraints on the barrier. For larger groups compare the cost of deleting one face at each connection with a simultaneous path that keeps the shared spins in the law. Retain the derivative of each conditional law in the exterior estimate.
