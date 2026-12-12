# YM-R252 | Uniform variance along a chain of Wilson stars

## Result

The linear dependence on chain length in the second comparison of YM-R244 can be removed at a polynomial cost in the coupling. This holds at every fixed exterior of the straight open chain in that note. In particular there is no alignment condition.

Here are explicit constants for \(t>0\). Write
\[
 c=\frac{8}{3\pi^3\sqrt e},\qquad
 K=c^{-5/2}(1+6t)^{15/4}e^{4t},\qquad
 D=\frac72 K,\qquad B=(4t+8)D .
\]
For an open chain of \(N\ge1\) variables on \(S^3\), take arbitrary one-site probability measures and multiply their product by the consecutive factors
\[
 V_i(x,y)=j(t|b_i+O_i x+O'_i y|),\qquad
 j(r)=\int_{S^3} e^{r u_1}\,d\sigma(u),\qquad |b_i|\le4,
                                                               \tag{1}
\]
then normalize. Here \(\sigma\) is probability Haar on the unit round sphere, and the maps are real orthogonal. Write \({\rm Var}_i\) for variance in coordinate \(i\) given **all** the others. For this probability and every real square-integrable test,
\[
                  {\rm Var}\,f\le64B\sum_i\mathbb E\,{\rm Var}_i f. \tag{2}
\]
All one-site weights, including boundary weights, can vary from site to site. The constants are independent of their supports and of \(N\).

In the Wilson application each center has at most six factors after conditioning. With \(C_X(t)\) from YM-R244 (1), define
\[
 C=64B C_X(t),\qquad
 C_{\rm group}=\tfrac13+(1+t^2)C,\qquad
 \beta=\tfrac{18}{7}(1-2/\pi).
\]
Then \(C\) is a Poincaré coefficient for the centers after integrating the selected spins, and \(C_{\rm group}\) is one for all \(6N+1\) links of the chain. Both are at most a polynomial in \(1+t\) times \(e^{(4+\beta)t}\). One may keep the better short-chain comparisons of YM-R244.

With the original exterior tensor and the original oscillation argument, this permits \(N=o(M/(\log M)^2)\) at \(m=LM,\ t\sim a\log M,\ 0<a<2/(4+\beta)\), with fixed \(L\). Sections 7–9 give a second argument. Its logarithmic Sobolev coefficient has the same exponential rate and is also uniform in \(N\). At the same running slopes the coefficient conditions in the entropy reduction then hold for every open-chain length in the geometry of YM-R244, including lengths proportional to \(M\). It uses an explicit diagonal cost on the exterior. The required entropy estimate for that exterior remains open.

## Labels

**conjectured**. Paper calculation. The argument for (2) uses only the interaction (1), probability and the geometry of the sphere. For the Wilson coefficients we use the single-center argument, the chain geometry and the conditional derivative calculation of YM-R244. For the entropy application we use the full-field setup of YM-R238. For the logarithmic Sobolev extension we use the ordinary Haar inequality on the round sphere, with its normalization verified below. The conditional comparisons do not supply an estimate of the remaining field. No measurements or formal replay.

## Evidence

### 1. A six-point comparison for the actual bond

For one edge suppress the orthogonal maps by rotating the two sets of vectors. Write \(F(u,v)=|b+u+v|\) and \(V(u,v)=j(t F(u,v))\). For six unit vectors \(x,y,u,v,U,V'\), we have
\[
 \begin{split}
    &2 F(x,v)+2 F(u,y)+ F(U,V')\\
    &\quad -2 F(x,y)- F(U,v)- F(u,V')- F(u,v)\le 8 .                \tag{3}
 \end{split}
\]
For the proof choose unit vectors \(a,d,w\) attaining the three positive norms by scalar products, using any unit vector at zero. Bound the four subtracted norms below by scalar products with \(p,q,q,s\) in that order, of norms at most one. Require \(2p+2q+s=2a+2d+w\), so that the vector \(b\) cancels. The desired upper bound reduces to bounding
\[
 2|a-p|+2|d-p|+|2a-q-s|+|2d-q-s|+2|w-q|.
\]
If \(|a+d|\le1\), use \(p=a+d,\ q=w,\ s=-w\), giving eight. Otherwise put \(a+d=(1+h)n\), with \(n\) unit and \(0<h\le1\). Take
\[
      p=n,\qquad q=w+\tfrac h2(n-w),\qquad s=hn-(1-h)w .
\]
These meet the norm and cancellation conditions. Since
\[
 |a-p|=|d-p|=\sqrt{1-h},\qquad
 2a-q-s=2(n-d)+\tfrac h2(n-w)
\]
and the analogous expression holds for \(d\), the sum is at most \(8\sqrt{1-h}+4h\le8\). This proves (3).

For \(r\ge0\),
\[
            c(1+r)^{-3/2}e^r\le j(r)\le e^r .
\]
Indeed integrate on the cap of angular radius \((1+r)^{-1/2}\). Its Haar mass is at least \(8(1+r)^{-3/2}/(3\pi^3)\) by \(\sin s\ge2s/\pi\) on this interval, and the exponent is at least \(r-1/2\). Since every length in (1) is at most six, (3) gives, with \(W_{xy}(u,v)=V(x,v)V(u,y)/V(x,y)\),
\[
 W_{xy}(u,v)
 \sqrt{\frac{V(U,V')}{V(U,v)V(u,V')V(u,v)}}\le K .                  \tag{4}
\]
We also have \(W_{xy}(u,v)\le e^{4t}V(u,v)\). In fact the log oscillation of \(V\) in either argument is at most \(2t\), since the distance between two unit vectors is at most two and \(|(\log j)'|\le1\).

### 2. The density ratio and correlation of the same edge

The actual joint law of the two vertices of an edge is
\[
  d\pi(u,v)=V(u,v)\,dP(u)dQ(v)/Z,\qquad Z=\int V\,dP\,dQ
\]
for some probabilities \(P,Q\), obtained by cutting that edge and keeping the boundary marginals of the two sides. Write \(\mu,\nu\) for the marginals under \(\pi\). Put
\[
 R=\left\|\frac{d(\mu\otimes\nu)}{d\pi}\right\|_\infty ,
 \qquad
 \rho=\sup_{f,g}\int f(u)g(v)\,d\pi(u,v)
\]
over centered unit \(L^2(\mu)\) and \(L^2(\nu)\) functions, with \(\rho=0\) if one centered space is trivial. Both the displayed density ratio and its reciprocal are at most \(e^{4t}\). Indeed the ratio at \(x,y\) is \(R_{xy}=Z^{-1}\int W_{xy}\,dP\,dQ\), and \(e^{-4t}V(u,v)\le W_{xy}(u,v)\le e^{4t}V(u,v)\). In particular \(1\le R\le e^{4t}\).

The main estimate limits how large \(R\) and \(\rho\) can be together.
\[
                             R\le D(1-\rho).                        \tag{5}
\]
To prove it, fix \(f,g\) as above, and put \(r=\int fg\,d\pi\). Consider
\[
 T=\int W_{xy}(u,v)
        (f(U)-g(v))(g(V')-f(u))\,d\pi(U,V')\,dP(u)dQ(v).
\]
All terms are absolutely integrable by \(W_{xy}\le e^{4t}V\), the two independent pairs and second moments. Expanding the two parentheses and using the centering gives
\[
 T=rZR_{xy}+\int W_{xy}(u,v) f(u)g(v)\,dP(u)dQ(v)
        \ \ge\ r ZR_{xy}-\tfrac12 e^{4t} Z(1-r).
\]
Here \(fg\ge-(f-g)^2/4\), and \(\int(f-g)^2d\pi=2(1-r)\). On the other hand use (4) and Cauchy in the product measure \(P\otimes Q\otimes P\otimes Q\), with variables \(U,V',u,v\). This yields
\[
 \begin{split}
 |T|&\le \frac KZ
 \left(\int V(U,V')V(u,v)\right)^{1/2}\\
 &\quad\cdot
 \left(\int V(U,v)V(u,V')
               (f(U)-g(v))^2(g(V')-f(u))^2\right)^{1/2}\\
 &=2KZ(1-r).
 \end{split}
\]
The last integral factors into two integrals on crossed pairs. Adding \((1-r)R_{xy}\le(1-r)e^{4t}\) to the resulting upper bound on \(rR_{xy}\) proves \(R_{xy}\le(2K+3e^{4t}/2)(1-r)\). Take the essential supremum of \(R_{xy}\) and then let \(r\) tend to \(\rho\). This proves (5), including the trivial case by the crude ratio bound.

### 3. Two costs for a finite interval

Work first under the actual chain law. Write \(R_i,\rho_i\) for the preceding quantities at edge \(i\), joining sites \(i\) and \(i+1\). For each interval \([a,b]\) define its weight by
\[
                     \mathcal R([a,b])=\sum_{i=a}^{b-1} R_i .
\]
The weight is zero for one site. It refers to the edge marginals under the law being considered and can change after conditioning.

**Cost of a sweep.** On a whole chain of total weight \(\mathcal R\) one has
\[
                 {\rm Var}\,f\le 2(1+\mathcal R)\sum_i\mathbb E\,{\rm Var}_i f .
                                                                    \tag{6}
\]
Indeed let \(X'\) be an independent copy of \(X\). Take \(Z_i\) to consist of its first \(i\) coordinates followed by the last \(N-i\) coordinates of \(X\). The law of \(Z_i\) relative to the full chain is bounded by \(R_i\), with \(R_0=R_N=1\). This follows by conditioning on the two adjacent sites of the cut. The other variables on both sides have their original conditional laws. With \(f_i\) the conditional mean given all sites but \(i\), we have \(f_i(Z_{i-1})=f_i(Z_i)\). Hence
\[
  \mathbb E|f(Z_i)-f(Z_{i-1})|^2
                 \le2(R_{i-1}+R_i)\mathbb E\,{\rm Var}_i f.
\]
Use weighted Cauchy in the telescoping sum with weights \(R_{i-1}+R_i\), then divide by two. This proves (6).

**Correlation across an interval.** If \(\mathcal R([a,b])\ge B\), the joint density of \(X_a,X_b\) relative to their own product marginals lies between \(1-\epsilon\) and \(1+\epsilon\), with \(\epsilon=1/100\). Indeed the centered conditional expectation operator at each edge has norm \(\rho_i\) by definition. Its kernel is the edge density relative to product marginals minus one. Every row and column of this centered kernel, up to null sets, has \(L^2\) norm at most \(e^{2t}\), since the uncentered density is at most \(e^{4t}\) and integrates to one. The centered kernel across an interval is the product of these operators by the Markov property. Therefore the essential supremum of its absolute value is at most
\[
       e^{4t}\prod_{i=a+1}^{b-2}\rho_i
        \le\exp\!\left(4t+2-\mathcal R([a,b])/D\right).                      \tag{7}
\]
For every \(b\ge a+2\), the first estimate in (7) uses Cauchy for the two end kernels, with the empty middle product interpreted as one. The second uses (5), \(1-u\le e^{-u}\) and \(R_i\le D\) for the two omitted edges. An interval of weight at least \(B\) certainly contains two end edges, and \(e^{-6}<1/100\). The estimate applies to the joint law of the entire past through \(a\) and the entire future from \(b\) as well, since their density relative to the product depends only on those two sites.

### 4. Conditioning an interval at its ends

When the outside of any interval \(J=[a,b]\) is fixed, its conditional law has the same edges, with only the endpoint weights changed relative to the original marginal. This is a consequence of the product in (1). In particular each law relative to the other is proportional to a product of positive functions of \(X_a\) and \(X_b\), allowing a constant at either side. Use tildes for the conditional weights and ratios. We claim
\[
                   \widetilde{\mathcal R}(J)\le 2(B+e^{4t})+2\mathcal R(J).            \tag{8}
\]
If the conditional weight is at most \(2(B+e^{4t})\), this holds directly. Otherwise take the shortest initial and final intervals of \(J\) of conditional weight at least \(B\). They use at most \(B+e^{4t}\) apiece and leave a middle interval \([j,k]\), with the initial one ending at \(j\) and the final one starting at \(k\).

Under the conditional law use (7) on both end intervals. The relative density of the original law on \([j,k]\) is proportional to the conditional expectation of the two endpoint factors given that middle interval. This expectation factors by the Markov property. Each expected factor lies between \(1-\epsilon\) and \(1+\epsilon\) times its own mean. Thus the normalized middle density ratio and its reciprocal are bounded by \(d^2\), \(d=(1+\epsilon)/(1-\epsilon)=101/99\). This applies to each one-site and adjacent-pair marginal there. Taking the two one-site factors and one pair factor in the definition of \(R_i\) gives \(\widetilde R_i\le d^6 R_i\le2 R_i\) for every interior edge. Adding the two ends proves (8). This is why an estimate under one fixed chain law suffices when intervals later have different boundary conditions.

### 5. Combining intervals of bounded weight

Partition the sites from left to right. Take each shortest nonempty block of internal weight at least \(B\), moving next to the first unused site. Keep any remaining nonempty terminal block. Each internal weight is at most \(B+e^{4t}\), and all but possibly the last are at least \(B\). An edge crossing between two blocks was not counted inside either one.

Let \(A\) be the union of blocks numbered \(1,5,9,\ldots\), and \(A'\) the union of blocks numbered \(3,7,11,\ldots\). On conditioning on \(A\), the remaining sites split into conditionally independent intervals of at most three successive blocks. The same holds when conditioning on \(A'\). Each such interval has original weight at most \(3B+5e^{4t}<4B\), including the edges between its blocks. Thus its conditional weight is at most \(11B\) by (8). Applying (6) under that conditional law, and using the elementary product variance inequality over the independent intervals, gives
\[
       \mathbb E\,{\rm Var}(f\mid X_A)
              \le24B\sum_{i\notin A}\mathbb E\,{\rm Var}_i f         \tag{9}
\]
and the same estimate with \(A'\). The single-site conditionals on the right retain both original neighbors where present.

We verify that the two sets have maximal correlation at most \(1/8\). In their joint marginal keep each of the odd-numbered blocks as one variable, and integrate the intervening blocks. These retained variables form a Markov chain. Their density relative to the product of their own marginals is a product of the consecutive pair density ratios. Each ratio lies in \([1-\epsilon,1+\epsilon]\) by (7), since a full intervening block separates the two variables. This conclusion applies also to a retained final block of small weight.

Consider conditioning one retained variable on all others. Only the two neighboring factors can enter its conditional density. Changing one neighbor gives a likelihood ratio at most \(d^2\), including the normalization. Thus the total variation distance, in the convention \(\sup_E|P(E)-Q(E)|\), is at most \(d^2-1<1/16\). Variables in \(A\) are independent given \(A'\), and conversely. A change of one variable on one side can affect at most two conditional marginals on the other side.

For a bounded function of one side, let its oscillation in a coordinate be the essential supremum of its change on replacing just that coordinate, and take the maximum over the coordinates. Conditional expectation onto the other side multiplies this maximum by at most \(2/16\). In fact change the affected conditional marginals one at a time in their product integral. Each change costs at most \(1/16\) times the corresponding coordinate oscillation. All these essential bounds are compatible since the finite laws are equivalent to products of their marginals. With at most two partition blocks \(A'\) is empty. A missing side consists of constants and already has correlation zero.

For completeness let \(T\) be conditional expectation from functions of \(A\) to functions of \(A'\), on the centered \(L^2\) spaces. Its adjoint is expectation in the reverse direction. For bounded centered \(g\), after \(k\) iterations of \(T^*T\) the \(L^2\) norm is at most the number of retained variables times the initial maximum oscillation times \(64^{-k}\). Indeed the full oscillation is at most the sum of the coordinate oscillations. For a self-adjoint \(S\), \(\|Sg\|_2^2\le\|g\|_2\|S^2g\|_2\). Applying this successively at powers of two to \(S=T^*T\) and taking roots gives \(\|Sg\|_2\le\|g\|_2/64\), and then density gives \(\|T\|\le1/8\).

For centered \(f\) let \(g,g'\) denote the two conditional means given \(A,A'\). Then
\[
  \|g\|_2^2+\|g'\|_2^2=\langle f,g+g'\rangle,\qquad
  \|g+g'\|_2^2\le(1+1/8)(\|g\|_2^2+\|g'\|_2^2).
\]
Thus the sum of the two left sides in (9) is at least \((1-1/8){\rm Var}\,f\). On adding the two right sides the coefficient is at most \(48B\). Since \(48/(1-1/8)<64\), this proves (2).

### 6. Returning to all the links

For the straight open chain of YM-R244 Section 5 with \(N\) centers, the transverse period must be greater than \(2N\). There are \(5N+1\) selected spins. Each shared selected spin has exactly two distinct routes through centers, and the remaining four give the vector \(b_i\) in (1). The other selected spins give one-site weights after integration. Conditional on the other centers, every center therefore has the six-factor law of YM-R244. The repeated use of arbitrary one-site weights for (2) imposes no restriction on these factors. Applying YM-R244 (1) to the six-factor conditionals after (2) gives the center coefficient \(C\). This holds also on subintervals conditioned on all other centers.

At fixed centers the selected spins are conditionally independent tilts with joint Poincaré coefficient \(1/3\). A tangent \(v\) at the centers changes each tilt by \(t d_j(v)\), where \(d_j(v)\) sums the orthogonal images of the incident center velocities. There are at most two per selected spin and six occurrences per center, so
\[
                       \sum_j |d_j(v)|^2\le12|v|^2 .
\]
The spin covariance is at most \(I/4\), hence the score variance is at most \(3t^2|v|^2\). Differentiating the conditional mean and decomposing variance as in YM-R244 gives \(C_{\rm group}\).

Use this coefficient in the exterior tensor of YM-R238. For \(f_b=30N+6\) assigned faces and \(L_b(v)=\sum_e n_{be}|v_e|^2\), the original score \(s_{b,v}\) still satisfies
\[
 |s_{b,v}|^2\le 3 f_b t^2 L_b(v),\qquad
 |d_b s_{b,v}|^2\le36 t^2 L_b(v).                                   \tag{10}
\]
Here \(n_{be}\) counts assigned faces containing exterior link \(e\). These are the same estimates in the original link coordinates as in YM-R244. Neither integrating the centers for the proof of (2) nor the temporary cuts in the proof replace the exterior score. In particular with \(C_b=C_{\rm group}\), the original tensor \(W^{-1}=I+4\sum_b C_b{\rm Var}_b(s_{b,\cdot})\) and diagonal allowance \(4t^2 C_b\min(3f_b,36C_b)L_b\) still work under the block oscillation condition of YM-R238. Take \(C_b=1/3\) for any remaining single selected spin.

Use \(m=LM\) with fixed \(L\) and \(t\sim a\log M\). On the list of YM-R238 Section 5 the smallest \(\alpha\) is at least a constant times \(M/\log M\), and \(\theta=\alpha^2/(32t)\). For
\[
                     0<a<\frac{2}{4+\beta}
\]
we eventually have \(\theta\ge16 C_{\rm group}\) for every step, independently of \(N\). The same condition follows from \(0<a<77/190\). For the original oscillation argument also require \(\alpha\ge400(6N+1)t\). It holds for every \(N=o(M/(\log M)^2)\). Thus the variance comparison alone permits these growing lengths without changing the exterior derivative estimates.

### 7. Entropy across a cut

Use homogeneous entropy
\[
        {\rm Ent}_\pi H=\int H\log(H/\mathbb E_\pi H)\,d\pi
\]
and the convention \({\rm Ent}_\pi f^2\le\Lambda\int |df|^2d\pi\). We first give two elementary estimates of the error in splitting entropy. Work on any probability space with two groups of variables \(L,R\). They need not exhaust the variables. Suppose their joint density relative to their product law is \(z\le D_1\). For bounded \(f>0\) with \(\mathbb E f^2=1\), put
\[
  H=f^2,\quad a=\mathbb E[H\mid L],\quad b=\mathbb E[H\mid R],
  \quad \Delta={\rm Ent}\,a+{\rm Ent}\,b-{\rm Ent}\,H
                  =\mathbb E\,H\log(ab/H).
\]
In this section \(a,b\) denote densities. The entropy chain rule gives
\[
 {\rm Ent}\,H=\mathbb E\,{\rm Ent}(H\mid L)
                 +\mathbb E\,{\rm Ent}(H\mid R)+\Delta,             \tag{11}
\]
where the conditional entropies integrate the variables left free. We claim
\[
  \Delta\le (40+12\log D_1){\rm Var}\,f,\qquad
  \Delta\le 8\delta\,{\rm Var}\,f
        \quad\text{if also } |z-1|\le\delta .                       \tag{12}
\]

Write \(r=\mathbb E(f-1)^2=2(1-\mathbb E f)\le2{\rm Var}\,f\). The corresponding expectations for \(\sqrt a,\sqrt b\) are at most \(r\) by conditional Jensen. On \(E=\{a>4\text{ or }b>4\}\), we have \(\Pr(E)\le2r\) and \(X=\mathbb E[H\mathbf1_E]\le6r\), since \(f^2\le2(f-1)^2+2\). On its complement \(H\log(ab/H)\le ab-H\). The part \((a-1)(b-1)\) of \(ab-H\) integrates there to at most \(9r\) by Cauchy, since \(1+\sqrt a,1+\sqrt b\le3\). The remaining part has mean zero on the full space. Its integral on the complement is at most \(\mathbb E[(H+1)\mathbf1_E]\le8r\).

On \(E\), \(\mathbb E[ab\mathbf1_E]\le8D_1 r\), by using the product law and \(a\le4(\sqrt a-1)^2\) on \(a>4\), likewise for \(b\). Jensen under the normalized restriction of \(H\) bounds the contribution to \(\Delta\) by
\[
       X\log(8D_1 r/X)\le (6\log D_1+8/e)r
\]
with zero contribution for \(X=0\). The first inequality of (12) follows. For the second, Jensen on the whole space gives \(\Delta\le\log\mathbb E[ab]\). Expressing the joint mean by the product law gives
\[
 \mathbb E[ab]-1=\int (z-1)(a-1)(b-1)\,d\pi_Ld\pi_R
      \le\delta\,\|a-1\|_1\|b-1\|_1\le4\delta r.
\]
Use \(|a-1|=|\sqrt a-1|(\sqrt a+1)\) and similarly for \(b\). This proves (12). Both estimates extend by homogeneity to arbitrary normalizations.

### 8. A logarithmic Sobolev bound uniform in the number of centers

First consider the unit three-sphere with smooth positive density \(p\) relative to \(\sigma\), \({\rm Lip}(\log p)\le6t\), \({\rm osc}(\log p)\le12t\) and Poincaré coefficient \(C_1\). These hypotheses hold for a center conditional in this chain. Each of the at most six terms has oscillation at most \(2t\) by the chordal distance of two unit vectors. They hold also for each selected spin given the centers, since its tilt has norm at most \(6t\). A logarithmic Sobolev coefficient in our convention is
\[
                        L_1(C_1)=8+(144t^2+96t+22)C_1 .            \tag{13}
\]
Here is a verification. We use \({\rm Ent}_\sigma u^2\le\int |du|^2d\sigma\). In detail, for the positive heat flow \(H_s\) from \(u^2\) under \(\partial_s H_s=\Delta H_s\), entropy has derivative \(-I_s\), \(I_s=\int H_s|d\log H_s|^2d\sigma\). The integrated Bochner identity gives
\[
 I'_s=-2\int H_s\left(|{\rm Hess}\log H_s|^2+
                      2|d\log H_s|^2\right)d\sigma\le-4I_s
\]
by the round Ricci tensor. Integrating to equilibrium on the closed connected sphere gives \(I_0/4\) as the entropy bound. One can start with \(u^2+\eta\) and send \(\eta\) down to zero. This is the usual curvature argument, using smooth heat flow and convergence to the mean on the compact sphere.

For \(d\nu=p\,d\sigma\), applying the Haar inequality to \(u=h\sqrt p\) gives
\[
          {\rm Ent}_\nu h^2\le 2\int|dh|^2d\nu
                         +(18t^2+12t)\int h^2d\nu .
\]
Indeed \(\log p\ge-12t\) and differentiating \(\sqrt p\) costs at most \(3t\sqrt p\). To remove the last term as a defect, normalize \(f\ge0\) by \(\mathbb E_\nu f^2=1\), put \(h=f-1,\ r=\mathbb E_\nu h^2\le2{\rm Var}_\nu f\). Then
\[
                    {\rm Ent}_\nu f^2\le4\,{\rm Ent}_\nu h^2+11r.
\]
For \(f\le2\), bound \(f^2\log f^2-f^2+1\) by \((f^2-1)^2\le9h^2\). For \(f>2\), bound it by \(4h^2\log(4h^2)\le4h^2\log(h^2/r)+4h^2\log8\), since \(r\le2\). The omitted part of the integral of \(h^2\log(h^2/r)\) is at least \(-r/e\). Use \(4\log8<9\) and \(9+4/e<11\), with the constant case immediate. Applying Poincaré proves (13).

Return to the Wilson center chain and all its interval conditionals, all with Poincaré coefficient \(C\) by Section 6. This class is closed under further conditioning outside a subinterval. Let \(\Lambda(n)\) denote the supremum of the optimal entropy coefficients on these length-\(n\) conditionals over the given class of Wilson chains. The one-site laws used here have the smooth densities above. This step makes no entropy claim for the arbitrary one-site probabilities in (2). Define
\[
 N_0=\lceil 2^{16}B\rceil,\qquad
 L_0=L_1(C)+(40+48t)C\lceil\log_2 N_0\rceil,\qquad
 \Lambda_X=2(L_0+C).
\]
For any length \(n\le N_0\), split at the midpoint into two nonempty halves when \(n>1\). For this split the joint density relative to the product is at most \(e^{4t}\), as in Section 2. Apply (11) and the first estimate of (12). The error costs at most \((40+48t)C\int |df|^2\), and the two free intervals have disjoint gradients. Repeat on each conditional interval. Each coordinate is charged at most \(\lceil\log_2 N_0\rceil\) times before the final one-site inequality (13). Thus \(L_0\) works.

For \(n>N_0\), put \(s_n=\sqrt{B/n}\) and \(d_n=\lceil\sqrt{Bn}\rceil\). Choose \(k\) uniformly among the integers between \(3n/8\) and \(5n/8\). In (11) let \(L\) be the sites through \(k-d_n\) and \(R\) those from \(k+1\) onward. The two conditional intervals left free have lengths \(k\) and \(n-k+d_n\), both at most \(3n/4\) since \(d_n\le2\sqrt{Bn}\le n/128\). Their overlap has length \(d_n\). Any coordinate is counted in both intervals with probability at most \(5d_n/n\le10s_n\), since there are at least \(n/5\) choices of \(k\).

The intervening edges have total weight at least \(d_n\), since \(R_i\ge1\). By (7), the joint density error for \(L,R\) is at most
\[
       \exp(4t+2-d_n/D)\le\exp(-6/s_n)\le s_n .
\]
Thus (11) and the second estimate of (12), averaged over \(k\), bound the required coefficient at \(n\) by \(1+10s_n\) times the largest coefficient used for its children plus \(8Cs_n\). In particular
\[
       \Lambda(n)\le(1+10s_n)\max_{1\le j\le 3n/4}\Lambda(j)+8Cs_n .
\]
Iterating this inequality down a branch of maximal child bounds is uniform in the original length. In fact along any branch before entering the base case,
\[
             \sum s_n \le \frac{1}{256(1-\sqrt{3/4})}<1/32 .
\]
This follows by summing backward from the last \(n>N_0\). The product of the multipliers is at most \(e^{10/32}<2\). Hence \(\Lambda_X\) works for every center chain.

To restore the selected spins \(Y\), take a smooth positive \(f\) on the whole group and put \(g(X)=(\mathbb E[f^2\mid X])^{1/2}\) for centers \(X\). Write \(\mathbb E_X\) for averaging over \(Y\) given \(X\). For \(v\) tangent to the centers differentiate \(g\), using the selected-spin scores \(s_j=t y_j\cdot d_j(v)\) of Section 6. One obtains
\[
 |dg[v]|\le |v|(\mathbb E_X|d_X f|^2)^{1/2}
                   +\frac1{2g}\sum_j|{\rm Cov}_X(f^2,s_j)|.
\]
For a bounded score \(s\) on any probability,
\[
         |{\rm Cov}(f^2,s)|\le4\|s\|_\infty
                     \sqrt{\mathbb E f^2\,{\rm Var}\,f}.             \tag{14}
\]
Indeed subtract \((\mathbb E f)^2\) from \(f^2\), center \(s\) and use Cauchy. Apply (14) to each selected spin with all others fixed, then average by conditional independence and apply Cauchy. Since \(\sum_j|d_j(v)|^2\le12|v|^2\) and each selected spin has coefficient \(1/3\), the second term is at most \(4t|v|(\mathbb E_X|d_Y f|^2)^{1/2}\). Thus \(|dg|^2\le(1+16t^2)\mathbb E_X |df|^2\). By entropy tensorization on the selected spins and the chain rule, one can take
\[
          \Lambda_{\rm group}=L_1(1/3)+(1+16t^2)\Lambda_X .           \tag{15}
\]
The inequalities extend to smooth real tests by approximating the absolute value by \(\sqrt{f^2+\eta}\). The logarithm of \(N_0\) is \(O(1+t)\), so (15) has the same exponential upper rate \(4+\beta\) as the variance coefficient.

### 9. A diagonal exterior estimate without a block oscillation hypothesis

Fix disjoint open groups as in YM-R244 and leave all other selected spins as singletons. Use the original link coordinates for all derivatives. Denote the full law by \(\mu\), the exterior variable by \(z\), and its marginal by \(\rho_{\rm ext}\). For each block \(b\) let \(C_b,\Lambda_b\) be the variance and logarithmic Sobolev coefficients of Sections 6 and 8, using \(1/3,L_1(1/3)\) respectively for a singleton. The displayed choices give \(\Lambda_b\ge 2C_b\). Write \(f_b\) for the face count, six for a singleton. For the exterior comparison define the diagonal form \(\widetilde W\) by
\[
    \langle v,\widetilde W^{-1}v\rangle
       = |v|^2+4t^2\sum_b\Lambda_b\min(3f_b,36\Lambda_b)L_b(v).
                                                                    \tag{16}
\]
This is the diagonal structure from (10) with the larger coefficients \(\Lambda_b\). Section 6 retains the original covariance tensor. The present estimate uses only linkwise coefficients.

Take any smooth positive invariant likelihood \(h\) and put \(g=\mathbb E[h\mid z]\). Conditional independence, entropy tensorization and (15) give
\[
       {\rm Ent}_\mu h\le {\rm Ent}_{\rho_{\rm ext}}g
                         +\int\sum_b\Lambda_b|d_b\sqrt h|^2\,d\mu .
                                                                    \tag{17}
\]
To bound the derivative, consider one conditional block law with expectation \(\mathbb E_b\). For the score \(s=s_{b,v}\) in (10), (14) and the variance inequality give
\[
      |{\rm Cov}_b(h,s)|^2
        \le 16 C_b\cdot 3 f_b t^2 L_b(v)
                        (\mathbb E_b h)\mathbb E_b |d_b\sqrt h|^2 .
\]
There is also a bound on the same left side by
\[
            \Lambda_b^2\cdot36t^2 L_b(v)
                         (\mathbb E_b h)\mathbb E_b|d_b\sqrt h|^2 .
\]
Indeed for score Lipschitz constant \(l\), apply the entropy inequality to \(e^{\lambda s/2}\). Dividing by \(\mathbb E_b e^{\lambda s}\) and integrating the derivative of \(\lambda^{-1}\log\mathbb E_b e^{\lambda s}\) from zero to \(\lambda>0\) yields
\(\log\mathbb E_b e^{\lambda(s-\mathbb E_b s)}\le\Lambda_b l^2\lambda^2/4\).
The same holds for \(-s\). Jensen under the probability with density \(h/\mathbb E_b h\) and optimization in \(\lambda\) now give
\[
 |{\rm Cov}_b(h,s)|^2
        \le\Lambda_b l^2(\mathbb E_b h){\rm Ent}_b h.
\]
Use (10) and the block entropy estimate. Thus in both regimes we can use
\[
 |{\rm Cov}_b(h,s_{b,v})|^2
     \le 8t^2\Lambda_b\min(3f_b,36\Lambda_b)L_b(v)
                          (\mathbb E_b h)\mathbb E_b|d_b\sqrt h|^2 .
\]
The two choices are upper bounds, irrespective of which is smaller.

With \(\mathbb E_z\) denoting the conditional average of all block variables \(Y\), we have
\[
 d\sqrt g[v]=\frac{\mathbb E_z(\sqrt h\,d_z\sqrt h[v])}{\sqrt g}
                     +\frac1{2\sqrt g}\sum_b{\rm Cov}_z(h,s_{b,v}).
\]
Each covariance is the average of the single-block covariance by independence. Average its bound using Cauchy. Applying Cauchy again in the sum, including the exterior derivative term, gives
\[
 |d\sqrt g[v]|^2
   \le\langle v,\widetilde W^{-1}v\rangle\,
           \mathbb E_z\big(|d_z\sqrt h|^2+\tfrac12|d_Y\sqrt h|^2\big).
\]
This is the derivative allowance needed in YM-R238 (7), with (16). It used no oscillation bound on \(h\).

For \(\theta\ge2\max_b\Lambda_b\), (17) is absorbed with the remaining half of the block energy in the proof of YM-R238 (8). More precisely take finitely many smooth positive invariant densities \(h_i\), each of mean one, with positive priors summing to one and pointwise mean density one. Their conditional averages have these properties on the exterior by gauge equivariance. With bars denoting the prior averages of entropy and square-root gradient energy,
\[
       \bar D_\mu\le\theta\bar E_\mu+
                             \Gamma_{\rho_{\rm ext},\widetilde W}(\theta).
\]
Here \(\Gamma\) is the supremum of the exterior mean entropy minus \(\theta\) times the exterior mean square-root energy with the indicated form, over those same kinds of ensembles. The inequality follows by taking the supremum of the derivative quotient over \(v\), integrating, and adding (17).

For the same original full-field maximizer as in YM-R238 Section 5 take \(\alpha=q(v-u)\), \(\theta=\alpha^2/(32t)\ge2\max_b\Lambda_b\) for \(1\le u<v\le m/2,\ 0<q<1\). With the uniform weight on \([-1,1]\), the optimizer on that field has \(\bar E_\mu\le t Q_w\bar D_\mu/\alpha^2,\ Q_w<16\), independently of the subsequent disintegration. Substitution gives \(\bar D_\mu\le2\Gamma_{\rho_{\rm ext},\widetilde W}(\theta)\). The projection and actual-label step of YM-R227 concerns that same full-field maximizer, giving
\[
    I_v\le q I_u+2(1-q)\Gamma_{\rho_{\rm ext},\widetilde W}(\theta)
\]
for the original slice informations of YM-R238 (10). The condition \(\alpha\ge2800t\) in YM-R238 (9) was used there to guarantee small block oscillation at a seven-link block. This step used (17) for every smooth positive likelihood without that hypothesis. One may also keep \(\alpha\ge2800t\) on the asymptotic list since it holds eventually. In the slope range of Section 6, (15) is bounded by \(M^{a(4+\beta)+o(1)}\) whereas the smallest \(\theta\) is at least a positive constant times \(M^2/(\log M)^3\). Hence all these conditions hold eventually, even for all geometrically admissible lengths at once. There is no extra condition \(\alpha\ge400(6N+1)t\) for this version. The exterior coefficient in (16) may still be small, and the supremum for the remaining field has not been bounded.

## Not done / not checked

GAP: the comparison is for an open chain. Closing the chain by a factor of (1) admits a crude extra ratio cost of at most \(e^{4t}\) by varying its two arguments successively. We have not established the same rate for the cycle, several interacting chains or a higher-dimensional cluster. The exponent \(4+\beta\) is an upper rate with no sharpness assertion. The diagonal entropy comparison in Section 9 carries the stated exterior cost. It does not imply the six-percent physical seed, continuum existence or a mass gap. None of these calculations supplies the missing absolute estimate for the interacting exterior field.

## Resume here

Investigate whether the density-ratio and correlation argument can exploit the constrained one-site weights of the Wilson chain to lower the exponential rate. Keep the exterior score when testing sharper variance or entropy estimates. For a larger group geometry, quantify the exact number of shared selected spins crossing a cut before attempting a similar comparison.
