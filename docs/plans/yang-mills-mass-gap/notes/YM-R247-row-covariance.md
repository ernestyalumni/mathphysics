# YM-R247 | A single averaged row covariance on ordinary rings

## Result

On a fixed spatial torus at fixed bare coupling let \(Z_j={\rm Tr}\,T^j\), \(K_j=2\log Z_j-\log Z_{2j}\) for the projected Wilson transfer \(T\). Write \(\mathbb P_j\) for the one-slice marginal on a ring of period \(j\). Take opposite slices \(Y,V\) of the ordinary ring of period \(2r\), \(r\ge4\), and independently draw \(X\sim\mathbb P_k\), \(k=\lfloor r/2\rfloor\). Put
\[
 F_j(x,y)=\frac{T^j(x,y)}{\sqrt{T^j(x,x)T^j(y,y)}},\qquad
 J_k=\mathbb E_X{\rm Cov}\big(F_k(X,Y),F_k(X,V)\mid X\big).
\]
Then \(0\le F_j\le1\). With \(D\ge\max(K_k,K_{2k})\) a sufficient condition is
\[
        \boxed{\quad J_k\le
                  \frac{\exp[-(3/2+(r-2k)/(2k))D]}{84}
                      \quad\Longrightarrow\quad K_{2r}<1/20 .\quad}   \tag{1}
\]
The conditional centering uses the same independent anchor in both terms. The covariance uses a single specified family of bounded functions, with no supremum over events. One bounded expectation of binary comparisons suffices. A finite threshold list or an absolute approximation to \(F_k\) also works at tolerances fixed in the mesh for fixed \(D\).

We also give a direct scalar test at the full half-period \(r\), an anchored version with \(X\sim\mathbb P_r\), and versions allowing the omission of rare target slices. The return bounds and reference costs for the physical Wilson family remain open. Evaluating a normalized kernel ratio may itself require difficult integrations. Section 5 compares the work with direct evaluation of the swap affinity.

## Labels

**conjectured**. Paper argument from the finite transfer setting of YM-R237 and the residual modes of YM-R243. We give the comparison including its constants. There is no assumption of a uniform estimate on the individual transfer eigenfunctions. No measurements, formal replay or physical mass-gap claim.

## Evidence

### 1. Weighted comparison at one period

Use a symmetric positive semidefinite transfer \(T\) with continuous strictly positive kernel on a compact metric slice space with full-support reference probability \(dx\). In the Wilson application use the physical transfer with equal spatial half weights and site-gauge projection as in YM-R215 Section 1. A scalar per transfer step cancels in \(F_j\) and in the costs. The two-point Gram bound on \(T^j\) gives \(F_j\le1\). Positive semidefiniteness of continuous kernels at points follows by testing linear combinations of approximations to point masses. All functions \(F_j\) are invariant under independent site gauges at the two ends.

Let \(\lambda_0\) be the top eigenvalue of \(T\) and \(S_j=Z_j/\lambda_0^j\) for \(j\ge2\). Use
\[
 \begin{split}
 \mathbb P_j(dx)&=T^j(x,x)\,dx/Z_j,\quad
 C(dy,dv)=T^r(y,v)^2\,dy\,dv/Z_{2r},\\
 d\mu(y)&=d\mathbb P_{2r}(y)=a(y)^2dy,\quad a(y)>0,\qquad
 \ell(y,v)=\frac{T^r(y,v)}{\sqrt{Z_{2r}}a(y)a(v)}.
 \end{split}
\]
The density of \(C\) in \(\mu\otimes\mu\) is the pointwise square \(\ell^2\). Work on \(L^2(\mu)\), writing \(A\) for the operator of kernel \(\ell\) and \(R\) for the operator of kernel \(\ell^2-1\). In unmarked double integrals use \(d\mu(y)d\mu(v)\). The rows of \(\ell\) have second moment one. The pointwise square is a Gram kernel by tensoring feature vectors and fixes the constant function. Nonnegativity and unit row integrals give the Markov contraction in second norm by Jensen and symmetry. Subtracting the constant projection preserves positivity on its orthogonal complement and annihilates constants. In particular
\[
         \langle f,Rf\rangle
              ={\rm Cov}_C(f(Y),f(V))\in[0,{\rm Var}_\mu f].
\]
Conjugating by multiplication by \(a\) identifies \(A\) with \(T^r/\sqrt{Z_{2r}}\). It has squared Hilbert–Schmidt norm one and top eigenvalue
\[
             \lambda=S_{2r}^{-1/2},\qquad
             p=1-\lambda^2,\qquad
             K_{2r}=-\log{\rm Tr}\,A^4\le-2\log(1-p).               \tag{2}
\]

Choose a positive continuous weight \(b\) and a measurable set \(E\). Take them invariant for applications to invariant Wilson tests. Put
\[
  \varepsilon=\mu(E^c),\qquad H=\int_E b\,d\mu,\qquad
   w=\mathbf1_E/\sqrt b,\qquad B=M_w R M_w,\qquad
   M={\rm Tr}(BA)=\iint R(y,v)w(y)\ell(y,v)w(v).
\]
Here \(M_w\) is multiplication by \(w\). Both \(A,B\) are positive semidefinite, so \(M\ge0\). We claim
\[
 \boxed{\quad\varepsilon\le1/128,\quad H M\le1/84
              \quad\Longrightarrow\quad
            p\le2HM,\quad K_{2r}<1/20.\quad}                         \tag{3}
\]
The upper estimate is useful also when the weight is far from the diagonal of \(\ell\).

First subtract \(\langle w,Rw\rangle\ge0\) from \(M\). The remainder is the integral on \(E\times E\) of \((\ell-1)^2(\ell+1)/\sqrt{b(y)b(v)}\). By Hölder,
\[
 \left(\iint_{E\times E}(\ell-1)^2\right)^3
 \le M^2\iint_{E\times E}
            \left(\frac{\ell-1}{\ell+1}\right)^2 b(y)b(v)
 \le M^2H^2.
\]
The omitted region costs at most \(4\varepsilon\) since \((\ell-1)^2\le\ell^2+1\) and both laws have marginals \(\mu\). The full integral is \(2(1-\langle1,A1\rangle)\ge2(1-\lambda)\). Hence
\[
               1-\lambda\le2\varepsilon+\tfrac12(HM)^{2/3}.
\]
Under (3) this is at most \(1/64+1/32<1/20\), using \(1/84<1/64\).

For the linear estimate suppose \(p>0\) and let \(v_0\) be a normalized positive top eigenfunction of \(A\), available by strict kernel positivity and the Rayleigh quotient. Write \(u=\lambda v_0\), \(L=A-u\otimes u/\lambda\), and
\[
            s(y)=\int L(y,v)^2d\mu(v)=1-u(y)^2 .
\]
Indeed \(L\) is positive semidefinite, annihilates \(u\) and gives the residual rows. In particular \(0\le u\le1\), \(\int s\,d\mu=p\). The pointwise square of \(L\) is a positive semidefinite kernel with row sums \(s\) and total mass \(p\), so it dominates \(s\otimes s/p\) in operator order by Cauchy–Schwarz against the constant function. Expanding the pointwise square of \(\ell\) gives YM-R243 (7),
\[
      R\succeq\frac{(s-p)\otimes(s-p)}{p\lambda^2}
                       +\frac2\lambda M_u L M_u .
\]
Here the first term results from combining the bound for the pointwise square with the top square and subtracting the constant kernel.

Put \(c=\int wu\,d\mu\), \(g=\int wsu\,d\mu\). In \(M={\rm Tr}(R M_w A M_w)\) pair the first term of the operator bound with the top part of \(A\) and the second term with \(L\). Both omitted terms are nonnegative by operator positivity. The second retained term uses the pointwise square of \(L\) tested on \(wu\). Thus
\[
 M\ge\frac{(g-pc)^2}{p\lambda^3}
                       +\frac{2g^2}{\lambda p}
          \ge\frac{2pc^2}{\lambda(1+2\lambda^2)} .
\]
The last step minimizes the quadratic in \(g\). Hölder gives \(c^2 H\ge(\int_E u^{2/3}d\mu)^3\ge(\lambda^2-\varepsilon)^3\) for \(\lambda^2>\varepsilon\). Consequently
\[
         p\le \frac{\lambda(1+2\lambda^2)}
                           {2(\lambda^2-\varepsilon)^3}\,HM .       \tag{4}
\]
For \(\lambda\ge19/20,\ \varepsilon\le1/128\), the coefficient equals
\((\lambda^{-3}+\lambda^{-5}/2)(1-\varepsilon/\lambda^2)^{-3}\).
It is bounded by \((6/5+2/3)(21/20)<2\), using \(\varepsilon/\lambda^2<1/100\). This proves \(p\le2HM\), including the trivial case \(p=0\). By (2), \(K_{2r}\le2p/(1-p)\le2/41<1/20\).

### 2. A direct comparison and an averaged one

Take \(b(y)=d(y)=\ell(y,y)\). Then \(H=\tau_E=\int_E d\,d\mu=e^{K_r/2}\mathbb P_r(E)\), and the scalar \(M\) in (3) is
\[
 M_E=
   \mathbb E_C[\mathbf1_E(Y)\mathbf1_E(V)F_r(Y,V)]
  -\mathbb E_{\mu\otimes\mu}[\mathbf1_E(Y)\mathbf1_E(V)F_r(Y,V)] .
                                                                    \tag{5}
\]
This is a direct difference of bounded expectations. At \(\mu(E)\ge127/128\), \(\tau_E M_E\le1/84\) suffices.

There is a version using the covariance of the **same** function at opposite slices. At anchor \(x\) write \(f_{j,x}(y)=\mathbf1_E(y)F_j(x,y)\) and denote \(\langle f_{j,x},R f_{j,x}\rangle\) by \(V_{j,x}\). Set
\[
                   J_{r,E}^{\rm in}=
                \mathbb E_{X\sim\mathbb P_r(\cdot\mid E)} V_{r,X}.
\]
The event \(E\) has positive mass under this shorter marginal. Put \(A_E=M_{\mathbf1_E} A M_{\mathbf1_E}\). Then \(M_E={\rm Tr}(B A_E)\), and
\[
              {\rm Tr}\,B=\int_E (d-1/d)d\mu\le\tau_E,\qquad
              {\rm Tr}(B A_E^2)=\tau_E J_{r,E}^{\rm in}.
\]
For the first identity a continuous positive semidefinite kernel gives continuous feature vectors by the Gram construction. Their span is separable by compactness and continuity. The integral of the square of their norms after multiplication by \(w\) is the squared Hilbert–Schmidt norm of the associated feature operator, hence the trace. For the second identity integrate over the intermediate variable \(x\in E\) in the operator square. The factors \(w(y)\ell(x,y)=\sqrt{d(x)} f_{r,x}(y)\) give exactly the weight \(d(x)d\mu(x)\). Hilbert–Schmidt Cauchy–Schwarz applied to \(B^{1/2}\) and \(A_E B^{1/2}\) now gives
\[
  0\le M_E\le \tau_E \sqrt{J_{r,E}^{\rm in}},\qquad
                 \tau_E^2\sqrt{J_{r,E}^{\rm in}}\le1/84
                         \quad\Longrightarrow\quad K_{2r}<1/20       \tag{6}
\]
with the same marginal requirement on \(E\). Conditioning can be avoided by inserting the factor \(\mathbf1_E(X)\) under the ordinary anchor law and dividing by \(\mathbb P_r(E)\). The target pair is never conditioned on \(E\).

### 3. A shorter anchor and a linear covariance test

Let \(2\le k\le r/2\) be an integer. Use \(b=d\mathbb P_k/d\mu\), \(H=\mathbb P_k(E)\) and
\[
             J_{k,E}=\mathbb E_{X\sim\mathbb P_k} V_{k,X}.
\]
Here the anchor is drawn on the entire shorter ring marginal, even when the functions vanish outside \(E\). The quotient defining \(b\) is continuous and strictly positive. It enters the proof only. Let
\[
              G_j(y,v)=\frac{T^j(y,v)}{a(y)a(v)}
\]
as an operator kernel in \(\mu\). This is the conjugate of \(T^j\), so
\(G_r\preceq \lambda_0^{r-2k}G_{2k}\) by the nonnegative spectrum. As \(A=G_r/\sqrt{Z_{2r}}\), operator positivity gives
\[
 \begin{split}
 M&\le\frac{\lambda_0^{r-2k}}{\sqrt{Z_{2r}}}
                                  {\rm Tr}(B G_{2k})\\
  &=\frac{\lambda_0^{r-2k} Z_k^2}{\sqrt{Z_{2r}}}\,J_{k,E}
                  =\frac{S_k^2}{\sqrt{S_{2r}}}\,J_{k,E}.             \tag{7}
 \end{split}
\]
There is equality for \(r=2k\). To see the factors explicitly, \(b(y)=T^k(y,y)/(Z_k a(y)^2)\), so
\[
        w(y)G_{2k}(y,v)w(v)=
                Z_k^2\int f_{k,x}(y)f_{k,x}(v)\,d\mathbb P_k(x).
\]
This follows by integrating \(T^k(y,x)T^k(x,v)\) against \(dx\). Taking the pairing with \(R\) yields (7). For an odd \(r\) the comparison of powers is in operator order. A pointwise comparison of the kernels has not been used.

Suppose \(D\ge\max(K_k,K_{2k})\), and set \(\Delta=r-2k\). We have
\[
 \log\frac{S_k^2}{\sqrt{S_{2r}}}
       =K_k+\tfrac12K_{2k}
                          +\tfrac12(\log S_{4k}-\log S_{2r})
       \le\left(\tfrac32+\frac{\Delta}{2k}\right)D .                \tag{8}
\]
Indeed the logarithm of the power sum \(S_j\) is convex by Hölder, so the decline over \([4k,4k+2\Delta]\) is at most \((\Delta/k)(\log S_{2k}-\log S_{4k})\le(\Delta/k)D\). For \(\Delta=0\) the extra term vanishes. Equations (3), (7) and (8) prove (1) with \(E\) the whole space. At \(\mu(E)\ge127/128\), the same sufficient bound applies to \(\mathbb P_k(E)J_{k,E}\), and hence also to \(J_{k,E}\) by itself. With an independently controlled coefficient one can use \(\mathbb P_k(E) S_k^2/\sqrt{S_{2r}}\) directly in (7). In particular for \(r=2k\) it is \(\mathbb P_k(E) Z_k^2/\sqrt{Z_{4k}}\), a finite ratio.

### 4. Binary variables and fixed tolerances

At the given anchor \(X\), independently draw \((Y,V)\sim C\) and \(V'\sim\mu\). Write \(f=f_{k,X}\), or use \(f_{r,X}\) and the anchor law of (6). Then
\[
            \mathbb E[f(Y)(f(V)-f(V'))\mid X]=V_{k,X}
\]
in the first case. Replacing each of the three values by a bit of that mean, using independent random numbers conditional on all slices, preserves the equality. One can also use one fair independent coin. Under the first outcome declare success when the bits at \(Y,V\) are both one, and under the second declare success unless the bits at \(Y,V'\) are both one. At a fixed anchor the success probability is one half plus one half the difference of its two target expectations. After averaging the anchor its success probability is \((1+J_{k,E})/2\). No knowledge of a conditional mean is needed in this representation.

For \(E\) the full space, one copy uses one ordinary ring of period \(k\), two of period \(2r\), and at most three comparisons. With the coin drawn first only two comparisons are used. A bit at \(y\) with mean \(F_k(X,y)\) uses a uniform number \(U\) in \([0,1]\) and the comparison
\[
               T^k(X,y)> U\sqrt{T^k(X,X)T^k(y,y)} .                  \tag{9}
\]
Only a common transfer normalization is needed. The same construction works at exponent \(r\), with the corresponding anchor, or for each term of (5). A localized test also uses membership in \(E\). With a conditioned anchor in (6), using an unconditioned draw as described there requires the corresponding marginal probability.

One **shared** uniform threshold on the two target functions gives a sufficient upper bound on \(V_{k,X}\) by the average of the indicator covariances. Indeed \(f=\int_0^1\mathbf1_{\{f>q\}}dq\), so Jensen in the squared seminorm of \(R\) proves the claim. The threshold and anchor must be kept fixed for the independent-pair subtraction as well. This uses a distinct covariance for each threshold and then averages. It does not average the indicators before taking both moments.

A finite list with a positive margin also suffices. Let \(\delta>0\) be a desired upper bound on \(J_{k,E}\) or \(J_{r,E}^{\rm in}\), take \(n\ge2/\sqrt\delta\) an integer, and use \(n\) comparison means \(g_i\in[0,1]\) with
\[
     g_i=0\ \text{when } f\le i/n,\qquad
     g_i=1\ \text{when } f\ge(i+1)/n,\qquad 0\le i<n .
\]
Inside the band choose any fixed measurable responses. They include a deterministic midpoint comparison using an absolute approximation to \(f\) accurate to strictly less than \(1/(2n)\). Put \(\bar f=n^{-1}\sum_i g_i\). Then \(\|\bar f-f\|_\infty\le1/n\). The covariance seminorm is at most the ordinary second norm. Its triangle inequality, followed by Minkowski for the anchors and Jensen for \(\bar f\), gives
\[
      \sqrt{J_{k,E}}\le\frac1n+
        \left(\frac1n\sum_i\mathbb E_X
                     \langle g_i,Rg_i\rangle\right)^{1/2}.           \tag{10}
\]
The right side is at most \(\sqrt\delta\) if the mean of the \(n\) indicator or response covariances is at most \(\delta/4\). By the same seminorm proof the first summand \(1/n\) in (10) may be replaced by \((\mathbb E_X\|\bar f-f\|_{L^2(\mu)}^2)^{1/2}\). For instance an error at most \(1/n\) outside a set of joint anchor and target probability \(\eta\) costs at most \(1/n+\sqrt\eta\) when the responses stay in \([0,1]\). The same proof applies to (6). One uniform discrete level can be drawn per copy to represent the mean, with independent response bits at the three calls given the level, anchor and slices. For exact midpoint indicators, \(1/(2n)\) replaces \(1/n\) and \(n\ge1/\sqrt\delta\) suffices. These are bounds on population expectations with at most \(n\) levels. They are separate from the number of samples needed to estimate a small covariance with a specified confidence.

### 5. What a correlation estimate would have to control

The direct difference (5) has the simpler trace constant. The anchored version makes available estimates for covariances at separated slices. For example if the covariance on the prescribed functions is bounded by \(\rho\) times their marginal variance, then \(J_{k,E}\le\rho\,\mathbb E_X{\rm Var}_\mu(f_{k,X})\le\rho/4\). This applies under the corresponding maximal correlation estimate of YM-R235, but controlling these functions alone suffices. More generally under an upper bound
\[
    \langle f,R f\rangle\le a_1\,\mathcal E(f)+a_2
\]
on the specified family, with nonnegative \(a_1,a_2\) and a chosen quadratic energy \(\mathcal E\), the input becomes \(a_1\mathbb E_X\mathcal E(f_{k,X})+a_2\). If gradients are required, a discontinuous indicator need not belong to their domain. On the compact projected Wilson model \(F_k\) is smooth by integration of the finite smooth kernel and positivity of its diagonal. A smooth response in a transition interval can also be used in (10). No estimate uniform in the number of links on these gradients is assumed or proved.

For comparison, the swap affinity at \(2r\) can already be evaluated from exact full half-period values of \(F_r\) on four pairs, even though each \(F_r\) has been normalized. Draw \((y,v),(u,w)\) independently from \(C\), and set
\[
           L_*=\frac{F_r(y,w)F_r(u,v)}{F_r(y,v)F_r(u,w)}.
\]
The four diagonal factors cancel. This is the square root of the density ratio of the swapped law to the original law. Consequently
\[
       \mathbb E\frac{2L_*}{1+L_*^2}=\mathbb E L_*
           ={\rm Tr}\,A^4=e^{-K_{2r}} .
\]
For the first equality the bounded function is invariant under swapping \(v,w\), which inverts \(L_*\), so its original expectation equals its expectation in the equal mixture of the two laws. The second equality follows by multiplying the four amplitudes in the cycle, the functional of YM-R135. This observation applies directly to the shorter period \(2k\) when full \(F_k\) values and samples of its own opposite pair are available. The shorter-period cost bounds the longer one by convexity of \(\log S_j\). At \(r=2k\) one may also form the amplitude ratios at \(r\) by an additional integration of \(F_k(x,y)F_k(x,v)\) against \(\mathbb P_k(dx)\). Its kernel equals \(T^{2k}(y,v)/(Z_k\sqrt{T^k(y,y)T^k(v,v)})\), so all separate endpoint factors cancel in the swap. A small absolute error in a value of \(F_j\) need not give a small relative error in a denominator. The case for (9)–(10) is their direct covariance form and absolute tolerances. No computational superiority follows from these identities.

### 6. A different power in (6) given a coarse top-eigenvalue bound

Take \(E\) the whole space and \(b=d\) as in Section 2. Write \(J_r=J_{r,E}^{\rm in}\), \(\tau=e^{K_r/2}\). There is a stronger estimate for this \(r\)-step anchor if a preliminary lower bound on \(\lambda\) is available,
\[
                   p^2\le
            \frac{\tau^2(\tau-\lambda+2p\lambda)}{2\lambda^5}\,J_r . \tag{11}
\]
In particular, for \(\lambda\ge1/2\) this gives \(p\le 6\tau^{3/2}\sqrt{J_r}\), using \(\tau\ge1\) and \(\tau-\lambda+2p\lambda\le2\tau\). We do not assume this lower bound in (1) or (6).

Use \(u,s,L,w,B,c,g\) from Section 1 and suppose \(p>0\). In \({\rm Tr}(B A^2)=\tau J_r\) write \(A^2=u\otimes u+L^2\), where \(L^2\) denotes the **operator** square. Again retain the top term paired with the imbalance and the residual term paired with the mixed operator. This gives
\[
       \tau J_r\ge\frac{(g-pc)^2}{p\lambda^2}
            +\frac2\lambda{\rm Tr}(L M_{uw} L^2 M_{uw}).
\]
If \(L\) has positive eigenvalues \(\alpha_i\) with orthonormal eigenvectors \(e_i\), the last trace is a sum of nonnegative terms \(\alpha_i\alpha_j^2|\langle e_i,M_{uw}e_j\rangle|^2\). Keep only terms \(i=j\) in this spectral sum and use Cauchy–Schwarz to get
\[
        {\rm Tr}(L M_{uw} L^2 M_{uw})\ge
            \frac{(\sum_i\alpha_i^2\langle e_i,M_{uw}e_i\rangle)^2}
                 {\sum_i\alpha_i}
          =\frac{g^2}{\tau-\lambda}.
\]
The numerator uses the diagonal of the operator square of \(L\), namely \(s\). The denominator is positive since \(p>0\). Minimize the two resulting terms in \(g\), obtaining \(\tau J_r\ge2p^2 c^2/(\lambda(\tau-\lambda+2p\lambda))\). Now \(c^2\tau\ge\lambda^6\), which proves (11).

An abstract example shows that the power \(\tau^{3/2}\) matters for this test. In the one-coordinate retention model of YM-R243 Section 6, fix \(r\ge2\), take \(a_*\) coordinates with \(n=a_*^r\) symbols each, and let \(a_*\) grow through even integers. With probability \(2^{-1/r}\) one step retains a uniformly chosen coordinate, and otherwise retains none. All unretained coordinates are refreshed independently and uniformly. This transfer has
\(\sigma=1/(2a_*^r)\), \(D_1=a_*(n-1)\), \(S_{2r}=1+D_1\sigma^2\), and \(\tau=(1+D_1\sigma)/\sqrt{S_{2r}}\). The ring marginal is uniform, \(d=\tau\) is constant and \(F_r=\ell/\tau\). On the nonconstant range of \(A\) the covariance operator \(R\) has eigenvalue
\(\rho_1=(2\sigma+(n-2)\sigma^2)/S_{2r}\). Indeed the row of \(T^r\) is \(1+\sigma\sum_i(n\mathbf1_{\{x_i=y_i\}}-1)\), and its pointwise square has the indicated coefficient of each centered one-coordinate projection after division by \(S_{2r}\). The remaining two-coordinate terms are orthogonal to this range. Thus
\[
       J_r=\frac{{\rm Tr}(R A^2)}{\tau^2}
                 =\frac{p\rho_1}{\tau^2},\qquad
       \frac{p^2}{\tau^3J_r}=\frac p{\tau\rho_1}\longrightarrow \frac25 .
\]
Here \(p\sim1/(4a_*^{r-1})\), \(\tau\sim a_*/2\) and \(\rho_1\sim5/(4a_*^r)\). This rules out \(o(\tau^{3/2})\) in a uniform estimate linear in \(\sqrt{J_r}\) even when \(\lambda\to1\). It concerns the \(r\)-step test, with no claim on the optimal cost for \(k=\lfloor r/2\rfloor\).

### 7. Physical widths

Take \(m=LM=2r\), spatial sides \(2m\), \(u=b_0M\ge2\) integer and \(L\ge4b_0\). Let \(t\sim a_0\log M\), \(a_0>0\). If the reference cost at width \(u\) on spatial sides \(2u\) is at most \(B_0\) at the same coupling, YM-R165 (1) gives \(K_j\le D=(2L/b_0-1)^3 B_0\) at final spatial size for every \(j\ge u\). In particular \(k=\lfloor m/4\rfloor\ge u\). One may take
\[
                      \delta=e^{-7D/4}/84
\]
in the binary test of Section 4 since \(k\ge2\) and \(r-2k\in\{0,1\}\). If \(4\) divides \(m\), \(e^{-3D/2}/84\) suffices. The average of the response covariances should then be at most \(\delta/4\). The number of levels \(n=\lceil2/\sqrt\delta\rceil\) can thus stay fixed as \(M\) grows at fixed \(L\). Each exact \(T^k\) evaluation can itself involve \(k-1\) intermediate slices and their temporal links. The tolerances can deteriorate exponentially in \(L^3\). For the direct test (5) with \(E\) equal to the full space, \(L\ge2b_0\) and \(M_E\le e^{-D/2}/84\) suffice. Under the same width assumption, \(J_r\le e^{-2D}/84^2\) suffices by (6).

At one fixed multiplier, simultaneous reference and covariance bounds on arbitrarily fine meshes give \(K_m<1/20<\log(53/50)\) there. The shorter and final rings used in the covariance are at the **same final spatial size** and coupling. The change in spatial size is used only for the prior reference comparison.

## Not done / not checked

GAP: No physically uniform estimate of \(J_k\), \(M_E\) or the reference cost has been obtained. Exact normalized kernel comparisons at a pair of given boundary fields remain substantial integrations. Counting the number of tested levels does not control the work per call or the accuracy of any stochastic estimate. The example in Section 6 concerns an abstract transfer without Wilson locality. No continuum construction or physical mass gap is established.

## Resume here

Try a separated covariance or gradient estimate on the normalized \(k\)-step row with the anchor law fixed before taking either moment. When testing a restricted set \(E\), keep its probability under the full-period marginal separate from its shorter-ring weight.
