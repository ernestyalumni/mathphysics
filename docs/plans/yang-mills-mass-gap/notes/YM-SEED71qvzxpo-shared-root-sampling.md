# YM-SEED71qvzxpo. Sampling the Wilson ring from one shared starting slice per batch

## Result and scope

Take the ordinary SU(2) transfer T on the spatial cube of side \(2m\) with probability Haar, the site gauge average, and Wilson coupling \(t\ge1\). Put
\[
 V=(2m)^3,\qquad U=T/\|T\|,\qquad
 Z_j=\operatorname{Tr}T^j,\quad M_j=\operatorname{Tr}U^j,\quad
 H=Z_{2m}/Z_m^2 .
\]
Use integers \(2\le b\le c,\ 2c\le m\), and \(h=m\) or \(2m\). We give a positive particle construction for the **actual periodic integral and full field** from short cylinders. Every particle in one batch starts from the same random slice. The proposal for the next slice is the midpoint of a bridge returning to the current slice. This makes the squared transition weight cancel the whole proposal at a coincident particle draw.

In the ideal short-cylinder model the number of calls for fixed relative accuracy and confidence on the two integrals is at most
\[
                  \operatorname{poly}(m)\,M_{2b}M_{2c}^{2+b/c} .            \tag{1}
\]
Section 4 constructs those calls, including random draws, and corrects the grid to the continuous law. For positive rational t and inverse powers of two as tolerances, a relative estimate of each \(Z_h\) to accuracy \(0<\epsilon<1/4\) with failure probability at most \(\xi<1/4\) has a finite bit implementation with work at most
\[
 \boxed{
 \epsilon^{-2} M_{2b}M_{2c}^{2+b/c}\,
 \exp[C c m^2\log(2+m(1+t))]\,
 \operatorname{poly}(m,t,\operatorname{bits}(t),\log(1/\epsilon),\log(1/\xi)).
 }                                                                     \tag{2}
\]
In the ideal continuous sampling model one output field within \(\epsilon\) total variation needs only \(\epsilon^{-1}\) in place of \(\epsilon^{-2}\) in (2). Independent outputs use independent runs. The integrals determine a two-sided confidence interval for H. No equilibrium start or estimate of the physical gap is required.

At \(\log m\asymp t\), with fixed accuracy and confidence and polynomial input bit length, take \(b=\lfloor t^\alpha\rfloor,\ 0<\alpha<1/26,\ c=b^2\). Conditional on OL (1), the log work is at most
\[
                   \left(\frac{\pi^2}{120}+o(1)\right)\frac V{b^3}.   \tag{3}
\]
Other widths and dependencies are in §5. This is still a very large upper bound. There is no numerical assertion about H.

**Conjectured** paper argument pending independent review. The operator input is the ordinary positive transfer (R388). The particle identity is the one in PE (3), proved again below. The short thermal estimates PL, OL and OH enter separately, only for rates. The discrete construction uses the positive feature principle of SEED71qvzf and the cell comparison in PF. SEED71qvzw uses independent banks of short-ring pins and dense matrix products. SEED71qvzx already gives deterministic thermal enclosures. Our question here is how to *generate* a ring and a normalizer using positive transitions with cost linear in the leading short trace in (1) when the longer trace is subleading.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 1402e6ce6 "$N" | grep -E 'YM-(R388|SEED71qvz(w-|f-|x-|x(oh-|ol-|pe-|pf-|pl-|pn-)))'
~~~

## 1. One batch

First work with U for analysis. Write
\[
 d(x)=\sqrt{U^{2b}(x,x)},\qquad \mu(dx)=d(x)^2dx,\qquad
 K_j(x,y)=\frac{U^j(x,y)}{d(x)d(y)} .
\]
Here dx is the spatial probability measure. All kernels in use are strictly positive as functions. In \(L^2(\mu)\) these operators compose by adding indices, have norm one, and are positive semidefinite, by the unitary map multiplying by d. In particular \(\mu(1)=M_{2b}\), \(K_{2b}(x,x)=1\), and
\[
 \int K_b(y,z)^2\,d\mu(z)=1,\qquad K_i(x,x)\le K_j(x,x)\quad(i\ge j\ge2).
\]
The latter follows by contraction or spectral expansion. All these facts hold on finite weighted grids too.

Write \(p=\lfloor(h-c)/b\rfloor\ge1,\ f=h-pb\in[c,c+b)\). Draw one root x with law \(K_{2c}(x,x)\mu(dx)/M_{2c}\), and attach a scalar factor \(M_{2c}/K_{2c}(x,x)\) to the entire batch. Start S records at x. Perform p steps.

* At step one use x for each parent. At later steps select S parents independently with replacement in proportion to their latest weights, retaining their histories.
* From a parent ending in y draw z independently with law
\[
           K_b(y,z)^2\,\mu(dz)=\frac{T^b(y,z)^2}{T^{2b}(y,y)}\,dz .
\]
Append z. The incremental weight is \(1/K_b(y,z)\). At the last step multiply this same weight by \(K_f(z,x)\).
* Multiply the batch scalar by the empirical mean of the S incremental weights at each step. Use the last weights to choose a final record.

Call the resulting scalar \(\widehat M_h\). The proposal times its incremental weight gives \(K_b(y,z)\mu(dz)\) and the closing factor remains at the end. Iterating conditional expectation, the expected scalar times any bounded test of the selected record is the integral of the test around this cycle against the kernel product, with root measure \(\mu(dx)\). At each selection the previous mean cancels the denominator in the selection law. Thus \(E\widehat M_h=M_h\). The conditional law inside each retained segment is the ordinary Wilson bridge for the given two pins. Drawing these bridges independently gives the analogous identity for the full ring. This last draw is needed only for a selected path.

For implementation replace U throughout this algorithm by T, and \(M_{2c}\) by \(Z_{2c}\). The starting and transition laws are unchanged. With \(\lambda=\|T\|\), the root fee is multiplied by \(\lambda^{2b}\), each reciprocal by \(\lambda^b\), and the closing factor by \(\lambda^{f-2b}\). Thus the same selections now give \(\widehat Z_h=\lambda^h\widehat M_h\), using only short transfers and their traces.

## 2. Second moment with a common root

Conditional on x, expand the square using two copies. At each step choose a hit independently with probability \(1/S\). At a free step use independent proposed continuations of the two records. At a hit replace the entire second proposed prefix by the first **before** collecting both current weights. The two parent states can be different before this operation. This is exactly the second-moment rule because distinct child indices are independent draws conditional on the previous population, whereas equal indices give two copies of one draw. In both terms the squared previous mean cancels both empirical denominators. One can introduce an unused independent second proposal at a hit, integrating it to one. This derivation also works at step one with the common deterministic parent conditional on x.

The contribution of the empty hit set, before its probability, is
\[
 M_{2c}\int\frac{K_h(x,x)^2}{K_{2c}(x,x)}\,d\mu(x)
                       \le M_{2c}M_h.                              \tag{4}
\]
At a hit, the proposal in the first copy times the two reciprocal weights is exactly \(\mu(dz)\), independent of both previous endpoints. The two records now have the same endpoint z. If this is the last step the remaining factor is \(K_f(z,x)^2\).

Fix r positive hits. Write \(j_0,\ldots,j_r\) for the numbers of free steps before, between and after them. Take \(K_0=I\) as an operator. Put \(g_j=K_{jb}1\). The integrated contribution is exactly
\[
 M_{2c}\left(\prod_{a=1}^{r-1}\|g_{j_a}\|_\mu^2\right)
 \int g_{j_0}(x)^2\,
        \frac{K_{2(j_r b+f)}(x,x)}{K_{2c}(x,x)}\,d\mu(x).           \tag{5}
\]
Indeed the last common z is integrated against two independent pinned continuations, giving that diagonal numerator. Each earlier segment starts from a common point and has two free ends. The next hit integrates both of these ends without a terminal factor. This works also for consecutive hits. The diagonal quotient in (5) is at most one. Integrating the first free segment **after** using this quotient costs at most \(M_{2b}\), since \(\|g_j\|_\mu^2\le\|1\|_\mu^2=M_{2b}\). This proves the bound \(M_{2c}M_{2b}^r\) for (5).

Averaging (4)–(5) over the hit set gives
\[
 \frac{E\widehat Z_h^2}{Z_h^2}
 \le \frac{M_{2c}}{M_h^2}\left[
 (M_h-1)(1-1/S)^p+
 \left(1+\frac{M_{2b}-1}{S}\right)^p\right]
 \le e\,\frac{M_{2c}}{M_h}\qquad(S\ge p M_{2b}).                    \tag{6}
\]
In the last step \(M_h\ge1\). A reference check is a constant rank-one kernel, for which \(M_j=1\) and the first inequality is exact. For a nonconstant rank-one kernel with a strictly positive eigenfunction, the transformed kernel is again constant and all record weights are deterministic after the normalization.

## 3. Choosing populations from short traces

Compute the two upper estimates
\[
 A=Z_{2b}\left(\frac{Z_{2c}}{Z_{4c}}\right)^{b/c},\qquad B=\frac{Z_{2c}^2}{Z_{4c}} .
\]
Cancellation of \(\lambda\) and monotonicity give
\[
            M_{2b}\le A\le M_{2b}M_{2c}^{b/c},\qquad
            M_{2c}\le B\le M_{2c}^2.                              \tag{7}
\]
Take \(S=\lceil p A\rceil\). Average over \(n=\lceil C B/\epsilon^2\rceil\) independent batches. At sufficiently large absolute C, (6) and Chebyshev give failure probability below \(1/8\) at relative tolerance \(\epsilon/2\). Use independent groups and their median for higher confidence. At each period a root sample needs time \(2c\), an advance uses time \(2b\) with equal pins, and the longest contraction including the pilot is \(4c\). A history can be retained by pointers. The number of calls per group is \(O(n p S)\) up to polynomial overhead in the lattice sizes. No dense table of all pairs of records is used.

For a draw, let \(W_i,X_i\) be the scalar and selected field of batch i. Select one of the n fields proportionally to \(W_i\). For a measurable set E, the absolute difference between its output probability and its target probability equals the left side of
\[
 \left|E\left[\left(1-\frac{\bar W}{Z_h}\right)
           \frac{\sum_i W_i 1_E(X_i)}{\sum_i W_i}\right]\right|
 \le \frac12 E|1-\bar W/Z_h|,\qquad \bar W=n^{-1}\sum_i W_i .        \tag{8}
\]
Here the first expression is the absolute difference by the weighted identity in §1. The half uses the zero mean of \(1-\bar W/Z_h\). This gives the asserted total variation accuracy for the **averaged law** of the single output. It makes no claim of independence among particles in a batch.

For this last purpose the number of independent batches can be reduced. Let \(w=W_1/Z_h\), and write Q for the averaged output law, P for the target. Conditional Jensen over the other \(n-1\) scalars gives
\[
 Q(E)\ge E\frac{n w 1_E(X_1)}{w+n-1},\qquad
 P(E)-Q(E)\le E\frac{w(w-1)_+}{w+n-1}\le\frac{Ew^2}{n}.
\]
The last bound uses \(w+n-1\ge n\) where the numerator is positive. Thus \(n=\lceil C B/\epsilon\rceil\) suffices for sampling.

The inverse-n rate is sharp for this last selection given just a second moment bound. To see this abstractly, take \(n\ge B_0\ge2\) and a rare record of probability \(r=(B_0-1)/(100n^2)\) with \(w=n\). Use \(w=(1-rn)/(1-r)\) elsewhere. Then \(Ew=1\) and \(Ew^2\le B_0\) by the two-point variance formula. The target rare probability is \(nr\). With exactly one rare draw its chance to be selected is at most \(3/4\), and the probability of at least two is at most \((nr)^2/2\). So the deficit is at least a constant times \((B_0-1)/n\). This statement concerns arbitrary weighted records.

## 4. Positive grids and correction back to Haar

### 4.1. One fixed grid

Use a fixed small absolute \(\eta\), say \(1/10\). Partition a copy of Haar on the unit quaternions into equal-probability cells using independent uniforms in the coordinates
\[
 (\sqrt r\cos\theta,\sqrt r\sin\theta,
       \sqrt{1-r}\cos\phi,\sqrt{1-r}\sin\phi),\qquad
 r\in[0,1],\quad\theta,\phi\in[0,2\pi).
\]
Uniformity follows by writing the normalized four-dimensional standard Gaussian in two polar pairs. Take \(O(\delta^{-2})\) intervals for r and \(O(\delta^{-1})\) for each angle, with
\(\delta=\eta/[C(1+t)mV]\). At each cell center choose a rational unit representative within \(\delta\) by rounding in a stereographic chart with denominator bounded away from zero and mapping back. Two opposite poles suffice. The maximum error over each cell is \(O(\delta)\), including the polar endpoints. Representatives can share the same point while retaining distinct labels.

Take these cells for every spatial link. For each temporal link take **two** independent Haar labels a and b' and use \(a(b')^{-1}\). The exact continuous product is Haar. On the grid use the product of the two representatives. This choice preserves positivity of the transfer as an operator. Approximate a face factor \(\exp[-s(1-r_0)]\), with \(r_0\) the real part of the face, by
\[
     P_s(r_0)=\frac{\sum_{k=0}^D [s(1+r_0)]^k/k!}
                       {\sum_{k=0}^D (2s)^k/k!},\qquad s=t,\ t/2 .
\]
Use t on temporal faces and \(t/2\) on the two magnetic halves. For \(D=\lceil C(t+\log(2mV/\eta))\rceil\) the uniform log error is at most \(\eta/(C' m V)\) with any prescribed absolute \(C'\) by increasing C. One may bound the logarithm from above by a binary length when forming D. For example the missing relative tail at \(0\le u\le2t\) is bounded by \(\exp(2t)2^{-D}\) from the Poisson generating function at 2.

Denote the resulting transfer by \(\widetilde T\) on spatial cell labels with their uniform probability measure. Its bare electric kernel is a product of polynomials in link dot products with nonnegative coefficients, hence has a Gram representation by tensor powers. Simultaneous site rotations of the two spatial fields preserve all those dot products. For the electric weight between x and the gauge transform of y by \(a(b')^{-1}\), transfer \(a^{-1}\) to x, leaving \((b')^{-1}\) on y. Independent equal-law averaging gives the inner product of two averaged features. Multiplication by the magnetic halves preserves this property. Thus \(\widetilde T\) is symmetric positive semidefinite and has strictly positive entries. No exact gauge symmetry of the grid is needed.

For every ring length \(j\le\max(2m,4c)\), use the same cells and polynomials. A face real part changes by at most the sum of its link errors by the product rule for unit quaternions. Consequently on the augmented space of Haar labels, the true unnormalized density divided by the discretized density lifted as a cellwise constant is a function \(w_j\) in \([e^{-\eta},e^\eta]\), by the choices above. All traces through that length obey
\[
                 e^{-\eta}\le Z_j/\widetilde Z_j\le e^\eta.         \tag{9}
\]
In particular the **computable** pilot \(\widetilde A,\widetilde B\) works for the grid by (7) and costs at most \(e^{3\eta}\) times each respective upper bound in (7) on the true transfer. This comparison needs no approximation to an eigenfunction.

### 4.2. A single correction per batch

Use §§1–3 on \(\widetilde T\) with its own pilots. In each batch keep one weighted final record, complete its grid bridges, and lift all cell labels by independent uniform draws inside the corresponding cells in the original scalar parameters. Denote this augmented sample by X. Multiply the batch estimate by \(w_h(X)\). Push temporal pairs forward by the product map for physical readings. If the corrected estimate is W, then for any bounded test u of the full physical field
\[
            E[W u(X)]=Z_h E_{\rm Wilson}u,\qquad
            E[W^2]/Z_h^2\le e^{4\eta+1}\widetilde B .             \tag{10}
\]
The first identity follows by the weighted grid law, lifting, and the pointwise change of density. The second uses (6) and (9). This gives both the integral estimate and (8) for the **continuous** law with \(n=\lceil C\widetilde B/\epsilon^2\rceil\). For a single draw use the conditional Jensen improvement with \(n=\lceil C\widetilde B/\epsilon\rceil\). Keeping \(\eta\) fixed is important. The cost per slab does not acquire a power of \(1/\epsilon\) in its alphabet, even when a small joint error is needed over many independent starts.

### 4.3. Finite work

The short contractions can be performed by summing in a spatial direction, retaining the active layer, a bounded number of neighboring layers and the wrap layer. Each contains \(O(cm^2)\) spatial or temporal variables, each of alphabet polynomial in \(m,1+t\). A fixed number of endpoint constraints, the periodic identifications and constraints fixing some individual cell labels do not increase this width. Exact draws from a root, a returning bridge or a pinned bridge can be made by sequentially conditioning on one label at a time and using these same contractions for the remaining masses. The number of such contractions per call is polynomial in \(m,1+t\). This proves the exponential factor in (2). The argument concerns arithmetic work with retained arrays, with polynomial bit charges per addressed entry.

For completeness, the following precautions give the linear dependence on the number of particles in (2) up to logarithmic factors.

1. All primitive masses and cell factors are rational with polynomial bit lengths. For each primitive type the number of possible local assignments is polynomial in \(m,1+t\), since the arity is bounded. Take a common denominator over those assignments. In a contraction the denominator can be a product of these denominators, one per factor, including any Haar masses. The logarithm of the number of summed configurations is polynomial as well. Thus all partial contractions and the rational quantities entering the pilots have polynomial bit lengths. Compute the ceiling involving \(\widetilde A\) by binary search comparing c-th powers of positive numbers, with polynomial bit lengths since \(c\le m\). Rational representatives can be computed within the required tolerances by bisection for square roots and convergent trigonometric series on bounded intervals. Use a slightly larger C to allow rounding.
2. Work first with the exact randomized prescription in (10). Use a deterministic upper bound J on the number of random choices in all runs, including the pilot-based population sizes, degree of replication for the median and all label draws. One can take \(J=\operatorname{poly}(m,1+t)\, n p S\,\lceil C\log(1/\xi)\rceil\), enlarged for both periods. Its logarithm is polynomial in \(m,t,\operatorname{bits}(t),\log(1/\epsilon),\log(1/\xi)\) by step 1. Approximate each individual positive incremental weight and scalar prefactor with log error at most
\[
                 \kappa=\frac{\epsilon \xi}{C J (2m+2)} .
\]
Their log magnitudes are polynomially bounded by the sizes of the short rational contractions. Thus a common dyadic denominator of polynomial bit length works even for the square roots. A sum of rounded weights has relative factor \(e^{\pm\kappa}\) and needs only the common precision plus the integer range and \(O(\log S)\) carry bits. Products of at most \(2m+2\) resulting positive factors still have polynomial bit length. In particular one never multiplies all S distinct input denominators to implement a population sum. Store cumulative integer tables once per stage and find parents by binary search. Equivalently sort the requested integer tickets and scan the table for a sequential implementation.
3. For a scalar estimate the lifted draw entering \(w_h\) need only be evaluated to the same log tolerance. Generate its uniform parameters to finitely many binary places, coupled to the underlying continuous uniforms. The square-root modulus at the poles is \(O(\sqrt{\text{parameter error}})\). With the face Lipschitz bound, \(O(\log((2+mVt)/\kappa))\) places up to an absolute factor suffice for the coordinates. Positive factors in \(w_h\) can then be rounded to give the required log precision by interval operations, evaluating exponentials with argument bounded by \(O(tmV)\) by series and range reduction. These operations have polynomial bit cost. For the sampling assertion one retains the continuous within-cell uniforms in the ideal model. A list of rounded fields alone would not give total variation accuracy on Haar space.
4. For the same records, each resampling probability changes by at most a relative \(e^{\pm2\kappa}\) factor, and the final corrected batch weight by \(e^{\pm(2m+2)\kappa}\). Jointly couple each categorical draw while histories agree. A union bound gives probability at most \(C'J(2m+2)\kappa\) of any mismatch. Exact integer draws from the rounded tables and from the short conditional sums use rejection below a power of two. Each attempt succeeds with probability at least one half. Limit attempts at each choice to \(\lceil\log_2(8J/\min(\xi,\epsilon))\rceil+1\), counting exhaustion as a failure. On matching choices the same log bound passes to the group means and median. With the absolute constants enlarged, the error and failure allowances in §3 and these rounding charges fit \(\epsilon,\xi\). Apart from the contractions, the pilot arithmetic, selection, correction and median have at most linear cost in J times polynomial factors in its logarithm and the other indicated bit sizes.

For \(Z_m,Z_{2m}\) use failure allowance \(\xi/2\) each. For example from outputs \(a_m,a_{2m}\) accurate to relative \(\epsilon\) the interval for H is
\[
       \frac{a_{2m}}{a_m^2}
       \left[\frac{(1-\epsilon)^2}{1+\epsilon},
             \frac{(1+\epsilon)^2}{1-\epsilon}\right]\cap[0,1] .   \tag{11}
\]
An empty intersection counts as a failed certification. This is probabilistic. A threshold too close to the true value may remain unresolved.

## 5. Physical scaling and limitations

At \(\log m\asymp t\) and fixed accuracy and confidence, any polynomial \(b,c\) makes \(c m^2\log(2+m(1+t))\) negligible compared with \(V t^{-A_0}\) for each fixed positive \(A_0\). Here and below take polynomial input bit lengths. Three separate paper inputs illustrate the remaining dependence in (2).

* PL (6) at \(j=\lceil t^{1/200}\rceil\), \(L\asymp t^{1/100}\), gives \(\log M_j=O(Vt^{-1/200}\log t)\). Taking \(b=c=j\) already gives this log-work order by monotonicity. This uses the free-box thermal estimate alone.
* For (3) take \(\alpha<\delta<1/26\) in OL (1)–(2). Then \(\log M_{2b}=(\pi^2/120+o(1))V/b^3\). The integral in OL (1) is \(O(c^{-3})\) at \(2c\), since the frequency is bounded below by a constant times the momentum norm. Its remaining per-volume error \(O(t^{-3\delta}\log t)\) is \(o(b^{-3})\). Thus \(\log M_{2c}=o(V/b^3)\), proving (3).
* Under the stronger OH (1) with its signed expansion and placement hypotheses, take \(b=c=\lfloor t^\alpha\rfloor\) at any fixed \(\alpha\ge.60\). The log work is \(O_\alpha(V\log t/t^{3\alpha})\). These are separate fixed-exponent estimates, with no interchange of the exponent and the physical limit.

In particular PL alone suffices to supply the independent short starts in PN at total log work \(O(Vt^{-1/600})\) for its fixed-accuracy test. Indeed for N independent fields with \(\log N=O(Vt^{-1/600})\) take each total variation tolerance \(\xi_0/N\), at fixed joint error \(\xi_0>0\), and use (8)–(10) with independent runs. The factors N and \(N/\xi_0\) cost only \(O(Vt^{-1/600})\) in logarithms. The PN lower estimate on the truncated mean still has its own placement hypothesis. Direct use of (11) does not require PN.

Finally, put \(S_m=M_m-1\). The normalized eigenweights of \(T^m\) have collision probability H and maximum \(1/(1+S_m)\). Thus \(H\ge17/18\) first gives \(S_m\le1/17\), and then
\[
 17/18\le H\le\frac{1+S_m^2}{(1+S_m)^2}
       \quad\Longrightarrow\quad S_m\le17-12\sqrt2<.030 .
\]
The same hypothesis gives \(-\log H\le\log(18/17)<.061\). Nothing in the second-moment argument places the lower endpoint of (11) above \(17/18\). Passing the actual test along the required physical sequence, and the hypotheses connecting it to a continuum theory, remain separate issues.
