# YM-SEED44. A signed test on two fresh endpoint squares

## Result

At each pair of endpoint prefixes, compare the actual law of the two new squares with the product of its two marginals. Test **one scalar direction** at that pair. Let \(\mathcal R\) sum the squared positive responses divided by the local second moments, as in (11). On the original pure Wilson law the first-mask comparison satisfies
\[
     p_n G\ \le\ \frac{283}{220}\Delta_n+\frac{458}{55}\mathcal R .
                                                               \tag{1}
\]
There is also a signed version (10) that keeps cancellation across prefix pairs. Both tests use the SEED43b intersection probability. They allow either reveal order. They use no domination of either hit list by independent bits.

No additional power of the boundary size multiplies the sum in (1). The sum still has \(O(s^6)\) terms. The unrestricted information estimate for that sum is too large. Section 5 gives a sufficient scale and a control that separates the restricted price from the full information.

## Labels

**Conjectured** pending independent review. **Source-claims** for the SEED4 geometry, SEED6 square ordering, SEED42b and SEED43b comparisons. The PI suggested restricting the middle calculation to the functions tested by fresh squares. Here the squares are on the two **ends**, and a second test inside the scalar direction pays the change of law. Two author-side readers checked the conditioning and the closure. One supplied the sharp scalar estimate in §1. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED42b-coincidence SEED43-hitsets SEED43b-disjointness
do
    git show d770efa3f:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Center the hit test at unit likelihood

Use the unselected positive Wilson law at \(\beta\ge1\) on periodic sides \(4s,8s,8s,8s\), \(s\ge8\), with probability Haar and action \(\sum_f(1-\operatorname{ReTr}U_f/2)\). Use the positive links anchored at the one-anchor boundary of \([-j,s-1+j]^4\) for \(S_j\). Write
\[
 X=S_0,\quad Z=S_{\lfloor s/4\rfloor},\quad Y=S_s,\qquad
 P=P_{XY},\quad Q=\mu\otimes\nu,\quad r=dP/dQ ,
\]
where \(\mu,\pi,\nu\) are the respective marginals of \(X,Z,Y\). Use the SEED42b trial with integer \(n\ge2\), thresholds \(\alpha,\gamma>1,\ \alpha\gamma=n\), and
\[
 b(x,y)=\int\left(\frac{dP_{X|z}}{d\mu}(x)\wedge\alpha\right)
             \left(\frac{dP_{Y|z}}{d\nu}(y)\wedge\gamma\right)d\pi(z).
\]
This integrates the common references before either reveal. By separation \(0\le b\le\min(n,r)\). Define
\[
 \begin{split}
 p_n&=(1-1/n)^n,\qquad \Delta_n=E_Q(r-b),\\
 F(x,y)&=p_n-(1-b(x,y)/n)^n,\qquad D_n=(P-Q)F .
 \end{split}
\]
Thus \(F\) is the hit probability less its value at \(b=1\). It lies in an interval of length one, with \(|F|\le3/4\) since \(1/4\le p_n\le e^{-1}\). For the SEED4 prediction
\[
 G=E_{\mu\otimes\nu\otimes\nu}
        \frac{(r(x,y)-r(x,y'))^2}{2(r(x,y)+r(x,y'))}
\]
we have
\[
 p_nG\le D_n+\Delta_n,\qquad
 E_P F^2\le\frac9{16}D_n+\frac{63}{64}\Delta_n.                    \tag{2}
\]
The first assertion is SEED42b (6). For the second, pointwise
\(bF^2\le(9/16)(b-1)F\). For \(b<1\) bound \(b|F|/(1-b)\) by \(b(1-b/n)^{n-1}\), maximized at one, with value at most \(1/2\). For \(b=1+z>1\) we need \(bF/z\le9/16\). At \(n=2\) this ratio is \((1+z)(2-z)/4\), attaining the bound. At \(n=3\) it is \((12+6z-5z^2+z^3)/27\le(12+6z-3z^2)/27\le5/9\). For \(n\ge4\), the slope at \(1+z\) is at most \((27/64)e^{-z}\) by \((1-1/n)^{n-1}\le27/64\) and \(1-u\le e^{-u}\). The bound on the slope at one follows from monotonicity of \((1+1/m)^m\). Integrate and use \(3(1+z)(1-e^{-z})\le4z\). For \(0\le z<3\) the derivative of \(\log[3(1+z)/(3-z)]-z\) is \((z-1)^2/[(1+z)(3-z)]\), and \(z\ge3\) is immediate. Finally
\(F^2-(9/16)F\le63/64\). Multiply this by \(r-b\ge0\) and integrate to obtain (2). This uses one clipping allowance for the whole experiment.

### 2. Opposite reveals and the two distinct conditional laws

Use the SEED6 §6 order separately on the two cubes of sides s and \(3s\). Move the spanning tree first on each, preserving the original order of the chords. Each chord closes a square with three already known links. At a fixed raw prefix, revealing the oriented square is therefore equivalent to revealing the next link by a Haar isometry. Denote the left prefixes including the tree by \(H_j\), the right prefixes by \(K_k\), with 0 for each full tree. For one position pair let
\[
       H=H_{j-1},\quad K=K_{k-1},\quad H_j=(H,W),\quad K_k=(K,V).
\]
There are \(N_X\le32s^3,\ N_Y\le864s^3\) non-tree positions, by counting all links. The endpoints have disjoint vertex sets and neither touches Z. Independent site gauges on either endpoint graph extend to the full field. Each tree is Haar independently of the other endpoint by tree-leaf integration. The profiles and F are invariant in each end separately. Thus an integral of F over the first end given just its tree equals its integral over that whole end. The corresponding statement holds on the second end for separately invariant functions even given H. These observations justify starting at the trees.

Define the left reveal by integration under the **single** marginal \(\mu\), with y a fixed parameter,
\[
 F_j(H_j,y)=E_\mu[F(X,y)\mid H_j],\qquad
 u(w,y)=F_j(H,w,y)-F_{j-1}(H,y),\qquad
 t(w,y)=F_{j-1}(H,y)u(w,y).
\]
In particular \(F_0(y)=E_\mu F(X,y)\). Both u and t integrate to zero under \(W\mid H\) at every fixed y. For each fixed \(H,w\) use the actual \(\nu_H=P_{Y|H}\) to define
\[
 M_k(w,K_k)=E_{\nu_H}[u(w,Y)\mid K_k],\qquad
 N_k(w,K_k)=E_{\nu_H}[t(w,Y)\mid K_k].
\]
The parameter w is **not** an additional pin in this integration. Put \(M_-=M_{k-1},\ N_-=N_{k-1}\) and
\[
                      d=M_k-M_-,\qquad e=N_k-N_- .                  \tag{3}
\]
These functions depend on \(H,K,w,v\). We have \(|M_k|\le1,\ |N_k|\le3/4\), including the initial values. The integrations at \(K_0\) remove the right tree because u and t are invariant in y. Hence \(E M_0(W,K_0)=E N_0(W,K_0)=0\) by the fixed-y centering under \(W\mid H\). Their mean squares need not vanish.

For the local tests write
\[
 \mathsf P=P_{W,V|H,K},\quad
 \mathsf Q=P_{W|H,K}\otimes P_{V|H,K},\quad
 \partial=\mathsf P-\mathsf Q,\qquad
 \Sigma=\sum_{j=1}^{N_X}\sum_{k=1}^{N_Y} E_{H,K}.                   \tag{4}
\]
The expectation uses the **joint** prefix law. The first marginal in \(\mathsf Q\) now includes K. It can differ from \(P_{W|H}\). Both d and e have zero integral over the second marginal for every w. In particular \(\mathsf Q d=\mathsf Q e=0\), and the same holds after multiplying by any function of \(H,K,w\).

Telescoping on the second end and then the first gives
\[
 \begin{split}
 D_n&=\Sigma\,\partial d,\\
 U:=\sum_j E_P u(W,Y)^2
    &=E_P(F^2-F_0^2)-2\Sigma\,\partial e .                          \tag{5}
 \end{split}
\]
Indeed the terminal \(M,N\) at the actual w are u and t. Their initial terms have mean zero. Now use \(E_P F_0=E_Q F\) and \(F_j^2-F_{j-1}^2=u^2+2t\) on that same field. In particular the second line pays the change from the integration used to define \(F_j\) to the actual joint law of X and Y.

### 3. Pay both changes of law

Let
\[
 \begin{split}
 Z_2&=d^2+e^2,\qquad S=\Sigma(\mathsf P+\mathsf Q)Z_2,\qquad a=25/8,\\
 h&=(3M_-+M_k)d+(2a+3N_-+N_k)e .
 \end{split}
\]
Then
\[
 S+\Sigma\,\partial h=a E_P F^2-B,\qquad B\ge0,                    \tag{6}
\]
with explicit subtraction
\[
 B=aE_P F_0^2+
     2\sum_j E_P\!\left[M_0^2+N_0^2+
               (9/16-F_{j-1}^2)u(W,Y)^2\right].                   \tag{7}
\]
For example
\[
 (\mathsf P+\mathsf Q)d^2+\partial[(3M_-+M_k)d]
                     =2\mathsf P(M_k^2-M_-^2)
\]
by (3) and \(\mathsf Q(M_-d)=0\). The same computation holds for N. Sum under the original pair law to get \(2\sum_j E_P[u^2+t^2-M_0^2-N_0^2]\), before adding \(2a\Sigma\partial e\). Use \(t^2=F_{j-1}^2u^2\) and (5). The signed correction in (6) is essential because the right increments are evaluated at the jointly distributed W.

### 4. One signed local test

Choose \(\lambda=2/25,\quad L=d-\lambda h\). Keep the sign across all prefix pairs by setting
\[
 \begin{split}
 \mathcal T&=\Sigma\big[\partial L-\lambda(\mathsf P+\mathsf Q)Z_2\big]\\
  &=\Sigma\,\mathsf P\left[
      (1-4\lambda M_-)d-\lambda(2a+4N_-)e-2\lambda Z_2\right].
 \end{split}                                                       \tag{8}
\]
The second line needs only the actual new pair for the outer integral. The conditional functions in it are still those of §2. Expanding h and using the second-marginal centering proves the equality. The identity (6) gives
\[
       D_n-\lambda a E_P F^2=\mathcal T-\lambda B .                 \tag{9}
\]
Since \(\lambda a=1/4\), (2) now yields
\[
         \boxed{p_nG\le\frac{283}{220}\Delta_n+
                          \frac{64}{55}(\mathcal T-\lambda B).}    \tag{10}
\]
One may drop B for a sufficient test. One may also average the right side over legitimate orders, including interchanging the ends and reversing the roles of the two filters. Use the same F with its arguments correspondingly interchanged. The quantity on the left of (9) is independent of the order. Thus two orders cannot give opposite total answers after all the corrections. Their local contributions and discarded B can differ. A reversed chord list with missing square edges would require a separate justification.

For a positive sufficient estimate define
\[
 \mathcal R=\Sigma
  \frac{[(\partial L)_+]^2}{(\mathsf P+\mathsf Q)L^2},              \tag{11}
\]
using zero when the denominator vanishes. One can center L by its mean under \((\mathsf P+\mathsf Q)/2\) in the denominator for a **larger** sufficient price. The integral \(\partial L\) already ignores all row and column terms. By the bounds on M and N,
\[
 L^2\le\left[(1+4\lambda)^2+
                \lambda^2(2a+3)^2\right]Z_2=(229/100) Z_2 .
\]
At each prefix, bound \(\partial L\) by the square root of the product of its price in (11) and \((229/100)(\mathsf P+\mathsf Q)Z_2\). Completing the square against the subtraction in (8) gives \(\mathcal T\le[229/(400\lambda)]\mathcal R\). This proves (1). One may use (8) on some position pairs and the positive estimate on the others. The direction L is fixed by the original end test and laws, with no optimization over all functions of the two squares.

### 5. The remaining size and a check

A sufficient allocation for \(\epsilon=1/150000\) is
\[
             \Delta_n\le10^{-6},\qquad \mathcal R\le2\cdot10^{-7}.
\]
Indeed the right side of (1) is less than \((2\epsilon-\epsilon^2)/4\), and \(p_n\ge1/4\). Hence \(G\le2\epsilon-\epsilon^2\) and SEED4 (2)–(3) give the first-mask mean-loss test. At the SEED42b §1 schedule the clipping allowance eventually holds under the stated SEED10 inputs as \(s,\beta\to\infty\).

Dropping the direction restriction in (11) gives at most
\[
 \mathcal R\le\Sigma\int\frac{(d\mathsf P-d\mathsf Q)^2}
                                  {d\mathsf P+d\mathsf Q}
         \le 2\Sigma D_{\rm KL}(\mathsf P\Vert\mathsf Q)
         =2 I(X;Y).                                                \tag{12}
\]
Use Cauchy–Schwarz, the pointwise comparison to twice the squared difference of square roots, Jensen for the affinity, and the mutual information chain rule first for the left positions, then for the right at fixed H. Tree terms vanish by the gauge independence above. The subextensive SEED10 bound on this last quantity can still exceed an absolute target.

For a separating probability control let a common symbol be zero with probability \(1-\rho\), and otherwise uniform on \(2^m\) other symbols. Both ends read the symbol and it is also the middle. Use one position on each end with no tree, and thresholds at least \(2^m/\rho\) for \(0<\rho<1/2\), with integer product n. Then \(b=r\), the reciprocal symbol probability on the diagonal and zero elsewhere. The single term in (11) costs at most the triangular integral in (12), itself bounded by \(2(1-\sum p_i^2)\le4\rho\) since the diagonal law has masses \(p_i\) and the independent law masses \(p_i p_j\). But \(I(X;Y)\ge\rho m\log 2\). Taking \(\rho=m^{-1/2}\) makes the restricted price vanish while information diverges. This uses a growing alphabet in a single position and illustrates the cost of the entropy comparison only. For a separate sign check take a middle of two independent fair bits, and let each end read one different bit. For thresholds at least two the hit kernel is constant. Both arms read their respective bits perfectly, all the increments in (3) vanish, and \(G=0\). Neither control uses Wilson dynamics.

## Not done / not checked

**GAP:** A physical bound on (8) or (11) is open. There is no assertion that the \(O(s^6)\) pair contributions are individually small enough. The order for the same issued family is \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at fixed physical length, cutoff first at fixed outer index and then the same outer returns. The other masks, native matching and the continuum gap remain open.

## Resume here

The new links underlying W and V have no shared plaquette. Conditional on the remaining field they therefore have independent one-link Wilson laws in their two current frames. Retain the sign of the covariance of these two conditional kernels against L, and pay the quadratic subtraction under the same two laws. A uniform absolute error for this calculation would isolate which parts of the staple dependence must decay.
