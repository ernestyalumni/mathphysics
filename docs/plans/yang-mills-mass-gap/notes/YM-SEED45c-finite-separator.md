# YM-SEED45c. A finite separator with no bare-coupling factor in its alphabet

## Result

Let Z be the actual middle skin of SEED45, with m links and cycle rank r. For \(0<\rho<1,\ \beta\ge1\) there is a single randomized channel from Z to a finite symbol T such that
\[
 \boxed{\quad I(X;Y\mid T)\le\rho,\qquad
  |\mathcal T_{\rm alphabet}|\le1+
        \left[C(m/\rho)^{3/4}\log^3(2m/\rho)\right]^r .\quad}        \tag{1}
\]
C is absolute. A successful symbol is one index per fresh square. The extra symbol is failure, included in the information price. The node locations and the channel probabilities do depend on the coupling. The count does not.

The construction starts with the heat time paid by SEED45b. It uses small positive quadrature rules for translates of the heat density, in a frame where a Wilson concentration estimate controls the number of retained nodes. The same channel works in the signed bound and in the original Gram bound of SEED45. It is chosen before seeing the endpoint prefixes.

## Labels

**Conjectured** pending independent review. **Source-claims** for the square order, one-face estimate and SEED45–45b. SEED37 uses positive quaternion cubature on the full field, and SEED43c uses a tree to count concentrated endpoint cells. An author-side reader suggested random rotations of a discrete heat rule and checked the local analytic approximation. A second checked the posterior and failure calculation and suggested a Wilson reference on the squares. Here only the middle observation is discretized. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED37-cubature SEED43c-detection SEED45-separator SEED45b-heat-separator
do
    git show e2184942c:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A local positive rule for all heat centers

On the unit three-sphere group take the heat kernel \(k_t\) of \(\Delta/2\) against probability Haar, \(0<t\le1\). For any integer \(q\ge4\) there is a positive probability rule \((x_i,b_i)\) with
\[
 \left|\sum_i b_i k_t(gx_i h^{-1})-1\right|\le C_1 2^{-q}
                  \qquad(g,h\in SU(2)).                            \tag{2}
\]
In every geodesic ball of radius R the number of nodes, also after a common rotation, is at most
\[
             C_2 q^3(1+R/a)^3,\qquad a=c\min(1,\sqrt{q t})          \tag{3}
\]
for absolute constants \(C_1,C_2\) and fixed sufficiently small \(c>0\).

Here are the analytic details. Use the three right-invariant unit frame derivatives \(D_i\). Write \(P_t\) for heat. Commutation with the derivatives and Jensen give, for smooth f,
\[
 P_t f^2-(P_t f)^2
    =\int_0^t P_{t-u}|\nabla P_u f|^2\,du\ge t|\nabla P_t f|^2 .
\]
Thus \(\|D_i P_t\|_{\infty\to\infty}\le1/\sqrt t\). For any ordered word I of length n at least one, split the heat into n equal pieces and commute each derivative with heat, preserving the order among derivatives. Applying the bound to each piece gives
\[
            \|D_I k_t\|_1\le(n/t)^{n/2}.                           \tag{4}
\]
Indeed the derivative of \(P_t f(x)=\int k_t(xy^{-1})f(y)\,dy\) acts on the first factor, and the operator norm bounds its absolute integral by duality. The same estimate holds for translated kernels, using the group invariance of heat and the centrality of \(k_t\).

Take an a-separated maximal net, with Voronoi cells of radii at most a. For each center y, write \(x=\exp(U)y\) in its cell, with \(|U|\le a\). Use nodes in its closure to integrate polynomials in U through degree \(q-1\) exactly for that cell. The normalized moment vector is in the convex hull of the evaluations on the compact closure. Eliminating an affine dependence from any longer convex combination gives at most \(\binom{q+2}{3}\) nodes because the constant is included. Multiply by the cell measure and omit zero weights. Packing disjoint balls of radius \(a/2\) gives (3), since any contributing center lies within \(R+a\) of the specified ball center.

For clarity, for any smooth function h the net satisfies
\[
 \sum_y |\mathrm{cell}_y|\sup_{B(y,a)} |h|
      \le C_3\sum_{l=0}^3 a^l\sum_{|J|=l}\|D_J h\|_1 .             \tag{5}
\]
Use a coordinate cube of side \(4a\) centered at zero in the above chart. In one dimension the supremum is bounded by the interval mean of the absolute value plus the integral of the absolute derivative. Iterate in the three variables. After multiplication by a cell volume \(O(a^3)\), each mixed coordinate derivative of order l has coefficient \(O(a^l)\). The charts have uniformly bounded volume distortion and their derivatives through order three are bounded combinations of frame derivatives of the same or lower orders. Lower orders are absorbed since \(a\le1\). The enlarged boxes have bounded overlap by packing. This proves (5).

For \(f(x)=k_t(gxh^{-1})\) expand \(f(\exp(\tau U)y)\) through degree \(q-1\) at \(\tau=0\) and set \(\tau=1\). The Taylor terms are polynomials in U. The remainder is bounded by
\[
           \frac{a^q}{q!}\sum_{|I|=q}\sup_{B(y,a)}|D_I f| .
\]
Positivity bounds the total quadrature error by twice the sum of these bounds weighted by the cell masses. By (4)–(5) it is at most
\[
 C_4\frac{(3a)^q}{q!}
      \sum_{l=0}^3(3a)^l\left(\frac{q+l}{t}\right)^{(q+l)/2}
 \le C_5(1+q)^3(3\mathrm e c)^q .
\]
Use \(a\le c\sqrt{qt}\), \(q!\ge(q/\mathrm e)^q\) and bounded \((1+l/q)^{(q+l)/2}\) for the four l. Choosing c sufficiently small, in particular \(3\mathrm e c\le1/4\), proves (2). The constants do not depend on the heat time.

### 2. The noisy square coordinates

Use positive links on the boundary anchors at layers \(0,\lfloor s/4\rfloor,s\) for \(X,Z,Y\), on the unselected periodic pure SU(2) Wilson field of SEED45, \(s\ge8\). Set
\[
               t=\frac1\beta\sqrt{\frac{\rho}{135m}} .
\]
Write \(T_t\) for all m noised middle links. They are conditionally independent given Z with the indicated group heat translates. Gauge the tree of SEED6 §6 to the identity with root frame fixed, moving the tree to the start of the order. Use the r oriented fresh square matrices \(w_1,\ldots,w_r\) in that frame. At each step the other three links are already present, so the new matrix is a Haar isometry of the new link given the tree and preceding chords. The full tree and the list w recover \(T_t\). The same coordinate change on raw Haar links has product probability Haar as image.

Middle site gauges leave both endpoints fixed. The noisy joint law has this symmetry since heat commutes with link translations. The subgroup with root gauge identity acts transitively on tree assignments and preserves the tree-framed w. Averaging that subgroup makes the tree product Haar independently of \((X,Y,w)\). Consequently
\[
                    I(X;Y\mid w)=I(X;Y\mid T_t)\le\rho/2            \tag{6}
\]
by SEED45b. The tree need not be independent after fixing the raw Z.

Let \(k(w\mid Z)\) be the density of this noisy square list given Z. **Before** integrating out the noisy tree and at fixed Z it is a sequential product of r heat translates, one per square, with centers depending on the tree, Z and earlier w values. Indeed the raw chord noises are independent and translations and inversion preserve the heat family. The actual k integrates this product against the noisy tree given Z. In particular any product quadrature from (2) sums k to at most \((1+\delta)^r\) if \(C_1 2^{-q}\le\delta\). Sum the last variable first, then iterate with positive weights before integrating the tree.

### 3. A finite reading channel

Take
\[
 p_*=(\rho/(80m))^2,\quad \delta=p_* /(2m),\quad
 B=\log(1048m/p_*),\quad
 q=\max\{4,\lceil\log_2(\max(1,C_1)/\delta)\rceil\}.
\]
Choose independent Haar rotations \(g_1,\ldots,g_r\) for the **design**. At each position retain only nodes \(w_j=g_jx_{i_j}\) satisfying
\[
                       |w_j-{\bf1}|\le10\sqrt{B/\beta}              \tag{7}
\]
in Euclidean chord distance. For a retained index tuple use the output probability conditional on the raw separator
\[
          \Pr(T=i\mid Z,g)=(1+\delta)^{-r}
                          \Big(\prod_j b_{i_j}\Big) k(w\mid Z).       \tag{8}
\]
All remaining mass produces a single failure symbol. Section 2 proves this is a probability channel for every design. It uses neither endpoint nor a position pair of SEED44.

At a fixed successful design and index the posterior of the field is the ordinary posterior given the continuous noisy w at those nodes. This follows because the factor in (8) outside k is independent of the field. Averaging over the rotations and summing the successful indices restores exactly \((1+\delta)^{-r}\) times the continuous w law restricted by (7). For each index tuple the rotated nodes are independent Haar, and the weights before retention sum to one. Thus the mean success contribution to \(I(X;Y\mid T,g)\), with success **probabilities included**, is at most (6). The discarded portion of that information is nonnegative.

To bound the mean failure probability p, let \(U_t\) be a single heat increment from identity and \(D=|U_t-{\bf1}|^2\). The generator on the sphere gives
\[
  (\Delta/2)D^k=k(2k+1)D^{k-1}-k(k+2)D^k/2 .
\]
Integration from zero and induction bound \(E D^k\) by \(t^k\prod_{j=1}^k(2j+1)\). The exponential series then gives \(E\exp[D/(4t)]\le2^{3/2}\). The distance of a noisy square from identity is at most the original face distance plus four link noise distances, by bi-invariance. The tree frame conjugation preserves that distance. For the original face, \(E\exp[\beta|U_p-{\bf1}|^2/4]\le512\) by SEED4 (6). Since \(t\le1/\beta\), the chance of failing (7) on a given square is at most \((512+4\cdot2^{3/2})e^{-B}<524e^{-B}\). Therefore
\[
        p\le 1-(1+\delta)^{-r}+524r e^{-B}\le p_* .                \tag{9}
\]
This is averaged over the design. No uniform typicality claim at fixed pins is needed.

### 4. Pay the failed posterior

Failure can depend strongly on the field. Write \(\pi\) for the **raw** Z marginal, \(\mu\) for the X marginal and \(E\) for the joint expectation including the design and channel. Put \(U=\log(dP_{Z\mid X}/d\pi)(Z)\). If p is positive, the failure contribution satisfies
\[
 \int \Pr(\mathrm{fail}\mid g)\,I(X;Y\mid \mathrm{fail},g)\,dg
              \le E[1_{\rm fail} U] .                             \tag{10}
\]
Indeed \(X\perp Y\mid Z\) still holds after conditioning on the design and failure. Use data processing through Z and compare the conditional X law at Z to \(\mu\). This costs the failed conditional information with Z plus the divergence of the failed X marginal to \(\mu\). The likelihood of X given Z is unchanged by the design and channel. Bayes gives the stated U. If \(p=0\) the cost is zero.

Use the **unnoised** tree and square coordinates of Z in this calculation. The conditional density of Z given X is bounded relative to product Haar by
\[
                          (400\beta^{3/2})^r .
\]
The tree is independent Haar at X. After that each new square has a conditional density bounded by \(16e^{1/2}(6\beta)^{3/2}\) by the single-link argument of SEED6, which also holds for mixtures with earlier pins. Use a reference probability R with independent Haar tree and square densities
\(e^{-\beta P_j/2}/J(\beta/2)\), where \(P_j=1-\operatorname{Re} w_j\) now uses the corresponding **raw** face in its tree frame and \(J\) is the one-link Haar integral of this numerator. By SEED4 §3, \(J(\beta/2)\le12\beta^{-3/2}\), using \(J\le1\) for \(1\le\beta<2\). Thus
\[
 U\le r\log4800+\frac{\beta}{2}\sum_j P_j+\log(dR/d\pi)(Z).
\]
Conditional Jensen on failure bounds the expectation of each \(\beta P_j/2\) there by \(\log(512/p)\) using the original one-face moment. The final log has failed expectation at most \(\log(1/p)\) since \(E(dR/d\pi)(Z)=1\). No independence of actual Wilson squares enters. Consequently (10) is at most
\[
 p\,[r\log4800+r\log(512/p)+\log(1/p)]
 \le20m p(1+\log(1/p))\le40m\sqrt p\le\rho/2 .                     \tag{11}
\]
The last steps use (9) and \(p(1+\log(1/p))\le2\sqrt p\). This pays the failure label even if it concentrates on rare events shared by the two ends.

### 5. Count and use the symbols

Combining (6), (8) and (11), the average over designs of the information for the finite reading is at most \(\rho\). Thus at least one fixed design gives the required bound. This selects a single set of rotations at the regulator, before either endpoint is revealed. It does not require finding a good rotation separately at each prefix. Alternatively one can average the signed comparisons of SEED45 over the public designs, with (11) included, if a fixed alphabet without public randomness is unnecessary.

The points in (7) are in a geodesic ball of radius at most \(5\pi\sqrt{B/\beta}\) since geodesic angle is at most \(\pi/2\) times chord length. By (3), using the whole sphere count if \(qt\ge1\), the number per square is bounded by
\[
        C_6\left[q^3+\left(\frac{q B}{\beta t}\right)^{3/2}\right]
              \le C_7 (m/\rho)^{3/4}\log^3(2m/\rho).
\]
Here \(B,q=O(\log(2m/\rho))\) and \((\beta t)^{-1}=\sqrt{135m/\rho}\). This proves (1), counting the failure symbol only once.

For the first mask one can now use the finite posterior sum over this T in SEED45 (2)–(6). For instance with \(\epsilon=1/150000,\ \theta=0\), a sufficient allocation is
\[
     \rho=10^{-8},\qquad \eta=10^{-7},\qquad
     \Delta_n\le10^{-6},\qquad \mathcal B_T(0)\le10^{-6}.
\]
Indeed \((283/220)10^{-6}+(64/55)(10^{-6}+10^{-7}+19\cdot10^{-8})\) is below \((2\epsilon-\epsilon^2)/4\). The inequality for \(\mathcal B_T(0)\) is **unproved**. It must use the same design as the information budget, or both bounds must hold in the corresponding averaged comparison. The two conditional means at each successful value use the joint prefix posterior. The contribution of the failure value to the coarse covariance in SEED45 must also be included.

### 6. Preserve the signed comparison on average

For a design g let \(T_g\) be the whole finite reading including failure. For any channel S denote by \(\mathcal T_0[S](\theta)\) the exact signed expression of SEED45 (4), and by \(\mathsf P_0[S]\) its product mixture at a fixed pair of prefixes. Then
\[
 \boxed{\left|E_g\mathcal T_0[T_g](\theta)-
                  \mathcal T_0[T_t](\theta)\right|\le \rho^2/25}
                      \qquad(\theta=0,\ 1/2).                     \tag{12}
\]
The average uses independent rotations for the positions of the common middle reading, with the same design on the entire array of endpoint pairs. This compares the projected signed terms themselves.

To see this, condition on the actual H,K. The successful part of \(E_g\mathsf P_0[T_g]\) is a submeasure of \(\mathsf P_0[T_t]\). Indeed at a fixed successful index the **two** conditional marginals are precisely those at its continuous w given both prefixes. The posterior weight of the pair is linear in the index probability, so the rotation identity after (8) applies once, even though two conditional means are multiplied. The continuous noisy tree is immaterial by §2 since H,K are endpoint functions. The submeasure uses the factor \((1+\delta)^{-r}\) on the retained domain. Its missing mass is \(p_{H,K}=\Pr(\mathrm{fail}\mid H,K)\) averaged over the design. The averaged failure mixture has exactly that mass. The difference therefore has absolute integral at most \(2p_{H,K}\).

The common \(\mathsf Q\) drops out of the comparison. The tested function \(L-\theta\lambda Z_2\) has absolute value at most \(9/2\). Each prefix pair therefore costs at most \(9p_{H,K}\). With \(b=s+2\lfloor s/4\rfloor\) the exact middle count is \(m=32[(b-1)^3+(b-1)]\ge32s^3\). Hence \(N_XN_Y\le(32s^3)(864s^3)\le27m^2\), and the absolute total costs at most \(243m^2p_*\le\rho^2/25\).

In particular some fixed design satisfies the **combined** bound
\[
  \mathcal T_0[T_g](\theta)+cI(X;Y\mid T_g)
   \le \mathcal T_0[T_t](\theta)+\rho^2/25+c\rho
\]
for either prescribed choice of \((\theta,c)\) in SEED45. This follows by averaging the left side. Such a design need not minimize the information alone. No independent choice of rotations for the two factors of a conditional product would justify (12).

## Not done / not checked

**GAP:** The retained signed covariance is open. Existence of a design small in conditional information does not show it has small retained prediction. The total alphabet can be exponential in \(m\log(2m/\rho)\). The degree count is per square. It gives neither a practical contraction nor a supply of independent pinned samples. The result applies at fixed physical length with \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at fixed issued index, then the same outer returns. It proves no other mask estimate or continuum gap.

## Resume here

In the design-averaged comparison, the successful conditional law is exactly the continuous heat law restricted to the observed cap. Estimate the signed overlap of the two conditional means propagated to this noisy skin. A small residual information alone can coexist with nearly perfect retained prediction.
