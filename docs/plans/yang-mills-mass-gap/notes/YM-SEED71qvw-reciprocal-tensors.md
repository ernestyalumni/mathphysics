# YM-SEED71qvw. A five-copy tensor upper bound for all eight conditional comparisons

## Result

Use the periodic SU(2) Wilson lattice on \((4s,8s,8s,8s)\) of SEED2, with \(s\ge8\) and any finite \(\beta\ge0\). For each mask let \(P,X,D\) denote respectively its raw earlier-neighbor links, the raw target cell and the raw distance-two cell shell. Write \(Z_0\) for the Wilson partition integral with probability Haar. Compare the true joint law of \((P,X,D)\) with the law having the same \((P,D)\) marginal and the true kernel \(X\mid P\). Let \(u\) be half the triangular discrimination between these two probability laws. It upper bounds the mean affinity loss in SEED2 (3).

For any precision \(0<\epsilon\le1/2\) there is a finite tensor contraction on a positive link alphabet of size
\[
       O\!\left(((1+\beta)\log(2s/\epsilon))^3\right)               \tag{1}
\]
per link. It gives a partition sum \(Z_0^{\rm grid}>0\) and two forms \(B(h),G(h,h)\) on any real trial tensor h on at most \(C s^3\) interface links. For every h,
\[
 \boxed{\displaystyle
     u\le 1-\frac{2}{Z_0^{\rm grid}}\big[2B(h)-G(h,h)\big]
                                                       +\epsilon .} \tag{2}
\]
The forms use at most **five** copies of hidden variables at a shared raw reading. The best right side over all h differs from u by at most \(2\epsilon\). An analogous three-copy test gives (2) for the actual squared sign prediction \(E[E(S\mid B_{\rm chart},D)^2]\) in the one-bit masks of SEED71c.

In particular for all eight masks, a sufficient test is
\[
           2[2B(h)-G(h,h)]\ge
              (1-1/150000+\epsilon) Z_0^{\rm grid} .                \tag{3}
\]
It uses \(\epsilon<1/150000\) and can use different h for different masks. This tests one scalar inequality between finite tensor contractions without dividing by a rare pin probability. It is enough by the affinity route of SEED2. No trial meeting (3) on the physical family is established.

## Labels

**Conjectured** pending independent review. **Source-claims** for the physical mask implication, chart, and cell quadrature. The PI suggested the scale-free positive test, the analytic error relative to local mass, and the complementary lower bound in §6. Exact arithmetic on paper. No numerical contraction or complexity claim for arbitrary trial tensors.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED4-first-mask SEED71-actual-pins SEED71c-sign SEED71g-row-tests SEED71qvt-annular-twist
do
    git show 1f73c6604:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The entire mask

Let a be the **unnormalized** marginal density for \(P,X,D\), and b,c,d the corresponding marginal densities for \((P,X),(P,D),P\). All are relative to product Haar and integrate to \(Z_0\) when lifted to the full reading. In particular d is a function of the pins, with d constant in the empty mask. All are strictly positive. The two normalized laws have densities
\[
                        p=a/Z_0,\qquad q=bc/(d Z_0).
\]
Here and below integrals of lifted densities are over all the exposed coordinates. Then
\[
 u=\frac12\int\frac{(p-q)^2}{p+q}
             =1-\frac2{Z_0}\int\frac{abc}{ad+bc}.                 \tag{4}
\]
The isolated inverse of d has canceled exactly. Since
\[
 \tfrac12(\sqrt p-\sqrt q)^2
       \le \tfrac12(p-q)^2/(p+q)
       \le(\sqrt p-\sqrt q)^2 ,
\]
the mean conditional loss \(1-\operatorname{Aff}\) lies in \([u/2,u]\). Indeed p and q have identical \((P,D)\) marginals. Thus (3) for all the masks implies a whole-split affinity loss at most \(4\cdot512/150000\le1/73\) by SEED2 (3). The kernels use the true \(X\mid P\), regardless of how the trial tensors h are chosen to certify the bounds.

For comparison with SEED4 §1, let \(G_{\rm fork}\) average the same half triangular discrimination between \(p(X\mid P,D)\) and \(p(X\mid P,D')\) for two independent draws at the same P. Then \(u\le G_{\rm fork}\le 2u\). The lower inequality follows by joint convexity averaging the second draw. For the upper, the squared \(L^2(dt)\) distance between \(x e^{-tx}\) and \(y e^{-ty}\) on \(t\ge0\) is \((x-y)^2/[2(x+y)]\) for nonnegative scalar densities x and y. The expected squared distance between independent copies of a Hilbert-space vector equals twice its variance, at most twice its mean squared distance to the embedding of the mean density. Apply this at each X and P, then integrate. The physical threshold above uses u directly.

### 2. The single sign

For this part expose the raw array \(x=(P,G,D)\) with the boundary graph G of SEED71 instead of X. Use a for its unnormalized marginal, and \(a'(x)=a(Tx)\) with T restricted to the exposed links from SEED71qvt. On these links T is the single prescribed center step on G. It leaves P and D fixed. Put \(B_{\rm chart}=(P,W,[K])\) with \(K=S\kappa([K])\).

The ratio \(a'/a\) is a function of \((B_{\rm chart},D,S)\). Indeed at fixed full signed chart the lifts of G are transitive under site rotations equal to identity at every contact by SEED71 §4. Extend them by identity outside the free G vertices, which do not meet D. They preserve the Haar integral defining a by an interior change of variables and commute with the center signs of T. Hence both a and \(a'\) are constant over these lifts. By change of variables and (3) of SEED71qvt the ratio is \((1-S m)/(1+S m)\), \(m=E[S\mid B_{\rm chart},D]\). Therefore
\[
 u=E m^2=\frac1{2 Z_0}\int\frac{(a-a')^2}{a+a'}
                     =1-\frac2{Z_0}\int\frac{aa'}{a+a'}.           \tag{5}
\]
The first equality after \(E m^2\) uses \(S m=(a-a')/(a+a')\) and symmetrizes the integral by T. This argument precedes any discretization. The grid will integrate the rational expression. It need not retain the continuous site group or correctly disintegrate a discretized chart.

For consistency, distinguish the whole-mask value \(u_{\rm all}\) of (4) from \(u_{\rm bit}\) of (5). For these three masks
\[
                         u_{\rm all}\ge u_{\rm bit}/4 .
\]
Indeed project to the bit and \(z=(B_{\rm chart},D)\). Under q of §1 the bit is fair given z, by the center reversal of SEED71c at fixed pins and independence from D conditional on P. The z marginals may differ. In the triangular dual of §6 with integrals in place of grid sums, take \(f=\alpha S+\gamma\), with \(\alpha=m(z)/2\), \(r=\sqrt{1-\alpha^2}\), \(\gamma=r-1\). Under q the conditional mean of \(f+f^2/2\) is zero. Under p the mean of \(f-f^2/2\) at z is \(\alpha m(1-\gamma)+2\gamma=m^2(1+r-r^2)/(2(1+r))\ge m^2/4\). This proves the comparison under the original law.

### 3. Removing pure exposed factors

For (4) write the exposed-only plaquette weight as \(w=w_P w_X w_D\), where the three factors are the products for faces wholly in P, faces in \(P\cup X\) touching X, and faces in \(P\cup D\) touching D respectively. No face touches both X and D by cell separation. Use the same centered or uncentered Wilson convention throughout. Write
\[
       a=w A,\quad b=w_P w_X B_1,\quad
       c=w_P w_D C_1,\quad d=w_P D_1 .
\]
Each capital is the corresponding hidden integral retaining only faces with at least one integrated link. For example the X links are integrated in \(C_1,D_1\). It follows that
\[
        \frac{abc}{ad+bc}=w\,\frac{M}{N},\qquad
        M=A B_1 C_1,\qquad N=A D_1+B_1 C_1 .                     \tag{6}
\]
Each dependence of the four capitals on an exposed link is through a face meeting its complement for that integral. Such a face crosses a cell interface, since each exposed set in its integral is a union of full anchor cells. There are a fixed number of cells, each with \(O(s^3)\) anchors within one step of its boundary. Thus all four dependencies together use at most \(C s^3\) exposed links.

For (5) take w to be the product of all faces wholly exposed at \(P,G,D\). It is unchanged by T. Any such face with a negated j link must also use a second j link at the same step. The second cannot be in P at that step and cannot be in D within one anchor step of G. Hence it too belongs to G and changes sign. With \(a=w A,\ a'=w A'\) we have
\[
                \frac{aa'}{a+a'}=w\,\frac{M}{N},\qquad
                 M=A A',\qquad N=A+A'.                           \tag{7}
\]
In addition to the cell boundaries there are just \(O(s^3)\) G links and their neighboring faces. The same interface bound holds.

In both cases let \(\mathcal I\) be the indicated union of exposed links. We retain the weight w in the final integration even though the reciprocal trial needs only \(\mathcal I\). In the exact integral, \(Z_0=\int w A\). All factorizations (6)–(7) are algebraic and persist under positive product quadrature for the integrated links.

### 4. One positive grid, chosen before the trial

Here is a uniform comparison with a finite alphabet. Use the positive formulas of SEED71g §4 on angular cells of chord diameter at most \(1/[192(1+\beta)]\), using \(d_0+1\) nodes per angle in each cell. Thus there are \(O(((1+\beta)(d_0+1))^3)\) nodes per link. The rule is exact for the restriction of every polynomial of degree at most \(d_0\) to a cell, integrated over that cell. In fact in the coordinates
\[
   v=(\cos x,\sin x\cos y,\sin x\sin y\cos z,\sin x\sin y\sin z)
\]
take short equal subdivisions per angle. Use normalized Haar factors proportional to \(\sin^2 x,\sin y,1\) respectively. Each ambient polynomial has angular frequencies at most \(d_0\) per angle. Translation by the interval midpoint and tangent half-angle substitution give a polynomial of degree at most \(2d_0\) divided by \((1+r^2)^{d_0}\) in each new coordinate r. The positive Gaussian rule for the interval measure divided by this denominator, reweighted at the nodes, gives the claimed rule. Use the same nodes on every link. Product quadrature has positive weights summing to one.

Fix all but one of the exposed links and integrate out the hidden links by any fixed positive product measure. As functions of the remaining quaternion v, each of \(a,b,c,d\) or \(a,a'\) is a positive mixture of \(e^{b'\cdot v}\) with \(|b'|\le6\beta\). Indeed each incident face reads v or its inverse once, the real part is linear in its four coordinates, and at most six faces meet a link. Omitted coordinates can be treated as constant functions. Reversing its center sign has the same bound. Products of at most three such functions, or positive sums of such products, have the same representation with bound \(18\beta\).

On a cell let \(v_0\) be its center point and \(\Delta\) its chord diameter. Write \(v=v_0+w'\). For any such product or sum f, the series
\[
              \frac{f(v_0+t w')}{f(v_0)}=1+U(t)
\]
satisfies \(\sum_{n\ge1}2^n |[t^n]U|\le e^{36\beta\Delta}-1<1/4\). This follows by averaging the exponential series with positive weights at the center. The series norm is submultiplicative, so the reciprocal has norm at most \(4/3\) by geometric expansion. For f itself or the quotient of two such functions the normalized series has norm at most 2. Each order n term is an ambient homogeneous polynomial of degree n in \(w'\). Hence for the actual integrands in (4) and (5), and also for a alone, the degree-\(d_0\) approximation has absolute error at most \(2^{1-d_0}\) times the integrand at the cell center. The same integrand is at least \(e^{-36\beta\Delta}\) times its center value throughout the cell. Exact polynomial integration and positivity bound the one-link relative integration error by
\[
                         \delta=8\cdot 2^{-d_0}.                    \tag{8}
\]
This argument also covers a link inside a hidden-field integral with all its other links held fixed, where only a single exponential is needed. No inverse of the smallest conditional density enters (8).

Take \(n_e=4(4s)(8s)^3\), the total number of links. Choose \(d_0\) so \(\delta\le\epsilon/(100 n_e)\), proving (1). First replace the hidden integrals of each marginal by their product rules, one variable at a time. The bound is uniform with every previously replaced variable fixed, so at every exposed x each marginal changes by a factor in \(\exp(\pm 2 n_e\delta)\), where this notation denotes the interval between the two exponentials. The rational integrand in (4) changes by at most \(\exp(\pm10 n_e\delta)\), using three factors above and two below with positive addition. The bound covers (5) as well. Now integrate the exposed links by the same grid one at a time. At this stage the pointwise mixtures from the discrete hidden integrations still satisfy (8). Each replacement is estimated before summing over the other exposed links. This costs a further factor in \(\exp(\pm 2 n_e\delta)\).

Write \(\langle\cdot\rangle\) for the product rule on exposed variables with all hidden sums already evaluated using their own copies. Reuse the letters \(A,M,N,w\) for these discrete functions. With \(Z_0^{\rm grid}=\langle w A\rangle\), put
\[
                u_{\rm grid}=1-\frac{2\langle w M/N\rangle}
                                          {Z_0^{\rm grid}} .
\]
The partition changes by at most \(\exp(\pm 4 n_e\delta)\). The exact subtracted fraction in (4) or (5) belongs to \([0,1]\), so
\[
               |u-u_{\rm grid}|\le e^{16 n_e\delta}-1
                                                        \le\epsilon . \tag{9}
\]
As a standing convention for both formulas include each node and its antipode with half weights independently per link. The transformed rule has the same one-link bound by applying it to the reflected integrand. With this convention \(u_{\rm grid}\in[0,1]\) exactly, by the same probability calculation for (4) or by symmetrizing (5) on the grid. No gauge invariance of the grid is required.

### 5. Certified upper and finite tensor form

For any real h on the exposed interface alphabet, define
\[
         B(h)=\langle w M h\rangle,\qquad
         G(h_1,h_2)=\langle w M N h_1 h_2\rangle .
\]
The error identity is
\[
  1-\frac{2[2B(h)-G(h,h)]}{Z_0^{\rm grid}}-u_{\rm grid}
            =\frac{2}{Z_0^{\rm grid}}\left\langle
                       \frac{w M}{N}(1-N h)^2\right\rangle .       \tag{10}
\]
This proves (2) by (9). It also gives equality to \(u_{\rm grid}\) in the unrestricted trial space at \(h=1/N\). The best right side in (2) lies between u and \(u+2\epsilon\). The analysis of the grid has been completed before selecting h, so the bound permits a trial optimized on that same grid.

For (6), \(M\) uses three hidden sums, and \(MN=A^2 B_1 C_1 D_1+A B_1^2 C_1^2\) uses five per term. For (7), M uses two and \(MN=A^2 A'+A(A')^2\) uses three per term. Each individual factor is realized by assigning a link variable per edge of that copy, summing integrated coordinates with the positive weights, and attaching a tensor for each retained Wilson face with four link arguments. At common exposed coordinates identify the indices by equality tensors and apply their weights once. A link hidden in another marginal receives a separate integration there. Include w only once. The same interface feeds h or the two copies for G. The resulting finite contractions for B and G contain no division by N. The single partition contraction sums the full field with all weights once.

For a list of trial features \(\phi_i\), form the vector \(b_i=B(\phi_i)\) and matrix \(G_{ij}=G(\phi_i,\phi_j)\). Its null vectors synthesize functions vanishing on the grid because all weights in G are positive. Thus b lies in its range and
\[
       \max_{h\in{\rm span}\{\phi_i\}}(2B(h)-G(h,h))
                            =b^{\mathsf T}G^\dagger b .
\]
An approximate solve can be used by evaluating (2) at its actual coefficients.

For a single nonzero trial, optimizing the scalar multiplier gives
\[
                 u\le 1-\frac{2B(h)^2}{Z_0^{\rm grid}G(h,h)}
                                    +\epsilon,\qquad
           0\le\frac{2B(h)^2}{Z_0^{\rm grid}G(h,h)}\le1.           \tag{11}
\]
The latter follows by Cauchy and \(u_{\rm grid}\ge0\). For a nonnegative tensor description of h with nonnegative local entries, every term in these three contractions is nonnegative. A certified lower bound on B (clipped below at zero) and upper bounds on G and the partition give a safe upper bound on u. For example if these three directed bounds are within relative error r of their respective values, \(0<r\le1/2\), the ratio used is at least \((1-r)^2/(1+r)^2\) times its exact value. The resulting additional error is at most \(4r\). This uses no conditioning bound for a numerical Gram solve.

The precision needed in a nonnegative trial can also be expressed as overlap of two probability densities on the grid. Put
\[
        \mu=\frac{w M/N}{\langle w M/N\rangle},\qquad
        \nu_h=\frac{w M N h^2}{G(h,h)} .
\]
Then for \(h\ge0\),
\[
             \frac{2B(h)^2}{Z_0^{\rm grid}G(h,h)}
                =(1-u_{\rm grid})\operatorname{Aff}(\mu,\nu_h)^2 .
\]
This separates failure of a particular trial from a large grid statistic. At \(\beta=0\) all hidden integrals and w equal one, \(N=2\), and \(h=1/2\) gives ratio one and grid statistic zero for both tests.

### 6. A complementary lower test

For the whole mask take \(p,q\) of §1 under the discrete law. The exact grid statistic is
\[
 u_{\rm grid}=\sup_f\left\langle (p-q)f-\tfrac12(p+q)f^2\right\rangle
\]
by completing the square. Use \(f=D_1 g\), with g a real interface trial and \(D_1\) from (6). Put \(J=A D_1-B_1 C_1\). Then
\[
   u\ \ge\ \frac{\left\langle w[Jg-\tfrac12 D_1 N g^2]\right\rangle}
                    {Z_0^{\rm grid}}-\epsilon.                    \tag{12}
\]
The gap between \(u_{\rm grid}\) and the fraction on the right is exactly
\[
        \frac1{2 Z_0^{\rm grid}}\left\langle
                 w\frac N{D_1}\left(D_1g-\frac JN\right)^2
                                   \right\rangle .
\]
Thus three hidden copies suffice for the whole-mask lower test. Equality at the grid value is possible with an unrestricted interface tensor. A large certified lower result also gives a lower bound at half its value on the true conditional mean affinity loss of §1. This concerns the specific conditional-product trial of that section.

For the single sign, let \(J=A-A'\) in (7). Then
\[
             u\ \ge\ \frac{\langle w(2Jg-N g^2)\rangle}
                                    {2Z_0^{\rm grid}}-\epsilon .
\]
This is the same square completion for the two grid densities \(w A/Z_0^{\rm grid}\) and \(w A'/Z_0^{\rm grid}\). It uses one hidden copy per term. These lower bounds use signed arithmetic. Directed enclosures would need to account for the subtractions.

## Not done / not checked

**GAP:** Although (1) has a small local alphabet on logarithmically running families, h may require a tensor with large internal indices. No bound on those indices, no feasible contraction at physical size and no value meeting (3) are proved. All formulas assume the prescribed quadrature and contractions evaluated exactly or enclosed with their arithmetic errors. A fitted tensor without verified normalization and contraction errors cannot certify the continuum premise. No mass-gap claim follows.

## Resume here

A positive physical certificate can target (11) directly. A trial whose ratio is near one has paid the overlap and its normalization simultaneously by (10). The neighboring unnormalized transfer trace in SEED71qvr does not supply the required lower bound on this ratio.
