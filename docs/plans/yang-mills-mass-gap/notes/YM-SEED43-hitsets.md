# YM-SEED43. A signed middle calculation with a uniform local degree

## Result

The signed overlap of the two Wilson endpoint profiles can be tested by revealing the ordinary middle skin **inside a calculation**, while allowing the final test function to see only the two ends. For each fresh square use a conditional matrix of size
\[
                   O\big(\log^3(s/\eta)\big).
\]
The total omitted signed functional has norm at most \(\eta\) against all end tests bounded by one. This is an absolute error for the whole boundary, uniform in \(\beta\ge1\), with \(0<\eta<1\). It also holds with the conditional density in the matrix estimated from independent conditional readings at the same prefix. There is no lower bound imposed on the probabilities of the prefix or fresh square.

The estimate uses concentration **under the original law** to reduce the domain of integration and a complex Taylor bound on that domain to limit the degree even at large coupling. Section 5 prices the signed hit-set comparison of SEED42b. The retained responses at physical width still need a bound. The matrix dimension here is per prefix. It does not count the number of prefixes or the cost of sampling from an interacting conditional field.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry and ordinary one-face moment in SEED4 and SEED6, and the binary comparison of SEED42–42b. The PI supplied the covariance centering. An author-side reader suggested a separate harmonic treatment using the conditional likelihood divided by the square root of its marginal. Two author-side readers checked the local approximation, the conditional moments and the dual test. Here both profiles use polynomials against normalized Haar on a cap, with a common regularized denominator. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED23b-modes SEED25-cap SEED42-coarse SEED42b-coincidence
do
    git show f65d4a5bf:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The two arms at one true prefix

Take the pure unselected periodic SU(2) Wilson field of SEED42, sides \(4s,8s,8s,8s\), \(s\ge 8,\ \beta\ge1\). Write
\[
 X=S_0,\quad Z=S_{\lfloor s/4\rfloor},\quad Y=S_s,\qquad
 Q=\mu\otimes\nu,\quad r=dP_{XY}/dQ ,
\]
where \(S_j\) reads all links with positive anchors on the boundary of \([-j,s-1+j]^4\), and \(\mu,\pi,\nu\) are the X,Z,Y marginals. The true conditional end densities \(a_z(x),b_z(y)\) of SEED42 (2) satisfy \(r=E_\pi a_z b_z\).

Expose Z in the order of SEED6 §6. In that construction each link adding a vertex belongs to a tree, and each chord closes an elementary square with three previously available links. Move all tree edges to the start, keeping the chord order. The same three links remain available. The tree is independent of either endpoint by vertex gauge averaging, since neither end shares a vertex with this skin. Let N be the number of chords, at most \(108s^3\). For each chord let H denote the full raw middle prefix before it, and w the newly completed oriented plaquette product. Given H this is a Haar-preserving transform of the single new link by translations and possibly inversion. The prefix is available from the original middle configuration and is never added to the end test.

At fixed H put \(\mu_H=P_{X\mid H},\ \nu_H=P_{Y\mid H}\). Use Haar densities \(p,q_x,q'_y\) of w given respectively H alone, \((H,X=x)\), and \((H,Y=y)\). Then
\[
             \int q_x\,d\mu_H=\int q'_y\,d\nu_H=p .
\]
For any bounded end function F,
\[
 \begin{split}
 \int F(r-1)\,dQ
  &=\sum_{j=1}^N E_H\int F(x,y)D_H(x,y)\,d\mu_H(x)d\nu_H(y),\\
 D_H(x,y)&=\int_{SU(2)}
              \frac{(q_x-p)(q'_y-p)}{p}\,dw .                     \tag{1}
 \end{split}
\]
The index j specifies the prefix. Indeed the two conditional density martingales of \(a_Z,b_Z\) in this filtration have initial values one, and their expectations of products telescope by the paired increments. At H the two increments are the current end densities relative to \(\mu,\nu\) times \(q_x/p-1,\ q'_y/p-1\) by Bayes. Integrating the new w against p gives (1). This uses the product of the two **conditional marginals** at H. The original conditional joint law of the ends at an incomplete prefix need not factor. The summation keeps a single F, including its sign, on all prefixes.

### 2. A uniform polynomial price

Put
\[
 \delta=\eta/(32N),\quad L=\log(512/\delta),\quad
 C=\{w:\,1-\operatorname{Re}w\le2L/\beta\},\quad v=|C|_{\rm Haar}.
\]
By SEED4 (6) the mean probability of \(w\notin C\) is at most \(\delta\) for each of the prescribed squares. This is unconditional, after integration of H. The absolute cost of dropping that part of (1) for \(|F|\le1\) is at most \(4\delta\) per position, since \(\int|q_x-p|\,d\mu_H\le2p\) and likewise on the other side.

On C use the probability measure \(\sigma=dw/v\). In the rest of the calculation on C use \(p,q_x,q'_y\) for the **subdensities** relative to \(\sigma\), obtained by multiplying the previous densities by v. They still satisfy the two marginal identities and (1) restricted to C with \(d\sigma\). They have not been normalized conditionally on landing in C.

Let \(P_D\) denote the orthogonal projection on degree at most D in the four real quaternion coordinates restricted to C. Set
\[
     H_* =4096 L^{3/2},\qquad
     D=\left\lceil\frac{72L+\log(2H_*/\delta)}{\log 2}\right\rceil,
     \qquad d=\sum_{l=0}^D(l+1)^2 .                              \tag{2}
\]
For **every** one of the subdensities u, at every actual history where defined,
\[
                 \|u\|_\infty\le H_*,\qquad
                 \|u-P_Du\|_{L^2(\sigma)}\le\delta/2.              \tag{3}
\]
The dimension is d by the spherical harmonic decomposition. Restriction to a cap with interior preserves linear independence by analyticity. Unlike a global harmonic cutoff in the full Haar norm, (2) costs no power of the coupling.

For the proof, conditional on every link except the new one, its density after the indicated translations is \(e^{h\cdot w}/Z(h)\) with \(|h|\le6\beta\) and \(Z(h)=\int e^{h\cdot u}du\). This is the six-staple Wilson identity. Conditional on fewer of the other links it remains a mixture of these densities. A Haar ball of radius \((6\beta)^{-1/2}\) about the maximizing direction has mass at least \((6\beta)^{-3/2}/16\), and the exponent loses at most \(1/2\) there. Also \(v\le7(L/\beta)^{3/2}\), by integrating \((2/\pi)\sin^2 t\) up to angle at most \(\pi\sqrt{L/\beta}\). Hence \(v\,e^{|h|}/Z(h)\le H_*\).

For \(w\in C\), continue the exponential on the complex line \(1+\lambda(w-1)\), keeping its normalization fixed at \(Z(h)\). If \(|\lambda|=2,\ u=\operatorname{Re}\lambda\), then
\[
 |1+u(w-1)|^2=1+u(u-1)|w-1|^2
                      \le1+12(1-\operatorname{Re}w).
\]
Thus the absolute continued **subdensity** is at most \(H_* e^{72L}\), using \(\sqrt{1+z}\le1+z/2\) for the upper estimate. Its Taylor sum through degree D in \(\lambda\), evaluated at one, is a real polynomial in w with uniform error at most \(H_* e^{72L}2^{-D}\) by Cauchy's estimate. Integrating over the fixed mixture preserves the bound. Best approximation in second norm proves (3). The slope at identity need not be small for every exterior.

### 3. The retained signed matrix

Use a real orthonormal basis vector \(\varphi\) of these d functions under \(\sigma\), and set \(\Phi=1_C\varphi\), zero elsewhere. At the actual prefix define
\[
 \begin{split}
 c&=E[\Phi(w)\mid H],\\
 f_x&=E[\Phi(w)\mid H,x]-c,\qquad
 g_y=E[\Phi(w)\mid H,y]-c,\\
 M_H&=\int_C\frac{\varphi(w)\varphi(w)^\top}
                       {(\widehat p(w))_++\delta}\,d\sigma(w).
 \end{split}                                                      \tag{4}
\]
Take \(\widehat p=\varphi^\top c=P_Dp\), or replace c **only in this denominator construction** by the average of \(\Phi\) on m independent fresh draws given H, with
\[
                          m\ge4dH_*/\delta^2 .                    \tag{5}
\]
For this second version always use independent draws from the conditional **full** w law, allowing \(\Phi=0\) outside C. The mean squared vector error is at most \(d H_*/m\) since the uncentered second moment matrix is at most \(H_* I\) by (3). In either version
\[
        (E_{\rm aux}\|\widehat p-p\|_2^2)^{1/2}\le\delta,\qquad
        0\preceq M_H\preceq \delta^{-1} I                         \tag{6}
\]
by (3) and the triangle inequality. The auxiliary expectation can be dropped in the deterministic version. Define the signed functional
\[
       \mathcal L(F)=
       \sum_j E_{H,{\rm aux}}\int F(x,y)\, f_x^\top M_H g_y\,
                                                    d\mu_H d\nu_H.
\]
Then
\[
          \boxed{\sup_{|F|\le1}
           \left|\int F(r-1)\,dQ-\mathcal L(F)\right|\le\eta .}    \tag{7}
\]

Here is the absolute error accounting. Work conditionally on H with \(h=(\widehat p)_++\delta,\ e=|\widehat p-p|\). Then \(|p-h|\le e+\delta,\ p/h\le1+e/\delta\). Replacing p in the denominator only, before projecting the two numerator factors, costs in mean at most
\[
       4 E_{\rm aux}\int_C p |p-h|/h\,d\sigma
                     \le4(\delta+2\delta+\delta)=16\delta .
\]
This uses the true conditional marginals in (1) and (6). The two numerator differences \(q_x-p,\ q'_y-p\) each have projection error at most \(\delta\) in second norm by (3). Replacing both by their projections yields (4) in the bilinear form. For each term linear in a projection error, average the other original factor in absolute value against its true marginal to get at most \(2p\). The second norm of \(p/h\) averaged over the auxiliary draws and \(\sigma\) is at most 2. Each of these two terms therefore costs at most \(4\delta\). The product of errors costs at most \(\delta^2/\delta\) by the floor. Including the outside-cap term of §2 gives \(29\delta\) per position in the full average. This proves (7). In particular no positive lower bound on p was used.

### 4. Raw conditional readings and a separate unsigned test

The signed functional in (7) has an expression without response ratios at the endpoints. Choose a uniform position j and the ordinary prefix H there. Given H take independent conditional full-field draws, reading \((X_1,w_1)\) on one and \((Y_2,w_2)\) on another. Use two further fresh w values \(w_3,w_4\) from independent conditional draws, all independent of the auxiliary draws of (5). Then
\[
 \begin{split}
 U&=N(\Phi(w_1)-\Phi(w_3))^\top M_H(\Phi(w_2)-\Phi(w_4)),\\
 \mathcal L(F)&=E[F(X_1,Y_2)U],\qquad
             E U^2\le4N^2 d H_*^2/\delta^2 .                     \tag{8}
 \end{split}
\]
Condition first on the two end readings to verify the identity. For the second moment the two independent difference vectors conditional on H and the auxiliaries have covariance at most \(2H_*I\) each. Trace contraction and (6) give (8). These are probability statements, without a cost bound for producing an independent pinned draw. The test F cannot depend on the position or on H.

An alternative is to set \(C_X=E_{\mu_H} f_x f_x^\top,\ C_Y=E_{\nu_H}g_y g_y^\top\). Then
\[
         \|\mathcal L\|_{\infty\to\mathbb R}
              \le\sum_j E_{H,{\rm aux}}
                   \sqrt{\operatorname{tr}(M_H C_X M_H C_Y)} .    \tag{9}
\]
Indeed these are the conditional second moments of the signed kernel, square-rooted before integrating H. The matrices can use two draws sharing the indicated endpoint and H, independent otherwise. This test gives up sign cancellation across histories. Separate one-arm entropy estimates do not bound the right side at the required absolute scale.

### 5. The hit-set quantity and a sufficient inequality

Retain the notation of SEED42b. At a fixed pair of independent endpoints let
\[
 A_z=a_z\wedge\alpha,\qquad B_z=b_z\wedge\gamma,\qquad
 b=E_\pi A_z B_z,\qquad \kappa=b-(E_\pi A_z)(E_\pi B_z)
\]
with \(\alpha\gamma=n\), and put \(\Delta_n=1-E_Q b\). Then
\[
     E_Q|\kappa-(r-1)|\le3\Delta_n .                              \tag{10}
\]
In fact \(E_Q(r-b)=\Delta_n\), and each missing arm mass integrated against its own end is at most \(\Delta_n\), since the clipped integral on the other end given z is at most one. In (1) we used the **unclipped** martingales, so this loss is charged once, not once per chord.

For \(z\ge-1\) write \(\Psi(z)=e^{-z}-1+z\), and set
\(\Psi^*(t)=(1-t)\log(1-t)+t\) on \(1-e\le t\le1\), using the continuous endpoint value. Define the retained price
\[
 \mathcal R=\sup_{1-e\le F\le1}
       \big\{\mathcal L(F)-E_Q\Psi^*(F)\big\}.
\]
Here e is the base of natural logarithms. The variable F ranges over measurable functions of the two ends only. The independent-end subtraction uses Q, while (8) uses the same random prefix in both copies. Pointwise maximization of \(tz-\Psi^*(t)\) gives \(\Psi(z)\) at \(t=1-e^{-z}\). Consequently
\[
 \begin{split}
 |E_Q\Psi(r-1)-\mathcal R|&\le(e-1)\eta,\\
 |E_Q\Psi(\kappa)-\mathcal R|&\le(e-1)(\eta+3\Delta_n).             \tag{11}
 \end{split}
\]
Both arguments are at least \(-1\), so the second line follows by the Lipschitz constant on this half-line. These bounds price the nonlinear statistic without requiring its maximizing end test in advance.

In particular, take \(\epsilon=1/150000\). A sufficient finite test of the empty first mask is
\[
            \boxed{\mathcal R+(e-1)\eta
                     \le(e-2)(2\epsilon-\epsilon^2).}              \tag{12}
\]
To see this, SEED42b (4) gives \(G\le E_Q (r-1)^2/(1+r)\). For \(z\ge0\), \((2+z)\Psi(z)-z^2=z-2+(2+z)e^{-z}\ge0\). For \(z=-x\) with \(0\le x\le1\), the ratio
\((2-x)(e^x-1-x)/x^2\) is at least its value \(e-2\) at one, since the series after the constant has nonpositive coefficients. Thus \(G\le E_Q\Psi(r-1)/(e-2)\), and SEED4 (2)–(3) apply. As a concrete allocation, \(\eta=10^{-6},\ \mathcal R\le7\cdot10^{-6}\) suffices. Alternatively, \(\mathcal R\) is at most \(e-1\) times the right side of (9). No clipping allowance is needed in (12) because it uses the first line of (11).

At the physical scale \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take the original coupling and spacing, cutoff first at fixed outer index and then the same outer returns. The error statement (7) holds directly at that separation. For the clipped comparison one may take the SEED42b §1 growing schedule, under SEED10, to make \(\Delta_n\) vanish. The finite degree in (2) instead uses only \(\beta\ge1\) and the one-face moment.

## Not done / not checked

**GAP:** Equation (12) still needs an infrared estimate for the retained signed functional. The second moment in (8) controls one fixed bounded trial and gives no uniform control over the maximizing F. Fitting F to finitely many draws cannot by itself certify an upper bound. The number of conditional histories, the evaluation of (4) and the original gauge-field sampling problem remain separate from the local mode count. No physical seed or continuum mass gap follows here.

## Resume here

For a fixed recorded endpoint feature map, move the supremum in (11) to its finite cell table and price the projection error separately. To improve the unprojected bound seek cancellation between different terms of (1) that is lost in (9), for example by comparing different legitimate middle skins with the same two endpoints.
