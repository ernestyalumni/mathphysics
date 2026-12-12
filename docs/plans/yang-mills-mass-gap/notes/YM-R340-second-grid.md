# YM-R340 | A second-order comparison of the periodic bulk coefficient

## Result

Take integer periods \(b\le N_i\le2b\) in four dimensions, \(W=\prod_i N_i\), and the ordinary transverse chart for the fundamental \(SU(2)\) Wilson action
\[
 U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad
 g_0=1,\qquad D_1^*v=0,\qquad \sum_x v_{x,i}=0 ,
\]
where \((D_1\xi)_{x,i}=\xi_x-\xi_{x+i}\). Use the counting metric on the real slice \(\mathscr V\) of \(v\)'s and \(\sqrt W\,|da|\) on the four constants. Write \(S_a\) for the sum of the shifted face prices \(1-\operatorname{Re}U_p\), \(S_0(a)=S_a(0)\), and \(J(a,v)\) for the absolute chart Jacobian. Take
\[
 \mathcal A=\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
               b\,{\rm dist}(a,\mathcal C)<\kappa\},
\]
with collinear tuples \(\mathcal C\) and sufficiently small fixed \(\kappa\) as in YM-R326.

Write \(Q_a=S_a''(0)\) on \(\mathscr V\), \(G_a=Q_a^{-1}\), and use the centered Gaussian expectation \(\mathbb E_g\) on this slice with covariance \(G_a\). Let \(C_3,S_4\) be the homogeneous cubic and quartic Taylor terms of \(S_a\), and \(J_2\) the homogeneous quadratic term of \(\log J(a,\cdot)\) with factorials included. For the same coefficient as in YM-R327 (19) put
\[
 \beta_N(a)=\frac1W\mathbb E_g
 \left[\tfrac16\langle\nabla C_3,G_a\nabla C_3\rangle-S_4+J_2\right].
\]
Then for the common real \(\beta\) defined by the zero-background continuous Fourier integrals of YM-R327 (24), we propose the uniform bounds
\[
 \boxed{\begin{aligned}
     |\beta_N(0)-\beta|&\le C/b^2,\qquad \beta_N'(0)=0,\\
      \sup_{a\in\mathcal A}\|\beta_N''(a)\|&\le C\log(2b),\\
      |\beta_N(a)-\beta|&\le C\big(b^{-2}+|a|^2\log(2b)\big).
 \end{aligned}}                                                     \tag{1}
\]
In particular the error in the extensive term \(W\beta_N(a)/t\) is at most \(C b^2\log(2b)/t\), and the additive error in the angular integral is \(O(t^{-3}(\log t)b^2/t)\), of relative size \(O(b^2/t)\) against the full main term as specified in Section 5. At \(b\le C_0\sqrt t/(\log t)^{3/2}\) the two errors are respectively \(O((\log t)^{-2})\) and \(O((\log t)^{-3})\). This calculation treats the dependence of a specified Gaussian coefficient on the lattice and its background. Controlling the remainder of the nonlinear integral is a separate problem.

## Labels

**conjectured**. Paper calculation conditional on the transverse symbol and determinant formulas of YM-R325, YM-R326 and YM-R327. It uses only the fixed-lattice Taylor coefficients up to the indicated orders. There is no need for a probability estimate on the chart or for any measurement.

## Evidence

### 1. The Fourier products and their derivatives

Use angles \(k_i=2\pi j_i/N_i\) on the four-dimensional angle torus, the normalized uniform grid law and its product for two frequencies \(k,p\). The continuous law is product probability Haar. All matrices below have a fixed number of internal directional and color indices. Extend the covariance by zero on the longitudinal complement and at the ordinary zero frequency. As in YM-R327 (21)–(24), the following list describes the products in the normalized two-frequency sums.
\[
\begin{array}{c|l}
 \mathbb E_g S_4/W &G_a(k)G_a(p)\\
 \mathbb E_g\langle\nabla C_3,G_a\nabla C_3\rangle/W
     &V_a(k,p)\widetilde V_a(k,p)G_a(k)G_a(p)G_a(k-p)\\
 \mathbb E_g{\rm Tr}\,K_2/W&G_a(k) F_a(p)\\
 \mathbb E_g{\rm Tr}(K_1^2)/W&G_a(k) F_a(p)\widetilde F_a(p+k).
\end{array}                                                        \tag{2}
\]
In this display matrices or tensors have fixed contractions and may have reversed signs in the arguments, transposes, conjugations, bounded translation phases or smooth coefficients with bounded derivatives. Each row is a fixed finite linear combination of the indicated type. In the second row the two cubic tensor coefficients \(V,\widetilde V\) have been kept together with their full translation phases.

For clarity, \(K_j\) is the homogeneous degree-\(j\) matrix term of the chart differential multiplied on the right by the inverse of its constant term, using the mean-zero gauge columns. Then \(J_2={\rm Tr}\,K_2-\tfrac12{\rm Tr}(K_1^2)\) by the log determinant. Such matrices are sums of local multiplication operators times convolution operators of symbol \(F_a\). The first row of (2) uses two ordinary Gaussian covariances. For the second, pair two ambient quadratic gradients through the extended \(G_a\). A pairing internal to one gradient has zero output frequency, removed by \(G_a(0)=0\). Each other pairing leaves two free frequencies. Orthogonal slice projections on the external gradient legs are already included in \(G_a\). In the third row the diagonal of a convolution gives its grid average. In the last row the displacement sum in its trace enforces the shifted argument \(p+k\). This is the calculation in YM-R327 Section 6, using normalization \(W^{-2}\sum_{k,p}\) in all four rows. Only the periods in the grid and the explicit zero-mode conventions enter.

Put \(d(k)=\min(1,{\rm dist}(k,0))\) and \(z_i=1-e^{\mathrm i k_i}\), so \(|z|\asymp d(k)\). For nonzero **grid** frequencies the bounds for \(j=0,1,2\) are
\[
 \|\partial_a^j G_a(k)\|\le C d(k)^{-2-j},\qquad
                 \|\partial_a^j F_a(k)\|\le C d(k)^{-1-j}.          \tag{3}
\]
Indeed \(Q_a(k)\) on the fixed slice has inverse norm at most \(C d(k)^{-2}\) and \(\|\partial_a^j Q_a(k)\|\le C d(k)^{2-j}\) by YM-R326 (4). Differentiate the inverse. The Jacobian multipliers use
\[
   B_i=I-e^{\mathrm i k_i}{\rm Ad}(e^{a_i}),\quad
   Y\longmapsto (z^*B)^{-1} z^* Y,\qquad
   Y\longmapsto Y-B(z^*B)^{-1}z^*Y .
\]
These are the vertex and transverse inverses in YM-R327 Section 5. Here \(\|B\|\le C d(k)\), its positive-order derivatives are bounded, \(\|(z^*B)^{-1}\|\le C d(k)^{-2}\), and \(\|\partial_a^j(z^*B)\|\le C d(k)\) for \(j=1,2\). Product and inverse differentiation gives (3), also after fixed shifts and multiplication by bounded coefficients smooth in \(a\). At zero the covariance and its derivatives vanish, and the inverse on constant arrays is a smooth uniformly invertible exponential differential inverse. The \(F\)'s and their first two background derivatives there are bounded. This includes any multiplier supported only at zero.

For **continuous** \(k\ne0\) only the background zero is needed. For \(0\le j\le3\),
\[
 \|\partial_k^j G_0(k)\|\le C d(k)^{-2-j},\qquad
                 \|\partial_k^j F_0(k)\|\le C d(k)^{-1-j}.          \tag{4}
\]
In fact \(G_0=P/|z|^2\) with \(P=(I-zz^*/|z|^2)\otimes I_3\). The inverse multipliers in the Jacobian use \(z^*/|z|^2,P\) and smooth phases. These explicit formulas give (4) by the product rule since \(\partial^j |z|^2=O(d(k)^{2-j})\) for \(0\le j\le3\). A pure zero-frequency multiplier has continuous representative zero away from zero.

### 2. The common zero of the two cubic tensors

In the second row of (2) each cubic coefficient before projection is smooth with bounded derivatives in the background and both continuous angles. It is a finite sum of fixed translation phases with coefficients from a single local density and its derivatives. At \(a=k=p=0\) the **whole tensor** vanishes. Indeed for constant link perturbations at the identity the commutator on a face differs from identity only at second order, and its price is half the squared chord. There is no cubic action on constant perturbations. Polarize the cubic on constant arrays with arbitrary direction and color entries to obtain the zero tensor. Equivalently, as in YM-R325 Section 5, the cubic is a sum of products of one linear curl and one quadratic term. Every curl vanishes at zero frequency. Differentiating the action in one of the three fields keeps precisely this trilinear tensor with one external leg.

It is important to collect the finite phases belonging to each vertex before taking absolute values. With arguments \(k,p,k-p\), the bound on the grid is
\[
      |V_a|+|\widetilde V_a|
              \le C\big(|a|+d(k)+d(p)+d(k-p)\big).
                                                                    \tag{5}
\]
Here and below a norm of the full tensor or of any contracted component can be used. The same estimate holds at continuous arguments with \(a=0\). Derivatives of the tensor coefficients of all the required positive orders are uniformly bounded. No derivative cancellation is assumed separately in any one frequency.

### 3. Two independent frequencies suffice in the bounds

Let \(\varepsilon=1/b\). For a row of (2) write \(q_i\) for its list of distinct frequency arguments up to sign. These are \(k,p\) and possibly \(k-p\) or \(k+p\). Any pair is independent uniform under either the grid law or the continuous law. In fact the corresponding two-by-two integer matrix has determinant \(1\) or \(-1\), hence gives a bijection in each coordinate, including on the finite cycle. Put
\[
       \delta_i=\max(\varepsilon,d(q_i)),\qquad
       m=\min_i\delta_i .
\]
Write \(P_a(k,p)\) for one summand from a row of (2), retaining both tensors in the cubic row. On the grid we have for \(0\le j\le2\)
\[
 \|\partial_a^j P_a(k,p)\|
      \le C m^{-j}\sum_{i\ne l}\delta_i^{-2}\delta_l^{-2}
      \le C'\sum_{i\ne l}\delta_i^{-2-j}\delta_l^{-2}.              \tag{6}
\]
For the first inequality the following details cover all four rows.

* Nonzero grid distances are at least \(c/b\), so (3) applies with \(\delta_i\) up to constants, including at zero by the bounded conventions. Each background derivative of an inverse symbol costs one additional power of \(m^{-1}\).
* The first row already has both exponents two. For the third row one can enlarge the order-one exponent to two. In the last row use \(\delta_i^{-1}\delta_l^{-1}\le(\delta_i^{-2}+\delta_l^{-2})/2\) for the two Jacobian multipliers.
* In the cubic row \(|a|\le C/b\). By (5), the product of the two coefficients, with \(j'\) derivatives on it, is bounded by \(C(\max_i\delta_i)^2 m^{-j'}\). An undifferentiated factor is bounded by \(C\max_i\delta_i\) and a differentiated one by \(C\max_i\delta_i\,m^{-q}\) for its order \(q\ge1\). Thus the product removes one inverse square from the three covariance factors. This step uses the Wilson cubic.

For the second inequality in (6), if the minimum does not belong to the pair in a term, replacing one of its two distances by the minimum only increases that term. Relabel with the smallest distance first.

The four-dimensional grid shell count gives
\[
 \mathbb E_{\rm grid}\delta^{-2}\le C,\qquad
 \mathbb E_{\rm grid}\delta^{-4}\le C\log(2b),\qquad
 \mathbb E_{\rm grid}\delta^{-5}\le C b .                          \tag{7}
\]
Here \(\delta=\max(\varepsilon,d(k))\). There are at most \(C(j+1)^3\) centered integer indices in a shell of radius \(j\) and width one, with \(\delta\ge c(j+1)/b\) and \(j\le C b\). Include the zero index in this estimate. The same three bounds follow by radial integration in the continuous law.

By (6) at \(j=2\), pair independence and (7), the entire background Hessian of \(\beta_N\) is bounded by \(C\log(2b)\). Common color conjugations preserve the ordinary slice, the covariance and Taylor expressions after the corresponding change of variables, and the absolute Jacobian. Thus \(\beta_N\) is invariant under simultaneous \(SO(3)\) rotations on all four constants. Its first derivative at zero, a linear functional of four color vectors, is zero by averaging the vectors under this group. The segment from zero to \(a\in\mathcal A\) remains admissible since distance to the collinear cone scales linearly. Taylor's formula now gives
\[
                    |\beta_N(a)-\beta_N(0)|
                                 \le C |a|^2\log(2b).              \tag{8}
\]

### 4. The centered grid rule at background zero

We compare each normalized grid average at zero background with its continuous integral. At continuous arguments away from the singular sets, estimates (4)–(5) give (6) with **ordinary distances** \(d(q_i)\) in place of \(\delta_i\) and joint angle derivatives of any order \(0\le j\le3\). The same proof works because differentiating an argument \(k\pm p\) has bounded cost and the coefficients have bounded derivatives. In particular the products are integrable.

Use a smooth even periodic cutoff \(\chi_\varepsilon(q)\) that vanishes for \(d(q)\le\varepsilon\), equals one for \(d(q)\ge2\varepsilon\), takes values in \([0,1]\), and has derivatives at orders \(j\le3\) bounded by \(C_j\varepsilon^{-j}\). Construct it by radial scaling in the angle coordinates near zero for \(b\) large. Multiply the continuous zero-background summand by \(\prod_i\chi_\varepsilon(q_i)\) and extend by zero to obtain a smooth periodic function \(P^\sharp\). Use only the arguments present in the row. All values of the uncut continuous formula at nonsingular grid points agree with the grid formula. Indeed \(2\varepsilon<\pi/b\le\min_i(2\pi/N_i)\), so every nonzero grid argument has cutoff one.

The change in either normalized average from cutting off is \(O(\varepsilon^2)\). For the continuous law, on the omitted region at least one \(d(q_i)\le2\varepsilon\). In the pair bound at order zero place a smallest distance first as in (6). The error is bounded by a constant times
\[
 \sum_{i\ne l}\int {\bf1}_{d(q_i)\le2\varepsilon}
                           d(q_i)^{-2} d(q_l)^{-2}\,dk\,dp
                                                    \le C\varepsilon^2 .
\]
Here \(dk\,dp\) denotes the normalized Haar measure and we used independence of each pair. On the grid use (6) with \(\delta_i\). Place a smallest distance first before discarding the ordering restriction from each pair. For \(i\ne l\) the omitted contribution is then bounded using
\[
 \mathbb E_{\rm grid}\big[{\bf1}_{d(q_i)\le2\varepsilon}
                \delta_i^{-2}\delta_l^{-2}\big]
  =\mathbb E_{\rm grid}\big[{\bf1}_{d(q_i)\le2\varepsilon}
                \delta_i^{-2}\big]\mathbb E_{\rm grid}\delta_l^{-2}
  \le C W^{-1}\varepsilon^{-2}=O(\varepsilon^2)
\]
by the pair bijection and (7). The independence used here is for the full grid, before imposing any collision condition. In particular that argument covers a bounded nonzero \(F_a(0)\) or a multiplier supported at zero.

For \(P^\sharp\), the derivative bound (6) holds with \(\delta_i\) for the angle derivatives through order three everywhere. Any positive-order cutoff derivative is supported where a distance is between \(\varepsilon\) and \(2\varepsilon\), costing at most \(C_j m^{-j}\). The bound elsewhere follows from (4)–(5) or vanishing. Divide the product of the two four-dimensional angle tori into periodic cells centered at the grid pairs. Each coordinate side length is one of \(2\pi/N_i\), and the cell diameter is \(O(\varepsilon)\). Throughout a cell each \(\delta_i\) is comparable to its center value by the distance inequality and the floor \(\varepsilon\), including for \(k\pm p\). Applying (6) at order three, (7) and pair independence **at the centers** gives
\[
                 \mathbb E_{\rm grid}\ \sup_{\rm cell}
                          \|\partial^3 P^\sharp\|\le C b .         \tag{9}
\]

For completeness, denote the eight coordinate side lengths by \(h_j\), constant across the cells. The cell average at center \(z\) by Taylor expansion is
\[
  P^\sharp(z)+\sum_{j=1}^8\frac{h_j^2}{24}
                        \partial_{jj}P^\sharp(z)
         +O\!\left(\varepsilon^3
                         \sup_{\rm cell}\|\partial^3P^\sharp\|\right).
\]
The linear terms and the mixed quadratic terms integrate to zero. For each diagonal second derivative, its integral over the whole torus is zero by periodicity of the smooth cutoff product. Its normalized grid average therefore has magnitude at most \(C\varepsilon\,\mathbb E_{\rm grid}\sup_{\rm cell}\|\partial^3P^\sharp\|\) by comparing the value at each center with its cell average. Thus after summing the displayed expansion with uniform cell weights the total error is \(O(\varepsilon^3 b)=O(b^{-2})\) by (9). Using a pointwise absolute Hessian estimate in place of this periodic cancellation could cost an extra logarithm.

Removing the cutoff at the preceding cost proves \(|\beta_N(0)-\beta|\le C/b^2\) upon restoring the signs, multiplicities and fixed contractions in (2). The continuous integrals are exactly those defining \(\beta\), with zero-frequency-only multipliers assigned the value zero off their exceptional set. Together with (8), this proves (1).

### 5. Relative size after the angular integration

Let \(D_N\) be the reduced scalar Laplacian determinant, and denote the normalized determinant factor from YM-R326 by
\[
     L_a=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q_a},\qquad
                   e_a=\frac Wt(\beta_N(a)-\beta).
\]
For fixed \(C_0>0\), take \(t\) sufficiently large and
\[
                b_*\le b\le C_0\sqrt t/(\log t)^{3/2}.
\]
By (1) and the angle cap, \(\sup_{\mathcal A}|e_a|\le C b^2\log(2b)/t=o(1)\). We claim
\[
 \begin{aligned}
 W^3\int_{\mathcal A}e^{-tS_0} L_a(1+tS_0)
                 \big(|e_a|+|e^{e_a}-1|\big)\,da
                   \le C t^{-3}\log t\cdot b^2/t .                \tag{10}
 \end{aligned}
\]
Thus it suffices to remove this part of the extensive coefficient **after** angular averaging when the additional multiplicative test is bounded by \(C(1+tS_0)\). The unweighted integral without the error and without that extra test is comparable to \(t^{-3}\log t\) after the \(W^3\) normalization by YM-R326 (10). Estimate (10) is additive in these units and permits bounded weights that vanish. It does not give a relative error for an arbitrary reweighting with small integral.

By YM-R326 (2), \((1+tS_0)e^{-tS_0}L_a\le C e^{-tS_0/2}\) since \(C\log(2b)\sqrt{S_0}\le t S_0/4+C^2\log^2(2b)/t\) and \(\log^2(2b)=o(t)\). Use \(y_i=W^{1/4}\operatorname{Im}e^{a_i}\), so
\[
 S_0=2\sum_{i<j}|y_i\times y_j|^2,\qquad
  W^3 da\le C\,dy,\qquad |a|^2\le C b^{-2}|y|^2 .
\]
The caps give a fixed containing ball. The integral of \(e^{-tS_0/2}\) there is \(O(t^{-3}\log t)\), and with the factor \(|y|^2\) it is \(O(t^{-3})\). Indeed let \(r=\max_i |y_i|\) and choose a largest vector. It contributes \(C r^2 dr\) and the three longitudinal coordinates of the other vectors have volume at most \(C r^3\). The six perpendicular coordinates \(z\) have norm at most \(C r\) and \(S_0\ge2r^2|z|^2\). Thus the two bounds respectively use
\[
     C\int_0^{C'} r^{5+j}\min\{r^6,(t r^2)^{-3}\}\,dr,
              \qquad j=0,2,
\]
split at \(t^{-1/4}\). Insert (1), use \(|e^{e_a}-1|\le C |e_a|\), and observe that \(\log(2b)/\log t\) is bounded. The resulting upper bound is
\[
          C(W/t)b^{-2}t^{-3}(\log t+\log(2b)),
\]
which gives (10). In particular the angular logarithm pays for the logarithm on the background Hessian without any derivative claim about an asymptotic remainder.

## Not done / not checked

GAP: Independent review is needed for the collected cubic tensors, the singular coordinate planes in the angular Fourier integrals and the background derivatives of the full chart determinant contribution. The error in (10) concerns only the difference of the first extensive coefficients. It does not bound subsequent terms in the transverse integral, imply a Wilson pressure estimate by itself or establish a physical mass gap.

## Resume here

Verify (5) before expanding a cubic tensor into individual phases. Check the pair replacement in (6), the average of cell suprema in (9) and the periodic cancellation for each second derivative. For applications keeping a signed insertion, center first so that the remaining test in (10) is bounded in units of \(1+tS_0\).
