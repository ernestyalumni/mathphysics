# YM-R220 | A homogeneous positive transfer can retain a rare tilt

## Result

Consider a time circle of \(2n\) identical scalar spins with a linear tail in the one-site price and a Gaussian nearest-neighbor coupling. The transfer is symmetric, positive semidefinite and strictly positive as a kernel. The Gaussian observation at each crossing separates the two banks exactly when used on both edges of a cut. The ordinary Poincaré coefficient and the mixed-time Hessian row bound are bounded independently of \(n\). Yet one can tilt only the time-zero spin so that its input relative entropy and the output relative entropy at time \(n\) both tend to **any prescribed positive constant**.

We give a smooth unit-circle lift with the same conclusion and a bounded product of the two coefficients. This strengthens the general obstruction of YM-R219 by imposing temporal homogeneity, reversibility and a positive transfer. We also prove a limitation of the example. The mutual information of the actual opposite slices tends to zero exponentially, even for polynomially many independent copies. The ratio to the information at an intervening pair of slices decays exponentially when their distance to the opposite slice is at least a fixed positive fraction of \(n\).

## Labels

**conjectured**. Paper comparison. The only entropy input being tested is an attempted replacement of the logarithmic Sobolev hypothesis of YM-R216 by ordinary Poincaré control. The example has a Gaussian crossing and no Wilson gauge constraint. No measurement or formal replay.

## Evidence

### 1. A reversible ring and its Gaussian cuts

Let \(N=2n\), \(n\ge2\), \(H=n^3\), and take heights \(h_i\in[0,H]\) with subscripts modulo \(N\). Use Lebesgue reference measure, with probability
\[
 d\mu=Z^{-1}e^{-U(h)}\prod_i dh_i,\quad
 U=\sum_i V(h_i)+\tfrac12\sum_i(h_i-h_{i+1})^2,\qquad
 V(x)=x-\log(1+x).                                                 \tag{1}
\]
Using uniform probability instead of Lebesgue on each interval gives the same law. The mixed-time Hessian has absolute row sum two in the ordinary Euclidean metrics. The symmetric transfer kernel is
\[
       k(x,y)=e^{-(V(x)+V(y))/2}\,e^{-(x-y)^2/2}.
\]
It is strictly positive and positive semidefinite, as follows by factoring the two diagonal multipliers and expanding \(e^{xy}=\sum_{j\ge0}x^j y^j/j!\). Its cyclic product gives exactly (1).

For any edge oriented from an old height \(x\) to a new height \(y\) observe
\[
                    Z_s=e^s x+e^{-s} y+G
\]
with fresh standard real Gaussian noise. Multiplication by its conditional density cancels the factor \(e^{xy}\). The remaining field dependence of this edge is a product of a function of \(x\) and a function of \(y\). On a ring, use independent noises on the **two** boundary edges between a consecutive block and its complement. Given their observations the two full banks are independent under the reference law. This reasoning also covers a one-site bank with its height repeated in the observation pair. A single observed edge on a ring would leave the other path open. The same cancellation holds with a height that is a deterministic function of a spin.

### 2. Uniform Poincaré estimate on the box

We prove that a numerical \(C_0<\infty\) works for all the boxes in
\[
             \operatorname{Var}_\mu f\le C_0\int |df|^2d\mu .       \tag{2}
\]
The main step is a local estimate for each coordinate, before summing the gradient equations. Write \(\mathcal L=-\Delta+\nabla U\cdot\nabla\) with reflecting boundary conditions, and fix \(i\). Put
\[
    s=1/4,\qquad \alpha=1/16,\qquad
    a_j=e^{-\alpha\,{\rm dist}(i,j)},\qquad
    w(x)=e^{s x}-s x,\qquad W_i=\sum_j a_j w(h_j),
\]
where distance is circular. Then \(1\le W_i\), \(w(x)\ge e^{s x}/2\) on \([0,H]\) and \(\sum_j a_j\le A=(1+e^{-\alpha})/(1-e^{-\alpha})\).

For the one-site terms,
\[
        V'(x)w'(x)-w''(x)\ge e^{s x}/16-1 .
\]
Indeed \(V'(x)=x/(1+x)\) is at least \(1/2\) for \(x\ge1\) and nonnegative elsewhere. On an edge order its values \(x\ge y\) and let \(a,b\) be the corresponding weights. The contribution
\[
                    (x-y)\big(a w'(x)-b w'(y)\big)
\]
can be negative only when \(y>0\), \(b>a\), and \(e^{s(x-y)}\le w'(x)/w'(y)<b/a\le e^\alpha\). In this case \(x-y<\alpha/s\) and the loss is at most
\((\alpha/s)(b-a)w'(y)\le\alpha^2 b e^{s y}\). A site is charged at most twice. It follows that
\[
     \mathcal L W_i\ge (1/16-2\alpha^2)\sum_j a_j e^{s h_j}-A
                                  \ge W_i/32-A .                   \tag{3}
\]

On the lower faces the outward derivative of \(W_i\) vanishes and on the upper faces it is nonnegative. For every smooth \(g\), integration by parts therefore gives
\[
   \int g^2\frac{\mathcal L W_i}{W_i}\,d\mu
      \le \int \nabla(g^2/W_i)\cdot\nabla W_i\,d\mu
      \le \int|\nabla g|^2d\mu .
\]
In the first step the omitted boundary term is minus the integral of \((g^2/W_i)\partial_{\rm out}W_i\) against the weighted surface measure. The second step completes a square. For \(R=s^{-1}\log(128A)\), (3) gives \(\mathcal L W_i/W_i\ge1/64\) at \(h_i\ge R\), and everywhere it is at least \(-A\). Since \(V''(h_i)=(1+h_i)^{-2}\), we obtain
\[
      \int g^2d\mu\le 64\int|\nabla g|^2d\mu
          +(1+64A)(1+R)^2\int V''(h_i)g^2d\mu .                    \tag{4}
\]
The constants do not count the number of sites. This is why the weight is centered separately at each \(i\).

For a finite sum \(f\) of products of Neumann cosines on the box,
\[
 \int(\mathcal L f)^2d\mu=
         \int\Big(\sum_{i,j}|\partial_i\partial_j f|^2
                    +\langle\nabla f,\nabla^2 U\,\nabla f\rangle\Big)d\mu .
\]
In fact differentiate \(\mathcal L f\) after integrating by parts once. In the next integration by parts with \(\partial_i f\), the function vanishes on the two faces normal to \(i\), and its normal derivative vanishes on every other face. There is no corner term. The Hessian is bounded below by \({\rm diag}(V''(h_i))\) because the quadratic interaction is convex. Apply (4) with \(g=\partial_i f\) and sum. This yields
\(\int|df|^2d\mu\le C_0\int(\mathcal L f)^2d\mu\).

For detail on passage to (2), on any one finite box a first positive Rayleigh minimum exists by compactness of the Sobolev embedding into \(L^2\) and equivalence of the weighted and unweighted norms. Its weak eigenfunction with eigenvalue \(\lambda>0\) solves the unweighted Neumann problem \(-\Delta f=\lambda f-\nabla U\cdot\nabla f\in L^2\), by testing with the reciprocal weight times an unweighted test. Expansion in the product cosine basis shows that its partial sums converge in the Neumann Laplacian graph norm and hence also in the gradient norm. The last estimate thus applies to this eigenfunction, giving \(\lambda\ge1/C_0\). More explicitly, let \(f_k\) be these partial sums and let \(w_\mu\) be the density against Lebesgue measure. At fixed \(N,H\)
\[
 \|\mathcal L(f_k-f)\|_{L^2(\mu)}
 \le\|w_\mu\|_\infty^{1/2}
 \big(\|\Delta(f_k-f)\|_2+
        \|\nabla U\|_\infty\|\nabla(f_k-f)\|_2\big)\to0 ,
\]
using unweighted norms on the right. The two constants outside the differences may grow with the box. Only convergence of the error to zero at that box is needed. Passing to the limit in the weighted inequality leaves exactly the same \(C_0\) from (4), since neither side of the inequality was replaced by an unweighted norm. Now vary the box.

### 3. A tilt that travels around half the ring

Let \(X=h_0\), \(Y=h_n\), and set
\[
  A_0=\{X\ge H-1\},\qquad B_0=\{Y\ge(1-\epsilon)H\},\qquad
                            \epsilon=n^{-1/4}.
\]
The all-low unit box has energy at most \(3N/2\), and the box in which every height belongs to \([H-1,H]\) has energy at most \(NH+N/2\). The total volume is \(H^N\). Consequently
\[
      e^{-3N/2}\le Z\le H^N,\qquad
        \log(1/\mu(A_0))\le NH+N/2+N\log H .
\]
Any two heights differ along a path of at most \(n\) steps. By Cauchy–Schwarz the gradient energy is at least their squared difference divided by \(2n\). On \(A_0\cap B_0^c\) this is at least
\((\epsilon H-1)^2/(2n)\), of order \(n^{9/2}\), whereas \(NH=2n^4\). Bounding the volume by \(H^N\) and comparing with the all-high box gives \(\mu(B_0\mid A_0)\to1\).

On \(B_0\) either every height is at least \((1-2\epsilon)H\) or the gradient energy is at least \((\epsilon H)^2/(2n)\). In the first case the one-site sum is at least \(N((1-2\epsilon)H-\log(1+H))\). Using the preceding lower bound on \(Z\) gives
\[
                       \log(1/\mu(B_0))\ge (1-o(1))NH .
\]
For \(Q=\mu(\cdot\mid A_0)\), the input divergence is \(\log(1/\mu(A_0))\), and the output divergence is at least \(Q(B_0)\log(1/\mu(B_0))-\log2\) by the two-event partition. Thus both are asymptotic to \(NH\) by data processing.

For any fixed \(c>0\) use \(Q'=(1-\lambda)\mu+\lambda Q\) with \(\lambda=c/(NH)\) for large \(n\). This again tilts only \(X\). The input divergence is at most \(c+o(1)\) by convexity. At the output \(Q'(B_0)\ge(1-o(1))\lambda\) and \(Q'(B_0)\to0\). The sharper binary lower bound
\[
      D_{\rm KL}(Q'_Y\Vert\mu_Y)
          \ge Q'(B_0)\log(1/\mu(B_0))-h_2(Q'(B_0))
\]
uses \(h_2(u)=-u\log u-(1-u)\log(1-u)\). The right side is at least \(c-o(1)\), proving the assertion. Any uniformly bounded two-sided change of density preserves the probability estimates used here, with constants on the probabilities and the new law's own conditioning in the tilt.

### 4. A smooth unit-circle law

Take angles \(\theta_i\) with normalized Haar on the unit circle and first use the height map \(q(\theta)=H|\theta|/\pi\) on \([-\pi,\pi]\). Weight the product by \(\exp[-U(q(\theta))]\). Its height law is exactly (1). Given all heights, the signs of the angles are independent fair signs, up to the null endpoints. Thus one can lift every tilt of Section 3. For such a tilt the divergence at a site agrees with the height divergence there because the sign law is unchanged.

To establish the Poincaré bound on angles we need to control the sign dependence too. First, on (1), integration of \(\partial_i(h_i e^{-U})\) gives \(\mathbb E h_i\partial_i U\le1\) by the upper boundary contribution. Sum over \(i\). The interaction contributes \(\sum_i(h_i-h_{i+1})^2\ge0\), and \(h_i V'(h_i)\ge h_i-1\). Translation symmetry therefore gives \(\mathbb E h_i\le2\). For
\[
                    E_i=\{\max(h_{i-1},h_i,h_{i+1})\le12\}
\]
we have \(\mu(E_i)\ge1/2\).

If \(g\) vanishes when \(h_i=0\), then
\[
                   \int_{E_i}g^2d\mu\le144e^{156}\int|\partial_i g|^2d\mu .
\]
Indeed at fixed neighbors bounded by 12 the one-site potential at \(0\le x\le\min(12,H)\) lies between zero and \(12+144\). Integrate \(g(x)-g(0)\) along this interval with all other heights fixed and compare its conditional weight to the constant weight on the same interval. The normalizing factor is common to both terms. By \(\mu(E_i)\ge1/2\),
\[
             (\mathbb E_\mu g)^2\le
                    4\left(\operatorname{Var}_\mu g+\int_{E_i}g^2d\mu\right).
\]
Together with (2) this bounds \(\int g^2d\mu\) by a numerical constant times \(\int|dg|^2d\mu\).

For any smooth circle-array test expand
\[
       F(\sigma_i\pi h_i/H:\ 0\le i<N)
                  =\sum_{S\subset\{0,\ldots,N-1\}} f_S(h)\prod_{i\in S}\sigma_i
\]
in the independent signs \(\sigma_i=\pm1\). The empty coefficient is controlled by (2). Every other \(f_S\) vanishes at \(h_i=0\) for \(i\in S\), so the anchored bound just proved applies to its full second moment. Parseval gives the variance as the variance of the empty coefficient plus all those second moments. The sum of the height gradient integrals equals \((\pi/H)^2\) times the angle gradient integral. Thus the angle Poincaré coefficient is at most \(c_1/H^2\).

Now convolve \(q\) periodically with a smooth even nonnegative probability kernel supported at angular distance at most \(n^{-10}\) from zero. Call the result \(q_*\). We have \(0\le q_*\le H\), \(\|q_*'\|_\infty\le H/\pi\), and \(\|q_*-q\|_\infty\le H n^{-10}/\pi\). The single-edge log kernel changes by \(O(H^2 n^{-10})\) uniformly, because \(0\le V'\le1\). Hence the complete density ratio, including normalization, is \(e^{O(NH^2 n^{-10})}=e^{o(1)}\). Comparing variance about constants and then gradient integrals transfers the Poincaré bound with a factor \(e^{o(1)}\). The angle events defined by the original \(q\) in Section 3 retain the stated probability estimates. We use the new law's own tilt on these events. There is no need to invert \(q_*\).

This gives a smooth time-homogeneous unit-circle example. Its transfer kernel \(k(q_*(\theta),q_*(\varphi))\) is positive semidefinite by the same series and it has the same Gaussian cuts. The absolute mixed-time Hessian row bound is at most \(2(H/\pi)^2\). Its product with the Poincaré coefficient stays bounded. The mixed row itself grows here, and no uniform bound on the pure second derivatives is asserted.

### 5. What happens to the actual screened information?

The preceding likelihoods are selected externally. We next calculate bounds for information on the equilibrium ring itself. They apply both to (1) and to the smooth circle law. Use \(X,Y\) for the actual spins at zero and \(n\), \(C_r\) for the pair at \(r,-r\), \(1\le r<n\). We will obtain constants \(c,C>0\) and numbers \(q_n\) bounded away from both zero and one, with
\[
 \begin{split}
       I(X;Y)&\le C(1+H^2)\,q_n^{2n},\\
       I(X;C_r)&\ge c\,q_n^{2r}.                                   \tag{5}
 \end{split}
\]
All comparisons are uniform for large \(n\).

For the circle law, the coordinate \(x=H|\theta|/\pi\) before smoothing still has a uniform reference density on \([0,H]\), and the signs are independent fair signs given these coordinates, since \(q_*\) is even. Consequently every information in (5) equals its value on the \(x\) coordinates. The radial kernel in Lebesgue measure is
\(k_n(x,y)=k(q_*(\pi x/H),q_*(\pi y/H))\). A constant scaling of the transfer to account for the reference measure cancels in the cyclic probability. For the interval law simply take \(k_n=k\) on this interval.

Extend the kernels by zero outside \([0,H]^2\) in the half-line. Both converge in Hilbert–Schmidt norm to \(k\) on \([0,\infty)^2\). Indeed \(k^2\le e^{-V(x)-V(y)}\) is integrable, and the uniform log change on the interval in the smooth case tends to zero. The limiting compact operator is positive semidefinite by finite truncation, has simple positive top eigenvalue, and has rank at least two. For simplicity, taking the absolute value improves the top Rayleigh quotient strictly for an eigenfunction of varying sign because the kernel is strictly positive. A nonnegative top eigenfunction is positive almost everywhere by its eigenvalue equation, excluding an orthogonal second top eigenfunction. Rank at least two follows already from the strictly positive determinant of the two-by-two kernel matrix on distinct points and continuity, by testing on small intervals. The same positivity and simplicity hold on the active interval for each large \(n\).

Let \(T_n\) be the interval operator and denote its eigenvalues in decreasing order by \(\lambda_j\), starting at \(j=0\). Normalize \(P=T_n/\lambda_0\), \(b_j=\lambda_j/\lambda_0\), \(q_n=b_1\), \(S_u=\operatorname{Tr}P^u\) for integer \(u\ge2\). By the variational characterization and operator norm convergence the top two eigenvalues converge to their positive limiting values, with a strict gap at the top. Thus \(0<c_2\le q_n\le c_3<1\), \(\lambda_0\) is bounded above and below, and \(\sum_j b_j^2\) stays bounded. In particular
\[
                           S_u-1\le c_4 q_n^{u-2}.                  \tag{6}
\]

Write \(\psi_0,\psi_1\) for real normalized eigenfunctions for \(\lambda_0,\lambda_1\), with \(\psi_0>0\) on the interval. Then
\[
                    \int_0^H\psi_0|\psi_1|\,dx\ge c_5>0 .          \tag{7}
\]
If this failed along a sequence, extend the functions by zero. The eigenvalue equations, operator norm convergence and compactness of the limit give strongly converging subsequences in \(L^2\) for both functions, since both eigenvalues stay away from zero. The limiting top function is positive almost everywhere and the limiting second function has norm one. Their overlap in (7) is positive, a contradiction.

For the lower information bound let \(f=\operatorname{sign}(\psi_1)\). The common one-site density is \(P^{2n}(x,x)/S_{2n}\), using powers also to denote their kernels. The two-site density at spacing \(r\) is \(P^r(x,y)P^{2n-r}(y,x)/S_{2n}\). These identities follow by integrating the two arcs, without a ground-state approximation. Hence the two-point moment of \(f\) is
\[
          \frac1{S_{2n}}\sum_{i,j} b_i^{2n-r} b_j^r
                                 |\langle\psi_i,f\psi_j\rangle|^2 .
\]
This expansion follows by pairing the two Hilbert–Schmidt powers with the bounded multiplication operator. Subtracting the squared mean leaves the diagonal part equal to a nonnegative variance with weights \(b_i^{2n}/S_{2n}\). The other terms are nonnegative. The term \(i=0,j=1\) and (7) give covariance at least \(c q_n^r\). As \(|f|\le1\), the absolute covariance is at most twice total variation from the product of the marginals, and Pinsker's inequality gives \(I(X;C_r)\ge I(X;h_r)\ge c' q_n^{2r}\), with \(h_r\) denoting the interval coordinate in either case.

For the upper bound compare the opposite-slice density \(p(x,y)=P^n(x,y)^2/S_{2n}\) to the product density \(p_0(x,y)=\psi_0(x)^2\psi_0(y)^2\). Mutual information is at most this relative entropy, since the true marginals minimize the divergence to a product. The kernel is positive pointwise, so the square-root distance is
\[
     \int(\sqrt p-\sqrt{p_0})^2\,dx\,dy
                      =2-2/\sqrt{S_{2n}}\le S_{2n}-1 .
\]
Here the overlap is computed by the ground eigenvalue of \(P^n\).

For both kernels \(e^{-H-H^2/2}\le k_n\le1\) on the active square. The eigenvalue equation yields
\(\|\psi_0\|_\infty\le\sqrt H/\lambda_0\), whence \(\int\psi_0\ge\lambda_0/\sqrt H\) by normalization. The same equation gives \(\psi_0(x)\ge e^{-H-H^2/2}/\sqrt H\). Sandwiching \(P^{n-2}\) between the two end kernels and using its operator norm gives \(P^n(x,y)\le H/\lambda_0^2\). Thus \(\log^+\sup(p/p_0)\le C(1+H^2)\). For \(z\ge0\),
\[
         z\log z-z+1\le C(1+\log^+ z)(\sqrt z-1)^2
\]
with a numerical constant, by the removable limit at one on \([0,4]\) and \(\sqrt z-1\ge\sqrt z/2\) above four. Integrating this inequality with \(z=p/p_0\) and using (6) proves (5).

In particular
\[
        \frac{I(X;Y)}{I(X;C_r)}
                  \le C(1+H^2)\,q_n^{2(n-r)} .
\]
For independent spatial copies both mutual informations add over copies, so the ratio is unchanged. At any polynomial number of copies the absolute upper bound at distance \(n\) still vanishes exponentially. Even the complete normalized thermal trace of that product tends to one at period \(2n\) by (6). All of this coexists with Section 3. The extreme tilted event is not weighted here as if it were a typical source.

## Not done / not checked

GAP: the example rules out a general replacement of an entropy assumption by ordinary Poincaré control for arbitrary tilts, including bounded-divergence tilts, even with a reversible homogeneous positive transfer and exact Gaussian cuts. Section 5 gives no obstruction to an estimate just for the screened mutual informations in YM-R209. Time homogeneity holds separately at each size. The compact lift has a growing mixed-time bound, and the interval version uses a growing interval. For a fixed interval and the same fixed positive continuous kernel, the ground function is bounded below and normalized powers converge uniformly to the ground projector. To see this, sandwich the remaining power between two bounded kernel rows and use operator norm convergence on the centered subspace. Consequently the opposite-slice joint density divided by the product of its marginals tends uniformly to one. No input tilt of this pair could then retain a fixed positive amount of output entropy. The array of independent copies lacks spatial Wilson interactions. No continuum mass gap statement follows.

## Resume here

Seek a proof that prices the actual distribution of the screening likelihoods. The example separates their averaged information cost from the worst-case relative entropy contraction coefficient even when both are calculated from a single transfer.
