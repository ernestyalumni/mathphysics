# YM-R219r | Review of rare tilts and equilibrium information

## Result

The readings of YM-R219 and YM-R220 support both counterexamples to a dimension-independent contraction of arbitrary relative entropy from ordinary Poincaré control and temporal locality alone. Mixing a rare tilt into the original law can keep each divergence at a prescribed positive limit. In YM-R220 this happens on a reversible time-homogeneous ring with a positive semidefinite transfer and exact Gaussian cuts. The equilibrium information of its opposite sites nevertheless tends to zero exponentially, even for polynomially many independent copies. These calculations leave the Wilson screening question open.

## Labels

**conjectured**. Paper review of the smooth directed chains and the reversible height and angle models. We checked the expanded explanations of the conditional normalizer and the fixed-box limit against the earlier readings. No measurement, formal replay or inference about priority.

## Evidence

### 1. The conditional probability in the directed chain

In YM-R219 let \(J=n^{3/2}\), \(K=n^{5/4}\), \(\epsilon_n=n^{-1/8}\). The pushforward of three times probability Haar under the original angle function consists of two unit atoms and Lebesgue measure between them. Consequently the prefix recurrence has
\[
 m_{i+1}\le r_i+\rho m_i,\qquad
 r_i\le r_{i+1}\le r_i+C m_i/J,\qquad
 \rho=e(e^{-8}+1/8)<1 .
\]
Induction gives \(m_i\le r_i/(1-\rho)\), \(r_i\le e^{Ci/J}\) after changing the numerical constant. The all-low box and the upper prefix estimate give \(3^{-(n+1)}\le Z\le c_1 3^{-n}\).

Both readers suggested larger prefactors in the third line of (4). Either enlarged bound would suffice. The printed factor already works. For the high input \(A\) and near-high output \(B\), take the ratio of the two **unnormalized** integrals. On \(A\cap B^c\), the sum of \(u_i(1-u_{i+1})\) is at least \(u_0-u_n\ge\epsilon_n\), and the underlying product measure has mass one. The denominator includes the all-high box. Thus
\[
 \mu(B^c\mid A)\le
 \frac{e^{-J\epsilon_n}}{3^{-(n+1)}e^{-K-8(n+1)}}=o(1) .
\]
No estimate of \(Z\) enters this ratio. The two separate marginal estimates in (4) use \(Z\) and give \(\log(1/\mu(A))\le K+O(n)\) and \(\log(1/\mu(B))\ge(1-o(1))K\). Since \(J\epsilon_n=n^{11/8}\), conditioning on \(A\) and using the two-event divergence at \(B\) squeeze both divergences to \(K(1+o(1))\).

### 2. Unconditioned variance and locking

Clearing the active angles in increasing order matters. The factor \(e^{k_i}\) in the squared telescope is absorbed by the active-site weights in \(R_i\). Conditional on the earlier active set and its values, the replacement angles have product uniform low-arc law. Thus the weighted prefix factor against the original Haar reference is \(3^{-i}R_i(u_i)d\sigma_L^{\otimes i}\), or \(R_i(u_i)\mathbf1_{L^i}d\sigma^{\otimes i}\). The remaining exponent is the energy with low prefix. The incoming directed term has disappeared, so the residual dependence at site \(i\) is \(e^{-b q}\) with \(b\ge0\). Integration from a high or intermediate point to a low point stays at \(q\) no larger than the starting value. The interval bound therefore charges the gradient with the original Gibbs weight. The all-low product law costs at most \(3c_1\) in the last gradient comparison. The resulting coefficient is independent of \(n\).

Smoothing at radius \(n^{-4}\) changes the energy by \(O(n^{5/2}n^{-4})\) and preserves the probability bounds up to bounded factors. The mixed-time row bound is at most \(2J\). In the array at fixed \(a>0\), \(p=\lceil2J/(a\log n)\rceil\le n^2\) eventually. The strong interaction \(n^{24}(1-\cos d)\) for a relative angle \(d\) acts at the same time. For the product increment reference the probability that any \(|d|>n^{-6}\) is at most \(C n^{15}e^{-c n^{12}}\). The good event gives leader error \(p n^{-6}\le n^{-4}\) in each copy. Thus the error in the first part of the energy in (7) is \(O(n^{-1})\), and the exceptional probability remains negligible after multiplying by \(e^{C n^3}\). This gives the asserted uniform leader-density comparison.

A one-increment conditional variance costs \(O(n^{-12})\) by the two arcs from zero. The additional slope \(O(n^2)\) divided by \(\sqrt{n^{24}}\) tends to zero in the rescaled integral. In the squared generator identity the diagonal gain is at least \(c n^{12}\), whereas the off-diagonal row sum is \(O(n^8)\). The conditional estimate on the product of increments follows by the first nonconstant eigenfunction. The metric change costs \(p^2\) for the increment gradient and \(p\) for the squared direct leader derivative. Differentiating the conditional law also costs \(O(n^5)\) times the conditional variance, since there are \(n+1\) derivatives with potentials bounded in first derivative by \(O(n^2)\). Hence the physical coefficient is
\[
      O\big(p+(1+n^5)n^{-12}p^2\big)=O(p).
\]
Together with \(2J/p\le a\log n\), this gives the claimed separation parameter at least \(c n^{1/4}\). Only the rows connecting different times have this logarithmic bound. The same estimates work with any fixed positive row target and \(p\) rounded up accordingly.

For a lower bound of order \(p\) use the globally smooth average \(p^{-1}\sum_b\sin\phi_{0,b}\). Its squared gradient is at most \(1/p\). The unsmoothed leader chain assigns a fixed positive probability to its all-low box, where the first angle is uniform on the low arc. The two-sided density comparisons carry a fixed lower variance bound for the leader sine to the array, by minimizing over constants. Under the weighted array the good increment event still has probability tending to one by the energy bound above. The sine average therefore approaches the leader sine in \(L^2\). This justifies the order suggested by Opus while avoiding a branch choice in an arithmetic mean of angles.

### 3. Fixed budgets and cardinalities

Let \(p_A=P(A)\) in the chosen smooth law. For \(\lambda=c_0/K\) the mixture of \(P\) with \(P(\cdot\mid A)\) has input divergence at most \(c_0+o(1)\). Its probability of \(B\) is asymptotic to \(\lambda\), so the binary lower estimate with the binary entropy subtracted gives output divergence at least \(c_0-o(1)\). A deterministic report of \(A\) has information of order \(p_AK\), tending to zero.

In the randomized report \(N=\lfloor c_0/(p_AK)\rfloor\), the probability of exactly one occurrence is \(\zeta=Np_A(1-p_A)^{N-1}\sim c_0/K\). Conditional on index \(j\), the input density is \(N\) for a unique occurrence at \(j\), zero for a unique occurrence elsewhere and one in every other case. Its divergence is \(\zeta\log N\). The established estimate is \(\log N=\log(1/p_A)-\log K+\log c_0+o(1)\sim K\). An additive \(O(\log K)\) estimate relative to \(K\) is unnecessary and does not follow from (4). The probability of the reported output event lies between \(\zeta P(B\mid A)\) and that quantity plus \(P(B)\). This proves the same limit for the output divergence uniformly in the report. Obtaining nonvanishing information this way uses exponentially many copies.

The shifted copies in Section 7 give time-translation invariance with internal ages. The distinguished terminal field and the choice of orientation remain. The directed price itself obeys
\[
        u(1-v)=\tfrac12(u+v)-uv+\tfrac12(u-v).
\]
The last difference telescopes into boundary fields on an open path. The direction of that term alone does not disprove positivity for a symmetrized bulk kernel. No reversible positive transfer is deduced for the shifted construction. YM-R236 gives a separate argument about its equilibrium layer information and maximal correlation. Those estimates are outside these readings. The rare-tilt computation by itself does not estimate that information.

### 4. The reversible model and its reflecting boundaries

For YM-R220 use \(N=2n\), \(H=n^3\), \(V(x)=x-\log(1+x)\). The edge kernel has diagonal factors times \(e^{xy}\), so its series gives a positive semidefinite transfer and the cyclic product recovers the stated probability. On a cut between consecutive banks the likelihoods of independent observations on both boundary edges cancel the two \(e^{xy}\) factors. Given those observations the banks are independent under the equilibrium law. A single observed edge leaves the other path.

In the local estimate \(W_i\) of Section 2 the site term gives at least \(e^{s h_j}/16-1\) before weighting, with \(s=1/4\). Neighboring weights differ by a ratio at most \(e^\alpha\), \(\alpha=1/16\). A negative edge contribution requires a height difference smaller than \(\alpha/s\) and costs at most \(\alpha^2 a_j e^{s h_j}\) charged to the lower endpoint \(j\). Each site pays at most twice. Thus \(1/16-2\alpha^2=7/128\ge1/32\) and \(w(x)\le e^{s x}\) give (3). The boundary term for \(g^2/W_i\) against the nonnegative generator is minus the outward flux times that test. It vanishes on the lower faces and is nonpositive on the upper ones. Completing a square and using \(V''(x)=(1+x)^{-2}\) at \(x<R\) give (4). With \(A\) and \(R\) there one may take
\[
           C_0=\max\{64,(1+64A)(1+R)^2\}.
\]

For product Neumann cosine sums the derivative \(\partial_i f\) vanishes on faces normal to \(i\). Its normal derivative vanishes on other faces by tangential differentiation of the Neumann condition. Face integration by parts therefore gives the stated weighted Bochner identity, with no edge or corner term. The interaction Hessian is positive semidefinite. Applying (4) to the components yields \(\int|df|^2d\mu\le C_0\int(\mathcal L f)^2d\mu\).

Grok raised a possible dependence on the drift in closing this inequality. The distinction identified by Opus is decisive. At each fixed box, testing the weighted weak eigenproblem with a reciprocal-weight multiple of an unweighted test gives a Neumann Laplacian equation with right side in \(L^2\). Cosine partial sums converge in its graph norm, hence in gradient norm by integration by parts. In the error estimate for the weighted generator, the finite density and drift bounds multiply differences tending to zero on that fixed box. They never multiply \(C_0\) in the limiting inequality. For a normalized first nonconstant eigenfunction the result is \(\lambda\le C_0\lambda^2\). Only after this passage does one vary the box. The added graph-norm estimate makes this explicit.

### 5. The rare height and the circle lift

The price of a drop from \(H-1\) to below \((1-n^{-1/4})H\) across at most \(n\) edges is at least \((n^{-1/4}H-1)^2/(2n)\), of order \(n^{9/2}\). This exceeds the all-high price \(NH+O(N)\) and the volume logarithm \(N\log H\). The distant high event forces either a drop of this order or an onsite sum at least \(N((1-2n^{-1/4})H-\log(1+H))\). The two-event divergence thus recovers \((1-o(1))NH\). Diluting with weight \(c/(NH)\) and using the vanishing binary entropy again gives both divergences tending to \(c\).

For the angle lift, integrating \(\partial_i(h_i e^{-U})\) and summing gives \(\mathbb E h_i\le2\) by translation invariance. The three neighboring heights lie below 12 together with probability at least \(1/2\). The potential variation at the middle site on that interval is at most 156. The path from zero bounds the anchored second moment there with factor \(144e^{156}\). Combining with the variance estimate gives a uniform full second moment bound for functions vanishing at the lower face. In the expansion over independent signs each nonempty coefficient vanishes on such a face. Parseval supplies the factor \((\pi/H)^2\) on passing from height to angle gradients. This controls sign fluctuations as well as the even sector.

The even smoothing changes the height by at most \(H n^{-10}/\pi\). Since \(V'\le1\) and all heights are in \([0,H]\), the per-edge log change is \(O(H^2 n^{-10})\) and the total is \(O(n^{-3})\). The angle Poincaré coefficient remains \(O(H^{-2})\), the mixed row is at most \(2(H/\pi)^2\), and the product is bounded. The original angle events and the new law's own tilt suffice. Evenness preserves the independent fair signs conditional on the original radial coordinates.

### 6. Actual ring probabilities and reading record

Both radial kernels extended by zero converge in Hilbert–Schmidt norm to the half-line kernel, using \(k^2\le e^{-V(x)-V(y)}\) and the small log change on the retained square. The limit is compact with simple positive ground eigenvalue and rank at least two by its two-point determinant. Hence \(q_n=\lambda_1/\lambda_0\) stays in a fixed compact subinterval of \((0,1)\). Compactness and the eigenvalue equations give a positive lower bound on \(\int\psi_0|\psi_1|\) by subsequence convergence. The bounds are qualitative and uniform for large \(n\).

The actual joint density at distance \(r\) is \(P^r(x,y)P^{2n-r}(y,x)/S_{2n}\) for \(P=T_n/\lambda_0\). The moment of \({\rm sign}(\psi_1)\) leaves a nonnegative weighted variance on the diagonal after subtracting the squared mean. All off-diagonal terms are nonnegative by positive semidefiniteness, including for odd \(r\). The term with ground index first gives covariance at least \(c q_n^r\), hence information at least \(c' q_n^{2r}\) with the intervening pair by Pinsker.

At the opposite site the density is \(p=P^n(x,y)^2/S_{2n}\). Comparison to \(p_0=\psi_0^2\otimes\psi_0^2\) bounds the information above since the true marginals minimize divergence to a product. The squared distance of the square roots is \(2-2/\sqrt{S_{2n}}\le S_{2n}-1\). The uniform kernel lower bound on the box gives \(\psi_0\ge e^{-H-H^2/2}/\sqrt H\), while the two end rows yield \(P^n(x,y)\le H/\lambda_0^2\). Thus \(\log^+\sup(p/p_0)=O(1+H^2)\). The scalar divergence inequality and \(S_{2n}-1\le C q_n^{2n-2}\) give the asserted upper bound, absorbing \(q_n^{-2}\) into the constant. The information ratio is at most \(C(1+H^2)q_n^{2(n-r)}\). It decreases exponentially when \(n-r\) is at least a fixed positive fraction of \(n\). The ratio is unchanged under any finite number of independent copies. Polynomially many copies also preserve absolute exponential decrease.

The range grows with the length. For the same fixed positive continuous kernel on a fixed compact interval the ground eigenfunction is bounded below. Sandwiching the centered power between two bounded kernel rows gives uniform relative convergence to the ground product. The opposite density relative to its actual product of marginals then converges uniformly to one, precluding fixed positive output divergence for any tilt on the first site.

The table records SHA-256 identifiers. The readings preceded the explicit normalizer ratio in YM-R219 and the expanded graph convergence and fixed-interval discussion in YM-R220.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R219 | Kimi K3.1 Pro | 063bf4da6314af3155750b6ac98c3abecc42d4118b92997be5c95110f24f23ef | f1f4c2f15a2564d3833f6750df26d668d0e8372c22439b6f5b01d51500ebc91c |
| R219 | Opus 5.5 | e131e6b40f2119f734f2b2d5ce7e8b5ed9888fd3eb3a4ee6b2c99381e517cd03 | fefdd586f967da7720eb992118b1eb373c48a31c6c026b7823803c9dd4461b9f |
| R220 | Grok 4.7 | 02efc43b227c35b522a68316529fae38ed6a4bedd925762f414bce2250f7000e | 6d87a708b8ac5f2570a36332557e143822d5a6177bd7a592a09fad1ec9be16d9 |
| R220 | Opus 5.5 | 02efc43b227c35b522a68316529fae38ed6a4bedd925762f414bce2250f7000e | 9df02422a0abf02d871aa4abc85830578aa9c49a372bfd161818b0777758a671 |

## Not done / not checked

GAP: These examples address worst-case tilts for the stated general laws. They leave open the actual Wilson information estimates in YM-R209 and the logarithmic Sobolev input of YM-R216. The array uses very strong interactions within one time layer. The reversible example uses a growing height range or a growing mixed-time coefficient on the compact lift. Neither example has Wilson spatial interactions or site-gauge constraints. No physical mass gap follows.

## Resume here

Keep external tilt tests separate from the joint equilibrium law of the source and screen. In a product example, specify the number of copies before using decay of a single-copy information bound.
