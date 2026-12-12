# YM-R282 | Two controls for local readings at a heat crossing

## Result

On the actual \(SU(2)\) spatial link space use the same free link heat as in YM-R281. Consider the larger class of symmetric, strictly positive smooth transfer kernels with nonnegative operator spectrum, invariant under independent site rotations at their two ends. Two examples in this class have \(S_m=5/4,\ K_m\ge\log(5/4)\). Each passes through the rank ratio \(1+1/40\) and hence has a trace curvature above \(0.023\) somewhere. They have different implications.

1. For a spatially translation and cubic symmetric example, the law on observed links can be arbitrarily close to that of the rank-one transfer at **every heat time**. Keep any fixed number of joined arms. Observe at most \(k=o(n)\) paired links on each straight coordinate line of each heat seam, and at ordinary interior slices observe any proper subset of every such line. The chi-squared divergence from the rank-one law is \(O(k/n)\) uniformly in the heat time. At zero it vanishes exactly. Here \(n\) is the spatial period. This includes bounded-region observations even when they are repeated throughout the ordinary time direction.
2. A different, rank-two transfer has the uncorrected speed of YM-R276 uniformly \(O(1/\log V)\), with an integral equal to \(\arctan(1/2)\) and a crossing at heat time of order \(\log V\). In this example pinching cannot improve the speed. Its functions use contractible plaquette traces and are invariant even under the spatial center moves.

For each sufficiently large even \(m\) the constructions give a transfer depending on \(m\). Symmetry of a kernel means interchange of its two arguments. Only the first construction asserts translation and cubic invariance. In the first case the partial observations use deterministic sets, with \(q\) fixed, \(k<n\) and \(k/n\to0\). The claim concerns the stated spatial variables.

Both constructions use spatially nonlocal interactions in the **ordinary step**. The conclusions delimit arguments based only on the listed transfer properties and the choice of heat. Neither example is a Wilson action.

## Labels

**conjectured**. Paper arguments for independent review. Uses the trial speed of YM-R276 and the finite trace crossing of YM-R281. No measurement, numerical replay or assertion about the occurrence of these mechanisms in the physical theory.

## Evidence

### 1. Framework

Let \(m=2r\ge4\) grow through even integers, \(n=2m,\ V=n^3\). The positive-direction links of the spatial three-torus have product probability Haar measure. Write
\[
 H=-\sum_e\Delta_e,\quad R=T^r,\quad D_s=e^{-sH/2},\quad A_s=D_s R D_s,
\]
\[
 Z_q(s)={\rm Tr}\,A_s^q,\qquad N(s)=Z_2(s)/\|A_s\|_{\rm op}^2 ,\qquad
 C(s)=Z_2(s)Z_6(s)/Z_4(s)^2-1 .
\]
All Laplacians use the round unit three-sphere. The joined law for a positive integer \(q\ge2\) has \(q\) copies of the \(r\)-step arm separated by \(q\) seams \(e^{-sH}\), with all intermediate slices integrated in the trace. At zero a seam identifies its two endpoint slices. Denote the transfer with constant kernel one by \(T_{\rm ref}\). For this transfer \(N(s)=1\) for all \(s\).

Both examples below have top transfer eigenvalue one. Put \(S_m=Z_2(0)\), \(S_{2m}=Z_4(0)\) and \(K_m=2\log S_m-\log S_{2m}\). Since \(S_{2m}\le S_m\), the claimed value of \(S_m\) gives the bound on \(K_m\). At \(N(s)=1+\delta,\ \delta=1/40\), the squared eigenvalue ratios other than the largest sum to \(\delta\). The inequality of YM-R281 Section 1 gives
\[
            \frac{Z_2(s)Z_6(s)}{Z_4(s)^2}-1
                 \ge\frac{\delta(1-\delta)^2}{(1+\delta^2)^2}>0.023.
\]
This bound is purely spectral, so it applies to both examples.

### 2. Winding holonomies on every coordinate line

There are \(J=3n^2\) positively oriented straight coordinate lines of length \(n\) closing around the torus. They may share vertices, but **partition the links**. For a line \(\ell\) let \(P_\ell(x)\) be its ordered holonomy from a fixed base vertex. Changing base only conjugates it. Under product Haar each holonomy is Haar and is independent of the data on any strict subset of its line, by integrating a missing factor.

Let \(k_a(g,h)\) be the sphere heat kernel and put
\[
       L_a(g,h)=\int k_a(g,w h w^{-1})\,dw,\qquad a>0 .
\]
This strictly positive smooth kernel is heat followed by the commuting class projection. In class angle \(\theta\in[0,\pi]\) the real orthonormal basis and heat spectrum are
\[
    \chi_l(\theta)=\frac{\sin((l+1)\theta)}{\sin\theta},\qquad
    \lambda_l=l(l+2),\qquad
    L_a(g,h)=\sum_{l\ge0} e^{-a\lambda_l}\chi_l(g)\chi_l(h).
\]
At the endpoints take continuous limits. Indeed the class density is \((2/\pi)\sin^2\theta\,d\theta\), so the sine basis gives orthogonality and completeness. The radial Laplacian is \(\partial_\theta^2+2\cot\theta\,\partial_\theta\), giving the eigenvalues directly. In particular \(|\chi_l|\le l+1\) and the angle derivative is bounded by \(l(l+1)\) using the sum of the \(l+1\) exponentials with frequencies \(-l,-l+2,\ldots,l\).

For a positive parameter \(a\) choose the transfer
\[
                    T(x,y)=\prod_{\ell=1}^{J}
                        L_{a/r}(P_\ell(x),P_\ell(y)).                \tag{1}
\]
It is separately site-gauge-invariant by conjugation invariance of each argument, and invariant under translations and cubic symmetries by permutation of the lines, cyclic changes of base and inversion of holonomy. Every \(SU(2)\) character here is invariant under inversion. Also \(\chi_l(-g)=(-1)^l\chi_l(g)\). A center plane operation at both arguments simultaneously leaves (1) invariant since both character factors pick up the same sign. A center operation on just one argument need not preserve the kernel. The kernel is pointwise strictly positive, symmetric and smooth. Each line operator has nonzero eigenvalues \(e^{-(a/r)\lambda_l}\) on \(\chi_l(P_\ell)\), since pullback by a Haar holonomy is an isometry and the kernel averages over all other variables. Thus the tensor product is positive semidefinite and trace class at every fixed input. No claim of a uniform norm for the one-step kernel is needed.

In a function of one holonomy, every constituent link Laplacian acts as the group Laplacian because multiplication by fixed group elements at both ends is an isometry. Thus \(H\) has the eigenvalue \(n\lambda_l\) on this single-line basis, and \(A_s\) has the product of the corresponding eigenvalues \(e^{-(a+ns)\lambda_l}\). Its top eigenvalue is one. With
\[
                 \Xi(y)=\sum_{l\ge1} e^{-2y\lambda_l}
\]
we have \(N(s)=(1+\Xi(a+ns))^J\). Choose \(a=a_J\) by \((1+\Xi(a_J))^J=5/4\) and \(a'_J\) by \((1+\Xi(a'_J))^J=41/40\). Both exist uniquely by strict decrease, continuity and the endpoint limits. The crossing is at \(s=(a'_J-a_J)/n>0\). Since \(\Xi(y)\sim e^{-6y}\) at infinity by the series, the difference tends to
\[
                         \tfrac16\log\frac{\log(5/4)}{\log(41/40)}>0.
\]
In particular the crossing here takes place at heat time of order \(1/n\).

### 3. A uniform comparison on partial observations

For each seam, on each line, specify at most \(k<n\) edges. Observe both endpoint links of those edges. One-sided observations can be included by taking the union of their edge sets at the two ends. At each ordinary interior slice of every arm the observation may keep any proper subset of each line. All index sets are deterministic and may depend on the input and heat time. The estimate applies to the full list of these variables, hence also to functions of the list. Write \(\mu\) for its law under (1), \(\nu\) for its law under \(T_{\rm ref}\), using the same heat and number of arms.

For each fixed \(q\ge2\) there is a finite constant \(C_q\) independent of \(n,s,k\) such that
\[
          \chi^2(\mu\mid\nu)
             :=\int\left(\frac{d\mu}{d\nu}-1\right)^2d\nu
              \le \exp\!\left(C_q k s e^{-6(n-k)s}\right)-1
              \le \exp\!\left(C'_q\frac{k}{n-k}\right)-1.           \tag{2}
\]
In particular every statistic \(f\) of finite reference variance satisfies
\[
           |\mathbb E_\mu f-\mathbb E_\nu f|
                 \le\sqrt{\chi^2(\mu\mid\nu)\operatorname{Var}_\nu f}
\]
by centering and Cauchy–Schwarz. Total variation is at most half the square root of (2). The variance factor matters for an unbounded reading whose precision changes with the scale.

To prove (2), first analyze one line. Under the rank-one reference the \(q\) seams are independent. At seam \(i\) the first endpoint \(X_i\) is product Haar, and the other endpoint has links \(Y_{i,e}=X_{i,e}U_{i,e}\) for independent increments with density \(k_s(1,\cdot)\), independent of the \(X_i\). At zero each increment is the identity. Ordinary interior slice links are independent Haar. The arm from \(Y_i\) ends at \(X_{i+1}\), with cyclic indices. Weighting by the ordinary step kernels and integrating out the unobserved parts of the interior slices leaves their observed parts at their original law and the weight
\[
                     \prod_{i=1}^q L_a(P(Y_i),P(X_{i+1})).
\]
Indeed each interior holonomy remains independent Haar given all its observed links, and the class heat kernels compose across the \(r\) steps. Here \(P\) denotes this line's holonomy.

Write \(I_i\) for the observed set at seam \(i\), of size \(k_i\le k\). Given all \(X_i\), move each increment to the right past the subsequent \(X_{i,e}\)'s. This replaces it by a conjugate \(V_{i,e}\) by the ordered suffix product of the \(X_i\)'s, without changing the order of increments. Conditional on \(X_i\), these conjugates are still independent central heat increments. Define
\[
               Y_i^*=P(X_i)\prod_{e\in I_i}^{\rm ordered} V_{i,e}.
\]
Integrating the unobserved increments now gives the weight
\[
               W=\prod_{i=1}^q L_{a+(n-k_i)s}(Y_i^*,P(X_{i+1})).
\]
This uses centrality to commute each missing increment law past the fixed observed increments and the heat semigroup property. In these formulas the observed data can be written as \(X_{i,e},U_{i,e}\) on the specified edges, regardless of the suffix variables needed to compute \(V_{i,e}\).

Let \(W_0\) be the same product with \(Y_i^*\) replaced by \(P(X_i)\). It is independent of all observed data because each \(P(X_i)\) includes at least one unobserved Haar factor. The full \(X_i\) enter the conditional integrations while the observations retain just the specified subsets. Also
\[
  \mathbb E_0 |Y_i^*-P(X_i)|^2
                 =2(1-e^{-3k_i s})\le6ks
\]
in Euclidean quaternion norm, where \(\mathbb E_0\) includes all hidden reference variables. The mean quaternion of one central heat increment is \(e^{-3s}\) times the identity by the degree-one spectrum, and independence multiplies the means.

Uniformly for \(a=a_J,\ \tau\ge0\), the kernels \(L_{a+\tau}\) are bounded by an absolute constant, and their first argument Lipschitz constants in Euclidean distance are at most \(C e^{-3(a+\tau)}\). Indeed \(a_J\) is bounded below by the corresponding positive value for \(J=1\). Use the displayed character bounds and the angle Lipschitz bound \(\pi/2\) in Euclidean chord distance, which follows from the triangle inequality for geodesic distance to identity. The resulting exponentially convergent series starts at \(l=1\) for the differences. Telescoping the \(q\) factors and using the last second moment gives
\[
         \|W-W_0\|_2\le C_q e^{-3a} e^{-3(n-k)s}\sqrt{k s}.
\]

The line normalizer \(\mathbb E W=\sum_{l\ge0} e^{-q(a+ns)\lambda_l}\) is at least one. If \(\mathcal O\) denotes the observations on that line, the observed density minus one is
\[
          \frac{\mathbb E[W-W_0\mid\mathcal O]-\mathbb E[W-W_0]}
                        {\mathbb E W}
\]
under the reference. Conditional projection and centering bound its squared norm by \(\|W-W_0\|_2^2\), also at zero where the paired reference is supported on a diagonal. The lines are independent under both laws because they use disjoint links. Thus one plus the full chi-squared divergence is the product of one plus each line divergence. Finally
\[
             J e^{-6a_J}\le J\Xi(a_J)=J((5/4)^{1/J}-1)\le1/4
\]
by concavity of the \(J\)-th root. The inequality \(1+x\le e^x\) and maximization of \(s e^{-6(n-k)s}\) prove (2).

The same comparison allows the site rotations of the projected heat seam to be retained as extra observations. Independently on each seam replace \(Y_i\) by its site-rotated version, removing the rotations from the product heat kernel. Haar measure is unchanged and every adjacent transfer is separately invariant. The rotations are now independent of all link variables and can be adjoined under both laws. Transforming the observed links back uses only these rotations and the same observed subsets, so the comparison follows. There is no assumption of independent gauge variables after conditioning on an untransformed pair of endpoint slices.

One may impose the additional symmetry of independent center operations at the two ends. In (1) replace \(L_a(g,h)\) everywhere by \((L_a(g,h)+L_a(-g,h))/2\) at its corresponding time and solve anew for the tuning parameter. This discards precisely the odd indices. The positive kernel, the missing-link averaging and the tensor calculation persist. Now \(\Xi(y)\sim e^{-16y}\), the coefficient \(1/6\) in the crossing asymptotic becomes \(1/16\), and the nonconstant character series and its first angle derivative are bounded by a constant times \(e^{-8y}\) at large \(y\). Thus the squared discrepancy estimate above uses \(e^{-16(n-k)s}\) and \(Je^{-16a_J}\le1/4\). The order of (2) is unchanged.

The test is about observations in the stated joined probability laws. It gives no restriction on calculations from explicit knowledge of the nonlocal kernel, or on a growing number of independent repetitions that can resolve vanishing discrepancies. In particular there is no bound here on an observation that itself evaluates a winding holonomy.

### 4. A rank-two transfer with a long interval of small speed

We now construct a different example. Use disjoint elementary spatial plaquettes and write \(f_p={\rm Tr}\,U_p\) for the unnormalized real fundamental character. Under Haar it has mean zero, squared norm one and \(|f_p|\le2\). Also \(H f_p=12 f_p\) since its four links each have degree one. Products of these variables on disjoint plaquettes have the product Haar law and the heat acts separately. All these characters are invariant under site rotations and under the three independent spatial center moves.

Set
\[
  N=\lfloor\log_2 m\rfloor,\qquad
  n_j=2^{j-1}\lceil m^{1/4}\rceil\quad(1\le j\le N),\qquad
  L=m^2 .
\]
Here \(N\) without an argument is a block count. Use \(N\) signal blocks with \(n_j\) plaquettes and \(N\) auxiliary blocks with \(L\) plaquettes each, all disjoint in links. This is possible for all sufficiently large \(m\). For example take faces parallel to the first two axes with both base coordinates even, on every plane in the third coordinate. There are \(2m^3\) such faces with no common edge, whereas \(\sum_j n_j+N L=O(m^{5/4}+m^2\log m)\).

Fix \(c=1/4\). For any selected block \(B\) of size \(h\) put
\[
              C_B^\pm=\prod_{p\in B}(1\pm c f_p).
\]
These functions are strictly positive. On signal block \(j\) let \(E_j,O_j\) be respectively \(C_B^++C_B^-\) and \(C_B^+-C_B^-\), each divided by its own \(L^2\) norm. On the auxiliary blocks take the product choosing the minus sign on block \(j\) and plus on every other block. Normalize this product to unit norm and call it \(U_j\).

For \(s\ge0\) write
\[
 u=c^2e^{-12s},\qquad x=x(s)=\operatorname{arctanh}u,\qquad
 x_0=x(0),\qquad p_s=e^{-4Lx(s)} .
\]
The heat \(D_s\) acting on \(C_B^\pm\) simply replaces \(c\) by \(c e^{-6s}\), by expanding the product of disjoint degree-one plaquette characters. The two resulting functions have equal squared norm \((1+u)^h\) and pairing \((1-u)^h\). Thus their normalized overlap is \(e^{-2hx}\). Taking sums and differences proves
\[
 \begin{split}
    \langle D_s E_j,D_s O_j\rangle&=0,\\
    \frac{\|D_s O_j\|^2}{\|D_s E_j\|^2}
                       &=\frac{\tanh(n_j x)}{\tanh(n_j x_0)},\\
    \left|\frac{O_j}{E_j}\right|
                       &\le\frac{1}{\sqrt{\tanh(n_j x_0)}} .
 \end{split}                                                       \tag{3}
\]
The pointwise bound uses positivity of the two unnormalized functions. The vectors \(D_s U_j\) all have equal norm and any two with distinct indices have normalized overlap \(p_s\) since they differ in exactly two auxiliary blocks.

Define
\[
 \begin{split}
   \psi&=\frac{\sum_{j=1}^N U_j}
                   {\sqrt{N(1+(N-1)p_0)}}\prod_{i=1}^N E_i ,\\
   \phi&=\frac1{\sqrt N}\sum_{j=1}^N U_j O_j\prod_{i\ne j} E_i .
 \end{split}                                                       \tag{4}
\]
These are real orthonormal vectors by the overlap computation and the orthogonality in (3). In particular the terms in the second line are pairwise orthogonal. The vector \(\psi\) is strictly positive. At each configuration the ratio \(\phi/\psi\) is \(\sqrt{1+(N-1)p_0}\) times an average of \(O_j/E_j\) with positive weights \(U_j/\sum_i U_i\).

For \(d=1/4\) take the transfer
\[
          T=P_\psi+\alpha P_\phi,\qquad \alpha=d^{1/m},
\]
where \(P_f\) denotes orthogonal projection onto a unit vector \(f\). This operator is positive semidefinite. Its kernel is pointwise strictly positive for all sufficiently large \(m\). Indeed
\[
       \alpha\|\phi/\psi\|_\infty^2
           \le\alpha\frac{1+(N-1)e^{-4L x_0}}{\tanh(n_1 x_0)}<1 .
\]
The fraction is \(1+o(1/m)\) because \(n_1\ge m^{1/4}\), while \(1-\alpha\sim(\log4)/m\). This proves strict positivity by factoring out \(\psi(X)\psi(Y)\) from the kernel. It is smooth and separately site-gauge-invariant, with no dependence on unused links. The arrangement of blocks need not be translation invariant.

### 5. Exact rank and speed of the block example

Now \(R=P_\psi+\sqrt d\,P_\phi\). The two heated vectors \(D_s\psi,D_s\phi\) remain orthogonal by (3), so the nonzero eigenvalues of \(A_s\) are \(\|D_s\psi\|^2,\sqrt d\,\|D_s\phi\|^2\). In the ratio their common auxiliary norm and product of even-block norms cancel. Explicitly, define
\[
       b(s)=\frac{1+(N-1)p_0}{1+(N-1)p_s},\qquad
       G(s)=\frac1N\sum_{j=1}^N\frac{\tanh(n_j x(s))}{\tanh(n_j x_0)} .
\]
The ratio of the second eigenvalue to the first is
\[
                y(s)=\sqrt d\, b(s)G(s),\qquad N(s)=1+y(s)^2.       \tag{5}
\]
In particular it is the ratio itself that contains the average of the hyperbolic tangents. It decreases strictly from \(\sqrt d<1\) to zero, since \(p_s\) increases and each summand in \(G\) decreases. This proves the eigenvalue ordering as well as \(S_m=1+d\).

The crossing \(y(s)^2=1/40\) is unique and occurs at \(s\asymp\log V\). For example at \(s_-=(\log m)/96\) we have \(n_1 x(s_-)\to\infty\) and \(Lx(s_-)\to\infty\) as positive powers of \(m\). Hence \(G(s_-)\to1,\ b(s_-)\to1\). At \(s_+=(\log m)/8\), \(n_N x(s_+)=O(m^{-1/4})\) so \(G(s_+)\to0\). This puts the crossing between the two indicated times on a tail. Every fixed heat time leaves \(N(s)\to5/4\).

Let \(B_s=A_s/\|A_s\|_{\rm HS}\) and use the speed of YM-R276,
\[
              \sigma_s^2={\rm Tr}(B_s H B_s H)
                                   -({\rm Tr}(B_s^2H))^2 .
\]
For the two nonzero eigenspaces the off-diagonal matrix element of \(H\) vanishes. In fact differentiating \(\langle D_s\psi,D_s\phi\rangle=0\) gives \(\langle D_s\psi,H D_s\phi\rangle=0\). All functions have finite harmonic expansions here. If \(h_1,h_2\) are the two trial energy expectations on the normalized heated vectors, differentiating their squared norms gives \(y'/y=h_1-h_2\). Thus the full speed and the pinched speed are identical and satisfy
\[
       \sigma_s=\frac{y(s)|h_1-h_2|}{1+y(s)^2}
                    =\left|\frac{d}{ds}\arctan y(s)\right|,\qquad
       \int_0^\infty \sigma_s\,ds=\arctan(1/2).                      \tag{6}
\]
The zero eigenspace drops out of the two traces in this computation.

To bound the speed uniformly, \(|x'(s)|\le Cx(s)\) by differentiating the inverse hyperbolic tangent on \(0\le u\le c^2\). Also \(\tanh(n_j x_0)\ge\tanh x_0>0\). Therefore
\[
      |G'(s)|\le \frac C N\sum_j n_j x\,\operatorname{sech}^2(n_jx)
                       \le C'/N,\qquad
              G(s)\le C n_N x/N .
\]
The arguments \(n_j x\) double. Those at most one sum to at most two, and for those above one use \(\operatorname{sech}^2 z\le4e^{-2z}\) and the decrease of \(z e^{-2z}\) there. For the bound on \(G\) use \(\tanh z\le z\) and \(\sum n_j\le2n_N\). Meanwhile
\[
                |b'(s)|\le C N L x\, e^{-4Lx},\qquad
        |b'(s)|G(s)\le C\frac{n_N}{L}(Lx)^2 e^{-4Lx}
                              \le C' m^{-3/4}.
\]
These inequalities use \(1+(N-1)p_0\le2\) on a tail and the denominator at least one. Together with \(b(s)\le1\) this proves
\[
                         \sup_{s\ge0}\sigma_s\le C/\log V .          \tag{7}
\]
Conversely the variation from \(s_-\) to \(s_+\) tends to \(\arctan(1/2)\) by (5)–(6), so the order of this supremum cannot be improved for the example. No fixed positive lower threshold on the speed somewhere along the failed trace test follows in this class. This includes the speed at a spectral crossing.

### 6. Scope of the two comparisons

In (1) the ordinary step directly couples holonomies winding all the way around a spatial line. In (4) its kernel compares products over growing collections of contractible plaquettes through global functions of the whole slice. Neither kernel was obtained by integrating a local Wilson layer with its magnetic half weights. The first result excludes a constant separation of the specified observation laws over the stated larger class. It does not exclude detection by whole-line observations, growing sample counts or explicit nonlocal weight evaluations. The second shows that a pointwise small mixed heat covariance may accompany a compulsory constant rank crossing. It does not invalidate a uniform upper bound on the integrated speed with the required numerical constant. In the latter example (6) is exactly the cost of the angle change.

## Not done / not checked

GAP: These controls give no obstruction specific to the ordinary Wilson step. A successful localization theorem may use the spatial restrictions on its link interaction, quantitative regularity beyond positivity, or additional information on the joined measures. No physical seed or mass-gap claim follows.

## Resume here

For a proposed local test, identify where the actual ordinary Wilson layer enters the proof. In the winding example a local view under the full joined law can have the same limit as the rank-one reference at the crossing \(s_c\asymp1/n\) where \(C(s_c)>0.023\). In the block example the speed calculation loses a factor of order \(\log V\) if the duration of the change is omitted. Its integral \(\arctan(1/2)=\arcsin\sqrt{1-1/S_m}\) attains equality in YM-R276 (2).
