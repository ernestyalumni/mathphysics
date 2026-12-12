# YM-R364 | A dual estimate for the opposite row on a Wilson ring

## Result

Take the ordinary fundamental \(SU(2)\) Wilson field of time period \(m=2r\ge4\), spatial periods \(2m\), positive coupling \(t\), probability Haar on links and unit round metrics. Write \(X_j\) for the spatial field at time \(j\) modulo the time period, \(X=X_0,\ Y=X_r\), and
\[
 C_0=X,\qquad C_j=(X_j,X_{-j})\qquad(1\le j<r).
\]
Use the actual ring conditional densities \(p_j(y)=p(Y=y\mid C_j)\) relative to spatial probability Haar \(\sigma\). For \(1\le k<r\) define the bounded loss
\[
             \delta_k=\mathbb E\int(\sqrt{p_k(y)}-\sqrt{p_0(y)})^2
                                  \,d\sigma(y)\in[0,2].
\]
All expectations here use the unpinned field. In particular the argument \(y\) in these functions is integrated against a fixed reference.

At the same spatial geometry and coupling let \(T\) be the positive projected transfer, \(S_j={\rm Tr}(T/\|T\|)^j\), \(K_m=\log(S_m^2/S_{2m})\), and put
\[
        F_m(x,x')=\frac{T^m(x,x')}
                     {\sqrt{T^m(x,x)T^m(x',x')}}\in[0,1].
\]
Let \(X(s)\) denote the same spatial slice at stochastic time \(s\) under stationary heat with form \(\int|du|^2d\mathbb P\) on the full field, starting at the original configuration. All links move. Let \(X'\) have the slice marginal independently of that field and heat. We propose
\[
 \boxed{\begin{aligned}
   1-\mathbb E F_m(X,X(s))
      &\le \delta_k\left(1+\frac{\sqrt{1+c_*ts}}{k}\right)^2,\\
   1-1/S_m
      &\le D(s)+\delta_k\left(1+\frac{\sqrt{1+c_*ts}}{k}\right)^2,\\
   D(s)&=\mathbb E F_m(X,X(s))-\mathbb E F_m(X,X'),\qquad
                         c_*=1+\sqrt{13}.
 \end{aligned}}                                                     \tag{1}
\]
Thus the second right side strictly below \(1-e^{-1/40}\) implies \(K_m<1/20\). For \(k\) a fixed fraction of \(m\) one may take \(s\) a fixed multiple of \(m^2/t\) with a bounded coefficient on \(\delta_k\). The two tests \(\delta_k,D(s)\) use bounded quantities. They can still involve difficult transfer integrals.

A spectral alternative uses only the weight of a single centered row feature below one energy. There is also an estimate using its inverse energy without a cutoff. Neither estimate requires bounds for every posterior, a heat trace or a sum of absolute scores over links.

## Labels

**conjectured**. Finite paper argument. It uses the spatial row convention of YM-R352 and the geometry of unconditioned stochastic heat in YM-R294. The proof below includes the needed conditional law and the partial Bochner estimate. The optional entropy comparison uses the separate ring bound in YM-R296. No measurements, formal replay or physical gap assertion.

## Evidence

### 1. Unit rows and the law at a separating pair

Use \(d\mathbb P=Z^{-1}e^{-tS}dU\) on all links, where \(S\) is the sum of the prices \(1-\operatorname{Re}U_p\) over elementary faces in unit quaternion notation. If \(M\) is the spatial magnetic price and \(G\) the intervening list of temporal links, the transfer step is
\[
 T(x,z)=e^{-t(M(x)+M(z))/2}
                 \int e^{-t\|x-G\cdot z\|^2/2}\,dG .
\]
The norm uses the ambient quaternion array, and the site action sends \(z_{ab}\) to \(G_a z_{ab}G_b^{-1}\). The kernel before projection is positive semidefinite by the Gaussian factorization, or by the power series of the exponential of the scalar product. The averaging projection commutes with the step by common site invariance. Integrating all temporal links thus gives the cyclic product of the displayed continuous strictly positive kernels, with normalizer \({\rm Tr}\,T^m\). Powers have the usual kernel composition relative to \(\sigma\).

The list \(C_0,C_1,\ldots,C_{r-1},Y\) is a Markov chain. Cutting at \(X_j,X_{-j}\) separates the inner part around \(X\) from the outer part around \(Y\). Explicitly,
\[
       p_j(y)=\frac{T^{r-j}(X_j,y)T^{r-j}(y,X_{-j})}
                          {T^{m-2j}(X_j,X_{-j})}\qquad (0\le j<r).
\]
This formula at \(j=0\) uses the same spatial field at both ends. In particular \(\mathbb E[p_k(y)\mid X]=p_0(y)\).

Write \(s_j=\sqrt{p_j}\) in the real Hilbert space \(\mathcal H=L^2(\sigma)\), with norm one for every realization. Norms and inner products without a pointwise subscript below include the full probability and the output Hilbert space when applicable. Set
\[
     f=s_0-\mathbb E s_0,\qquad v=\|f\|^2,\qquad
                     v_k=1-\|\mathbb E s_k\|_{\mathcal H}^2 .
\]
Jensen gives \(\mathbb E[s_k\mid X]\le s_0\) pointwise in the output, hence \(v_k\ge v\). The inner product of two rows \(s_0\) at inputs \(x,x'\) is \(F_m(x,x')\). If \(\rho\) denotes the spatial marginal, then \(d\rho/d\sigma=T^m(x,x)/{\rm Tr}\,T^m\). Multiplication by \(\sqrt{d\rho/d\sigma}\) carries the operator of \(F_m\) on \(L^2(\rho)\) to \(T^m/{\rm Tr}\,T^m\). Its operator norm is \(1/S_m\). This proves
\[
  1-1/S_m\le v=1-\mathbb E F_m(X,X')\le1-e^{-K_m}.                    \tag{2}
\]
For the last inequality integrate \(F_m^2\le F_m\) and use the squared Hilbert–Schmidt norm. We may assume \(v>0\) since otherwise the feature is constant and (1) is immediate. Also \(K_m\le2\log S_m\), which gives the stated threshold.

### 2. A partial Bochner estimate

Write \(\mathcal L=-\Delta+t\,dS\cdot d\) for the nonnegative full generator. In each layer include all its spatial links and all forward temporal links from that layer. Make one block from layer zero, one block from each pair of layers \(j,-j\) for \(1\le j<r\), and one from layer \(r\). Let \(\mathcal L_j\) use the Laplacian and drift restricted to block \(j\). These operators sum to \(\mathcal L\) and are symmetric by integration by parts against \(\mathbb P\). For a smooth real function \(u\) we claim
\[
        \sum_{j=0}^r\|\mathcal L_j u\|^2
                  \le\|\mathcal L u\|^2+c_*t\langle u,\mathcal L u\rangle.
                                                                         \tag{3}
\]

In detail, integrating twice in product coordinates gives
\[
 \langle\mathcal L_i u,\mathcal L_j u\rangle
   =\mathbb E\|\nabla_j d_i u\|^2
       +2{\bf1}_{i=j}\,\mathbb E|d_i u|^2
       +t\,\mathbb E\,{\rm Hess}_{ij}S(\nabla_i u,\nabla_j u).
\]
Here \(d_i u\) is the block differential and \(\nabla_j d_i u\) its block covariant derivative. To see the identity, write the left side as the integral of \(d_i u\cdot d_i\mathcal L_j u\). Commuting \(d_i\) through the negative block Laplacian gives the covariant negative Laplacian on \(d_i u\), with the Ricci term only in its own block. The unit three-sphere has sectional curvature one and Ricci tensor twice its metric, with the same Ricci coefficient on a product. Differentiating the drift adds the indicated Hessian and the covariant drift on \(d_i u\). The latter combines with the covariant negative Laplacian by weighted integration by parts to give the first term. For \(i\ne j\) the derivatives commute on the different factors. In particular the curvature terms cancel when subtracting the sum of block squares from the full square.

Only cross-block Hessians of temporal plaquettes are needed in the difference. Within a plaquette, the mixed second derivative on two distinct links has absolute value at most the product of the two tangent norms, since all other factors are unit quaternions and inversion preserves tangent norms. Each temporal plaquette has three links in its starting layer and the opposite spatial link in its ending layer. In the sum of absolute off-block terms, a spatial link has at most two spatial partners and two temporal partners counted with multiplicity. Indeed it has the other spatial link in each of its two temporal faces, and the two temporal links only when it is the ending spatial link. A temporal link has at most six spatial partners, one for each incident temporal face. Grouping layers can only discard terms.

For the resulting symmetric nonnegative matrix of multiplicities, give weight one to spatial links and \(6/c_*\) to temporal links. The weighted row ratios are at most \(2+12/c_*=c_*\) and \(c_*\), respectively. Equivalently use \(2a_i a_j\le a_i^2 w_j/w_i+a_j^2 w_i/w_j\) on every unordered pair with \(a_i\) the length of the link gradient. This bounds the absolute off-block Hessian sum by \(c_*|du|^2\). Dropping the nonnegative cross derivative squares in the full square proves (3).

The argument sums over the coordinates of \(\mathcal H\). Below the generator acts on field variables only. The compact product and smooth strictly positive density give the nonnegative self-adjoint generator with constants as its nullspace, and a positive gap at each fixed finite geometry. For instance the ordinary compact product Poincaré inequality transfers by the finite upper and positive lower density bounds. No uniform size estimate on that gap is used. Smooth test functions suffice in (3), and the resolvent and inverse applications below follow by smoothing or finite eigenfunction sums for the elliptic generator. The rows are smooth in their field arguments at each fixed geometry. All components of \(f\) are site invariant and even under reflection in the time-zero slice. The full heat and resolvents preserve those symmetries.

### 3. One terminal row and disjoint derivatives

Fix \(k\). Use the martingale
\[
                h_j=\mathbb E[s_k\mid C_j],\qquad 0\le j\le k.
\]
The Markov property identifies these with conditional expectations given the full list through \(C_j\). This is a martingale of the **terminal square root**. In general \(h_j\ne s_j\). Put \(c=\langle f,s_k\rangle\). Then
\[
   \langle f,h_j\rangle=c,\qquad
   \sum_{j<k}\|h_{j+1}-h_j\|^2
           =v_k-\|h_0-\mathbb E s_k\|^2\le v_k-c^2/v .               \tag{4}
\]
The last inequality is Cauchy against \(f\).

Suppose an estimate \(c\le \rho_*\sqrt{v v_k}\) has been proved, with \(0\le\rho_*\le1\). Then
\[
 \begin{aligned}
      1-\delta_k/2
        &=\langle s_0,s_k\rangle\\
        &\le \sqrt{(1-v)(1-v_k)}+\rho_*\sqrt{v v_k}
         \le 1-(1-\rho_*)v .
 \end{aligned}                                                       \tag{5}
\]
For the last step use the arithmetic mean on both terms and \(v_k\ge v\).

For any smooth \(\mathcal H\)-valued test \(u\),
\[
    \langle \mathcal L u,h_j\rangle
          =\langle\mathcal L_j u,h_j-h_{j+1}\rangle
                           \qquad (0\le j<k).
\]
Indeed \(h_j\) uses only the spatial coordinates in block \(j\), and \(h_{j+1}\) uses none in it. The identity is integration by parts, requiring no conditional independence of the two block generators. Averaging over \(j\), using (3)–(4) and centering \(h_j\) in the residual gives
\[
 c\le \sqrt{v_k}\,\|f-\mathcal L u\|
      +\frac{\sqrt{v_k-c^2/v}}{k}
               \big(\|\mathcal L u\|^2+
                           c_*t\langle u,\mathcal L u\rangle\big)^{1/2}.
                                                                         \tag{6}
\]
One factor \(1/k\) comes from the average. The two sums after Cauchy are bounded independently of the number of blocks by (3) and (4).

An inverse-energy option is obtained by putting \(u=\mathcal L^{-1}f\) on the complement of constants. Set
\[
                  R_f=\frac{\langle f,\mathcal L^{-1}f\rangle}{v}.
\]
Solving (6) for nonnegative \(c\), with negative \(c\) automatic in the upper bound, gives
\[
 \boxed{\quad
  \left(1-\sqrt{\frac{1+c_*t R_f}{1+c_*t R_f+k^2}}\right)v
                                    \le \delta_k/2 .
       \quad}                                                       \tag{7}
\]
This uses (5). A Poincaré gap \(\lambda\) on the invariant even sector allows \(R_f\le1/\lambda\). Only spectral weights actually present in \(f\) enter \(R_f\). With a full gap input one can also use the exponential maximal correlation estimate of YM-R198 directly in (5) if available. An eigenvalue with tiny visible weight can still affect \(R_f\), which motivates the cutoff below.

### 4. Regularization and one bounded heat score

For \(a>0\) let
\[
    w_a=\frac1v\left\langle f,
            \frac{a(\mathcal L+c_*t)}
                 {(k^2+a)\mathcal L+a c_*t}\, f\right\rangle .
\]
This lies in \([0,1]\). For \(c\ge0\) put \(b=c/\sqrt{v v_k}\). Squaring (6) by weighted Cauchy gives
\[
 b^2\le\left(1+\frac{1-b^2}{a}\right)
     \frac{1}{v}\left[\|f-\mathcal L u\|^2+
        \frac{a}{k^2}\big(\|\mathcal L u\|^2+
                                    c_*t\langle u,\mathcal L u\rangle\big)\right].
\]
The minimum of the last normalized square bracket is \(w_a\), by completing the square at each spectral value. One minimizer is
\(u=k^2[(k^2+a)\mathcal L+a c_*t]^{-1}f\). Therefore \(b^2\le (1+a)w_a/(a+w_a)\). In (5) one can use
\[
       \rho_*=\sqrt{\frac{(1+a)w_a}{a+w_a}},\qquad
       v(1-w_a)\le\frac{1+a}{a}\delta_k .                           \tag{8}
\]
The first expression is admissible for either sign of \(c\). The inequality follows from \(1-\rho_*\ge (1-\rho_*^2)/2\).

Set \(\eta=a c_*t/(k^2+a)\). In the functional calculus,
\[
     v(1-w_a)=\frac{k^2}{k^2+a}
                \langle f,\mathcal L(\mathcal L+\eta)^{-1}f\rangle .
\]
For every \(\xi\ge0\) and \(s>0\),
\[
   {\bf1}_{\xi\ge1/s},\quad 1-e^{-s\xi}
          \ \le\ \min(1,s\xi)\ \le\ (1+s\eta)\frac{\xi}{\xi+\eta}.
\]
For either of the two multipliers \(B_s(\xi)\) on the left, (8) now gives
\[
 \begin{aligned}
    \langle f,B_s(\mathcal L)f\rangle
       &\le\delta_k(1+a)\left(\frac1a+\frac{1+c_*ts}{k^2}\right)\\
       &\le\delta_k\left(1+\frac{\sqrt{1+c_*ts}}{k}\right)^2
                   \qquad\text{at }a=k/\sqrt{1+c_*ts}.
 \end{aligned}                                                       \tag{9}
\]
This proves the spectral alternative
\[
  1-1/S_m\le\|{\bf1}_{(0,1/s)}(\mathcal L)f\|^2+
                        \delta_k\left(1+\frac{\sqrt{1+c_*ts}}k\right)^2 .
\]
For the heat option, stationarity and the row inner product give
\[
          \langle f,e^{-s\mathcal L}f\rangle=D(s),\qquad
          \langle f,(1-e^{-s\mathcal L})f\rangle
                              =1-\mathbb E F_m(X,X(s)).
\]
In particular \(0\le D(s)\le v\). This proves (1). No cross term involves an independently chosen terminal heat trajectory with its initial slice pinned throughout.

### 5. Relation to the pinned budget and the scale of the input

Let \(B_k=I(Y:X_k\mid X)\) on the true ring. Jensen for affinity under the first law gives the usual bound of squared Hellinger distance by relative entropy, with squared distance here the full squared norm. Consequently
\[
 \delta_k\le 2\big(1-e^{-I(Y:C_k\mid X)/2}\big)
                 \le I(Y:C_k\mid X)\le 2B_k .                       \tag{10}
\]
Indeed \(p(Y\mid X,C_k)=p_k\) by separation, so the averaged divergence is that conditional information. For the last inequality use the independence of the two arcs given \(X,Y\) and reflection symmetry. Their two separate conditional informations sum to \(2B_k\), and their joint information subtracts \(I(X_k:X_{-k}\mid X)\) from this sum. If YM-R296 (1) is used as well, then \(B_k\le\log(S_{m-2k}/S_m)\). The bounded loss in (1) requires no upper bound on that ratio.

For a sufficient scale example let \(m=LM\) along eligible meshes, take \(k=\lfloor m/4\rfloor\), \(s=\tau m^2/t\) with fixed \(\tau>0\), and \(t\asymp\log M\). The coefficient on \(\delta_k\) tends to \((1+4\sqrt{c_*\tau})^2\) for every fixed \(L\). If the upper limits of both \(\delta_k,D(s)\) at fixed \(L\) tend to zero as \(L\to\infty\), one fixed eligible \(L\) gives \(K_m<1/20\) for all sufficiently fine meshes there. Alternatively when \(R_f\le A M^2/t\) with one \(A\), the square root in (7) has upper limit \(O_A(1/L)\) and the bounded Euclidean loss alone remains to estimate.

## Not done / not checked

GAP: Neither the Euclidean loss nor the heat excess is estimated at the required physical scale. A small heat excess by itself does not enter (1) without the other term. The score \(F_m\) uses a long transfer kernel and its diagonal, even though its values are bounded. The heat observation is on the full unpinned field. No conditional heat or center-sector restriction can be substituted without a further argument. The threshold here is a finite transfer statement and gives no assertion of continuum existence, uniqueness or physical mass gap.

## Resume here

Check the division of temporal faces in (3), the terminal conditional mean in (4) and the location of the spectral minimizer in (8). For a positive application seek a small bounded loss at a growing separation together with decorrelation of the same unit row under one physical stochastic heat time.
