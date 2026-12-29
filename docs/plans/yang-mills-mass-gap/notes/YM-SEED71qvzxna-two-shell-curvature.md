# YM-SEED71qvzxna. Two integrations in a periodic Wilson chart just beyond the first power

## Result and scope

Use the four-dimensional SU(2) Wilson law, probability Haar, price \(1-\operatorname{Re}U_f\) in unit quaternions, coupling t and integer periods \(b\le N_i\le2b\), \(W=\prod_i N_i\). Use the product chart of SEED71qvzxma (3) with the twelve angles, site gauge pinned at zero and ordinary transverse space \(\mathscr V\) of mean-zero, co-closed links. In particular the link representative is **\(e^{v_{x,i}}e^{a_i}\)**. Write \(S_a(v)\) for the action and \(j_a(v)\) for the full log Jacobian with \(j_a(0)\) subtracted. All norms of arrays are counting norms. Put
\[
 \begin{gathered}
 L=\log t,\quad \lambda=t^{-1/2},\quad d=b^{-1}\asymp\lambda^{2+\sigma},
 \quad 0\le\sigma\le 0.0005,\qquad \theta=d/\lambda,\\
 R=\lambda^{0.01},\qquad r=\lambda^{1.001},\qquad
 D=-\Delta,\quad \rho_k^2=\sum_i|1-e^{\mathrm i k_i}|^2,\qquad
 \rho_\infty(k)=\max_i|1-e^{\mathrm i k_i}|.
 \end{gathered}                                                     \tag{1}
\]
Write \(O_L,\lesssim_L\) to allow fixed powers of L. Assume
\(\max_i N_i|a_i|\le .55\pi,\ b\,{\rm dist}(a,\mathcal C)\le\kappa\)
for the collinear cone \(\mathcal C\). Split \(\mathscr V\) orthogonally by \(\rho_\infty\) into soft S below r, middle M from r inclusive to R exclusive, and high H from R inclusive. For fixed \(J\ge2\), use the open product
\[
 \begin{gathered}
 v=\lambda(z+m+y),\qquad z\in S,\quad m\in M,\quad y\in H,\\
 \|z\|_\infty<\epsilon\theta,\qquad
 \|m\|_\infty<R L^J,\qquad \lambda\|y\|_\infty<c_* R .
 \end{gathered}                                                     \tag{2}
\]
Take \(\kappa,\epsilon,c_*\) sufficiently small and fixed. Use Lebesgue measure in the indicated spaces, \(x=z+m\), and
\[
  V(u)=\lambda^{-2}(S_a(\lambda u)-S_a(0))-j_a(\lambda u),\quad
  \Psi(x)=-\log\int_H e^{-V(x+y)}dy,\quad
  \Phi(z)=-\log\int_M e^{-\Psi(z+m)}dm ,
\]
where every integral uses (2). The proposed estimates are
\[
             V''|_H\succeq D/2,\qquad
   cD|_M\preceq\Psi''|_M\preceq CD|_M,\qquad
   cD|_S\preceq\Phi''|_S\preceq CD|_S .                            \tag{3}
\]
At each allowed a the normalized product-domain law gives superpolynomially small probability to exceeding half of any of the three cutoffs. This is a local chart assertion. In particular it does not assert coverage on the original torus.

**Conjectured**, for independent paper review. The separate two-loop input is the following estimate from SEED71qvzxnc, used only at zero background. Let \(Q_H(v)=P_H S_0''(v)P_H|_H\) and let \(G_H(v)\) be its inverse with zero extension. In R360 (4) replace the action derivatives and log Jacobian Taylor tensors by their values at v, and use \(G_H(v)\) for every covariance. Keep the entire angular Jacobian. Denote that unnormalized expression by
\[
 W\beta_H(v)=\tfrac12 j_0''(v):G_H(v)
 -\tfrac18 S_0^{(4)}(v):G_H(v)^{\otimes2}
 +\tfrac1{12}(S_0^{(3)}(v))^{\otimes2}:G_H(v)^{\otimes3}.
\]
All lines in the last term join the two vertices. We require
\[
             |(W\beta_H)''(0)[h,h]|\lesssim_L R
                         \qquad (h\in S,\ \|h\|=1).                \tag{4}
\]
Translation makes this a test at each nonzero soft frequency separately. A constant bound would not suffice. Here is the pinned evidence for this **Source-claim** and the earlier estimates.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 725741df9 "$N" | grep -E '/YM-(R(351|358|359|360|369|373|375|404)-|SEED71qvzx(ma|mj|nc)-)'
~~~

Apply SEED71qvzxnc (2) with cutoff R, after taking its ambient product-chart extension before projection. The rest uses the deterministic constant-background and slice results of R351, R358–360, R369, R373 and R375, with SEED71qvzxma and SEED71qvzxmj for methods. No conclusion of SEED71qvzxma at larger b is assumed. No numerical verification.

### 1. Initial chart and high tails

Write \(P_B\) for the transverse projector on a band B, \(G_B=P_B D^{-1},\ A_B=G_B^{1/2}\). Use zero extensions, always excluding constants. The R375 injectivity argument and R373 complement inverse use the small sum
\[
           b\lambda\|z\|_\infty+
       r^{-1}\lambda\|m\|_\infty+R^{-1}\lambda\|y\|_\infty.
\]
Indeed the paired gradient estimate R375 (3) and the operator estimate R369 (7) are linear in the co-closed multiplier. Apply them separately with the lower support thresholds r and R on the two upper pieces. The first contribution is at most \(\epsilon\), the second is \(O_L(\lambda R/r)=o(1)\), and the third is at most \(c_*\). The same check works along segments of the product domain. We use both R373 (5) and the coordinate derivative bound there. By R351 the bare \(Q_a=S_a''(0)\) is comparable to D on the entire slice. On H the first-difference estimate of R404 (7) with \(|a|+\|\lambda(x+y)\|_\infty\le(c_*+o(1))R\), and the \(O(\lambda^2)\) Jacobian Hessian, give the first bound of (3).

At fixed x, the high conditional has the variance and centered linear moment bounds in the metric D by convex exhaustion, including all linear tilts. The inverse diagonal is bounded. Its mean is \(O_L(\lambda/R^2)\) in maximum norm. To see this, temporarily assume the maximum is at most one. Centered coordinates then have bounded fixed moments. Since \(R/\lambda\) tends to infinity by a power, ordinary high integrations by parts cost \(O(t^{-\infty})\), meaning smaller than every prescribed inverse power. As in R373 §2 insert a product cutoff on the outer half of the domain and use the centered linear tails. In the mean equation the constant score is absent, \(P_H Q_a x=0\), \(Q_a-D\) costs \(O(d)\) per coordinate in expectation, and the nonlinear and Jacobian terms cost \(O(\lambda)\) by Taylor and the coordinate derivative bound. The high inverse has maximum-norm cost \(O_L(R^{-2})\) by R373 §2. At \(x=0\) translation gives mean zero. Continuity along the segment to x closes the estimate. Thus \(\|\,\|y\|_\infty\|_{L^p}=O_{L,p}(1)\) for every fixed p. Throughout we suppress negligible boundary errors of polynomially bounded tests, including any fixed polynomial number of entries.

### 2. Bounds for a finite Gaussian expansion

This section explains why the ordinary finite-box Taylor coefficients can be used with uniform error. A bound on a total action remainder multiplied by W would not work.

For a finite translation-invariant tensor fix any one input index and sum the absolute coefficients over all its other indices, taking the supremum over the fixed index. We use the largest of these **rooted sums** over all choices of leg. Direction and color have bounded multiplicity. Products connected by contracting an index have the product bound, by summing outward from the fixed index. Further identifications, or bounded pointwise Gaussian pairings, can be estimated in absolute value. The corresponding kernels with two free indices have the same second-norm operator bound by row and column sums. This allows two unit test vectors in a scalar expression. With one unit mark the gradient has bounded second norm, at cost of the tensor bound times fixed powers of the maximum remaining entry. A single free coordinate costs just the absolute bound.

The local action derivatives of fixed order have bounded rooted sums. Those of \(j_0\) at the origin through order four have \(O_L(1)\) sums. In SEED71qvzxmj (3) each nonlocal term is a trace of a cycle with at most four kernels bounded by \(C(1+\operatorname{dist})^{-3}\), interspersed with local diagonal factors. Such an absolute cycle rooted at a fixed site costs \(O_L(1)\). Indeed two convoluted kernels cost \(C(1+\operatorname{dist})^{-2}\) by the four-dimensional shell sum. At length four use its squared sum. Constant columns are included. The same bounds apply to mixed unnormalized angle derivatives of total order at most four by summing their entries as constants.

Here are details for Taylor remainders of the determinant at the random input. Write \(v=\lambda(x+y)\), \(s=|a|+\|v\|_\infty\), so \(s=O_L(\lambda)\) in every fixed probability norm. In the complement representation of SEED71qvzxmj (3) write \(M_c=I+\Delta,\ N=M_c^{-1}\), with determinant on the projected space and \(\|N\|\le C\). Denote a first derivative matrix at the origin with a unit link test by H' and the complement projection by P. As in that note (4),
\[
  \|\Delta H'\|_{\rm HS}+\|H'\Delta\|_{\rm HS}
     +\|\Delta P e_i\|+\|e_j^*K\Delta\|\lesssim_L s .               \tag{5}
\]
Here K is any of the fixed kernel list there, and the bounds are uniform in the mark. They also hold with the appropriate extra local coefficient norms if H' changes. In particular the differences of \(j'_a\) and \(j''_a\) after removing the degree-one Taylor terms about \((0,0)\) are \(O_L(s^2)\), for the gradient per entry and Hessian in operator norm. Use \(N=I-\Delta+\Delta N\Delta\) in the two traces as in that proof. These degree-one remainder bounds are pointwise.

We need one improvement. After removing the degree-two Taylor terms the remainder in \(j''_a(v)\) is \(O_L(\lambda^2 R)\) in each fixed probability norm of the operator norm. Using \(\|\Delta\|=O_L(\lambda/R)\) would be wrong in the presence of soft modes. Instead,
\[
            \|\Delta^2 H'\|_{\rm HS}+\|\Delta^2 P e_i\|
                           \lesssim_L \lambda R                      \tag{6}
\]
in those probability norms. The operator norm of \(\Delta\) is bounded by §1. Let Q project onto frequencies \(\rho\le s_0=R^2\), including zero. On \(1-Q\), \(\|\Delta(1-Q)\|\le C s/s_0\) by the order minus one kernels. In \(Q\Delta H'\) all terms except the linear high term \(U=P\operatorname{ad}(\lambda y) B_0 P\) cost \(O_L(\lambda R)\) by (5), since the other diagonal coefficients are \(O_L(d+\lambda R+s^2)\) in probability norms. This applies also to \(Q\Delta P e_i\).

For U, \(\|U\|\le C\lambda\|y\|_\infty/R\) by R369 (7). Also
\[
             \sup_i\|Q U P e_i\|\lesssim_L s_0^2\lambda/R .
\]
Indeed in this expression the input to \(B_0P\) may first be restricted smoothly to \(\rho\ge R/2\) since the high field multiplier has \(\rho_\infty\ge R\) and the output is low. The first norm of the restricted kernel is \(O(1/R)\) by smooth dyadic summation, and the columns of QP have second norm \(O(s_0^2)\). Now \(H'\) is a sum \(P\,{\rm diag}(h')K\) with \(\|h'\|\le C\). For K restricted on the right to Q use its row second norm \(O(s_0)\) together with \(\|U\|\). On \(1-Q\) its operator norm is \(O(1/s_0)\), so use the preceding column estimate on \(QUP\,{\rm diag}(h')\). This gives \(O_L(s_0\lambda/R)\) in both cases. It proves (6) by splitting between the two factors of \(\Delta\) and using (5) and \(\lambda^2/R^2\ll\lambda R\).

Expand the inverse in the single trace against a unit-pair second derivative through degree two, with remainder \(-\Delta N\Delta^2\). Pair (6) with the row bound of (5). For a trace with two first derivatives write \(N M_{c,h}\) as its constant, linear, and remaining parts in \((v,a)\). The remaining part has Hilbert–Schmidt norm \(O_L(s^2+\lambda R)\) in fixed probability norms by (6), using \(N=I-\Delta+N\Delta^2\). Hence its product with a nonconstant part of the opposite factor costs \(O_L(\lambda^2R)\) in trace. Paired with a constant opposite factor, expand the inverse through degree two and cycle the trace to put one \(\Delta\) and two \(\Delta\)'s against the two marks as in (5)–(6). Changes of the local derivative coefficients cost s per order, and changes of the fixed kernels times a diagonal obey (5) with the diagonal size. Thus terms involving a changed mark and two inverse increments cost \(O_L(s^3)\) by (5) on the two sides. The factors \(\Delta\) commute with N. This proves the degree-two remainder estimate, including the smooth one-link factors. All the estimates are uniform before taking moments since the right sides depend only on deterministic bounds and maxima of entries.

### 3. Uniform identification of the coefficients

In counting powers of \(\lambda\), freeze \(a/\lambda^2\) at its given bounded value, hence a has weight two. For each fixed lattice treat \(\lambda\) as a formal scalar with that convention. We need the Taylor coefficients of
\[
  \Psi'[h]=E V'[h],\qquad
  \Psi''[h,k]=E V''[h,k]-{\rm Cov}(V'[h],V'[k])                     \tag{7}
\]
under the actual high law, h,k below R. The required remainders after the indicated orders are
\[
\begin{array}{c|c|c}
 \text{test} &\text{order retained}&\text{remainder}\\ \hline
 \Psi'\text{ in maximum norm} & 3 & O_L(\lambda^3 R)
       \\
 \Psi''\text{ on two unit low tests} & 3 &O_L(\lambda^4R^{-20})\\
 \Psi''\text{ on two unit soft tests} &4 &O_L(\lambda^4 R).
\end{array}                                                        \tag{8}
\]
The first row uses a direct coordinate estimate. All orders count the Taylor expansion at the origin with the angle scaling above. The bounds are for arbitrary inputs on (2).

Here is a proof of both Hessian bounds. In the high variables let \(\mathcal R\) be inverse of the positive Gaussian Ornstein–Uhlenbeck operator \(y\cdot\nabla-\operatorname{Tr}G_H\nabla^2\) on polynomials after removing their Gaussian mean. Write \(\mathcal U=\nabla_y V(x+y)-Dy\), \(\mathcal B f=\langle\nabla\mathcal R f,G_H\mathcal U\rangle\). Denote the centered Gaussian law with covariance \(G_H\) by \(\gamma\). Integration by parts gives
\[
 \begin{aligned}
 E f &= E_\gamma f-E\mathcal B f,\\
 {\rm Cov}(f,g)&=E\langle\nabla\mathcal R f,G_H\nabla g\rangle
                                  -{\rm Cov}(\mathcal B f,g).
 \end{aligned}                                                     \tag{9}
\]
Only f needs to be polynomial. Boundary errors are negligible by §1. For gradients restricted to H one may use ambient derivatives inside \(G_H\). The operation \(\mathcal R\) on a polynomial of bounded degree has coefficients obtained by finitely many Gaussian pairings and bounded scalar factors. This follows by degree descent, dividing a homogeneous term of positive degree by its degree and adding the inverse applied to its contracted second derivative. Internal pairings cost bounded entries of \(G_H\). The first norm of an inserted \(G_H\) costs at most \(O_L(R^{-2})\).

More explicitly, remove the constant and bare terms in \(V'\), projecting the high residual or evaluating it against the indicated marks. The constant action derivative and constant Jacobian derivative vanish on these tests. The vector \(\mathcal U\) has a series starting at degree one with rooted sums \(O_L(1)\) through degree two. Its error is \(O_L(\lambda^3)\) in maximum norm and its derivative error in operator norm is \(O_L(\lambda^3)\), both in fixed probability norms. Use the action Taylor formula, (5) and the first-order determinant bounds, with the projections in maximum norm costing at most logarithms by R373. Also \(V'[h]/\lambda\), modulo arbitrary constants in y, starts at degree zero since \(P_H S''_0(0)h=0\). Its coefficients through degree two have the same tensor bounds. Its remainder has high gradient norm \(O_L(\lambda^3)\) in fixed probability norms by the determinant Hessian estimate through degree one. This last statement concerns a unit mark, and does not require a bound on the uncentered scalar. Finally \(V''[h,k]\) has bounded rooted sums through order four, using the Taylor coefficients of \(j''\) only through degree two. Its degree-three remainder is \(O_L(\lambda^4)\) by (5), and its degree-four remainder is \(O_L(\lambda^4 R)\) by (6) and Taylor for the action.

Use the same degree-two remainder \(O_L(\lambda^2R)\) in a single coordinate of \(j'_a(v)\) as in (6), by the single-trace proof with a one-coordinate first derivative in place of the second derivative. Thus \(V'\) evaluated on any projected coordinate below R has degree-three remainder \(O_L(\lambda^3 R)\). The low projections cost at most fixed powers of L in first norm by the smooth shell bounds and the rectangular multiplier of R379 §3.

To track errors in (9), a scalar with two marks or one fixed coordinate and rooted cost K has first absolute moment \(O_L(K)\) and gradient first norm \(O_L(K)\) in every fixed probability norm, by summing the coefficients with all other entries in maximum norm. A scalar with one unit mark has gradient second norm and Hessian Hilbert–Schmidt norm \(O_L(K)\). For the latter square sum use Cauchy with the absolute tensor weights, then sum over the differentiated indices. In addition, contracting its Hessian against a bounded array costs \(O_L(K)\) times the maximum bound in **second** norm by the same row and column estimate. The \(\mathcal B\) operation thus inserts a factor \(O_L(R^{-2})\) per coefficient of \(\mathcal U\), with its power of \(\lambda\) carried separately. For a remainder of \(\mathcal U\) in a one-mark covariance differentiate the scalar contraction once, paying the maximum norm of the remainder against the test Hessian, or the operator norm of its derivative against the test gradient. In this way one never bounds a covariance by the product of the two uncentered one-mark expressions. The variance inequality of §1 costs \(C/R\) per standard deviation.

For clarity the mean part of (7) needs at most three additional degrees from (9) after its first positive-degree term, which is linear in y. For two soft marks this term is independent of y because \(P_H S_0'''(0)[h,k,\cdot]=0\) by frequency support. Thus at most two additional degrees from (9) are ever needed for the second row, the third row, or the gradient through order three. Stop when the next insertion exceeds the power sought, estimating that insertion directly. At most three factors \(G_H\) are used in these mean remainders. For the covariance the overall factor is \(\lambda^2\), so again at most two further degrees are needed. Truncate the two scalar inputs by the gradient bounds above, apply (9) to the polynomial inputs, and expand its scalar expectation by the first identity. The same stopping rule uses at most four \(G_H\)'s and two standard deviation bounds. These costs fit \(O_L(R^{-20})\), and \(\lambda R^{-20}\ll R\). This proves (8) with the refined gradient claim, without any volume factor. The formal coefficients are exactly the unrestricted finite Gaussian Taylor coefficients, since (9) holds coefficientwise by polynomial Gaussian integration by parts.

Here is a useful description of those coefficients. For p in modes below R let \(u=p+\xi(p)\) with \(\xi\in H\) defined near zero by \(P_H S_a'(u)=0\), with \(\xi(0)=\xi'(0)=0\) by translation. Define
\[
 \mathcal T_a(p)=S_a(u),\qquad
 \mathcal L_a(p)=\tfrac12\log\det(P_H S_a''(u)|_H)-j_a(u).
\]
At zero angle write \(\mathcal T_j,\mathcal L_j\) for their jth derivatives at zero without factorials. Then the orders just retained for mean and Hessian are the respective derivatives of
\[
     \lambda^{-2}\mathcal T_a(\lambda x)+\mathcal L_a(\lambda x)
                            -\tfrac12\lambda^4(W\beta_H)''(0)[x,x] ,
                                                                    \tag{10}
\]
discarding terms beyond the required order. Only the soft Hessian needs the last term. Indeed, at fixed finite box make the formal high translation to the stationary point \(\xi(p)\), center the quadratic Gaussian there and expand the remaining exponential. Equivalently one may localize to a sufficiently small fixed high neighborhood where the stationary point is unique by positive Hessian and use ordinary Laplace expansion there. The leading action and determinant are the first two terms. At the next order \(\lambda^2\), the negative log contributes minus
\[
   \tfrac12 E_G j_a''(u)[Y,Y]-\tfrac1{24} E_G S_a^{(4)}(u)[Y^4]
        +\tfrac12 E_G\left(j'_a(u)[Y]-\tfrac16 S_a'''(u)[Y^3]\right)^2
\]
with \(G=(P_H S_a''(u)|_H)^{-1}\) and centered high Gaussian Y. The terms omitted by the three-cross-line convention of (4) are half the squared G-norm of the high projection of \(j_a'(u)-S_a'''(u):G/2\). This vector and its first low derivative vanish at p zero by translation, so its square has zero second derivative there. The high shift \(\xi''(0)\) has zero pairing with the translation-invariant first variation of the scalar coefficient. Two x derivatives of this Laplace order already cost \(\lambda^4\) so only zero angle is needed. Later nonconstant terms cannot affect (8). This is an identification at each fixed lattice. Uniform errors came from (9), independently of the radius of the finite-dimensional implicit function.

### 4. Small-momentum estimates at one loop

All rooted sums in this section allow restriction of the external fields to \(\rho\le C_0 R\) by smooth multipliers equal to one on this support. The bounds used below are
\[
\begin{array}{rl}
 \mathcal T_3=S_3:\ O_L(R),&
 \mathcal T_j:\ O_L(R^{4-j})\quad (4\le j\le6),\\
 \partial_a\mathcal T_3:\ O(1),&
 \partial_a\mathcal T_4:\ O_L(R^{-1}),\\
 \mathcal L_2:\ O_L(R^2),\quad \mathcal L_3:\ O_L(R),&
 \mathcal L_4:\ O_L(1),\qquad
                    \partial_a\mathcal L_2:\ O_L(R).
\end{array}                                                        \tag{11}
\]
Unspecified angular derivatives here are at the origin in a unit unnormalized constant tuple direction. \(S_j=S_0^{(j)}(0)\). Also \(Q_a-S_2\) on these inputs has rooted sums \(O_L(dR+d^2)\), since the quadratic difference linear in a vanishes at constant argument by the fourth-order start of the price on constant links. These bounds refer to the restricted tensors before projecting external arguments onto co-closed arrays. Each additional external projection has first norm at most polylogarithmic.

For the action use the tree formula for stationary elimination. Differentiate \(P_H S'(p+\xi(p))=0\) repeatedly. Each internal edge gives \(G_H\), with first norm \(O_L(R^{-2})\). With a fixed number of external legs, every internal frequency is a sum of these and has size \(O(R)\). Hence a cubic vertex gains R by smooth low restriction since its symbol vanishes at joint zero. Equivalently move a first difference to any input in its finite translation formula. Higher vertices are bounded. For j leaves the resulting power is at least \(4-j\), since each internal edge joins two slots and the number of such edges is one less than the number of vertices. A first angle derivative loses at most one R, including the differentiated inverse \( -G_H(\partial_a Q_a)G_H\). In particular
\[
 \mathcal T_4=S_4-
          \sum_{\text{three pairings}} S_3[\cdot,\cdot] G_H S_3[\cdot,\cdot].
                                                                    \tag{12}
\]
There are no stationarity corrections to the two- or three-vertex formulas, since \(P_H S''_a(0)p=0\). In these formulas \(G_H=G_H(0)\).

First consider the loop without the stationary substitution, namely
\[
     \mathcal D_a(v)=\tfrac12\log\det(P_H S_a''(v)|_H)-j_a(v).
\]
We detail the summation for its derivatives. Count an angle as one external leg at frequency zero. At total degree \(j=2,3,4\), a trace consists of a cycle of bounded local vertices. For the action the internal propagator costs \(s^{-2}\) on scale s and a vertex with one external mark gains s when all momenta are \(O(s)\), since the local third derivative at joint zero vanishes. For the Jacobian use the complement formula SEED71qvzxmj (3) with each kernel of order at worst minus one, bounded local coefficients, and at most one kernel per marked factor. The explicit one-link determinant is local. These rules include angle marks, as the site inverse in that formula is independent of a.

Decompose a cycle by internal frequencies into smooth dyadic shells, with sharp high restrictions retained on the action lines. A line of order minus l at scale s has first norm \(O_L(s^{-l})\) and maximum norm \(O(s^{4-l})\) by the Fourier kernel sum as in R373 §2. Sharp rectangular cuts cost logarithms only in first norm. At zero use scale d and the actual constant convention. Each vertex may be smoothly localized to the incident scales at a bounded first-norm cost. Its one-mark action gain at maximum scale s follows by the local first difference. At any maximal internal scale \(s\lesssim R\), all the action lines must in fact be comparable to R because of the high cutoff. Their product rooted sum costs \(O_L(R^{4-j})\), using the maximum norm on one line to break the cycle, and first norms on all others. More explicitly with n vertices and l single marks one gets \(R^{4-2n+l}\) and \(2n-l\le j\). For Jacobian lines at differing scales break the cycle on a **smallest** scale v. The cost is at most \(O_L(v^{4-j})\), which fits the same bound. There are at most logarithmically many choices per line.

Above a sufficiently large constant times R, every line of a contributing cycle has comparable scale s. There are no sharp restrictions there. The same estimate is \(O_L(s^{4-j})\), and differentiating in external frequencies k times costs an additional \(s^{-k}\) up to any fixed order needed. One rigorous way to evaluate this estimate is to choose one internal momentum as the free summation index and insert a smooth dyadic weight there. On its support of at most \(C W s^4\) indices the remaining symbols have the indicated smooth bounds by the inverse rule. All shifts are by sums of external momenta. Terms with this free index at most a large constant times R obey the preceding near estimate by further dyadic subdivision of each line. For comparing the far symbols at zero external momenta, only the near terms at the actual momenta and at zero need separate bounds. After smooth restriction to a box of external momenta of size \(O(R)\), a smooth symbol with scaled derivatives bounded by C has rooted sums \(O(C)\), by summation by parts in the independent external momenta. Indeed use the output leg as root and the other momenta as independent, and take more than four differences per variable. The same proof works with any other root by the finite linear change of independent momenta. One uses the ambient symbols without projecting a varying external argument at zero.

Here are the required cancellations of the far Taylor polynomials.

* At \(a=0\) the uniform zero-momentum quadratic coefficient with **all** nonzero internal modes is \(O(d^2)\) by R360 (7)–(10) or R358 (5)–(6), with the full constant columns. Omitting the low action lines costs \(O(R^2)\) by the normalized inverse-square sum and the two cubic gains. At zero external frequency those two internal lines have equal length. Thus the quadratic coefficient at zero with cutoff R costs \(O_L(R^2)\).
* For v marks only, use the additive infinitesimal constant columns \(L_{v_e}c_i\) for the parity check at zero a. This changes only the determinant. Any term of degree j involving the changed columns has a constant extractor, whose kernel has maximum \(O(1/W)\). Breaking the cycle there costs \(O_L(b^{j-1}/W)\) by the first norms on the other columns, within (11). For the additive columns all entries are in a common exponential. Simultaneous inversion of the four axes acts by negation and reflection of the link-centered v, with constant columns negated. It preserves the gauge columns by the corresponding site reflection and the transverse spaces, including the high cutoff. This identity holds in the ambient v variables of the fixed-column determinant as well. In particular the quadratic symbol is even and the cubic symbol is odd in link-centered coordinates. Equivalently average each expression with the reflected one before expanding its far terms. Only small external frequencies are used, so the link-center phase factors are smooth with bounded derivatives and the internal trace can still use periodic uncentered coordinates. In degree two the difference from zero costs \(O_L(R^2)\) by two Taylor differences, summing \(s^2(R/s)^2\) on the far shells and bounding the near terms separately. In degree three a single difference costs \(O_L(R)\), summing \(s(R/s)\). Degree four needs no difference.
* For \(\partial_a\mathcal D_a''(0)|_{a=0}\) the far comparison at varying external frequencies costs \(O_L(R)\) by one difference. We verify its value on constant external v at zero momentum using the **product** chart. This avoids postulating a parity of this chart in a. Introduce the auxiliary symmetric link \(e^{a_i/2}e^{u_e}e^{a_i/2}\). Under the simultaneous inversion its coordinates become \((-a,-u)\) after reflection of the entries. For this comparison restrict u to constants. The mixed coefficient with one angle and two constant marks in the symmetric formula vanishes. For the Jacobian this can be seen one nonzero frequency at a time paired with its negative. At a constant field the gauge columns and all nonzero transverse columns act within their respective frequency blocks. The zero block of the full Jacobian consists only of the twelve angle columns and its cost per site, also after these three derivatives near the origin, is \(O(1/W)\).

  To compare, write the same group entries in the symmetric formula with \(u_e=\operatorname{Ad}(e^{-a_i/2})v_e\). On each nonzero p the ordinary v columns then give the new transverse columns by applying this rotation on their inputs before the symmetric differential. At \(a=0\) they agree. To first order in a, decompose their change relative to the symmetric columns into gauge and transverse components. The first change of the log Jacobian block is the trace of the transverse change. At the constant background \(e^{v_i}\), the physical action gradient is \(O(|v|^3)\) in each component, by translation and the fourth-order start on constants. Consequently gauge slots in its Hessian are \(O(|v|^3)\) by differentiating gauge invariance, and all second-coordinate-change terms multiplying the gradient have the same order. For each fixed nonzero p the constants here may depend on the finite box, since only the Taylor coefficients through degree two in v are compared. Equivalently differentiate the map from symmetric u variations to physical link tangents. The transverse block change B gives \(B^*Q+QB\) in the Hessian up to \(O(|v|^3)\), so the half-log Hessian determinant has the same trace change through that degree. On H these changes cancel. For the omitted nonzero modes the Jacobian change alone costs \(O_L(R)\) in the mixed coefficient by the near-cycle estimate above, with three inverse powers at worst. This estimate applies also to the symmetric formula whose angular changes of gauge and transverse columns have bounded local derivatives and at most one order minus one site inverse per factor. The rotation of the two external v arguments costs \(O_L(R^2)\) by the quadratic bound already proved at zero momentum. This proves the mixed bound. The constant test here is normalized per site, equivalently two constant arrays divided by \(\sqrt W\) and one ordinary angle derivative.

Finally compose \(\mathcal D_a\) with the stationary substitution. A linear term on \(\xi\) vanishes by translation at every a. Each quadratic or higher derivative of \(\xi\) with k external leaves costs \(O_L(R^{1-k})\) by the same action tree count with one extra outgoing high inverse. The arguments of \(\mathcal D_j\) still have frequencies \(O(R)\). Thus, for instance, \(\mathcal D_2[\xi'',\cdot]\) costs \(O_L(R)\), and both \(\mathcal D_3[\xi'',\cdot,\cdot]\) and \(\mathcal D_2[\xi'',\xi'']\) cost \(O_L(1)\). These estimates prove (11).

We will also need the same quadratic estimate when H is replaced by all frequencies \(\rho_\infty\ge r\), tested only on S. The proof with r in place of R gives a rooted sum \(O_L(r^2)\) because \(d\ll r\).

### 5. The true intermediate Hessian

We now give the consequences of (8)–(11) used in the second integration. On all arguments below R,
\[
 \begin{split}
 \Psi''(x)={}& Q_a+\lambda S_3[x]+\lambda^2\big(\mathcal L_2+
                                      \tfrac12\mathcal T_4[x^2]\big)\\
   &+\lambda\,\partial_a S_a'''(0)|_{a=0}[a,x]
      +\lambda^3\big(\mathcal L_3[x]+\tfrac16\mathcal T_5[x^3]\big)
                           +O_L(\lambda^4 R^{-20}) .               \tag{13}
 \end{split}
\]
We suppress the two free slots. The derivative multiplying a denotes the first angle change of the bare cubic. The remainder is in operator norm. **For two unit soft slots** the same expression has remainder \(O_L(\lambda^4 R)\). Indeed the additional fourth-order terms have respective bounds
\[
 \begin{array}{rcl}
 \lambda^2(\partial_a\mathcal T_4)[a,x^2]/2 &:& O_L(\lambda^2dR),\\
 \lambda^2(\partial_a\mathcal L_2)[a] &:& O_L(\lambda^2dR),\\
 \lambda^4(\mathcal T_6[x^4]/24+\mathcal L_4[x^2]/2)&:& O_L(\lambda^4 R^2),\\
 -\lambda^4(W\beta_H)''(0)&:& O_L(\lambda^4 R)
 \end{array}
\]
by (2), (4) and (11), keeping the full \(Q_a\). No inequality on the sizes of the separate terms in the last signed Hessian was used. For the gradient in maximum norm, use the degree-three computation of §3 and (11) to obtain
\[
 \Psi'(x)=Q_a x+\tfrac12\lambda S_3[x^2]
           +\lambda^2(\mathcal L_2 x+\tfrac16\mathcal T_4[x^3])
                                      +O_L(\lambda^3 R).           \tag{14}
\]
Indeed the discarded cubic-degree-in-\(\lambda\) terms cost \(O_L(\lambda dR^2+\lambda^3 R^3)\). The projection to the lower space is understood. In particular (14) uses the single-coordinate expansion, without summing a per-coordinate derivative error over W sites.

On M, use the first-difference bound for \(S_3[x,h,h]\), at most \(C\|x\|_\infty d_h\) for unit h and \(d_h=\|D^{1/2}h\|\). This follows by moving the single cubic difference onto the two tests by summation by parts. All the terms after the cubic in (13) cost \(O_L(\lambda^2 R^2)\). Since \(d_h\ge r\) and \(\lambda R/r\to0\) by a power, the middle bound of (3) follows. This proof has no smallness requirement on \(\lambda/r\), which tends to infinity.

### 6. Intermediate mean and covariance

Fix z and let E be expectation in the actual law proportional to \(e^{-\Psi(z+m)}\) on M in (2). Write
\[
 \mu=Em,\quad w=z+\mu,\quad u=m-\mu=A\chi,\qquad A=A_M,
 \qquad e=dR,\quad \eta=e/r .
\]
Temporarily assume \(\|\mu\|_\infty\le\epsilon\theta\). Then \(\|w\|_\infty\le2\epsilon\theta\). The centered linear moment and variance bounds in the whitened variable \(\chi\) have bounded constants, since the middle Hessian is comparable to D. In particular \(E u_i^2\le CR^2\), and \(\|\|u\|_\infty\|_{L^p}\le C_p R\sqrt L\) for fixed p by the middle inverse diagonal bound. Transitions outside the inner half of the m cutoff have probability \(O(t^{-\infty})\), since \(\theta\ll R\) and \(J\ge2\). Thus integrations by parts hold up to negligible errors as in §1. The derivatives used here are polynomially bounded on the entire chart, also after the high integration by the conditional expectation and covariance formulas.

For a unit soft h set
\[
  F=A S_3[h] A,\qquad J_h=\chi^*F\chi,\qquad W_1=A F\chi.
\]
Write \(U=\nabla_\chi\Psi-\chi\), where \(\Psi\) is evaluated at \(w+A\chi\). Its mean is negligible. From (13)
\[
 H_1=\nabla_\chi U=\lambda A S_3[u] A+A D_1 A,\qquad
                        \|D_1\|\lesssim_L e .                     \tag{15}
\]
In fact \(Q_a-S_2\) costs \(O_L(dR)\), the contribution of \(\lambda S_3[w]\) costs \(O_L(\lambda\theta R)\), and \(\lambda^2 R^2=o(dR)\). Use the cubic gain in (11) for the w term. We will use
\[
                     \lambda R\ll\eta,\qquad \eta^2\ll e,
                   \qquad e\ll\theta^2                            \tag{16}
\]
with strict power savings, since \(r/\theta\), \(dR/r^2\) and \(\lambda^2 R/d\) tend to zero by powers. In particular \(\eta/\theta=\lambda R/r=o(1)\), even though \(\eta\) is larger than \(\lambda R\).

For \(B=F,\ A e_i\) or a sum or difference of two such columns,
\[
 \|B\|_{\rm HS}\le CR,\qquad \|A B\|_{\rm HS}\lesssim_L1,\qquad
 \|A S_3[f] A\|_{\rm HS}\lesssim_L R\|f\|                         \tag{17}
\]
for any ambient f in the last bound. The squared norms for F use one inverse square and one inverse fourth power, respectively, normalized and restricted to \(\rho\le2R\). The two internal lengths are comparable since their difference has length at most \(2r\) and the shorter is at least r. Each cubic symbol costs at most the sum of the lengths. For general f the two internal legs force the external length to be \(O(R)\), and the normalized convolution of two inverse squares is at most \(C L\). These are the Fourier estimates of SEED71qvzxma (6) with the extra upper restriction. The same last estimate without the factor R holds for any diagonal multiplier by f, including fixed translations of its input, output and coefficient. More generally for a translation-invariant trilinear tensor with rooted sum C on the indicated frequencies the corresponding estimate costs \(O_L(C)\|f\|\), by the bound on its symbol.

We give the signed contractions, retaining the intermediate powers:
\[
 \begin{aligned}
  E\|H_1B\|_{\rm HS}^2+E\|B^*U\|^2&\lesssim_L\eta^2,\\
   |\operatorname{Tr} B^*(E\chi\chi^*-I)B|&\lesssim_L e .
 \end{aligned}                                                     \tag{18}
\]
By symmetry and \({\rm Cov}(u)\preceq C G_M\), the squared norm of \(A S_3[u] A B\) in expectation is bounded by \(C\sum_j\|A S_3[A B_j]A\|_{\rm HS}^2\lesssim_L R^2\), using the columns of B and (17). For \(A D_1 A B\) use \(e/r\) in norm up to logs. Poincaré applied to \(B^*U\) proves the first line. Integration by parts against coordinates and U gives
\[
        E\chi\chi^*-I=-E U\chi^*=-E H_1+E U U^* .
\]
Since \(Eu=0\), the first test on the right costs \(O_L(e)\|AB\|_{\rm HS}^2\), which proves the second line. In particular
\[
 |E u_i u_j-(G_M)_{ij}|+
   |E\|F\chi\|^2-\operatorname{Tr} F^2|\lesssim_L e.
                                                                    \tag{19}
\]
For linear forms \(l_j(\chi)\) with coefficient norms \(c_j\), integration by parts along \(Ae_i\) and (18) give
\[
 \left|E u_i l_1-E_{\rm G}u_i l_1\right|\lesssim_L\eta c_1,\qquad
           |E u_i l_1 l_2|\lesssim_L\eta c_1 c_2.                 \tag{20}
\]
Here \(E_{\rm G}\) denotes standard Gaussian in \(\chi\). For the second identity the differentiated term has zero mean and the remaining term uses the two linear fourth moments. In particular \(E u_i u_j u_k=O_L(\eta R^2)\) by (17).

To close the temporary mean bound project \(E\Psi'(x)\) from (14) onto M. The result vanishes up to the negligible boundary terms. In the linear terms translation kills z. The Gaussian contribution \(S_3:G_M\) is spatially constant and is also killed. The other pair terms have entries bounded by \(O_L(e+\theta^2)\) by (19), and the projected cubic vertex gains R. In the trilinear product use (20). Thus the middle inverse of first norm \(O_L(r^{-2})\) gives
\[
 \|\mu\|_\infty\lesssim_L r^{-2}
  \big[(dR+\lambda^2 R^2)\theta+
   \lambda R(e+\theta^2)+
   \lambda^2(\theta R^2+\eta R^2+\theta^3)+\lambda^3R\big]
                 \lesssim_L\lambda^3R/r^2\ll\theta .              \tag{21}
\]
The ratio in the last comparison is at most \(O_L(\lambda^{0.0075})\). For the cubic gain when using (19), project the three legs by smooth restrictions equal to one on their supports before applying the rooted bound. These projections act as identity on each field and on the covariance in its two legs. At z zero the middle mean is zero by translation. By continuity on every segment in the convex soft domain and (21) no first exit at \(\epsilon\theta\) is possible. This proves (15)–(21) throughout the domain.

### 7. The second signed variance

We give the details of the variance calculation because estimating a random input to a covariance by (18) as if it were deterministic could lose a power. Set \(Y=U\cdot F\chi\). Then
\[
      {\rm sd}(Y)\lesssim_L\eta,\qquad
                 {\rm Var}(J_h)=2\operatorname{Tr} F^2+O_L(e).    \tag{22}
\]
Indeed \(\nabla_\chi Y=FU+H_1 F\chi\). The first summand is controlled by (18), and \(A D_1 W_1\) costs \(O_L(e/r)\) in second probability norm by (15), (17). The remaining vector is \(\lambda A S_3[u]W_1\). Before the factor \(\lambda\) its derivative is
\(A S_3[W_1]A+A S_3[u]A F\), with Hilbert–Schmidt second moment norm \(O_L(R)\) by (17) and the argument for (18). For the mean, the Gaussian comparator is exactly zero. The contraction is equivariant under translations, linear in h and takes values in M, whereas h has only soft frequencies. To subtract it use (20) before the outer A, with the coefficient norms of the rows of \(W_1\) whose squared sum is \(O_L(1)\). The cubic gains R by (11), so this difference costs \(O_L(R\eta)\) in second counting norm before A. More explicitly each translated product of \(u_i\) with a row of \(W_1\) has error bounded by \(C L^C\eta\) times that row norm. Take the second norm over the translated indices and sum the absolute stencil coefficients of the restricted cubic. Multiplying by \(\lambda/r\) gives \(O_L(\eta)\) since \(\lambda R/r\ll1\). This proves the first assertion of (22) by Poincaré.

Integrate the divergence of \(F\chi(B-E B)\) for scalar B. Then
\[
  {\rm Cov}(J_h,B)=E(F\chi\cdot\nabla_\chi B)-{\rm Cov}(Y,B).       \tag{23}
\]
With \(B=Y\), the differentiated term equals
\[
 \operatorname{Tr}F^2(I-E\chi\chi^*)+
       \lambda E S_3[u,W_1,W_1]+E\, W_1^*D_1 W_1 .
\]
The first and last cost \(O_L(e)\). Use (20) and the squared row sum of \(W_1\) for the middle one. Its cost including the cubic gain is \(O_L(\lambda R\eta)\), at most \(O_L(e)\). Thus \({\rm Cov}(J_h,Y)=O_L(e)\) by (16). Taking \(B=J_h\) in (23) gives the second assertion of (22).

Write, including a possible constant in B,
\[
  \lambda^{-1}\Psi'[h]=J_h/2+p\cdot\chi+B,\qquad
                 p=A S_3[h] w,\qquad \|p\|\le C\|w\|_\infty .
                                                                    \tag{24}
\]
The last estimate uses the local cubic first difference moved to h or the middle test as in R373 (10), with \(d_h\le2r\). Its constant has **no** logarithmic loss. By (13)
\[
 \nabla_\chi B=\tfrac{\lambda}{2} A\mathcal T_4[h,u,u,\cdot]+A B_1,
                  \qquad \|B_1\|\lesssim_L e.                      \tag{25}
\]
Indeed \(P_M Q_a h=P_M\mathcal L_2 h=0\) by translation. The w terms in the quartic cost \(O_L(\lambda\theta R)=O_L(e)\). The cubic change costs \(O_L(dR)\) and the next two terms cost \(O_L(\lambda^2 R^2)\) by (11). The remainder divided by \(\lambda\) costs \(O_L(\lambda^3 R^{-20})=o(e)\).

The centered part of the first vector before the factor \(\lambda/2\) has second moment norm \(O_L(R)\). In its derivative use the translated diagonal-multiplier form of (17) with coefficient a product of h and u entries. More explicitly, express the tensor by fixing the first site and summing over relative shifts and component indices with absolute coefficient sum \(O_L(1)\). Each summand of \(A\mathcal T_4[h,u,\cdot,\cdot]A\) is two shifted A kernels about a diagonal whose expected squared second norm is at most \(O_L(R^2)\). The normalized inverse-fourth convolution costs \(O(L)\). Poincaré gives the stated bound. The Gaussian comparator for the mean is zero by the same disjoint-frequency argument as before. By (19) the difference costs \(O_L(e/r)\), using the rooted sum before applying A. Hence \({\rm sd}(B)\lesssim_L\eta\).

For (23) with this B the differentiated term is
\[
  \tfrac{\lambda}{2} E\mathcal T_4[h,u,u,W_1]+E\, W_1\cdot B_1.
\]
In the first term apply (20) with one u as the first marked entry, the other u as a linear form of norm \(O(R)\), and a row of \(W_1\) as the last. Cauchy on the h entries and the opposite row norms, summing over shifts as before, gives \(O_L(\lambda\eta R)\). Thus \({\rm Cov}(J_h,B)=O_L(e)\) since the second term costs \(O_L(e)\) and the covariance with Y costs \(O_L(\eta^2)\). Also \(|{\rm Cov}(J_h,p\cdot\chi)|\lesssim_L\eta\theta\) directly by (23) and \(E\chi=0\). Here \(\eta\theta=o(\theta^2)\) with a power saving. Combining (22)–(25),
\[
  \left|\lambda^{-2}{\rm Var}(\Psi'[h])
                  -\tfrac12\operatorname{Tr}F^2\right|
                    \le C\epsilon^2\theta^2+O_L(e+\eta\theta).                \tag{26}
\]
The sole unsaved term comes from the variance of the linear part in (24). Its constant is uniform in the small thresholds.

### 8. Combining the signs

Take a real unit soft h. In \(E\Psi''[h,h]\) use the two-soft version of (13). The cubic term with \(S_3\) costs \(C\lambda\epsilon\theta d_h\) by moving the difference. The angular change of that cubic costs \(C\lambda d\epsilon\theta\), with no logarithms by bounded local incidence. For the quartic use (19). Its two w arguments cost
\[
        |\mathcal T_4[h,h,w,w]|\le C\epsilon^2\theta^2+o(\theta^2).
\]
Indeed \(P_H S_3[h,h]=P_H S_3[h,z]=0\) by frequency support. Thus (12) on two z's reduces to the local \(S_4\), and any \(\mu\) term has a strict power gain by (21). The contribution of \(\lambda^3\mathcal L_3[w]\) is \(O_L(\lambda^3 R\theta)\), and that of \(\lambda^3 E\mathcal T_5[x^3]\) is \(O_L(\lambda^3 R^{-1}(\eta R^2+\theta R^2+\theta^3))\) by (20). Both are \(o(d^2)\). Use also \(\lambda^4 R=o(d^2)\) and \(\lambda^2(e+\eta\theta)=o(d^2)\) with power savings. As \(d_h\ge c d\), (26) and \(\Phi''[h,h]=E\Psi''[h,h]-{\rm Var}(\Psi'[h])\) give
\[
 \begin{split}
 \Phi''[h,h]={}& Q_a[h,h]+O((\epsilon+\epsilon^2)d_h^2)+o(d_h^2)\\
 &+\lambda^2\big\{\mathcal L_2[h,h]+
       \tfrac12\operatorname{Tr}(G_M\mathcal T_4[h,h])
                            -\tfrac12\operatorname{Tr}F^2\big\}.
 \end{split}                                                       \tag{27}
\]
The terms in braces combine **exactly**. The first term is
\[
   -j_0''(0)[h,h]+\tfrac12\operatorname{Tr}(G_H S_4[h,h])
              -\tfrac12\operatorname{Tr}(G_H S_3[h]G_H S_3[h]).
\]
One pairing of (12) vanishes by \(P_H S_3[h,h]=0\). The other two supply
\(-\operatorname{Tr}(G_M S_3[h]G_H S_3[h])\)
after the half factor. Together with \(-\tfrac12\operatorname{Tr}F^2\) this gives the one-loop expression with \(G_H+G_M\) throughout and just **one** copy of the full Jacobian. By §4 its size is \(O_L(r^2)\). Since \(\lambda^2 r^2/d^2=O(\lambda^{0.002-2\sigma})\), it is negligible after multiplication by \(\lambda^2\). Choosing \(\epsilon\) sufficiently small proves the last assertion of (3).

At fixed a the soft mean vanishes by translation. Its inverse diagonal is \(O(r^2)\), so the probability of exceeding half the soft cutoff costs at most \(C W\exp(-c\theta^2/r^2)\). The conditional middle and high costs are at most \(C W \exp(-c L^{2J})\) and \(C W\exp(-cR^2/\lambda^2)\) by (21) and §1. All three are superpolynomially small by (1). These statements use the same unselected law as (7), before any choice of sign image.

## Checks and limits

The calculation requires two independent cancellations. Bound (4) controls the fourth-order term of the top integration. The mixed term of (12) then restores the full one-loop trace through the middle band. Replacing the signed fourth-order Hessian by an unsigned constant would leave \(O(\lambda^4)\), at least the size of the desired bare \(d^2\). Even with that cancellation, keeping only one high cutoff with width proportional to r would fail the high tail requirement since \(r<\lambda\).

**Checks.** Paper readers checked (6), the rooted expansion (8), the reflected symbols and mixed angular derivative in (11), and the matching of the two traces in (27). The first draft underestimated \(e/r\) in (16). The stated choice \(\eta=e/r\) keeps the \(\eta\theta\) term in (26), with \(\eta/\theta=\lambda^{.009}\). This calculation depends on (4) and the cited earlier estimates.

**GAP.** Application to the original stationary Wilson probability requires a representation inside the specified chart with quantitative failure bounds. A further information argument has to treat all three bands with the appropriate conditional law. No physical thermal estimate or continuum gap is asserted.
