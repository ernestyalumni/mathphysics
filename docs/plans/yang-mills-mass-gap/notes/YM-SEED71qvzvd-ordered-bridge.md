# YM-SEED71qvzvd. Ordered Wilson updates and the weighted count

## Result

Consider the positive SU(2) Wilson transfer on spatial side \(2m\), \(m\ge4\), at coupling \(\beta>0\). On the invariant sector divide by the largest eigenvalue and list the resulting eigenvalues \(1=u_1>u_2\ge\cdots>0\) with their multiplicities. The same calculation applies if we also require invariance under translation by m in one spatial direction. Put \(S_m=\sum_{j>1}u_j^m\), in the chosen sector. The principal result gives an upper test for this **absolute** sum using prescribed local updates in any order.

On a stationary aligned path, make the short Gaussian observation of SEED71qvzue at \(1/2<s<1\). Denote the conditional expectation from the slice to the path by \(\mathcal M_s\). Follow it, as an operator on functions, by a product \(A_s(t)\) of conservative reversible semigroups, with optional stationary contractions acting between them. Use the time t common to the factors as specified in §2. The individual speeds are built into their generators. Define
\[
 H_{s,t}=\mathcal M_s^* A_s(t)^* A_s(t)\mathcal M_s .
\]
Its constant eigenvector has eigenvalue one. List the eigenvalues on the mean-zero space as \(b_2(s,t)\ge b_3(s,t)\ge\cdots\). For \(2\le h\le m\), the comparison is
\[
 \boxed{\qquad
      \log S_m\ \le\
           {\bf E}_{s,t}\log\sum_{i>1} b_i(s,t)^{m/h}.
       \qquad}                                                        \tag{1}
\]

At \(h=m\), the sum on the right is one squared Hilbert–Schmidt norm with the constant removed. It equals a chi-square dependence at the actual stationary path law. The sufficient right side for the full-sector test \(K_m<.061\) is \(\log(.0309)\). The optional half-translation test uses \(\log(.0154)\). The principal comparison holds also for every initial product of eigenvalues, every exterior power and every integrated counting function in §3.

**Conjectured**, pending independent review. The paper **Source-claims** are the finite Wilson transfer conventions, the stationary bridge in SEED71qvzue and, for the optional half-translation conclusion only, SEED71qvzn. The analytic argument is given here. Compared with a single semigroup, the new point is that each update can use the pins at that visit in the actual schedule. The exponent pays a sum of form values on the original columns. It has no factor from the number of links or the spectral dimension.

**Evidence.** The calculation uses the conventions at the following versions.

~~~sh
git ls-tree -r --name-only f52b96983 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvz(ue|n|v)-'
~~~

### 1. An analytic estimate for any finite ordered product

Work on a complex Hilbert space. Let A(t) be the ordered product of \(e^{-tW_j}\) for nonnegative self-adjoint \(W_j\), with interleaved constant contractions B, also allowed at either end. Fix a unit g in all the form domains with \(Bg=g\) for every B. Then \(B^*g=g\) by contractivity. Set
\[
      E=\sum_j\|W_j^{1/2}g\|^2,\qquad f(t)=\langle g,A(t)g\rangle
\]
using the inner product linear in the second argument. For every \(a>0\),
\[
  \boxed{\quad
   \int_0^1 -\log|f(a/\sqrt{1-v^2})|\,dv
                       \le {\pi a\over 2} E .
           \quad}                                                    \tag{2}
\]
Here \(\pi\) is the circle constant. A scalar semigroup \(f(t)=e^{-tE}\) attains equality.

Indeed f is analytic and bounded by one in the open right half-plane, by spectral calculus there. On the positive axis as \(x\downarrow0\),
\[
                    -\log|f(x)|=xE+o(x).
\]
To see this, expand the finite product in differences from identity at the semigroup factors. The single differences give the asserted slope by form convergence. Each outer difference in any term with at least two differences costs \(o(\sqrt{x})\) on g by the bound \((1-e^{-xu})^2/x\le u\) and dominated convergence. Every intervening factor is bounded and the fixed contractions outside preserve g in both directions.

Use \(t(w)=aw/\sqrt{1+w^2}\) on \(\operatorname{Re}w>0\), with the square root positive on the positive axis. The argument of \(1+w^2\) lies between zero and twice that of w, so \(\operatorname{Re}t(w)>0\). On the two boundary rays \(w=iy,\ |y|>1\) the interior limits are \(a|y|/\sqrt{y^2-1}\). Map the unit disk to the w half-plane taking the center to \(r>0\). Apply the submean inequality on circles to \(\log|f\circ t|\) after this map, and Fatou to the nonnegative function \(-\log|f\circ t|\). Discarding all but the two rays gives
\[
 -\log|f(t(r))|\ \ge\
      \frac{2r}{\pi}\int_1^\infty
       \frac{-\log|f(ay/\sqrt{y^2-1})|}{r^2+y^2}\,dy .
\]
This uses the Poisson density \(r/(\pi(r^2+y^2))\) from the disk boundary. The inequality holds at zeros by extended values. Divide by r, take \(r\downarrow0\) and use \(v=1/y\) to obtain (2). No lower bound on the real-time matrix element was used. In particular
\[
       \int_0^1 \log\|A(a/\sqrt{1-v^2})g\|^2\,dv\ge-\pi a E .           \tag{3}
\]
If \(0<\eta\le1\), uniform v on \((0,\eta)\) with a replaced by \(\eta a\) gives the same lower bound. This follows by restricting the nonnegative loss in (2). One can thus bound the entire range of real times in the test by fixing \(\eta<1\).

### 2. The Wilson comparison

Write \(N=(2m)^3,\ n=3N\), use the Euclidean coordinates of the n unit quaternions on a slice and set
\[
 a_0(x)=e^{-\beta M_{\rm mag}(x)/2},\qquad
 D(x,y)=a_0(x)e^{-\beta|x-y|^2/2}a_0(y).
\]
The magnetic price is the sum of \(1-\operatorname{Re}U_f\) over the spatial faces. Let \(\lambda,\varphi\) be the leading eigenvalue and positive unit eigenfunction of D in probability Haar. They agree with those for the sector projection since the kernel is simultaneously invariant and has simple leading eigenvalue. Use the Doob kernel
\[
          P_0 f=D(\varphi f)/(\lambda\varphi),\qquad
          d\mu(x)=\varphi(x)^2 dx,\qquad P=P_0|_{\rm sector}.
\]
This is reversible and strictly positive as a quadratic form, by expanding \(e^{\beta x\cdot y}\) in all polynomial moments. The trace is finite by continuity and positivity on a compact space. Use a finite stationary aligned path with transitions \(P_0\), two neighboring interior slices X,Y and a standard independent Gaussian G on \(\mathbb R^{4n}\). Denote the law of these variables and the surrounding path by \(\rho\). For \(1/2<s<1\),
\[
 Z_s=(1-s)X+sY+\sqrt{s(1-s)/\beta}\,G,\qquad
 \mathcal M_s f=E[f(X)\mid Z_s],\qquad \Gamma_s=\mathcal M_s^*\mathcal M_s,
\]
where \(\mathcal M_s\) maps the sector to \(L^2(\rho)\). The output conditional expectation is a function of the path and G. Use \(W_s f(z)\) for the posterior mean as a function of z.

Recall the exact short bridge identities
\[
 \Gamma_{1/2}=P,\qquad \Gamma_1=P^2,\qquad
       -\langle f,\Gamma'_s f\rangle
         =\beta^{-1}\int|\nabla W_s f(Z_s)|^2 d\rho .                 \tag{4}
\]
For verification let \(h_s(f)\) be the ambient Gaussian convolution of \(a_0\varphi f\,dx\) at variance \(s/\beta\). The z density is proportional to \(h_s(1)h_{1-s}(1)\), with constant independent of s, and \(W_s f=h_s(f)/h_s(1)\).
 Differentiation of the resulting quotient integral by the heat equations and integration by parts give (4). Given the midpoint observation the two spin arrays are iid. At \(s=1\) the observation is Y. Endpoint convergence on the finite subspaces below follows by the ratio formula, using compact x support and Gaussian tails. For \(s\ge1/2\), after canceling the common Gaussian exponential the likelihood ratio to \(\mu\) is bounded by \(C\exp(C|z|)\) at each fixed box. Derivatives on compact interior s intervals have the same type of bound, with polynomial factors allowed. In particular \(P^2\preceq\Gamma_s\preceq P\).

Allow measurable schedules \(A_s(t)\) of §1 on \(L^2(\rho)\). Semigroups and fixed factors must preserve \(\rho\) and be Markov for real times. Choose the schedule independently of f. Require every fixed contraction to fix the range of \(\mathcal M_s\) pointwise as vectors. Require a finite measurable \(C_s>0\) with
\[
       \sum_j\|W_{s,j}^{1/2}\mathcal M_s f\|^2
                   \le C_s\langle f,-\Gamma'_s f\rangle              \tag{5}
\]
for each finite linear combination of sector eigenvectors. This tests only the original columns, before applying any of the scheduled updates.

Sample s uniformly in \((1/2,1)\) and v independently uniformly in \((0,\eta)\), with fixed \(0<\eta\le1\). Use
\[
    a_h(s)=(h-2)/2+s-1/2,\qquad
               t=\frac{\eta a_h(s)}{\pi C_s\sqrt{1-v^2}} .            \tag{6}
\]
This has strictly positive time even when \(h=2\), up to null sets.

### 3. Keeping all multiplicities

For any finite set J of indices \(>1\) take the corresponding orthonormal eigenvectors \(f_i\). Compress \(\Gamma_s\) to their span to get the positive matrix \(G_s\). It is uniformly invertible for this set by (4). The path vectors \(\mathcal M_s f_i\) have squared volume \(\det G_s\). Apply (3) to their wedge divided by \(\sqrt{\det G_s}\), with the exterior powers of all factors, and initial scale \(a_h(s)/(\pi C_s)\). The semigroup generators on the wedge are the sums in the tensor slots. Their total form on the unit wedge is the sum of the individual forms over orthonormal columns spanning the vectors. This follows for bounded generators by expanding the determinant, and for form inputs by spectral truncation. The fixed contractions still fix the unit wedge. Thus by (5) the cost is at most
\[
     C_s{\rm Tr}(G_s^{-1}(-G_s'))=-C_s(\log\det G_s)' .
\]
At fixed s, taking the logarithm of the volume after applying the schedule and averaging over v gives
\[
 {\bf E}_v\log\det(H_{s,t}|_J)
       \ge \log\det G_s+a_h(s)(\log\det G_s)' ,
\]
where restriction inside a determinant denotes compression. Since \(a_h'=1\), integration over s gives exactly
\[
 {\bf E}_{s,t}\log\det(H_{s,t}|_J)
 \ge (h-1)\log\det(P^2|_J)-(h-2)\log\det(P|_J)
 = h\sum_{i\in J}\log u_i .                                         \tag{7}
\]
The integral is valid up to the endpoints by monotonicity and positivity of each finite Gram matrix. All log losses on the left are integrable. The upper bounds \(H_{s,t}\preceq\Gamma_s\preceq P\) follow from contraction.

Take \(J=\{2,\ldots,k+1\}\). The maximum squared volume on k orthonormal mean-zero inputs is \(\prod_{i=2}^{k+1}b_i\) by diagonalization. Therefore
\[
          h\sum_{i=2}^{k+1}\log u_i
                \le {\bf E}_{s,t}\sum_{i=2}^{k+1}\log b_i(s,t).
                                                                        \tag{8}
\]
For instance, take the maximum of the first k prefix sums, allowing the empty sum, after multiplying by \(p=m/h\) and adding A per index. Then let k increase. This bounds the integrated counting function, for any \(A\ge0\),
\[
   \sum_{i>1}(A+m\log u_i)_+
      \le {\bf E}_{s,t}\sum_{i>1}(A+p\log b_i)_+ .
\]

For an integer \(j\ge1\), let \(e_j\) sum products over all distinct increasing j-tuples of **excited** indices. Apply (7) to each subset in a finite truncation. Convexity of log-sum-exp and \(p\ge1\) give
\[
 \log e_j(u^m)
      \le {\bf E}_{s,t}\log e_j(b^p) .                               \tag{9}
\]
Indeed on each wedge of the original eigenvectors the pth power of the diagonal of \(\bigwedge^j H_{s,t}\) is bounded by the diagonal of its pth power by scalar spectral Jensen. These diagonals sum to at most its whole trace over the mean-zero wedge. This bound on the right is independent of the initial truncation. Monotone convergence of the sum on the left proves the claim, including (1). Equations (7)–(9) do not require the returning operators to have common eigenvectors at different parameters.

At \(h=m\), if \(\mathcal K_{s,t}\) is the conditional density kernel of \(A_s(t)\mathcal M_s\) with respect to \(\mu\) on the input slice, then
\[
       \sum_{i>1}b_i=\int|\mathcal K_{s,t}(\xi,x)-1|^2
                                      d\rho(\xi)d\mu(x).
\]
Here the input sector is implemented by group averaging x, so the expression includes no copies of noninvariant functions. A density exists since \(\mathcal M_s\) is Hilbert–Schmidt by (4), and the kernel is a conditional probability by the two Markov factors. This is the claimed chi-square dependence.

For the full physical sector \(K_m=2\log(1+S_m)-\log(1+S_{2m})\), with fixed spatial side and coupling. For the half-translation sector the full \(S_m\) is at most twice the sector \(S_m\) by SEED71qvzn (1)–(2). The two thresholds follow from \(e^{.0305}>1+.0305+.0305^2/2>1+.0309\). One may replace the right side of (1) by the log of the arithmetic mean to obtain a weaker test.

### 4. Wilson schedules at the physical number of visits

Here is a choice with cost proportional to the number of visits **per link**. At each visit redraw one link on either central level using all other links as pins in the aligned law. Its conditional probability on \(S^3\) is proportional to \(e^{B\cdot x}\), with B equal to \(\beta\) times the sum of four magnetic staples and the two temporal neighbors. This follows because both central slices are interior. Let \(\kappa=|B|\le6\beta\), R the conditional projection, and H the positive Laplacian in this probability, with ordinary round gradient form. Each \(\kappa\) uses the pins at that visit.

We have \(H\succeq(\kappa+1/2)(I-R)\) on each conditional sphere. Align the tilt with the scalar coordinate x and write \(w=1-x^2,\ L_a=w\partial_x^2+(\kappa w-a x)\partial_x\). The positive Laplacian in spherical harmonic order j of the two-sphere fiber is \(-L_3+j(j+1)/w\). For \(j\ge1\) the positive comparison function \(u=\sqrt w/(1+x)\) gives
\[
                (-L_3+2/w)u/u=\kappa+1/(1+x).
\]
For \(j=0\) the derivative of a nonconstant eigenfunction solves the eigenvalue problem for \(-L_5+3+2\kappa x\). With \(v=w^{-1/2}e^{-\kappa x/3}\),
\[
 (-L_5+3+2\kappa x)v/v
     = 2/w + 2\kappa^2w/9
       \ge\max(2,4\kappa/3)\ge\kappa+1/2.
\]
These bounds follow by integration by parts against the positive comparison function times a quotient, leaving the squared quotient derivative with nonnegative coefficient. The symmetric density of \(L_a\) is proportional to \(w^{a/2-1}e^{\kappa x}\). The boundary terms have factor \(w^{a/2}\) times a logarithmic derivative \(O(1/w)\) times a bounded squared amplitude. The smooth radial eigenfunction has bounded x derivative at the poles by rotational invariance. The same proof covers \(\kappa=0\).

Use any of the three generators
\[
      \frac{H}{\beta},\qquad
      \frac{\kappa+1/2}{\beta}(I-R),\qquad
      \frac{H+(\kappa+1/2)(I-R)}{2\beta} .                             \tag{10}
\]
Their dependence on the other links is measurable by the smooth dependence of the compact conditional heat problem on its finite field vector. The second gives a conditional redraw with probability \(1-e^{-(\kappa+1/2)t/\beta}\), otherwise retaining the link. The third gives the mixture
\[
     (1-e^{-(\kappa+1/2)t/(2\beta)})R
          +e^{-(\kappa+1/2)t/(2\beta)}e^{-tH/(2\beta)} .
\]
It has no atom at the starting spin. There are no excluded weak fields. Any fixed order, with at most L visits per link per central level, is permitted. Include one Gaussian Ornstein–Uhlenbeck update of generator \(\omega\mathcal N_G\) with \(\mathcal N_G\) the positive Gaussian number operator and \(\omega\ge0\). Arbitrarily many stationary steps fixing the two levels and G can be inserted at zero form cost. This includes resampling the exterior conditional on the two levels. The steps, including their pin rules, must be the same operators for every input f.

Each generator in (10) is bounded in form by \(H/\beta\). The chain rule for \(\mathcal M_s f\), with both tangent projections contractions, gives (5) with
\[
         C_s=L((1-s)^2+s^2)+\omega s(1-s).
\]
Thus for \(h=m,\ \eta=1/2,\ \omega=L\) the real times in every visit are between \((m-2)/(4\pi L)\) and \(2(m-1)/(3\sqrt3\,\pi L)\). In particular one can use \(L\) proportional to m with real times bounded above and below by constants. The price includes both the spin path and the Gaussian. No dimension-dependent minimum gap or burn-in time was used.

### 5. A boundary term which cannot be discarded

Index the stationary path by \(0,\ldots,\ell+1\), with \(X=X_i,\ Y=X_{i+1}\). If the returned schedule fixes the rightmost level as a random variable, for example because the exterior was left untouched, then
\[
          \sum_{j>1} b_j(s,t)^p \ \ge\
                  \sum_{j>1} u_j^{2p(\ell+1-i)}\qquad (p\ge1).        \tag{11}
\]
Indeed every function of that level is fixed by the adjoint too. Given \(Z_s\), X and Y are independent by the Gaussian bridge product, so the projection of \(\mathcal M_s f\) on Y is \(P_0 f(Y)\). By the stationary Markov property its projection on the rightmost level is \(P_0^{\ell+1-i}f\) evaluated there. Projecting \(A_s(t)\mathcal M_s f\) gives the same vector. The form lower bound on \(H_{s,t}\) and the min–max principle imply (11). Exterior updates matter even if the form price in (5) does not see them.

**GAP.** To use (1) one needs the upper estimate at the actual coupling, sector, vacuum and spatial side. Large individual spin rates, full support of the heat kernels and the absence of a logarithmic penalty in (5) do not prove that estimate. An approximate vacuum, finite arithmetic or a sampled overlap would each require their own error analysis. The physical threshold, native return and continuum gap remain open.
