# YM-SEED19. A Poisson field on the earlier Wilson surface

## Result

The earlier prediction in SEED18 (8) has an exact divergence fit on its own surface. Solve one weighted Poisson equation using only the earlier marginal, before choosing the farther reading. Use seven eighths of its gradient with the sign in (2). At any coupling the remaining test for this field is a **directional conditional Fisher information** in (3). A price at most \(W_h/7\) gives the required survivor \(W_l\le W_h/8\). The fit and response refer to the same field and to the same observation history. Equation (6) gives a necessary lower bound on the price of any exact fit.

For ordinary pinned Wilson laws, (12) verifies the test at all sufficiently large doubling widths, including widths proportional to s, for \(0<\beta\le6/25\) under the cited strong-coupling inputs. It keeps both rounded labels. The onset is logarithmic in the number of holes. For \(\beta<2/9\) there is also a direct single-link proof with explicit distance dependence. These are fixed strong-coupling controls. The elementary Gaussian benchmark gives a response fraction \(1-90/\pi^4+o(1)<1/8\) for the **undamped** fit. The corresponding directional estimate for increasing Wilson coupling through the later annuli remains open.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for SEED18 and the inputs in §§3–6. Three same-family collaborators contributed the force comparison, pinned marginal bounds and Gaussian check. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED18-ibp SEED18b-doubling SEED9-two-ended R136-ball-transport \
    PAIR1-uniform-two-link-odds DS2-hereditary-su2-plaquettes \
    DS2b-averaged-wilson-extension DS2br-claude-review
do
    git show c74dee58b:"$N/YM-$f.md" | grep -n '^##'
done
~~~

### 1. One field chosen before looking farther

Use exactly SEED18 §§1–3. On the periodic \(4s,8s,8s,8s\) lattice use product normalized Haar tilted by \(\exp(-\beta\mathcal A)\) with \(\mathcal A=\sum_p(1-\operatorname{ReTr}U_p/2)\). Write \(\partial_k\) for all positive links anchored on the boundary of \([-k,s-1+k]^4\). Let \(i=\lfloor s/4\rfloor,\ j=\lceil3s/4\rceil,\ D=j-i,\ X=\partial_i,\ Y=\partial_j\). Use the fixed SEED14 early lists \(B_X,B_Y\), the SEED12 readings \(A(X),C(Y)\), and \(\bar X=(B_X,A),\ \bar Y=(B_Y,C)\).

At \(2\le h<l\le D\) write \(R=R_h=\partial_{j-h}\), \(S=R_l=\partial_{j-l}\) except \(R_D=\bar X\). The m remaining Y links form the vector U of real quaternion coordinates. With independent standard Gaussian G observe
\[
 \mathcal D=(t,B_Y,C,Z_t),\quad Z_t=\sqrt t\,U+G,\quad
 V=(U-E[U\mid\mathcal D])/\sigma,\quad
 \sigma^2=E[|U-E[U\mid\mathcal D]|^2\mid\mathcal D].
\]
Use zero for a zero scale. Define \(F_h=E[V\mid\mathcal D,R]\), define \(F_l\) with S, and put
\[
 [g]=\tfrac12\int_0^T E[\sigma^2 g]\,dt,\qquad
 W_h=[|F_h|^2]=I(R;Z_T\mid\bar Y).
\]
Take \(T=\infty\) to mean \(I(R;Y\mid\bar Y)\). The same convention applies at l. In particular \(E[F_h\mid\mathcal D,S]=F_l\). No bin or prefix changes between steps.

On R with the product unit round metric let \(p=p_{\mathcal D}\) be its marginal density given the history, let \(K=-\beta\nabla_R\mathcal A\), and set
\[
 k=E[K\mid\mathcal D,R]=\nabla\log p,\quad
 \xi=E[K\mid\mathcal D,R,S]-k,\qquad
 \mathcal I_{h,l}(R)=E[\xi\xi^*\mid\mathcal D,R].                    \tag{1}
\]
The last matrix depends on R alone for fixed geometry and readings as maps. At fixed R the entire Y side separates from the interior. The R-only terms and all expected Y-side terms cancel in \(\xi\). It is the gradient of the log conditional density of S given R, taken with respect to R. A reference measure for S at the endpoint is the pushforward of reference Haar under the actual reading. The derivation of SEED18 (4) applies since all labels are off R. Denote the terms of K on faces reaching strictly inward by \(K^-\).

Use the positive weighted Laplacian \(\mathscr H=-p^{-1}\operatorname{div}(p\nabla)\). For each output component take
\[
   \mathscr H f=F_h,\qquad E[f\mid\mathcal D]=0,\qquad
   v_0=-\nabla f,\qquad
   p^{-1}\operatorname{div}(p v_0)=F_h .                             \tag{2}
\]
The rows of \(v_0\) are tangent vectors. Neither p nor the right side uses S or even l. This field uses the full earlier marginal and may be nonlocal on R.

For existence, at fixed finite cutoff the oscillation of \(\log p\) is at most \(12\beta |R|\) by changing links one at a time, where \(|R|\) counts links. Each changes six face terms by at most two apiece. This estimate survives integration over all other coordinates with the history weights held fixed. A comparison with the product Haar gap 3 gives a Poincaré constant at most \(e^{12\beta|R|}/3\) by testing the Haar mean and comparing the two densities at their extrema. The right side is centered and smooth by the same differentiation as for (1). The coercive Dirichlet form on the quotient by constants gives a unique solution after centering, smooth by elliptic regularity on the compact product. A countable smooth basis dense in the first Sobolev norm, for example product spherical harmonics, gives measurable Galerkin solutions converging in that norm at each history. Center them with p. Equivalently the weak equation and its smooth representative define the field. In particular
\([\,\|v_0\|_{\rm HS}^2\,]\le(e^{12\beta|R|}/3)W_h\).
All scores are bounded at fixed lattice. The ordinary divergence is \(F_h-v_0 k\), so it too is square integrable in brackets. One may first truncate t and the history coefficients and pass to the limit. These finite existence bounds have no uniform physical content.

The directional price is
\[
    B_{h,l}=[\,|v_0\xi|^2\,]
      =[\,\operatorname{tr}(v_0\mathcal I_{h,l}v_0^*)\,].            \tag{3}
\]
Equivalently with two independent completions at fixed \((\mathcal D,R,S)\) use the bracket of the dot product of \(v_0(K^-_i-E[K^-\mid R])\) in the two completions \(i=1,2\). The centering is the true inward mean with S unobserved. The square of a single completed force also charges its variance with S fixed.

For \(v=\theta v_0\), SEED18 (8) gives
\[
 \begin{split}
 W_l&\le (1-\theta)^2 W_h+\theta^2 B_{h,l},\\
 W_l&\le W_h/8+\tfrac{49}{64}(B_{h,l}-W_h/7)_+
                      \qquad(\theta=7/8).                           \tag{4}
 \end{split}
\]
The minimizing scalar is \(W_h/(W_h+B_{h,l})\) when the denominator is positive. If \(W_h=0\) all these predictions and the field vanish in brackets. The second line fixes the scalar in advance.

### 2. A necessity check on exact fits

Keep an arbitrary earlier field satisfying the last equality of (2). At fixed history let \(T_0\) map functions of R to their conditional expectations on S and \(T_0^*\) denote the reverse. Write \(z=v_0\xi\). Then \(E[z\mid\mathcal D,R]=0\), and the weighted divergence at fixed S has zero mean, so \(E[z\mid\mathcal D,S]=-F_l\). For any test \(\psi\) of S and the history, compare z with \(-\psi+T_0^*\psi\) in squared norm. This gives
\[
 B_{h,l}\ge 2[F_l\cdot\psi]-[|\psi|^2]+[|T_0^*\psi|^2].             \tag{5}
\]
Take \(\psi=\sum_{j=0}^{n-1}(T_0T_0^*)^j F_l\). Multiplying by \(I-T_0T_0^*\) telescopes, and the extra pairing with \((T_0T_0^*)^n F_l\) is nonnegative. Pass to increasing sums. For \(W_h>0\),
\[
 B_{h,l}\ge\sum_{j\ge1}[F_h\cdot(T_0^*T_0)^j F_h]
          \ge \frac{W_l}{1-W_l/W_h}.                               \tag{6}
\]
The last bound uses Jensen on the spectral probability measure weighted by \(F_h\) in the integrated space, with first moment \(W_l/W_h\). Read divergence of the series at ratio one as an exclusion by finiteness. In particular certifying the undamped price \(B_{h,l}\le W_h/8\) would require \(W_l\le W_h/9\). Damping in (4) removes this particular loss at the threshold. A distribution of rates across directions can still cost more than its mean.

### 3. From ordinary pinned laws to the noisy marginal

Use two inputs on ordinary Wilson laws with arbitrary **fixed raw links**, uniformly over their values and the choice of links. Write \(E_e\) for resampling a free link e given all others. For scalar functions g suppose
\[
 \operatorname{Var}g\le H_\beta\sum_e E[\operatorname{Var}_e g],
 \qquad
 \operatorname{corr}_{\max}(J_1,J_2)\le c_\beta(r)                   \tag{7}
\]
where the latter is the centered conditional expectation norm between free link sets at anchor max-distance at least r. Use \(c_\beta(0)=1\), and always take \(c_\beta\le1\). Both inputs are for fixed pins before observing a noisy channel. Formula (7) implies a gradient Poincaré constant \(H_\beta/3\) by the tilted sphere gap in PAIR1 (5), including the prior source credited there. The one-link density is a linear tilt on the unit three-sphere.

Here are two consequences for fixed pins. In a unit tangent direction a on a set of pinned links let g be the corresponding force from incident faces reaching the free region. For each free e it is affine in its quaternion, and its linear coefficient has norm at most
\(\beta\sum_u N_{eu}|a_u|\), where \(N_{eu}\) counts shared faces with the selected pins. Indeed quaternion multiplication by units and conjugation preserve Euclidean norm. Differentiation of a pinned link or its inverse in direction \(a_u\) inserts a quaternion of norm \(|a_u|\). Each row and column has sum at most 18. By Cauchy with these incidence weights and the tilted covariance bound R136 (1),
\[
   \operatorname{Var} g
       \le \frac{H_\beta\beta^2}4\sum_e
               \left(\sum_u N_{eu}|a_u|\right)^2
       \le J_\beta\|a\|^2,\qquad J_\beta=81H_\beta\beta^2.           \tag{8}
\]
The same proof holds for a chosen subset of the incident faces. The estimate has no factor counting pins.

At fixed R apply (8) to \(a\cdot K^-\) and then (7) to its centered prediction on the full skin at l. Its free support is on the first inward layer. At \(l=D\) conditioning down to \(\bar X\) costs no more by Jensen. This gives the matrix inequality
\[
         \mathcal I_{h,l}(R)\preceq
                 J_\beta\, c_\beta(l-h-1)^2 I .                    \tag{9}
\]
The argument also applies in the opposite role. Fix all of Y and predict its inward force using R. The gradient in y of the log density \(p_y(r)\) of \(R\mid Y=y\) equals the conditional force difference by differentiation. Consequently the Fisher matrix for this family, integrated over R at fixed y, is at most \(J_\beta c_\beta(h-1)^2 I\). Both applications use ordinary fixed-link laws.

Now fix a history. Its R marginal is a mixture of \(p_y\) with the actual posterior weights on Y. For any y and \(y'\) in that mixture the prefix is common. Join just the m hole links by constant-speed great-circle arcs. The squared speed on the product is at most \(\pi^2m\). The path is used only for the smooth kernel \(p_y\) with all of Y fixed. It may leave the recorded C bin. Since the squared \(L^2\) speed of \(\sqrt{p_y}\) is one quarter of the directional Fisher information, their affinity obeys
\[
 \int\sqrt{p_y p_{y'}}\ge 1-\frac{\pi^2m}{8}J_\beta c_\beta(h-1)^2
                      =:a_h.                                       \tag{10}
\]
The integration is against reference Haar on R. This proof has a squared distance factor \(c_\beta^2\) and counts only the unrevealed links on Y.

Suppose \(a_h>0\). If b and \(b'\) are the means of a scalar test under the two laws, v and \(v'\) its variances and a their affinity, then
\[
       a|b-b'|\le\sqrt{1-a^2}(\sqrt v+\sqrt{v'}).
\]
Indeed pair the test centered in the first law times \(\sqrt{p_y}\) with \(\sqrt{p_{y'}}-a\sqrt{p_y}\), and interchange the laws for the second term. Average the squared inequality over two independent draws from the posterior. The between-means variance is half the expected squared mean difference, hence at most \(2(a_h^{-2}-1)\) times the average within-law variance. Applying the raw-pinned gradient inequality to each component proves
\[
 \operatorname{Var}_{p} g\le P_h E_p|\nabla g|^2,\qquad
            P_h=(2a_h^{-2}-1)H_\beta/3 .                            \tag{11}
\]
This step handles arbitrary posterior weights. It invokes no single-site inequality in a label-restricted law.

Test the weak equation (2) with f and apply (11) and Cauchy to get \([\,\|v_0\|^2_{\rm HS}\,]\le P_h W_h\). Together with (9) this proves
\[
       B_{h,l}\le P_h J_\beta c_\beta(l-h-1)^2 W_h .
                                                                        \tag{12}
\]
In particular, for \(l=2h\le D\) it suffices that
\[
 J_\beta c_\beta(h-1)^2
       \le \min\left\{\frac4{\pi^2m},\,\frac{3}{49 H_\beta}\right\}.
                                                                        \tag{13}
\]
This gives \(a_h\ge1/2,\ P_h\le7 H_\beta/3\) and the threshold in (4). With \(m=0\) there is nothing to estimate. The same condition works for \(l\ge2h\) for nonincreasing c.

### 4. Two quantitative Wilson ranges

**Single links.** For \(0<\beta<2/9\) one may take, with \(\alpha=9\beta/2\),
\[
 H_\beta=(1-\alpha)^{-1},\qquad
 c_\beta(r)=\operatorname{sech}\left(
             r\operatorname{arcosh}\frac{3-\alpha}{2\alpha}\right).
                                                                        \tag{14}
\]
For the first assertion use random single-link heat bath on n free links. R136 (2) gives conditional chord transport at most \(\beta/4\) per changed co-plaquette incidence times its displacement. The sum of separate chord Lipschitz constants therefore contracts by \(1-(1-\alpha)/n\). On centered Lipschitz functions the oscillation controls the sup norm after any number of iterations. By positivity and self-adjointness of this average of orthogonal projections, the spectral measure has no support above that factor on the centered space, first by taking roots of the iterated norm bound and then by density. The gap inequality gives (7). With no free links the variance is zero.

For clarity here is the distance refinement of SEED9 §5. On the current free links let L be the unsigned link by plaquette incidence matrix retaining every original face. Put
\[
     M=(\beta/4)(LL^*-6I),\qquad G_0=(I-M)^{-1}.
\]
The off-diagonal entries of M are the nonnegative comparison coefficients and the diagonal vanishes. The row sums are at most \(\alpha\), so the spectrum lies in \([-\alpha/3,\alpha]\) by the displayed factorization. For two disjoint free subsets I and J let \(D_{IJ}\) be the matrix of weights of paths starting in I and first hitting J, with steps given by M. Then
\[
           D_{IJ}=(G_0)_{IJ}(G_0)_{JJ}^{-1}.
\]
Indeed split the convergent walk sum at the first hit. For conditional expectation from I onto J the vector of separate Lipschitz constants is bounded entrywise by \(D_{IJ}^*\) applied to the original vector. To see this, change one J pin at a time. Minimize total expected chord mismatch of the other free links between the two conditional laws as in SEED8 §3. Recoupling each free link optimally given the others bounds its mismatch by its M row applied to all mismatches, with common pins contributing zero. Iterate to the first hit. This argument works in both directions with the same original M.

Consequently the **squared** centered norm is bounded by the spectral radius of \(D_{IJ}D_{JI}\). Indeed iterate conditional expectation there and back. For a centered Lipschitz function the sup norm of the kth iterate is bounded by twice the sum of the resulting coordinate bounds, controlled by the kth power of the transposed matrix product. Taking kth roots and using the same spectral argument as above proves the claim. The radius equals
\(\|(G_0)_{II}^{-1/2}(G_0)_{IJ}(G_0)_{JJ}^{-1/2}\|^2\)
by similarity.

For integer distance \(r\ge1\) let
\[
     q(x)=T_r((3x-\alpha)/(2\alpha))/
                           T_r((3-\alpha)/(2\alpha))
\]
with \(T_r\) the Chebyshev polynomial of the first kind. Since \(q(1)=1\), \(G_0(I-q(M))\) is a polynomial of degree at most \(r-1\) in M. It has zero I,J block because one step moves the anchor at most one in max distance. Thus for vectors x and y supported in I and J,
\[
 |x^*G_0 y|=|x^*G_0 q(M)y|
      \le c_\beta(r)(x^*G_0x)^{1/2}(y^*G_0y)^{1/2}.
\]
This proves (14). The simpler choice \(\alpha^r\) follows directly by summing first-hit weights.

**Plaquette blocks.** For \(0<\beta\le6/25\) use the universal unit-weight result of DS2 and DS2b §§1–2, with the scope in DS2br. There is no special path marking here. Set
\[
 \begin{split}
 a_*&=.995,\quad \lambda=.001,\quad
 K_\lambda=432\beta e^{2\lambda}/(1-a_*e^{2\lambda}),\\
 H_\beta&=\{(1-a_*)(1-3\beta/4)\}^{-1},\\
 c_\beta(r)&=\min(1,K_\lambda e^{-\lambda(r-1)})\quad(r\ge1).
 \end{split}                                                        \tag{15}
\]
Use \(c_\beta(0)=1\). The second assertion of (7) is exactly the conditional all-function estimate of DS2b with the safe conversion of anchor distance r to midpoint distance at least \(r-1\). Local incidence and torus max distance apply on the rectangular fit here. All side lengths exceed four and the truncation is arbitrary.

For the first assertion of (7), average the conditional updates on the free parts of all N original plaquettes, counting the empty ones too. With one discrepant free link there are six erasures. By DS2b (1) the sum of additional expected chord distances in the other blocks is at most \(6a_*\) times the initial discrepancy. Thus this positive self-adjoint chain contracts the Lipschitz constant for the sum metric by a factor at most \(1-6(1-a_*)/N\). The same spectral argument as for (14) gives variance at most the sum of expected block variances divided by \(6(1-a_*)\). In any such block at most three other links act on each link, with at most one common plaquette per pair. The single-link argument within the block gives the factor \(1/(1-3\beta/4)\). Each single-link variance occurs six times, proving (15).

For example, put \(u=\min(4/(\pi^2m),3/(49H_\beta))\) for \(m\ge1\). In (15) it suffices to take
\[
         h\ge 2+\frac{1}{2\lambda}
                       \left(\log(J_\beta K_\lambda^2/u)\right)_+ .
                                                                        \tag{16}
\]
This constant can be very large. For fixed coupling and \(m=O(s^3)\) the right side is \(O_\beta(1+\log s)\), so the range eventually includes every doubling with \(h\) proportional to s and \(2h\le D\). In particular the proof of (4) on these annuli uses no small-tile approximation. It is a check of this specific field in a regime with independent mixing estimates. It does not extend the coupling range of those estimates.

### 5. The Gaussian price of this field

Use the one-color open tangent tile of SEED18 §7, with its linear wall readings and no nonlinear bin. Use raw units, so the common factor \(\sigma\) is canceled. Write J for the injection of the holes, \(\Pi\) for the transverse projection, \(\omega\) for the dispersion and \(f_*=2\sinh\omega\) for the infinite-normal precision. All inverse operators act on the indicated nondegenerate spaces. With
\[
 Q=J^*\Pi f_*\Pi J,\quad C_t=(Q+tI)^{-1},\quad
 A_h=e^{-h\omega}\Pi J,\quad R_h^0=f_*^{-1}(1-e^{-2h\omega}),
\]
the covariance of the plane y at h given the history is
\(\Sigma=R_h^0+A_h C_t A_h^*\).
The centered prediction is \(D_h(y-E[y\mid\mathcal D])\) with \(D_h=C_t A_h^*\Sigma^{-1}\). For the Euclidean weighted Poisson equation the solution is linear with gradient \(D_h\Sigma\), so
\[
        v_0=-C_t A_h^* .
\]
This uses the covariance before conditioning on the plane at l. SEED18 §7 also considered the different covariance after conditioning, which attains the exact decrement.

For \(l=2h\), the next plane is \(e^{-h\omega} y\) plus independent innovation of covariance \(R_h^0\), up to known offsets. Thus the response Fisher matrix is \(S_h=f_*\Pi/(e^{2h\omega}-1)\). Integrating with \(dt/2\) over the positive ray and summing three colors gives
\[
 \begin{split}
 B^{\rm tile}_{h,2h}
  &=\tfrac32\operatorname{tr}(JQ^{-1}J^* e^{-2h\omega} S_h)\\
  &=\tfrac32\operatorname{tr}\{JQ^{-1}J^*
                         (S_h-f_*\Pi e^{-2h\omega})\}.
 \end{split}                                                        \tag{17}
\]
Here \(\int_0^\infty C_t^2\,dt=Q^{-1}\). For the fixed b grid with tile side \(H^{10}\) and \(h=H/2\) as in SEED18b, the ratio to the corresponding earlier information n(h) is
\[
          B^{\rm tile}_{h,2h}/n(h)
                =1-\frac{90}{\pi^4}+O_b(h^{-1}).                   \tag{18}
\]
Indeed apply SEED18b (5) and the trace calculation (7)–(9) there. The subtracted multiplier obeys the same bounds \(C h^{-1}e^{-c h|k|}\) and \(C e^{-c h|k|}\) on its magnitude and scalar gradient. The commutator and reflected trace errors therefore remain relative \(O_b(h^{-1}+\sqrt{h/H^{10}})\). In the radial integral the subtracted multiplier keeps just the \(n=1\) term of \(2|k|\sum_{n\ge1}e^{-2hn|k|}\). Its fraction is \(1/\sum_{n\ge1}n^{-4}=90/\pi^4\). This verifies the strict margin for the undamped trial in this model. The Wilson information asymptotics of SEED18b alone do not transfer (17) to the Wilson Poisson field.

### 6. The remaining estimate at physical separation

Let \(h_q=2^qH\) up to the largest \(h_K<D\) and use the original history throughout. Formula (4) and SEED18 (13) give
\[
 I(\bar X;Y\mid\bar Y)
 \le (H/h_K)^3 W_H+\frac{49}{64}
       \sum_{q<K}(h_{q+1}/h_K)^3 (B_{h_q,h_{q+1}}-W_{h_q}/7)_+
                           +9\beta m/T .                            \tag{19}
\]
The final step to \(\bar X\) uses contraction. A finite T needs the last term just once. It is zero for infinite T.

For the SEED15 start take \(2\le b\le H,\ s\ge(10H^{10})^4,\ \beta\ge(10H^{10})^{80}\). Write \(B_*=b\log(2b)\). The initial information estimate of SEED18 §5 gives a first term \(O(B_* /(H+B_*))\) since \(h_K\ge s/4\). Thus for \(B_*=o(H)\) and \(\beta m/T=o(1)\) one sufficient infrared input is exactly
\[
    \sum_{q<K}(h_{q+1}/s)^3
        \left([\,\operatorname{tr}(v_{0,q}
                \mathcal I_{h_q,h_{q+1}}v_{0,q}^*)\,]-W_{h_q}/7\right)_+
                                   =o(1).                           \tag{20}
\]
This tests only the fields of (2) at the actual coupling, including their full dependence on the history and skin. One need not extend the uniform pinned estimates (7) to that coupling to use (20). The fixed strong-coupling range in §4 and this starting window are disjoint.

## Not done / not checked

**GAP:** Equation (20) for the selected growing-coupling Wilson family is unproved. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) keep the issued fit, fixed physical length, cutoff limit at the given outer index and the prescribed outer returns. Every term must use the same indices, same masks and same labels. The result concerns the middle term of SEED16 (15). The other terms, the coarse reading itself, other masks, matching, reconstruction and divergence requirements remain separate. No continuum gap follows.

## Resume here

A way to bound (3) without a worst-direction estimate is to start from the centered inward force contracted with \(v_0\). Successive conditional averages over links between R and S preserve its conditional mean given R and S. Each removes an explicit nonnegative squared norm. To improve (20), such a bound has to reach through the annulus while controlling the directions selected by the earlier marginal.
