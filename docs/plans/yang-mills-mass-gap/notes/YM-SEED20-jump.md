# YM-SEED20. A replicated jump through a full Wilson surface

## Result

The cost for the earlier Poisson field has an exact drop across a complete intermediate surface. Its expression uses two independent replicas **given the final reading**, with a common earlier skin and observation history. The part left over is the conditional mean preserved by SEED19b. We give two sufficient estimates for that part using independent intermediate readings. Conditioning first on just the scalar force component of interest improves the full-surface affinity estimate. In the Gaussian tile it bounds the surviving price by at most \(3/2\) times its true value, enough for the \(1/7\) test at large microscopic doublings.

There is an obstruction in the actual Wilson field to using the uncompressed affinity estimate. For fixed positive coupling and fixed remaining width it can remove at most an exponentially small fraction as the area grows, uniformly over the earlier field. On a specified growing-coupling, growing-width sequence allowed by SEED18b the resulting upper bound misses the \(1/7\) test. This sequence need not occur on the issued physical family. The obstruction does not apply to the exact jump or to the scalar estimate.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the inputs from SEED8, SEED18b, SEED19 and SEED19b. Same-family collaborators contributed the fixed-pin obstruction and scalar conditioning. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8-buffer SEED18b-doubling SEED19-field SEED19b-interior
do
    git show 1861a17d5:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Which mean survives

Use SEED19 §§1–2 and SEED19b §1 under the original periodic \(4s,8s,8s,8s\) SU(2) Wilson law. Put \(i=\lfloor s/4\rfloor,\ j=\lceil3s/4\rceil,\ D=j-i\). Write \(\partial_k\) for positive links anchored on the boundary of \([-k,s-1+k]^4\). The original early prefixes and rounded labels give \(\bar X=(B_X,A(X)),\ \bar Y=(B_Y,C(Y))\) on \(X=\partial_i,\ Y=\partial_j\). With U the remaining raw Y links, keep
\[
 \mathcal D=(t,B_Y,C,\sqrt t\,U+G),\quad
 \sigma^2=E[|U-E[U\mid\mathcal D]|^2\mid\mathcal D],\quad
 [f]=\tfrac12\int_0^T E[\sigma^2 f]\,dt
\]
with the same independent standard real Gaussian G at each experiment and the same choice of T, possibly infinite. For \(2\le h<h+w<l\le D\) use
\[
 R=\partial_{j-h},\qquad J=\partial_{j-h-w},\qquad
 S_*=\partial_{j-l},\qquad d=l-h-w.
\]
Use \(S=S_*\) except at \(l=D\) where \(S=\bar X\). Let \(\mathcal E=(\mathcal D,R)\). The earlier centered prediction \(F_h=E[(U-E[U\mid\mathcal D])/\sigma\mid\mathcal E]\) is zero at zero scale. Keep \(W_h=[|F_h|^2]\) and the original \(v_0=-\nabla f\) of SEED19 (2) solving the marginal weighted Poisson equation with right side \(F_h\). Define
\[
 \begin{split}
 g&=v_0(K^--E[K^-\mid R]),\\
 H(J)&=E[g\mid\mathcal E,J],\qquad
 M_*=E[g\mid\mathcal E,S_*],\quad M=E[g\mid\mathcal E,S],\\
 B_J&=[|H|^2]=B_{h,h+w},\qquad B_S=[|M|^2]=B_{h,l}.
 \end{split}                                                        \tag{1}
\]
Here \(K^-\) is the R score from faces reaching inward. The conditional mean of g given \(\mathcal E\) is zero. The free support of g is the first inward layer. Even for \(w=1\), the full J separates this support from \(S_*\) after J is read, so \(M_*=E[H\mid\mathcal E,S_*]\) and \(M=E[H\mid\mathcal E,S]\). The marginal Poisson field is never recomputed at J.

Given \(\mathcal E\), denote the actual law of J by \(\mu\), the S density given J by \(q_J\), and \(p=\int q_J\,d\mu\). The references are product probability Haar for the full skin and its pushforward under the true reading for the projected skin. These densities are positive at finite cutoff. By separation \(\mu\) uses just R as an exterior pin and \(q_J\) uses just J. No observation or label is freely resampled on the Y side. The factor \(v_0\) in H retains the actual \(\mathcal E\) dependence.

For a scalar or vector test write \(\|\cdot\|\) for its Euclidean norm. Draw \(J_1,J_2\) independently given **the same** \(\mathcal E,S\). Then
\[
 \begin{split}
 B_J-B_S
  &=\tfrac12[\,\|H(J_1)-H(J_2)\|^2\,]\\
  &=\left[\iint \tfrac12\|H(u)-H(v)\|^2
              L_p(q_u,q_v)\,d\mu(u)d\mu(v)\right],\\
 L_p(q,q')&=\int \frac{q(z)q'(z)}{p(z)}\,dz .
 \end{split}                                                        \tag{2}
\]
The first line is conditional variance. The second uses the two Bayes weights and one draw from p. Removing the denominator would change the law. If instead starting with the full reading, then
\[
             B_S=[|M_*|^2]-[|M_*-M|^2].
\]
The subtraction is half the squared difference averaged over two full readings conditional on \(\mathcal E,S\). Thus one may project the kernel before (2) or subtract exactly afterwards. Iterating interior updates with the full skins fixed leaves \(M_*\) invariant, and taking conditional expectation given the actual reading keeps M. The drop in (2) is a comparison between the two projections.

### 2. Removing unrelated channels before comparing replicas

Write \(a(q,q')=\int\sqrt{qq'}\) for affinity. Cauchy with \(\int p=1\) gives \(L_p(q,q')\ge a(q,q')^2\). Thus
\[
 B_S\le U_{\rm full}:=
 \left[\iint\tfrac12\|H(u)-H(v)\|^2
              (1-a(q_u,q_v)^2)\,d\mu(u)d\mu(v)\right].               \tag{3}
\]
Here “full” refers to using all of J as input to the affinity. The total pair weight without the last factor is \(B_J\) by centering.

Take an orthonormal frame in the real output space, fixed or chosen measurably given \(\mathcal E\). For a component x of H let \(\nu\) be its conditional law given \(\mathcal E\), and
\[
                     Q_x(z)=E[q_J(z)\mid\mathcal E,x].
\]
This averages **all remaining** J coordinates under the correct conditional probability. The law p is unchanged. Applying (2) for x, or disintegrating both \(\mu\) draws at their scalar readings, gives
\[
 \begin{split}
 B_S&\le U_{\rm scal}:=
     \sum_{\rm components}
       \left[\iint\tfrac12(x-y)^2
               (1-a(Q_x,Q_y)^2)\,d\nu(x)d\nu(y)\right]\\
      &\le U_{\rm full}\le B_J .                                   \tag{4}
 \end{split}
\]
Indeed squared affinity is concave in each argument separately. For fixed q' expand its square as a double integral against \(\sqrt{q'(z)q'(z')}\), then use concavity of the geometric mean of \(q(z),q(z')\). Average the two arguments successively using their independence at given x,y and \(\mathcal E\). This proves the second inequality even for nonsymmetric scalar laws with atoms. Every comparison is weighted by the actual squared difference of that component. Nothing allows replacing the conditional distribution by free Haar on a coordinate fiber.

For example if a channel independent of x given \(\mathcal E\) is also independent of the other output channels jointly with x, its factor in the scalar affinity is one. A product of such factors can ruin (3) when the comparisons are made before averaging the unused J coordinates. There is a separate limitation even after scalar projection. If x has a continuous symmetric distribution and an observation reads \(|x|\) exactly, the predicted scalar vanishes, while two different absolute values have disjoint output laws. In the probability-measure version of (4) the upper estimate then charges the entire scalar variance. This example illustrates a possible loss of sign information and makes no Wilson assertion.

### 3. A check with the actual Gaussian trial from SEED19

Condition on \(\mathcal E\) in the linear Gaussian tile of SEED19 §5. H is linear in the intermediate innovation and jointly Gaussian with the final full plane. For a nonzero-variance scalar component x let \(v=E[x^2\mid\mathcal E]\) and let \(r=E[E[x\mid\mathcal E,S]^2\mid\mathcal E]/v\). The pairwise squared affinity is
\[
           a(Q_x,Q_y)^2=\exp\left\{-\frac{r(x-y)^2}
                                                   {4v(1-r)}\right\}.
\]
Indeed whiten the output and rotate its correlation with \(x/\sqrt v\) into one coordinate. This coordinate conditional on x has mean \(\sqrt{r/v}\,x\) and variance \(1-r\). All other coordinates cancel. Use continuity at the degenerate limits. Since \(x-y\) has variance \(2v\) under the independent pair, the scalar contribution before the bracket is
\[
           v\{1-(1-r)^{3/2}\}\le \tfrac32 vr .
\]
This conclusion holds componentwise without any independence between the chosen components. Integrating, summing colors and taking \(T=\infty,\ l=2h\) gives in the fixed b, \(h=H_{\rm win}/2\) Gaussian tiles of SEED19 (17)–(18)
\[
       B_S\le U_{\rm scal}\le\tfrac32 B_S,\qquad
       \frac{U_{\rm scal}}{W_h}
          \le \tfrac32(1-90/\pi^4)+O_b(h^{-1})<\tfrac17             \tag{5}
\]
for sufficiently large h. The leading upper bound is less than 0.115. This check holds at any strict intermediate plane. It uses the linear Gaussian reading on the final plane, without any nonlinear label there. It does not identify a Wilson force variance from an asymptotic for the Wilson information.

### 4. A uniform obstruction to (3) with the full endpoint

Use \(S=S_*\). For fixed \(d\ge1,\ \beta>0\), and s sufficiently large relative to d, there are \(N\ge c(s/(d+3))^3\) and \(\tau=\tau(\beta,d)>0\) such that uniformly in R and every fixed J assignment \(u_0\),
\[
       \int a(q_u,q_{u_0})\,d\mu(u)
                    \le e^{-N\tau^2/2}=:\eta .                     \tag{6}
\]
The bound uses a product comparison with one prescribed boundary. Here are details of the modification of SEED8 §§4–5 to avoid a claim of uniform control based only on an unconditional estimate.

At fixed R compare the law \(\mu(du)q_u(z)\,dz\) to \(\mu(du)q_{u_0}(z)\,dz\). The left side of (6) is their affinity. Augment both by the same kernel of the strictly deeper links given \(S_*=z\). This preserves the affinity and supplies the backward layer at the lower surface. Under the first law the readings are from the actual field interior to R. Under the second they are from independent samples of J at fixed R and the interior field with J pinned to \(u_0\). In that field the unused gap links may be integrated for the argument.

Choose a spatial square at local time zero on the positive time facet of \(S_*\), with corresponding upper square on J at time d. Let T here be the normalized real trace on the upper square. We recall precisely the local construction used from SEED8 (7)–(8). Use weights \(K=e^{-\beta(1-\operatorname{ReTr}/2)}/J_0(\beta)\) normalized on Haar, each in \([e^{-2\beta},e^{2\beta}]\). Starting with the four edges at \(d-1\), enlarge the spatial list \(L_k\) to \(L_{k-1}\) by including all edges of every spatial face touching it. Let \(W_k\) multiply the spatial weights touching \(L_k\) at level k, including also the backward temporal weights under \(L_0\) for \(k=0\). Let \(E_k\) multiply the upward temporal weights on \(L_k\). Put \(W_d=1,\ D_0=1,\ D_{k+1}=D_k/(W_k E_k)\), and let m count all removed faces. Then \(e^{-2\beta m}\le D_k\le e^{2\beta m}\).

For each \(j'=0,1,2\), start with \(P_d=T^{j'}\) and choose site-invariant polynomials satisfying
\[
            \|C_k P_k-W_{k+1}^{-1}P_{k+1}\|_\infty\le\delta,
  \qquad \delta=e^{-4\beta m-12\beta}/(64d).
\]
Here \(C_k\) is product central K convolution on the listed edges. The target at k is on \(L_k\). Approximate the reciprocal weights by exponential polynomials, then invert on the finite representation list using positivity of each convolution multiplier for \(\beta>0\), as in SEED8. Denote \(F_{j'}=W_0^{-1}P_0\). These three bounded tests read just the lower patch and its backward layer. After multiplication by \(D_k/W_k\), only the factors \(E_k\) still involve the integration edges at k. Haar convolution gives \(C_k\) because upper endpoint gauges cancel on the invariant polynomial. Therefore, with any test f of modulus at most one on the upper reading and untouched coordinates,
\[
      |E[F_{j'} f]-E[D_d T^{j'} f]|
                              \le d\delta e^{2\beta m}.             \tag{7}
\]
This holds under the first law with T on the actual upper field. For the second law it holds in the lower sample with \(T=T(u_0)\) and f allowed to use the independent J sample. The pin R in the first law is exterior to J and never among the spatial integration edges. The prescribed upper pin in the second law is also outside them. Both calculations allow previous observations away from the current patch, by disintegration at those coordinates before integration.

Under the first law the conditional mean of \(F_2-2F_1T(u)+F_0T(u)^2\) has absolute value at most \(4d\delta e^{2\beta m}\). Under the second its mean is at least
\[
       e^{-2\beta m} E[(T(u_0)-T(u))^2]-4d\delta e^{2\beta m}
          \ge e^{-2\beta m-12\beta}/4-4d\delta e^{2\beta m}.
\]
For the last step integrate a single spatial edge of the actual J sample, with R fixed and all other links of its underlying field held. Its conditional density dominates \(e^{-12\beta}\) times Haar by the six plaquettes. Haar trace has mean zero and second moment \(1/4\). The same calculation works conditional on earlier disjoint readings, none using the selected upper link. Put \(C_*=\max(1,\max_{j'}\|F_{j'}\|_\infty)\). The observable is bounded by \(4C_*\). At every common history the mean gap is at least \(e^{-2\beta m-12\beta}/8\), so TV is at least
\[
                        \tau=e^{-2\beta m-12\beta}/(64 C_*).
\]
The spatial reach is at most \(d+2\) per coordinate about the square base. Place centers at spacing \(2d+6\) with the indicated margin on the positive facet, of side at least s. The backward layer is available under both augmented laws. This gives the claimed N with a universal c for \(s\ge C(d+3)\). Each next conditional affinity is at most \(\sqrt{1-\tau^2}\) by Cauchy applied to the difference of the two densities. Integrate in reverse order and use that forgetting observations increases affinity. This proves (6). No independence among patches is needed.

### 5. The weighted obstruction and its quantifiers

The matrix kernel \(a(q_u,q_v)^2\) is positive semidefinite, with vectors \(\sqrt{q_u}\otimes\sqrt{q_u}\). At fixed \(\mathcal E\), expand the squared difference in the gain \(B_J-U_{\rm full}\). The cross term is subtracted and is nonnegative before subtraction by the kernel property. For the two diagonal terms use \(a^2\le a\) and (6). Thus
\[
                   (1-\eta) B_J\le U_{\rm full}\le B_J.             \tag{8}
\]
This is uniform in the actual trial, even for a large cost concentrated on rare R or J readings. No estimate of \(B_S\) from below follows from (8).

For an explicit diagonal sequence take the SEED18b window with fixed \(b\ge2,\ H_{\rm win}=2h,\ T=\infty,\ \beta=(10H_{\rm win}^{10})^{80}\). Set \(l=2h,\ w=\lfloor h/2\rfloor,\ d=h-w\). At each h construct the finite \(\tau(\beta,d)>0\) above, then choose integer s large enough for \(s\ge(10H_{\rm win}^{10})^4,\ s\ge C(d+3),\ l<D\) and \(N\tau^2\ge 2h\). The window has no upper bound on s. The estimate of SEED18b (2) is uniform on these choices, and SEED19 (6) gives
\[
     W_{h+w}/W_h\to16/81,\qquad
     \liminf U_{\rm full}/W_h\ \ge\ 16/65\ >1/7.                   \tag{9}
\]
The estimate (3) therefore misses the single-step target even though the true Wilson information ratio \(W_l/W_h\) tends to \(1/16\). This conclusion does not decide the actual Poisson price \(B_S/W_h\). Nor does it rule out moving the intermediate surface closer to the far end. The constant \(\tau\) can be extremely small. The diagonal sequence makes no assertion about the relation between s and \(\beta\) on the selected trajectory or about a width proportional to s. Projection to the compressed endpoint can raise affinity, so (6)–(9) are for a full endpoint.

## Not done / not checked

**GAP:** In SEED19 (19) use the same fixed earlier fields on each doubling. A sufficient replacement in (20) is
\[
           \sum_{q<K}(h_{q+1}/s)^3
                       (U_{{\rm scal},q}-W_{h_q}/7)_+=o(1).         \tag{10}
\]
This is open at growing Wilson coupling and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\). The scalar mixtures use the true weights at each cutoff and the same outer returns. Keep the initial estimate, observation tail and the other terms of SEED16 (15) separate. The Gaussian calculation does not estimate the Wilson mixture and no continuum claim follows.

## Resume here

One can avoid comparing two entire output densities by transferring the conditional variance of H in increments. Exchange the order of revealing J and S one neighboring pair of entries at a time. This requires a quantitative estimate for the two changing entries with the common prefixes held and all remaining coordinates integrated.
