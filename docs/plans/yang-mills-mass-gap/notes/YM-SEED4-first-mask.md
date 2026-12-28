# YM-SEED4. What the first Wilson mask loses under independent link heat

## Result

For the empty earlier-neighbor mask of SEED2, a single ordinary first moment on a bounded interval of heat times suffices. The test is the squared gradient of a binary posterior. It compares two independent true exterior readings. Only an inner layer of \(n=O(s^3)\) links needs observation. No supremum over exterior values occurs.

The short-time cost is at most \(18\beta n u\) through time u. For \(\beta\ge1\) the cost remaining above time U is at most
\[
             2^{46} n(1024 e^{-3U/2})^8/\beta^2
             \quad\text{when }1024 e^{-3U/2}\le1/8.               \tag{1}
\]
This second estimate is an actual Wilson bound. A gauge average removes every support with a leaf, and invariance under simultaneous conjugation cancels the linear term on each surviving support. The conditional normalizers must also be compared. Section 5 does that with a convergent recursion. Section 6 specifies the missing intermediate-time estimate. No physical hit is asserted, even for this one mask.

## Labels

**Conjectured** pending independent review. Paper proof on the ordinary finite periodic SU(2) Wilson field. **Source-claims** for the prior scope and reviews below. No simulation or Lean run.

## Evidence and dependencies

Use the law and geometry of SEED2 at 854d2a281 and the Hilbert-space convention of SEED3 at 958f4cb86. The finite comparisons were reviewed at bac2fee80 and b16caee78. R181 uses a bounded binary posterior on moving Gaussian cuts. Here the two alternatives have different actual outer readings and the degradation is product group heat. R28 concerns mixed forces in interpolated slabs. R281 uses invariant support counting at high heat. The normalized face comparison is the single-face case of R552ch with a softened weight. The argument below includes its proof using the ratio identity of R552ck.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 854d2a281:"$N/YM-SEED2-slab.md" | sed -n '38,84p'
git show b16caee78:"$N/YM-SEED3-dec27-local-forks-review.md" | head -75
git show 76a75868f:"$N/YM-R181-binary-test.md" | head -63
git show 76a75868f:"$N/YM-R281-heat-witness.md" | head -38
git show 76a75868f:"$N/YM-R552ch-wilson-seam.md" | sed -n '28,91p'
git show 76a75868f:"$N/YM-R552ck-block-memory.md" | sed -n '52,76p'
~~~

### 1. Which loss is controlled

Use lattice sides \(4s,8s,8s,8s\), integer \(s\ge8\), with probability Haar on each positive link and density proportional to \(\exp(-\beta\sum_f P_f)\), \(P_f=1-\operatorname{ReTr}(U_f)/2\). Q denotes a cell of spatial parity 000 in the target layer of SEED2. By translation take its anchors to be \([0,s-1]^4\). Denote its whole reading by C and its distance-two cell shell by D. In the deterministic first mask there are **no earlier neighboring cells**. Thus there is no shared near pin to hold fixed when choosing two independent shells. This does not say that other earlier readings in the same color are independent. SEED2 §2 already charged them by the prefix mixture inequality.

For any two readings X,Y write \(p_y\) for the conditional density of X given Y, and draw \(y,y'\) independently from the true marginal. With \(F=\int\sqrt{p_y p_{y'}}\), put
\[
 G(X;Y)=E_{y,y'}\int\frac{(p_y-p_{y'})^2}{2(p_y+p_{y'})},\qquad
 W(X;Y)=E_{y,y'}(1-F^2).
\]
Under the mixture \((p_y+p_{y'})/2\), the variable \(b=(p_y-p_{y'})/(p_y+p_{y'})\) has mean zero and \(E\sqrt{1-b^2}=F\). Hence
\[
 1-E F\le G(X;Y)\le W(X;Y)\le 2G(X;Y).
\]
The middle step uses Cauchy–Schwarz. For the optimal **mean** SEED2 loss \(c_*\), measured as \(1-\)affinity and optimized over predictors seeing no pins,
\[
 c_*=1-\|E_y\sqrt{p_y^C}\|_2
     \le 1-\sqrt{1-G(C;D)},\qquad W(C;D)\le 2G(C;D).                \tag{2}
\]
Indeed the squared norm for the C,D pair is \(E F\). The identity uses the absence of a shared random pin. The W here is exactly SEED3 (1) for this type. The two smallness tests in §6 are different.

For \(j=0,\dots,s\), let \(\partial_j\) denote the one-anchor-thick boundary of \([-j,s-1+j]^4\), taking all four positive links at each boundary anchor. Choose any
\[
          0\le i\le\lfloor s/4\rfloor,\quad
          \lceil3s/4\rceil\le j\le s,\quad X=\partial_i,\quad Y=\partial_j.
\]
There are \(n=4[(s+2i)^4-(s+2i-2)^4]\le108s^3\) links in X. The two link graphs have disjoint vertex sets. All these boxes lift to the integer lattice without a winding identification, including the one extra vertex at the positive ends. By the range-one property on anchors, \(C,X,Y,D\) in that order form a Markov chain. For \(i=0\) X is part of C and separates the remainder. Since conditional triangular discrimination contracts under a common channel and is jointly convex in its two densities,
\[
                         G(C;D)\le G(X;Y).                         \tag{3}
\]
Both facts follow from Cauchy–Schwarz for a squared numerator divided by a positive denominator. For the right side of the chain, mix independently over \(Y\mid D\) and \(Y'\mid D'\) before using convexity. The bound thus holds also after averaging over any fixed distribution of these i,j. At \(i=0\) the passage from C to X alone costs nothing, since each is generated from the other by a channel independent of D.

### 2. The ordinary first moment

Use the unit round sphere metric on \(SU(2)=S^3\). Diffuse each link in X independently for time u by \(\Delta/2\), yielding \(Z_u\). Write \(G_u=G(Z_u;Y)\). Draw \(y,y'\) as above, choose a fair sign J, and draw the original field from its conditional law given the selected outer reading. Add the heat noise on X. Given \(y,y',Z_u=z\), the posterior mean of J is \(b_u(z)\), the ratio above for the two diffused densities. The expectation in the following display includes the fair choice, the two readings, the conditional field and the noise:
\[
 {\cal E}_{ij}(u)=E\|\nabla b_u(Z_u)\|^2,\qquad
 G_0= \int_0^\infty {\cal E}_{ij}(u)\,du .                         \tag{4}
\]
To verify it, the mixture density m and \(mb_u\) both solve the heat equation. Differentiate \(\int m b_u^2\), replacing the derivative by
\(\int[b_u\Delta(mb_u)-b_u^2\Delta m/2]\). Integration by parts gives \(-\int m|\nabla b_u|^2\). The densities are smooth and positive at fixed regulator, also at time zero. At infinity both tend to one by the compact heat expansion, so \(G_\infty=0\). Nonnegativity allows the remaining averaging.

Take the three derivatives at each link by left multiplication by unit imaginary quaternion generators. Write \(A_e\) for the resulting three components of the derivative of \(-\beta\sum_f P_f\) at that link on the original field. Heat commutes with each derivative by bi-invariance and integration of the unobserved links commutes with differentiation. Conditional normalization at fixed Y is constant in X. Therefore
\[
 \nabla_e b_u(z)=
        {\rm Cov}\big(J,A_e\mid y,y',Z_u=z\big)
       =\frac{1-b_u(z)^2}{2}
            \left(E[A_e\mid z,y]-E[A_e\mid z,y']\right).            \tag{5}
\]
Each mean uses the indicated alternative's normalized posterior. At \(u=0\) terms determined by X disappear in the difference. No such deletion inside the two separate posteriors at positive u is assumed.

The squared norm in (5) is bounded by the conditional second moment of \(A_e\) since the sign variance is at most one. The selected field, averaged over both readings and the sign, has exactly the original law. Integration by parts in this law gives
\[
 E|A_e|^2=-E\Delta_e\log\pi
      =3\beta\sum_{f\ni e} E(1-P_f)\le18\beta .
\]
Each of the six plaquette traces is linear in the quaternion coordinates at e and has Laplacian eigenvalue \(-3\). Thus \(\int_0^{u_0}{\cal E}_{ij}\le18\beta n u_0\). This includes the low end even without any estimate of the correlation across the intervening distance.

### 3. A Wilson moment used at high heat

For \(\beta\ge1\) and any elementary face of the original torus,
\[
      E e^{\beta P_f/2}\le512,\qquad
      \|\theta_f^2\|_{L^2(\pi)}\le320/\beta,                         \tag{6}
\]
where \(\theta_f\) is the group angle. Here and below these are unconditional bounds.

To see this let \(J(b)=\int e^{-bP}\) on one Haar group. With \(e^{-bP}/J(b)\) as normalized weight choose a transfer direction in f. Replacing its single weight by the normalized weight at \(\beta/2\) can only decrease the integral. In temporal gauge the electric kernel is the product of central convolutions. On twice-spin l its one-link multiplier is \(I_{l+1}(b)/I_1(b)\), by integrating the character against the angle density. It is increasing in b for \(l>0\): each successive Bessel ratio \(I_{k+1}/I_k\) is the mean of z under the density proportional to \(e^{bz}(1-z^2)^{k-1/2}\) on \([-1,1]\) by the Bessel integral series, with derivative equal to its variance. The site gauge projection commutes with these convolutions. The common magnetic half weights preserve the operator order. Closing the changed step against the remaining positive power of the same transfer preserves the trace inequality, since the trace of a product of two positive operators is nonnegative here. Thus \(E e^{\beta P_f/2}\le J(\beta/2)/J(\beta)\). For \(1\le\beta<2\) use \(J(\beta/2)\le1\). For the denominator restrict to the Haar ball of angle at most \(\beta^{-1/2}\), where the weight is at least \(e^{-1/2}\). With SEED1 §2 this gives numerator at most \(4\cdot2^{3/2}\beta^{-3/2}\) and denominator at least \(e^{-1/2}\beta^{-3/2}/16\). The ratio is below 512. Now use \(e^x\ge x^2/2\) and \(\theta_f^2\le(\pi^2/2)P_f\). This proves (6).

### 4. The orbit likelihood and the cancellation

Fix \(u\ge2\), set \(a=8e^{-3u/2}\), \(q=128a\), and require \(q\le1/8\). Let \({\cal B}\) be the n edges of X, with endpoint graph degree at most eight. Given any original x, randomize it by independent Haar gauges on its vertices, then diffuse its edges for time u. Denote the resulting density by \(P_x\) and the result starting with every link equal to the identity by \(P_*\). The outer conditional law of \(Z_u\) given Y is precisely the mixture of \(P_x\) over \(X\mid Y\). Indeed an arbitrary such site gauge extends to the whole torus without moving Y, and the Wilson field is gauge invariant. This point is specific to an unpinned inner graph.

For \(H\subset{\cal B}\), fixed observed z, and the heat kernel k at time u, write
\[
 Z_H(x)=\int\prod_{e\in H}(1+f_e)\,dg,\qquad
 f_e=k(z_e^{-1}g_{\mathrm{tail}(e)}x_e g_{\mathrm{head}(e)}^{-1})-1 .
\]
These Z are observed marginal densities with suppressed z. In this section they denote no spacetime partition functions. For \(e\notin H\) the next density is \(J_{H,e}=Z_{H+e}/Z_H\). The heat expansion on the unit sphere is
\[
       k(h)-1=\sum_{l\ge1}(l+1)e^{-l(l+2)u/2}\chi_l(h)
\]
with \(\chi_l\) the character of the degree-l symmetric power. The round Laplacian has eigenvalue \(-l(l+2)\) on these matrix entries. Along a constant-speed link geodesic of speed v, the absolute bounds for \(f_e\), its first and its second derivatives are \(a,av,av^2\). Indeed in the representation the generator norm is at most \(lv\) by the tensor power representation. The sum of \((l+1)^2l^2 e^{-l(l+2)u/2}\) is at most a, since for \(u\ge2\) the consecutive ratio is at most \(9e^{-5}<1/2\). In particular \(1-a\le J_{H,e}\le1+a\) for any history.

Expand the numerator of \(J_{H,e}-1\) into products containing \(f_e\). Group each product by the vertex-connected component C of e. With \(I_H(C)\) the H edges touching any C vertex,
\[
 J_{H,e}(x)-1
  =\sum_{C\ni e} w_C(x)R_C(x),\quad
 w_C=\int\prod_{f\in C} f_f\,dg,\qquad
 R_C=Z_{H\setminus I_H(C)}/Z_H .                                   \tag{7}
\]
Here the sum uses connected edge subsets of \(H+e\). The other edges left in the expansion are arbitrary subsets of \(H\setminus I_H(C)\), so their sum integrates independently to the stated numerator. A degree-one vertex kills \(w_C\) by Haar integration. Every surviving component has at least four edges and at most as many vertices as edges. For d edges the number of possible C is at most \(64^d\): traverse a doubled Euler walk from the fixed tail of e and record the \(2d\) directions. The edge set is recovered from the walk.

The essential centered bound, uniform even in fixed z, is
\[
      \left\|\sup_z |w_C(X)-w_C(*)|\right\|_2
            \le 160\,a^d d^6/\beta .                               \tag{8}
\]
Use invariance of \(w_C\) under gauging x alone by changing the integrating vertex gauges. Set a spanning tree of C to the identity. Every remaining chord is a conjugate of a loop of length at most d in C, up to inversion. Its angle is at most the sum of angles on at most \(d^2\) elementary faces. To see this lift the loop to its box, sort the coordinate steps by axis using adjacent interchanges, then cancel opposite steps on each axis. Each interchange costs one conjugated face by bi-invariance. The loop has zero net displacement in the lift. Faces during sorting need not belong to X. Equation (6) concerns the ambient field, so each is covered even if it occurs repeatedly.

Move the chords from identity to these values on geodesics with speeds \(v_f\) equal to their angles. At the initial point the first derivative of \(w_C\) vanishes. Each partial differential there is invariant under all common conjugations of the input links. There is no nonzero invariant linear functional on the imaginary quaternions, as each vector can be rotated into its negative. The product derivative bound controls the absolute second derivative by \(a^d(\sum v_f)^2\). The sum of speeds is bounded by a sum of at most \(d^3\) face angles. By Minkowski in \(L^4\) and (6), the \(L^2\) norm of its square is at most \(320d^6/\beta\). Taylor's integral remainder proves (8). The estimate dominates the supremum before integration because the angle bound has no z dependence. There is no conditioning of (6) on observed high-curvature histories.

### 5. Paying for every normalizer

Put \(D_*=\max_{H,e\notin H}\|\sup_z |J_{H,e}(X)-J_{H,e}(*)|\|_2\), finite by the uniform next-density bounds. For each surviving C the number \(m=|I_H(C)|\le8d\). Restore these m edges in any fixed order. Then \(R_C\) is a product of m reciprocal next densities, so
\[
 R_C\le(1-a)^{-8d}\le 2^d,\qquad
 \|\sup_z|R_C(X)-R_C(*)|\|_2
       \le m(1-a)^{-m-1}D_*\le16d\,2^d D_* .
\]
The second line is a product telescope with the same observed z in both terms. Supremum over z includes all partial histories, and the ambient X has the ordinary Wilson marginal throughout. No independence of the deletion ratios is needed. Combining (7), (8) and \(|w_C(*)|\le a^d\) yields
\[
 D_*\le \frac{160}{\beta}\sum_{d\ge4} d^6 q^d+
                       16D_*\sum_{d\ge4} d q^d
      \le \frac{160\cdot8192}{\beta}q^4+\tfrac12D_* .
\]
The first series has consecutive ratio at most \((5/4)^6/8<1/2\), and the second sum is at most \(5q^4\). Hence \(D_*\le2^{22}q^4/\beta\).

In any reveal order on the skin, apply the KL chain rule to \(P_X\) relative to \(P_*\) at fixed X. Each increment is bounded by the chi-squared divergence, using \(J_{H,e}(*)\ge1-a\ge1/2\). Take the z supremum for the corresponding edge, then integrate X. This gives
\[
                     E_X D_{\rm KL}(P_X\Vert P_*)\le2nD_*^2 .
\]
For two conditional densities, triangular discrimination in the convention of §1 is at most twice their affinity loss. Their expected affinity loss is the Hilbert variance of their square roots. Bound that variance by the mean squared distance to \(\sqrt{P_*}\), which is at most the mean KL to \(P_*\) by Jensen. Convexity for the conditional mixture over X now gives
\[
              G_u\le 2E_X D_{\rm KL}(P_X\Vert P_*)
                     \le2^{46}n q^8/\beta^2.
\]
This proves (1) for the remainder in (4). The flat orbit is only a comparison density **after** the heat operation. There is no flat-background assertion on the original Wilson ensemble.

### 6. The first missing Wilson inequality

Take \(s=\lceil L/a_{\rm mesh}\rceil\) at fixed physical L, and use the actual issued coupling \(\beta\) at each cutoff and returned period. For direct use in SEED2 choose integer L in its units so \(s=LM\) exactly. General rounding does not by itself invoke the integer-length transfer result. Use the ordinary auxiliary torus of §1, with no twists or sector selection. Suppose \(\beta\ge1\) on the tested set. Let
\[
 n_*=108s^3,\qquad \eta=10^{-6},\qquad
 u_0=\frac{\eta}{18\beta n_*},\quad
 U=\max\left\{\frac{26}3\log2,\
         \frac{126\log2+\log(n_*/(\eta\beta^2))}{12}\right\}.
\]
The first entry ensures \(1024e^{-3U/2}\le1/8\), and the second prices (1) at \(\eta\). At each regulator choose a fixed distribution on the permitted i,j, for instance uniform. With \(\mathcal U\) uniform on \([u_0,U]\) given the regulator and independent of these choices, put
\[
 B_{\rm mid}=(U-u_0)E_{i,j,\mathcal U}
                       {\cal E}_{ij}(\mathcal U).
\]
This is one nonnegative ordinary first moment with the posterior law of §2. In particular it involves no products of small conditional probabilities across a guessed reveal order. Equations (2)–(4) give
\[
 \begin{split}
 G(C;D)&\le B_{\rm mid}+2\eta,\\
 W(C;D)&\le 2(B_{\rm mid}+2\eta),\\
 c_*&\le1-\sqrt{(1-B_{\rm mid}-2\eta)_+}.
 \end{split}                                                        \tag{9}
\]
With \(\epsilon=1/150000\), the extra input needed for this route is
\[
 \boxed{\quad B_{\rm mid}\le 2\epsilon-\epsilon^2-2\eta
                  \quad\text{for }c_*\le\epsilon .\quad}           \tag{10}
\]
The stronger \(B_{\rm mid}\le\epsilon/2-2\eta\) gives \(W\le\epsilon\) for the SEED3 sufficient test. The first threshold is for the optimal predictor in the fixed mask. Neither budget needs an estimate on a particular trained predictor.

Require success frequently on the actual issued order at the same fixed physical size as the other masks. Sufficient nested quantifiers are frequency in the returned outer volume indices and eventual success in the inner cutoff at those volumes, jointly for all costs used. The remaining seven costs need a common budget from SEED2, whose mask multiplicities are equal. A separate frequent set for each would not suffice. The R134 consequence there also assumes its native matching and reconstruction hypotheses, divergent mesh denominator and physical period, and eventually even native side.

## Not done / not checked

**GAP:** Equation (10) has not been proved for the running Wilson family. The high-heat cancellation bounds the end of an interpolation. It does not control the intermediate posterior contrast, where the field can carry infrared information. A known fixed strong-coupling gap or untuned winding control does not pay that integral. The seven nonempty masks have pins that can remove local gauge freedoms. The leaf and linear cancellations here cannot simply be imposed on those conditional fields.

## Resume here

At intermediate heat, (5) involves a force difference with common observed inner data. Look for a mean estimate after subtracting a common local score, or for an annular comparison that exploits the separation of i and j. Any error must be charged after summing the n link components and integrating the stated times.
