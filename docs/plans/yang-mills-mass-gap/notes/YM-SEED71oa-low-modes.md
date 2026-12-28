# YM-SEED71oa. A Wilson curvature estimate for the random bottom projector

## Result

Take the corrected collar of SEED71n with fixed depth \(H\ge1\), walk polynomial \(f_R\) and \(n=R+1\). Use its **raw** conditional field trial \(\lambda_{f_R}\) given the original \(\mathcal H_0\). On the open bottom cube of side s let \(U\) denote the spatial connection, \(F_\sigma=\operatorname{Im}U_\sigma\) the face curvature based at its initial site and zero for a missing face, and \(D_U\) the adjoint Dirichlet operator. Define
\[
 M_R(u)=E_{\lambda_{f_R}}\!\left[
     \beta\sum_\sigma\langle F_\sigma,1_{D_U\le u}F_\sigma\rangle
                                                \,\middle|\,\mathcal H_0\right].
\]
With the expectation over the actual Wilson history, for sufficiently large \(\beta\), \(s\ge\beta,\ 1\le n\le\beta^{1/15},\ 0<u\le12\), I obtain
\[
 \boxed{\displaystyle
 \frac{E M_R(u)}{s^3}\le C_H\left(u+\beta^{-1/3}
                                  +\frac{n^{10}}{\beta}
                                  +\frac{n^2\beta}{s}\right).}       \tag{1}
\]
In particular above the displayed floor this is linear in u with constants independent of the walk order. The estimate tests the **same random connection** that supplies the curvature. The last term pays arbitrary side columns. Keeping it explicit matters when the dimensions are comparable.

This is an outer mean estimate. Section 6 gives a simultaneous version on true histories and a normalized price for an interval of omitted frequencies. The extreme infrared cost down to order \(s^{-2}\) remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the common-frame Wilson score recursion, the conditional stack and the covariant action. The PI contributed the covariant curl subtraction and the conditional overshoot argument. An author-side reader checked the column powers and the side remainder. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED69-common-frame SEED71m-collar SEED71n-compensation SEED71nb-fixed-orders
do
    git show 48a8f9a6b:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The variables and an ordinary exterior estimate

Use the one-bit mask, actual observation \(\mathcal H_0=\sigma(O,B)\), periods \(4s,8s,8s,8s\), Wilson coupling \(\beta\) and time-step deletion at \(2s-H-1\) as in SEED71m. Transport each spatial column to the top time \(2s\) by its vertical links. This is a gauge change for the spectral expression. The outward template on a top spatial edge e, denoted \(R_e\), is the detour through the plane at \(2s+1\). On the cube \(C=[0,s-1]^3\) these detours use O alone. Their loops and spatial transports are precisely the ordinary exterior-plane loops and transports up to site rotations. Define the scaled fields
\[
        X_\sigma=\sqrt\beta\operatorname{Im}U_\sigma,\qquad
        G_\sigma=\sqrt\beta\operatorname{Im}R_{\partial\sigma}.
\]
We use counting norms on the cube and extend by zero at missing faces. The notation \(E_*\) below averages over the actual \(\mathcal H_0\) and a conditional choice of bottom links. In particular it leaves the entire joint law of the templates unchanged.

Here is the ordinary bound used below. Fix a power of two \(b\le\beta^{1/9}\) and a positive spatial face orientation. Average over a translated b-cube with weights \(b^{-3}\), omitting any deterministic subset. Transport the template curvatures G to the lower corner along signed coordinate paths in the order of SEED69. Then the expected squared norm of the average is at most
\[
                           C(b^{-3}+\beta^{-1/3}).                 \tag{2}
\]
This is an uncentered estimate. Work in the actual exterior plane, root at that corner. For detail choose the length \(J=\lfloor c\beta^{1/3}\rfloor\) with a fixed small c satisfying SEED69 (3) at initial moment 2. For a face f use its cutoff potential \(v_f=\chi_{f,r}d^* A_4^{-1}t_f\) of SEED69 (6), \(r=\lfloor2^{-20}J\rfloor\), with \(t_f\) its unit cochain, d the ordinary link-to-face differential. In the common frame the scaled face component in any unit color i satisfies
\[
              \|F_i(f)-Z_{v_f,i}\|_{L^2}\le C J^{-1/2}.
\]
This is the initial-scale conclusion of SEED69 §§2–4 before resetting the cutoff. To check its use for displaced faces, allow all starting bases within b of the same root. Each descending support is still inside J because the extra displacement is at most \(b=o(J)\) and the old displacements sum to at most \(3\sum_l r_l\). The rotation and insertion bounds depend on path length and the inverse-cube sums along at most four monotone runs, uniformly in the shifted center. In (15) there one takes the maximum of the individual probability norms over this enlarged deterministic set at each level. No maximum of field samples or factor counting starting faces enters.

Let h be the face coefficients, \(a=\sum h_f v_f\), \(Y=\sum h_f F_i(f)\). Then \(\|h\|_1\le1,\ \|h\|_2^2\le b^{-3}\), and
\[
               \|da\|_2\le\|h\|_2+C r^{-2}.
\]
Indeed the uncut composition \(d d^* A_4^{-1}\) is the orthogonal curl projection. Each cutoff derivative error has counting second norm at most \(Cr^{-2}\) by the inverse fourth-power derivative tail and the inverse cube times \(C/r\) on the annulus. The parallel score identity SEED69 (5) gives
\[
 E Y^2\le E[\partial_{a,i} Y]+ C J^{-1/2}\|Y\|_{L^2},\qquad
          E[\partial_{a,i}Y]=\langle h,da\rangle+O(\sqrt{J/\beta}).
\]
To see the last estimate, the differentiated face has its four signed generator insertions. Replacing the framed links by identity there costs at most \(C\sqrt{J/\beta}\) per face in first mean by SEED69 (4) and the bounded supremum of a. The same-color rotation of the whole frame is a commutator with i and has zero i component. Equivalently the parallel path sums are bounded by the inverse cube along the coordinate runs. Absorbing the last linear norm term proves (2) since \(\sqrt{J/\beta}=O(J^{-1})\). Sum over the three colors.

### 2. Dyadic averaging with the bottom connection

Write
\[
  A_2=s^{-3}\sum_e E_*\beta|U_e-R_e|^2,\qquad
  A_4'=s^{-3}\sum_e E_*\beta|U_e-R_e|^4 .
\]
We first prove for any joint conditional choice of U with these templates that
\[
  s^{-3} E_*\|\Pi_u X\|_2^2
        \le C[(1+A_2)(u+\beta^{-1/3})+A_4'],\qquad
                         \Pi_u=1_{D_U\le u}.                      \tag{3}
\]
The projector acts on each orientation separately.

Let \(S_i\) be the forward shift transported by \(\operatorname{Ad}_{U_i(x)}\), zero when the edge is missing. Both \(I-S_i\) and \(I-S_i^*\) on a field \(\psi\) have squared norm bounded by \(\langle\psi,D_U\psi\rangle\) by the internal and missing bond formula. Define
\[
 P_l=\prod_{i=1}^3 (I+S_i^{2^l})/2,\qquad
 G_0=G,\quad G_{l+1}=P_l G_l .
\]
Use a fixed order. Telescoping one product and its powers with contractions on the left gives \(\|(I-P_l^*)\psi\|_2\le C2^l\|D_U^{1/2}\psi\|_2\). For every sample, by duality on the spectral subspace,
\[
        \|\Pi_u G\|_2\le C\sqrt u\sum_{l=0}^{m-1}2^l\|G_l\|_2+
                                                              \|G_m\|_2 . \tag{4}
\]
The shifts need not commute.

For \(b=2^l\le\beta^{1/9}\), \(G_l\) averages the b-cube with one monotone path per offset determined by its binary digits, with weight \(b^{-3}\). An endpoint outside C gives zero. A path to an endpoint inside C stays inside. Compare its transports to the template paths in (2).

* Changing the U path to the R path of the same order costs at most \(C |G_\sigma(y)|\sum_{e\in{\rm path}}|U_e-R_e|\) per terminal y. On \(|G_\sigma(y)|^2\le C_0\log\beta\), Cauchy on the path and Jensen on offsets give a squared price averaged over starting sites of at most \(C b^2(\log\beta) A_2/\beta\). For each offset and each step, translating the starting point reads any one edge at most once. On the exceptional set use the bound \(2|G_\sigma(y)|\) on the difference. The true single-face exponential moment gives \(O(\beta^{-2})\) after choosing \(C_0\) large.
* Reordering the template paths takes \(O(b^2)\) adjacent step exchanges. Each costs one template face chord times \(C|G_\sigma(y)|\). Its second norm is at most \(C/\sqrt\beta\) by the two fourth moments under the ordinary law. The squared price is at most \(Cb^4/\beta\).

Consequently (2) gives
\[
     s^{-3}E_*\|G_l\|_2^2\le C[b^{-3}+(1+A_2)\beta^{-1/3}].
\]
Take \(2^m\) the largest power of two through \(\beta^{1/9}\). In (4) the dyadic sum of \(2^l 2^{-3l/2}\) is bounded, and \(2^m\beta^{-1/6}\le1\). Minkowski therefore gives the part of (3) for G without \(A_4'\).

### 3. Removing the vertical difference

For each valid edge put \(A_i(x)=U_i(x)R_i(x)^{-1}\), \(W_i(x)=\sqrt\beta\,\operatorname{Im}A_i(x)\), zero-extending W at missing edges. With \(d_U W\) on a valid ij face equal to \((S_i-I)W_j-(S_j-I)W_i\), and zero on missing faces,
\[
 X-G=d_U W+E,\qquad
          s^{-3}E_*\|E\|_2^2\le C(A_4'+\beta^{-1}).                \tag{5}
\]
In fact, with \(R_p=R_i(x)R_j(x+e_i)R_i(x+e_j)^{-1}R_j(x)^{-1}\), substitution gives the exact product
\[
 U_p=A_i(x)\big(\operatorname{Ad}_{R_i(x)}A_j(x+e_i)\big)
    \big(\operatorname{Ad}_{R_p R_j(x)} A_i(x+e_j)^{-1}\big)
    \big(\operatorname{Ad}_{R_p} A_j(x)^{-1}\big)R_p .
\]
To first order in \(A-1\) this gives the R difference after replacing the prefix rotations by \(R_p\) with the identity. Multiplication of the increments by the final \(R_p\), that replacement, and changing the difference from R to U together cost at most
\[
 C\sqrt\beta\left(|R_p-1|\sum_{e\in p}|A_e-1|
                              +\sum_{e\in p}|A_e-1|^2\right)
\]
per face including the higher products. This uses \(1-\operatorname{Re}A=|A-1|^2/2\) and bounded chords. Square, sum and use the ordinary fourth moments of \(R_p\) to obtain (5).

For any face test \(\psi\), \(\|d_U^*\psi\|_2^2\le C\sum_\sigma\langle\psi_\sigma,D_U\psi_\sigma\rangle\). Indeed the adjoint first multiplies by the valid-face indicator, then applies backward differences and restricts to valid links. Cutting the last i or j plane of an orientation can only introduce a jump controlled by the original difference and the value on the removed plane. The latter value is charged by the missing-neighbor term of \(D_U\). Thus \(\|\Pi_u d_U W\|_2\le C\sqrt u\|W\|_2\). Combining with (4)–(5) proves (3).

### 4. Paying the total second moment uniformly in n

We now take U under the actual trial. We show \(A_2\le C_H\) first, without multiplying this coefficient by \(f_R(0)\). As in SEED71nb §4, condition on verticals and all lateral variables, moving the internal spatial edges of the cube from depth 0 through H. Top j edges are free, other top edges are pinned by O. Keep all their tether prices as constants. Let \(C_e\) denote the column tether plus the sum of squared vertical chords of SEED71m §4. Then \(|U_e-R_e|^2\le(H+1) C_e\).

In the numerator of the exponential moment of \((\beta/4)\sum C_e\), drop the nonnegative spatial terms and correction. Integration of the remaining chain prices gives \((C\beta^{-3/2})^m\) with m free spins. For the denominator use independent probability Haar caps of chord radius \(\beta^{-1/2}\) about each template for the free spins, with product volume at least \((c\beta^{-3/2})^m\). Apply Jensen on the caps to the **whole** exponential including the correction. The ordinary action price on the caps is bounded by
\[
    C_H\left(s^3+\beta s^2+\beta\sum_e P_e
                            +\beta\sum_p |1-R_p|^2\right),
\]
where \(P_e\) is the squared tether of a pinned top entry and zero for a free top. Sides use compactness and their count. The outer mean of this bound is \(O_H(s^3+\beta s^2)\).

For the correction itself, the bottom cap law in these frames depends only on the templates. The inward spatial links are all free and the curvature and adjoint operator transform together. Consequently the cap expectation of the correction is independent of the other conditioned variables at fixed O. Under these caps and the actual O law, \(A_2\le C,\ A_4'\le C/\beta\). Use (3) for that choice of U. Since \(f_R(x)\le C\min(\sqrt n,x^{-1/2})\), dyadic summation gives
\[
  \frac1{s^3} E_{\mathcal H_0} E_{\rm caps}\beta\mathcal B_{f_R}
                      \le C(1+\sqrt n\,\beta^{-1/3})\le C .         \tag{6}
\]
For example the band through \(1/n\) costs \(C\sqrt n(n^{-1}+\beta^{-1/3})\). Above it sum the cumulative mass estimate at the upper ends of doubling intervals times the inverse square root of the lower ends. The linear term sums toward the largest scales of x, the floor toward the smallest.

This estimate is on the trial filling alone, avoiding a circular use of the desired second moment. The Haar powers cancel in the conditional comparison. Taking logs at each history, then averaging over the fixed variables and history, bounds \(\beta E_*\sum C_e\) by \(C_H(s^3+\beta s^2)\). The condition \(s\ge\beta\) gives the asserted \(A_2\) bound. Neither matching representative signs nor conditioning on a good spectral event is needed.

### 5. The fourth moment and the side columns

Here a polynomial price in n suffices. The ball comparison of SEED71nb §2 has enlargement \(b\le Cn\), coefficient \(K\le C_H\sqrt n\). Indeed \(\sum_{l\le R}d_l\le C\sqrt n\). Each touched bottom square term can use its full walk majorant, and the substochastic column sums and bounded bond multiplicities there introduce no further power of n. For the ordinary cap costs use the entire enlarged ball. Constants can be increased to make \(K\ge1\).

Use the **random** sum \(X_r'=\beta\sum_{e\in A_r} C_e\) on a graph ball with its b-enlargement inside the cube. Put \(J_r=\sum_{e\in A_r}(1+\beta P_e+\beta K_e)\), with \(K_e\) the sum of incident squared template plaquette chords. Before conditional Jensen, the same cap comparison bounds the conditional moment of \(e^{X_r'/4}\) by
\[
        \exp\{(K/4)(J_{r+b}+X_{r+b}'-X_r')\}.
\]
The difference in the exponent is entirely on the fixed annulus. Hence \(Z_r=(X_r'-K(J_{r+b}+X_{r+b}'-X_r'))_+\) has tail bounded by \(e^{-t/4}\) at t, also after removing the conditioning. With \(\theta=K/(1+K)\), first rearrange pointwise.
\[
             X_r'\le\theta X_{r+b}'+\theta J_{r+b}
                                          +(1-\theta)Z_r .         \tag{7}
\]
After this step take joint second norms. The original plaquette bounds imply \(\|J_r\|_2\le C_H(r+1)^3\) by Minkowski. For a starting column at distance t from the nearest side, stop after \(\lfloor c t/b\rfloor\) steps, decreasing c to leave the incident-face margin. The summed price in (7) is at most
\[
    C_H b^3\sum_{i\ge0}\theta^i(i+1)^3
        \le C_H n^3(1+K)^4\le C_H n^5 .
\]
The remaining price is at most \(C_H\beta(1+t)^3 e^{-c_H t/n^{3/2}}\) by compactness and the ball volume, increasing constants for a starting margin below b.

Divide by \(\beta\), use the telescope and square. Cap the squared side remainder by a constant, since each actual chord is bounded. Its sum over t is \(O_H(n^2)\). To see this, use the constant through \(C_H n^{3/2}\log(2n)\), with the coefficient large, and the polynomial times the squared exponential beyond. Each distance occurs on at most \(Cs^2\) columns. Thus
\[
                 A_4'\le C_H\left(n^{10}/\beta+n^2\beta/s\right). \tag{8}
\]
Applying (3) to the actual trial with §§4–5 proves (1).

### 6. What the estimate pays

Let \(\eta_n=\beta^{-1/3}+n^{10}/\beta+n^2\beta/s\). For \(1/2<p<1,\ K>0\), monotonicity of the spectral mass and dyadic Markov give
\[
 \Pr\{\exists u\in(0,12]: M_R(u)> K s^3(u+\eta_n)^p\}
                                          \le C_{H,p}/K .           \tag{9}
\]
For \(\eta_n\le12\) start with one band through \(\eta_n\), then double. The sum of the upper endpoint powers \(1-p\) is bounded. For larger floors use \(E M_R(12)\le C_Hs^3\) directly from the second moment, the template moments and the four-edge product inequality. This latter total bound also applies for small floors.

For a spectral interval \(I\subset(0,12]\), let
\[
  Y_I=\tfrac\beta2\sum_\sigma
     \langle F_\sigma,(f-f_R)(D_U)1_I(D_U)F_\sigma\rangle,\qquad
  L_I=-\log E_{\lambda_{f_R}}[e^{-Y_I}\mid\mathcal H_0].
\]
This is the incremental conditional log price relative to the already corrected trial. Jensen and (1) give
\[
 \frac{E L_{[\tau,12]}}{s^3}
   \le \frac1{2s^3} E\int_{[\tau,12]}(f-f_R)(x)\,d M_R(x)
           \le C_H\left(n^{-1/2}+\eta_n\tau^{-1/2}\right).         \tag{10}
\]
Use (1) on intervals \([v,2v)\) starting at \(\tau>0\), including the upper endpoint 12 in the last interval. The linear term sums \(C\sqrt v e^{-c n v}\), and the constant term sums \(C\eta_n v^{-1/2}\). The multiplier bound is SEED71n (5). In particular for \(n\to\infty,\ \eta_n\to0\), the extra price per site above \(\tau=\eta_n\) vanishes in outer mean and in probability. The actual visible density ratio of the trial adding just \(Y_I\) to the old trial is at most \(\exp L_I\) at that history before and after symmetrization. No lower ratio bound follows from this estimate.

For the full omitted action retain the additional price
\[
       \frac{1}{2s^3}E\int_{(0,\tau)}(f-f_R)(x)\,dM_R(x).          \tag{11}
\]
Here Jensen is applied once to the full action, splitting its first moment. Two separately normalized log prices need not add. At the Dirichlet floor \(x\asymp s^{-2}\), (10) alone incurs the generally unaffordable \(\eta_n s\).

A deterministic check, due to the PI, is to set \(U_1=U_3=1\), \(U_2(x)=\exp(i b x_1)\) in the open cube for unit imaginary quaternion i, with the same templates and identical copies at all depths. All column costs vanish. The \(12\) curvature is \(i\sin b\) on valid faces. On color i the Laplacian is scalar Dirichlet. The first normalized tensor sine has sum comparable to \(s^{3/2}\) over valid bases, by restricting to the middle half. At \(b=\beta^{-(1+\gamma)/2}\), \(\gamma>0\), the scaled mass per site there is comparable to \(\beta^{-\gamma}\), yet the omitted action per site is at least a constant times \(s\beta^{-\gamma}\) when \(\sqrt n=o(s)\). This uses \(f_R\le C\sqrt n\). This checks the limitation of a curvature floor, without asserting any probability of such a background under the actual trial.

## Not done / not checked

**GAP:** Equation (11) or a direct bound on the full conditional log price still needs a long-distance estimate. Even a subvolume log price need not beat the separation rate of a varying-order reference. The signed moment in SEED71n (7) remains separate. No physical gap follows.

Use the prescribed \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) at the fixed issued index before the original outer returns. For a vanishing \(\eta_n\) require the stated growth gates, including \(\beta n^2/s\to0\). The exterior estimate (2) is the only use of ordinary Wilson scores. Equations (3)–(11) keep the joint random operator and curvature throughout.

## Resume here

The near-bottom spectral band requires information about covariant alignment over distances beyond the controlled template averages. A small density of nearly parallel color fields could help only with a quantitative estimate in their joint law with curvature. Alternatively try a lower bound on the conditional integral of \(e^{-Y}\) that avoids charging the full first moment.
