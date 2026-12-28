# YM-SEED70. A complete fixed box of Wilson links against the raw exterior

## Result

Use the ordinary pure SU(2) Wilson law on sides \(4s,8s,8s,8s\), with coupling \(\beta\) sufficiently large,
\[
 M=\lfloor\beta^{1/12}\rfloor,\qquad s\ge M^2,\qquad
 J_*=\min(s,\lfloor\beta^{1/3}\rfloor).
\]
Fix a finite coordinate rectangle B of vertices in four dimensions, rooted at its lower corner. Some side lengths may be zero. Take X to be **all** positive links with both endpoints in B. Let \(\mathcal H_d\) read all positive links whose anchors have periodic maximum distance at least d from the root. For a sufficiently large constant \(d_B\) depending only on the fixed box and \(d_B\le d\le s\), I obtain
\[
        \boxed{\displaystyle I(X;\mathcal H_d)
                          \le C_B\left(J_*^{-2}+d^{-8}\right).}     \tag{1}
\]
This includes the actual four links of a plaquette. Enlarging the rectangle by one in each direction covers every positive link anchored in a prescribed smaller box. No smoothing of the observation is required. The constants can depend on the rectangle.

The method uses tree-framed face coordinates. In a chart about identity the square root of the density relative to a Gaussian has a small Hessian. Root gauge invariance forces the Gaussian mean of each first derivative to vanish. This gives a second-order information estimate. An auxiliary random flag pays for the boundary of the chart.

## Labels

**Conjectured** pending independent review. **Source-claims** for the cited point, strip and action estimates. Author-side readers checked the triangular coordinates, mixed derivatives and square-root entropy argument. The PI emphasized smooth thinning and the exact conditional rotation symmetry. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED4-first-mask SEED51-prediction SEED54c-cosine SEED57b-pairs SEED60-rotation SEED60b-empirical SEED61-conditional-moments SEED69-common-frame
do
    git show 6200486b9:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Exact coordinates for the observed box

Translate the lower corner to zero and use the time-first order \(0,1,2,3\). Use unit quaternions, probability Haar, \(\delta=\beta^{-1/2}\), \(c_f=1-\operatorname{Re}U_f\), \(S=\sum_f c_f\), and Wilson density proportional to \(e^{-\beta S}\). The ordered paths from zero give a spanning tree in B. For their transports \(g_x\) put \(L_\mu(x)=g_x U_\mu(x)g_{x+e_\mu}^{-1}\). Every tree edge has \(L_\mu(x)=1\).

A positive edge in direction \(\mu\) is off the tree exactly when some \(x_\nu>0\) with \(\nu>\mu\). For this edge choose the largest such \(\nu\), set \(y=x-e_\nu\) and assign the positive \(\mu\nu\) face f based at y. Its two \(\nu\) edges are on the tree. Consequently
\[
              T_f=g_yU_fg_y^{-1}=L_\mu(y)L_\mu(x)^{-1}.
\]
Write \(\mathcal P\) for these distinct faces and T for their full quaternions. In order of increasing coordinate sum, \(L_\mu(x)=T_f^{-1} L_\mu(y)\) reconstructs every chord. Taking the nonroot \(g_x\) and the T as coordinates preserves product Haar, first by the tree change and then by this triangular formula. This describes the reference measure.

Every vertex of B lies far enough inside d that its incident links avoid \(\mathcal H_d\). Conditional on that exterior, independent site gauge transformations in B with identity at zero act by independent right translations of the nonroot \(g_x\), leaving T fixed. Hence the conditional law of these tree coordinates given T and the exterior is product Haar. A root transformation simultaneously conjugates all \(T_f\), still fixing the exterior. In particular
\[
       I(X;\mathcal H_d)=I(T;\mathcal H_d),\qquad
       \mathcal L(T\mid\mathcal H_d)
                   \text{ is invariant under joint conjugation}. \tag{2}
\]
These facts follow by averaging over the compact site groups in the conditional integral. If there are no chords the information is zero.

### 2. The constant covariance and ordinary score estimates

On the region \(\operatorname{Re}T_f>0\) for all selected faces use coordinates
\(H_f=\delta^{-1}\operatorname{Im}T_f\). The same imaginary vector is defined off the region, where it need not determine T. Index its components by \(a=(f,i)\) in an orthonormal imaginary basis. Put
\[
 C_{(f,i),(g,j)}=\Pi_{fg}\,{\bf1}_{i=j},\qquad
           \Pi=d_1d_1^* A_4^{-1},\qquad G=N(0,C).
\]
Here \(\Pi\) is the infinite orthogonal curl projection of SEED51. Its compression to \(\mathcal P\) is positive definite. Indeed a supported face cochain annihilated by the projection pairs to zero with every curl, including those of the single chord edges. The face-to-chord incidence minor is triangular with diagonal \(-1\) by §1. The cochain must vanish. Thus \(0<C\le I\) and \(\|C^{-1}\|\) is finite for fixed B.

Use the common frame throughout the lift as in SEED69. Put
\[
 L=M^2,\quad D=\min(d,L),\quad r=\lfloor 2^{-20}D\rfloor,\quad
 v_f=\chi_{f,r} d_1^*A_4^{-1}\delta_f,\quad
 P_a=\delta D_{v_f,i},\quad Z_a=\delta^{-1}D_{v_f,i}S .
\]
Take \(d_B\) and the coupling threshold large enough that every point cutoff is flat throughout B with a fixed incidence margin. All varied links miss \(\mathcal H_d\). With \(E_d=E[\,\cdot\mid\mathcal H_d]\), we have the conditional identity
\[
             E_d[P_a W]=E_d[Z_a W]                                 \tag{3}
\]
for smooth W, since the divergence-free generators of SEED69 (5) differentiate no exterior link. Write \(e=J_*^{-1/2}+d^{-2}\). The following are ordinary probability norms, before conditioning,
\[
 \|H\|_8+\|Z\|_8\le C_B,\quad
 \|H-Z\|_4\le C_B e,\quad
              \|P_b Z_a-C_{ba}\|_2\le C_B e^2.                    \tag{4}
\]

The first norms follow from SEED69 (4)–(5). For a face at fixed offset in B, the proof of SEED69 (1) applies with the starting face at that offset and the original root. Indeed at initial order four its starting J tends to infinity and the entire displacement plus the fixed offset fits inside J. This gives the residual bound at cutoff L. When \(D=d<L\), changing L to D costs at most
\(C_B(D^{-2}+\delta D^{-1/2})\)
in fourth norm by the parallel Hessian argument of SEED60b (6). Explicitly the cochain difference vanishes up to distance \(cD\), has inverse-cube decay, and its curl has inverse fourth-power decay including both cutoff bands. Its squared curl sums to \(O(D^{-4})\), and the sum of squared incident speeds weighted by one plus the root distance is \(O_B(D^{-1})\). The squared framed-link error at distance t has second norm \(O(\delta^2(1+t))\) by SEED60 (1). The real Hessian with two parallel insertions has no linear imaginary correction. Apply unconditional integration by parts to the cube of the score difference. Only this ordinary comparison uses the larger radius when it reaches the exterior.

For the last estimate in (4), put \(D_f=d_1 v_f=\Pi\delta_f+E_f\). Then \(\Pi E_f=E_f\), \(\|E_f\|_{\ell^2}\le C D^{-2}\) by the curl tail and \(E_f(g)=0\) for all selected g. Hence
\[
                 \langle D_f,D_g\rangle
                          =\Pi_{fg}+\langle E_f,E_g\rangle .
\]
The proof of SEED57b (5) estimates \(P_b Z_a\) by its identity-frame value \({\bf1}_{i=j}\langle D_f,D_g\rangle\) up to \(O_B(\delta)\) in second norm. The differentiated frame of the inner generator contributes \(\delta\) times a score with coefficients given by its cochain times a bounded path sum of the outer cochain, hence \(O(\delta)\) by (5) of SEED69. The direct insertions differ from their identity values by a sum of absolute speed products times framed-link deviations. Each point cochain has uniformly bounded squared mass weighted by one plus the root distance, since its center has bounded offset. Use Cauchy and the strip bound in (4) of SEED69 on dyadic shells to get \(O_B(\delta)\). Now \(\delta+D^{-4}\le C e^2\) by \(J_*\le\beta^{1/3}\) and \(L\asymp\beta^{1/6}\), proving (4).

### 3. Lift ordinary partial derivatives in a fixed chart

On the positive branch write \(x=H,\ t=\delta x\), so \(T_f=\sqrt{1-|t_f|^2}+t_f\). There is a deterministic smooth matrix
\[
                    P_a H_b=A_{ab}(t),\qquad A(0)=C.              \tag{5}
\]
Indeed use the parallel formula SEED54c §2 on links of B. In direction \((f,i)\) a framed positive link \(L_{xy}\) varies before the factor \(\delta\) by left insertion \(i(B_f(x)+v_f(xy))\) and right insertion \(-i B_f(y)\), where \(B_f\) is the signed path sum of \(v_f\). All framed links in B are the deterministic words from §1. The factors \(\delta\) and \(\delta^{-1}\) cancel. At identity the site contributions cancel around each face, leaving precisely its curl coefficient. The cochains are uncut in this calculation.

Choose a fixed ball \(|t|<a_B<1\) on which \(R(t)=A(t)^{-1}\) has bounded first two derivatives and bounded norm. On this chart define
\[
 \begin{split}
 L_b'&=\sum_a R_{ba}P_a,\qquad
       N_b=\sum_a(R_{ba}Z_a-P_a R_{ba}),\\
 D_b'&=(C^{-1}H)_b-N_b .
 \end{split}                                                       \tag{6}
\]
Thus \(L_b'\) acts on functions of H as the ordinary partial derivative in coordinate b. For smooth w compactly supported inside this chart, interpreted on its positive branch only, and a smooth multiplier U, (3) gives
\[
 E_d\!\left[\big(\partial_b w(H)-(C^{-1}H)_b w(H)\big)U\right]
                =-E_d\!\left[w(H)(D_b' U+L_b' U)\right].           \tag{7}
\]
All terms here integrate on the chart. The multiplier \(D_b'\) includes the divergence of the inverse matrix row. Compact support excludes both the chart boundary and the other branches.

On the chart, using its indicator in ordinary norms,
\[
           \|D_b'\|_4\le C_B e,\qquad
                        \|L_c'D_b'\|_2\le C_B e^2.                 \tag{8}
\]
Indeed \(R-C^{-1}=O_B(\delta |H|)\), \(P_a R=O_B(\delta)\), and \(L_c'P_a R=O_B(\delta^2)\) by (5). Expand \(D'=C^{-1}(H-Z)+(C^{-1}-R)Z+\operatorname{div}_P R\) and use (4). In the derivative the constant matrix \(C^{-1}\) cancels the constant part of
\(\sum_{a,j} R_{ba} R_{cj} P_j Z_a\), since \(C^{-1} C C^{-1}=C^{-1}\). All terms from differentiated coefficients times scores cost \(O_B(\delta)\) or less. Equations (4)–(5) give (8).

### 4. A second derivative bound for the square root

For each exterior value y take \(g=g_y\), the density **relative to G** of the subprobability in the positive chart. It is smooth and strictly positive there by finite integration of the smooth positive Wilson weight in the triangular Haar coordinates, including the local change of variables to x. Superscript bars below denote conditional expectations in this branch given x,y. By (7) with \(U=1\) and then \(U=D_b'\), integration against smooth interior tests gives
\[
       \partial_b g=g\,\overline{D_b'},\qquad
       \partial_c\partial_b g=
                    g\,\overline{D_c' D_b'+L_c' D_b'} .
\]
For example, integration of \(\partial_c w-(C^{-1}x)_c w\) against a density times G puts minus the derivative on the density. The first differentiation therefore uses the same sign as the defect in (6). Consequently
\[
 \partial_c\partial_b\sqrt g
      =\sqrt g\left[
                \tfrac12\overline{D_c'D_b'+L_c'D_b'}
                    -\tfrac14\overline{D_c'}\,\overline{D_b'}\right].
\]
By conditional Jensen and (8), integrating the squared Hessian over the chart against G and then averaging over y costs at most \(C_B e^4\). The squared gradient costs at most \(C_B e^2\). No inverse lower bound on the probability of the chart at y occurs.

Choose a smooth radial \(0\le\chi(t)\le1\) equal to one through \(a_B/3\) and zero beyond \(2a_B/3\). Put
\[
              u_y(x)=\chi(\delta x)\sqrt{g_y(x)}
\]
on the chart, extended by zero to all of Euclidean space. This is smooth with compact support. The first two derivatives of the multiplier cost \(C_B\delta,C_B\delta^2\). Since \(\int_{\rm chart}g_y\,dG\le1\), the product rule gives
\[
       E_y\int\|\nabla^2 u_y\|_{\rm HS}^2\,dG
                    \le C_B(e^4+\delta^2e^2+\delta^4)\le C_B' e^4. \tag{9}
\]
All factors in \(u_y\) are invariant under simultaneous SO(3) rotation of the colors for each y, by (2) and the form of C. Thus \(\int\nabla u_y\,dG\) is fixed under those rotations, and must be zero in every color triple. The Gaussian Poincaré inequality on the partial derivatives followed by the Gaussian log-Sobolev inequality gives
\[
 \operatorname{Ent}_G(u_y^2)
   \le 2\|C\|\int|\nabla u_y|^2 dG
   \le 2\|C\|^2\int\|\nabla^2u_y\|_{\rm HS}^2 dG.                  \tag{10}
\]
Here \(\operatorname{Ent}_G(f)=\int f\log f\,dG-(\int f\,dG)\log\int f\,dG\). For the constants, whitening reduces to standard Gaussian. For its Ornstein–Uhlenbeck semigroup \(P_t\), the variance and entropy are the time integrals of \(2\int|\nabla P_t u|^2\) and \(\int|\nabla P_t f|^2/P_t f\), respectively, by Gaussian integration by parts and convergence to constants. The gradient commutation factor \(e^{-t}\), Jensen and weighted Cauchy give the factors \(1,1/2\) on \(\int|\nabla u|^2,\int|\nabla f|^2/f\). Apply the latter to \(f=u^2+\epsilon\) and pass to zero. These identities follow directly from the Gaussian kernel with mean \(e^{-t}x\) and covariance \((1-e^{-2t})I\).

### 5. Recover the whole observation

Draw a binary flag A given T, with success probability \(\chi(\delta H)^2\) on the positive chart and zero elsewhere. Draw it independently of the exterior conditional on T. Write \(Y\) for the full exterior and \(b_y=P(A=0\mid Y=y),\ b=E_y b_y\). If the flag can fail, some selected face has \(c_f\ge c_B'>0\), by the finite number of faces and the smaller ball on which the cutoff equals one. By SEED4 (6),
\[
                     b\le C_B e^{-c_B\beta}.                      \tag{11}
\]
This tail is averaged under the true Wilson law.

By the information chain rule
\[
 \begin{split}
 I(T;Y)&= I(T,A;Y)\\
   &= I(A;Y)+(1-b) I(T;Y\mid A=1)+b I(T;Y\mid A=0).
 \end{split}
\]
The first term is bounded by the binary entropy of b. For success T and H determine one another. Compare the conditional H law at y on success with the fixed Gaussian G. Using a common reference adds the nonnegative KL of the success marginal to that reference. Therefore
\[
 (1-b)I(T;Y\mid A=1)
       \le E_y\left[(1-b_y)D_{\rm KL}
                       \big(\mathcal L(H\mid Y=y,A=1)\Vert G\big)\right]
       =E_y\operatorname{Ent}_G(u_y^2)\le C_B e^4 .                \tag{12}
\]
The equality uses the exact success mass \(1-b_y=\int u_y^2\,dG\).

For failure use **product Haar on T**. Given all links outside the observed edge set there are at most \(6|E(B)|\) incident plaquettes, each action in \([0,2]\), with \(E(B)\) the edges of B. Thus the density of X relative to product Haar is at most \(\exp(12\beta|E(B)|)\), also after mixing conditional on Y alone. The triangular map gives this bound for T against its own product Haar. Multiplying by the failure probability at T and normalizing costs at most \(1/b_y\) more. As in (12) we obtain
\[
 b I(T;Y\mid A=0)\le 12\beta |E(B)| b+E_y[b_y\log(1/b_y)]
                        \le 12\beta |E(B)| b+b\log(1/b).
\]
Zero masses have zero contribution. This avoids using the imaginary chart at the equator or on a second branch. Combine (2),(9)–(12) and \(e^4\le8(J_*^{-2}+d^{-8})\) to prove (1).

### 6. Lists and the partial masks

For any finite list of translated fixed boxes with readings \(X_i\), suppose \(\sigma(Y,X_{<i})\subset\mathcal H_{d_i}^i\) for each i, in the corresponding translated frame. Then
\[
   I((X_i)_i;Y)+\sum_i I(X_i;X_{<i})
              \le C_B\sum_i(J_*^{-2}+d_i^{-8}).
\]
Use (1), data processing and the chain rule. In particular take \(d_i\ge J_*^{1/4}\) and a list of size \(o(J_*^2)\) with adequate placement. This gives vanishing information for the original link readings, even for the joint target of earlier-neighbor pins P and the distance-two shell D in any SEED2 mask when their supports meet the stated condition. The mean conditional information about D given P is bounded by the joint information. Keeping the cutoff first at each issued index preserves every finite inequality. Any outer return needs its own scale and support check.

## Not done / not checked

**GAP:** The constants for a fixed rectangle do not give a bound for a complete physical cell. Neighboring boxes can violate the joint exterior condition, and the allowed count can be much smaller than the number of patches on a macroscopic facet. The open physical comparison concerns the remaining information after conditioning on the observed coordinates, including their interactions with the omitted links. No thermal or continuum gap result follows here.

## Resume here

Estimate the inverse and derivative costs in the triangular chart as its size grows. Keep the root symmetry and the Gaussian mean of the derivative conditional on the actual exterior.
