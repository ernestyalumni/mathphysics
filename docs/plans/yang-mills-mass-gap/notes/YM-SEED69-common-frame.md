# YM-SEED69. A common-frame estimate beyond the quarter power

## Result

On the ordinary periodic pure SU(2) Wilson field of SEED68b put
\[
 M=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad s\ge L,\quad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\qquad
 J_*=\min(s,\lfloor\beta^{1/3}\rfloor).
\]
Take the SEED61 point residual \(V_i^L(f)\) of a face based at the root in any of the six orientations and any unit color i. For all \(p\ge2\), with sufficiently large coupling and an absolute constant, I obtain
\[
 \boxed{\displaystyle
      \|V_i^L(f)\|_p\le C\left(\sqrt{p/s}+
                                       \beta^{-1/6}p^{2/3}\right).} \tag{1}
\]
In particular the fourth norm is \(O(J_*^{-1/2})\). For a positive 12-plaquette f and \(c_f=1-\operatorname{ReTr}U_f/2\), the same torus satisfies
\[
 \boxed{\displaystyle
 0\le(\beta T)^2\operatorname{Cov}(c_f,c_{f+2s e_3})
                                   \le C (T/J_*)^2.}               \tag{2}
\]
This proves the little-oh input of SEED68b whenever \(s/\beta^{1/4}\to\infty\). At \(s\ge\beta^{1/3}\) the unscaled covariance is \(O(\beta^{-8/3})\).

The gain comes from taking a discrete curl in the original tree frame and integrating the signed incidence errors against their own Wilson scores. In the recursion the radius halves while the moment order doubles. All radii use one common root. No new probability comparison on an open box is needed.

## Labels

**Conjectured** pending independent review. **Source-claims** for the local variations, point kernels, strip bound and conditional identity below. Author-side readers checked the two incidence expansions and suggested summing the differentiated prefixes along their paths. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED51-prediction SEED54c-cosine SEED57b-pairs SEED60-rotation SEED60b-empirical SEED61-conditional-moments SEED68-reflection SEED68b-plaquette
do
    git show a702ed1c5:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Point cochains on a single lift

Take probability Haar on positive links of sides \(4s,8s,8s,8s\), with density proportional to \(\exp(-\beta S)\), \(S=\sum_f c_f\). Use unit quaternions and \(\delta=\beta^{-1/2}\). First take an even \(p\ge2\) and an integer J with
\[
                       J\le s,\qquad pJ^3\le\beta .                \tag{3}
\]
All quantities below live on the original periodic field. On a lift about the origin write \(g_x\) for transport along the signed coordinate path to x in time-first order. Put
\[
        L_e=g_x U_e g_y^{-1},\qquad
        F(f)=\delta^{-1}\operatorname{Im}(g_{x_f}U_f g_{x_f}^{-1})
\]
for an edge from x to y and a face based at \(x_f\). Here the subscript in \(L_e\) distinguishes a framed link from the length L. At root distances through J, for every \(q\ge2\),
\[
     \|L_e-1\|_q\le C\delta\sqrt{qJ},\qquad
                  \|U_f-1\|_q\le C\delta\sqrt q .                 \tag{4}
\]
The link loop exchanges one step across at most three later coordinate runs, each giving a rectangle of width one and length at most J, up to base change and inversion. Use the triangle inequality and SEED60 (1). The second estimate also follows from the one-face exponential bound SEED4 (6).

Use \(D_{a,i}\), the left generator with coefficient \(a(e)g_x^{-1}i g_x\) on positive links for a deterministic cochain a. Write \(\partial_{a,i}=\delta D_{a,i}\) and \(Z_{a,i}=\delta^{-1}D_{a,i}S\). SEED51 §2 and SEED57b (6) give
\[
    E[Z_{a,i}W]=E[\partial_{a,i} W],\qquad
              \|Z_{a,i}\|_q\le C\sqrt q\,\|a\|_{\ell^2}.           \tag{5}
\]
In fact the path to the positive tail either avoids the link or ends with its inverse, making that summand a divergence-free left or right generator. The second inequality uses the parallel action Hessian bound \(24\|a\|_{\ell^2}^2\) and the odd-power test. All derivatives below have finite support inside the lift. We use only the ordinary law in (4)–(5).

For integer \(r\ge r_b\), a sufficiently large absolute constant, and a face f anywhere in the recursion, set
\[
 \begin{split}
 v(f,r)&=\chi_{f,r}d_1^* A_4^{-1}\delta_f,\qquad
 w(f,r)=\chi_{f,r}d_2 A_4^{-1}\delta_f,\\
 e(f,r)&=\delta_f-d_1 v(f,r)-d_2^* w(f,r),\\
 B_i(f,r)&=F_i(f)-Z_{v(f,r),i},\qquad F_i=i\cdot F .
 \end{split}
\]
The scalar \(A_4=d_1d_1^*+d_2^*d_2\) acts on infinite-lattice faces, \(\delta_f\) is their unit cochain, and \(\chi_{f,r}\) is the translated SEED61 profile equal to one through radius r and zero beyond \(2r\), with first and second differences bounded by \(C/r,C/r^2\). The cochains v,w are bounded by \(C(1+|x-x_f|_\infty)^{-3}\) on each cell, with first norms at most \(Cr\). Their next lattice differences have inverse fourth-power bounds. As in SEED57b §1, the error e is a commutator on the cutoff annulus. Each entry has size at most \(Cr^{-4}\), each first lattice difference at most \(Cr^{-5}\), by the cutoff differences and the same kernel bounds. Thus
\[
               \|e\|_{\ell^1}\le C,\qquad
               \|d_1^*e\|_{\ell^1}\le C/r .                       \tag{6}
\]
There are at most \(Cr^4\) affected cells. All counting norms are on the lift, and the path frame remains the one from the origin even for translated f.

### 2. The error as a sum of framed rotations times faces

Use q for the current even moment order. Suppress the center and radius on v,w,e. We have
\[
   B_i(f,r)=F_i(e)+\langle w,d_2 F_i\rangle+
                                      F_i(d_1v)- Z_{v,i}.         \tag{7}
\]
For the first term, put \(A(e')=\delta^{-1}\operatorname{Im}L_{e'}\). Expanding a four-link product about identity gives
\[
              \|F(g)-(d_1 A)(g)\|_q\le C\delta q J .
\]
Indeed inversion negates the imaginary part and the pointwise Taylor remainder is bounded by \(C\delta^{-1}\sum_{e'\in g}|L_{e'}-1|^2\). Apply (4) at order \(2q\). Pairing the additive curl by parts in the lattice sum, (4) and (6) give
\[
                \|F_i(e)\|_q\le C\left(\sqrt{qJ}/r+
                                                   \delta qJ\right). \tag{8}
\]

The last three terms on the right of (7) together are a sum of at most a fixed number of groups
\[
              \sum_j b_j Y_j F_a(g_j)                              \tag{9}
\]
plus a remainder of q-norm at most \(C\delta q r\). Each group has one fixed color a from an orthonormal basis. Its real coefficients and rotation entries satisfy
\[
 \begin{split}
 &|b_j|\le C(1+|x_j-x_f|_\infty)^{-3},
       \qquad x_j=x_{g_j},\quad |x_j-x_f|_\infty\le 3r,\qquad
       \sum_j |b_j|\le Cr,\\
 &Y_j \text{ is a component of a difference of the identity and a}\\
 &\quad\text{rotation by a bounded product of neighboring framed links},
                      \qquad \|Y_j\|_q\le C\delta\sqrt{qJ}.
 \end{split}                                                       \tag{10}
\]
There are boundedly many indices for any base. Here and below constants absorb incidence multiplicities.

To see (9), for the action take each occurrence of an edge in the oriented face g with traversal sign \(\epsilon\). Let P be the framed boundary prefix ending just before a positive traversal or just after a negative traversal. The real trace removes the base commutator. The contribution to \(F_i(d_1v)-Z_{v,i}\) is exactly
\[
            \epsilon v(e')\,(i-\operatorname{Ad}_P i)\cdot F(g).
\]
For the cube vary no links. Transport its six faces instead along paths from the cube base, preceded by the original path to that base. Each shifted face uses the one edge in the shift direction. Inside this cube choose a coordinate tree extending these paths. All its framed links differ from identity by \(O_{2q}(\delta\sqrt q)\) by boundedly many single-face swaps. In this notation \(O_q\) bounds the probability q-norm by the displayed quantity with an absolute multiplier. The additive curl of those links cancels in the alternating cube sum. The remaining terms cost \(C\delta q\) per cube by the same four-link Taylor bound. Returning to the original frames adds only the shifted-face terms with \(I-\operatorname{Ad}_{L_{e'}}\) and the three signs of the oriented differences in \(d_2\). This proves (9)–(10) using \(\|w\|_{\ell^1}\le Cr\).

### 3. Signed bound for the score in (9)

At each \(g_j\) use a new point cochain \(a_j=v(g_j,r')\), \(r_b\le r'\le r\), still in the same path frame. Write \(Z_j=Z_{a_j,a}\), \(\partial_j=\partial_{a_j,a}\). I claim
\[
               W=\sum_j b_jY_j Z_j,\qquad
                        \|W\|_q\le C q\delta J                     \tag{11}
\]
uniformly in the radii and the current q. This is a signed estimate under the ordinary measure. No independence between \(Y_j\) and the scores is used.

For clarity the two derivative bounds needed are
\[
 \begin{split}
      |\partial_j Y_j|&\le C\delta,\qquad
            \sup_k\sum_j |b_j|\,|\partial_j Y_k|\le C\delta,\\
      |\partial_j Z_k|&\le C(1+|x_j-x_k|_\infty)^{-2}.              \tag{12}
 \end{split}
\]
Write \(B_j(x)\) for the signed sum of \(a_j\) on the original path to x. By SEED54c §2, \(D_{a_j,a}L_{xy}\) inserts the left generator \(a(B_j(x)+a_j(xy))\) and right generator \(-a B_j(y)\). The inverse cube is summable on each of the four monotone runs, uniformly in \(x_j\). This proves the diagonal bound. For the weighted sum use
\[
 \sum_{y\in\mathbb Z^4}
       (1+|y|_\infty)^{-3}(1+|z-y|_\infty)^{-3}
                              \le C(1+|z|_\infty)^{-2}.             \tag{13}
\]
Split into the two balls of half the separation, the remaining comparable radii and the dyadic outer shells, whose contributions decay as inverse radius squared. This bounds \(\sum_j |b_j||a_j(e')|\) by the inverse square about \(x_f\), also summable along every such run. The product rule on the bounded prefixes proves the second estimate for Y. In the real action the site rotations cancel and the parallel generator a is unchanged. Thus the mixed Hessian for these two cochains costs at most
\[
         \sum_g\left(\sum_{e'\in g}|a_j(e')|\right)
                \left(\sum_{e'\in g}|a_k(e')|\right)
\]
by two direct insertions, including coincident edges. This proves the last part of (12) by (13). In particular
\[
           \sum_{j,k}|b_jb_k|\,|\partial_j Z_k|\le CJ.              \tag{14}
\]
For each fixed k the inner convolution of the inverse cube and the inverse square is uniformly bounded by Hölder with exponents \(3/2,3\) on \(\mathbb Z^4\). The remaining mass is at most \(Cr\).

Put \(u=\|W\|_q\). Integrate \(Z_j\) once in \(E W^q\) by (5):
\[
 \begin{split}
 u^q={}& E W^{q-1}\sum_j b_j\partial_jY_j\\
       &+(q-1) E W^{q-2}\sum_{j,k}b_j b_k Y_j
                           ((\partial_j Y_k) Z_k+Y_k\partial_j Z_k).
 \end{split}
\]
The first coefficient is at most \(C\delta r\). For the crossed derivative of Y, use deterministic majorants from the path proof of (12) **before** taking norms of \(Y_j Z_k\). Their \(q/2\) norms are at most \(C\delta q\sqrt J\) by (5),(10). The absolute summed derivative coefficients cost \(C\delta r\). For the Hessian the two Y factors cost \(C\delta^2 qJ\) and (14) costs \(CJ\). Consequently
\[
 u^q\le C\delta J u^{q-1}
        +Cq^2\delta^2(J^{3/2}+J^2)u^{q-2}.
\]
This gives (11), including zero u. The estimate would not follow from bounding each score term separately in absolute value.

### 4. Shrink the support and increase the moment order

Take \(r_l=\lfloor 2^{-20-l}J\rfloor,\ q_l=2^l p\) until the last index m with \(r_m\ge r_b\). Take J larger than a fixed constant to start. At level zero start with any face based at the root. At each later level admit the faces from (9) at the preceding level. These are deterministic finite sets, and the maximum over them below is a maximum of norms. The displacement through the recursion is at most \(3\sum_l r_l\), which together with the incident links, paths and cutoff supports stays within radius J. There is ample room in the shortest period \(4s\). Denote the maximum of \(\|B_i(f,r_l)\|_{q_l}\) over the admitted faces and basis colors by \(u_l\), with zero for an empty level.

For \(l<m\), insert \(F_a(g_j)=Z_j+B_a(g_j,r_{l+1})\) in (9). Its score part has (11). Its second part is bounded by Hölder at twice the current order. From (7)–(11),
\[
 u_l\le C\left(\frac{\sqrt{q_l J}}{r_l}+\delta q_l J\right)
                     +C r_l\delta\sqrt{q_l J}\ u_{l+1}.            \tag{15}
\]
At the last level \(u_m\le C\sqrt{q_m}\) by (4),(5) and the square summability of the inverse cube.

Using (3), \(r_l\asymp 2^{-l}J\) and \(2^m\asymp J\), we obtain
\[
 \begin{split}
      u_l&\le C 2^{3l/2}\sqrt{p/J}+ C 2^{-l/2}u_{l+1},\\
      u_m&\le C 2^{3m/2}\sqrt{p/J}.
 \end{split}
\]
In particular \(\delta\sqrt p\,J^{3/2}\le1\) is used at the initial scale only. The sum
\(\sum_{l\ge0} C^{l+1} 2^{-l(l-1)/4+3l/2}\)
is finite. Iteration proves \(u_0\le C'\sqrt{p/J}\), with an absolute constant independent of p and the number of levels. This proves the point estimate at J.

For general real \(p\ge2\), first round up to an even integer, still denoted by p. Choose
\[
                J=\min\big(s,\lfloor(\beta/p)^{1/3}\rfloor\big).
\]
If J is below the fixed starting constant then \(p\ge c\beta\) for large coupling, so the elementary \(C\sqrt p\) bound for the prescribed residual suffices. Otherwise change the root cutoff back to \(\lfloor 2^{-20}L\rfloor\). By (5) the score difference has p-norm at most
\[
               C\sqrt p/\min(J,L)\le C'\sqrt{p/J}
\]
by squaring and summing the inverse cube outside the common central region, since \(J\le C L^2\). This proves (1). For bounded p it also gives \(O_p(J_*^{-1/2})\) at the root with any original cutoff length between \(\sqrt{J_*}\) and L up to fixed factors.

### 5. Two projected ends and the physical scale

Use the open anchor box of radius \(d=\lfloor s/4\rfloor\) and \(E_d,\mathcal C_d\) as in SEED68b. Write
\[
              Q_f^*=J_*\sum_{i=1}^3 (V_i^L(f))^2,\qquad
              P_f^*=\beta J_*(c_f-Ec_f).
\]
The ordinary second norm of \(Q_f^*\) is bounded by (1). Equations (3)–(5) of SEED68b were at the L cutoff, with the projection error linear in the prefactor. They give
\[
 \|\mathcal C_d Q_f^*-2 E_d P_f^*\|_2\le C J_*/\beta,\qquad
                              \|E_d P_f^*\|_2\le C.                \tag{16}
\]
Indeed the two projected score derivatives have deterministic leading terms with \(O(1/\beta)\) errors in ordinary second norm, and
\(\sum_i F_i(f)^2=\beta(2c_f-c_f^2)\) with \(\beta\|c_f^2\|_2\le C/\beta\). The **original** L-cutoff scores and the links they vary are interior to d. The auxiliary radii in (15) were used only in an ordinary moment bound.

Reflect the hidden links at the second end by the spatial site reflection in \(x_3=s\). The two sets are disjoint and no plaquette reads both, including after the one-site reanchoring of inverse links. Given the actual complement of both sets the interiors are independent. Each one-end conditional mean in (16) is unchanged by using that common complement, by locality of the conditional density. Multiplying the two projected means and applying Cauchy gives \((\beta J_*)^2|\operatorname{Cov}(c_f,c_{f+2se_3})|\le C\). The covariance is nonnegative by site reflection positivity, proving (2).

For the common-radius spread lists of SEED68, if \(s/\beta^{1/4}\to\infty\) and \(R\to\infty\) then (2) and SEED68b (1) give the vanishing input of SEED68 (7). Even when \(s\) is at most a fixed multiple of \(\beta^{1/4}\), the number of distinct lattice sites is at most \(C s^4\), and \(s^4 R^{10}/(\beta T)^2\to0\). In that range the elementary SEED66 information sum already vanishes. These are finite Wilson estimates along the indicated scale choices. At a fixed physical width with \(s=\lceil L_{\rm phys}/a\rceil\), the condition for the direct improvement in (2) is \(a\beta^{1/4}\to0\). Keep the cutoff at fixed issued index first and then the same prescribed outer returns.

## Not done / not checked

**GAP:** These estimates concern a point residual and a restricted family of probes. Decay of the normalized two-plaquette covariance leaves open the prediction of arbitrary interface data and gives no lower bound on the full transfer spectrum. The spatial decay in (2) saturates at the auxiliary radius \(\beta^{1/3}\).

## Resume here

Use the improved root moment under the actual closer past in SEED66. The parallel square needs a separate projection estimate when nearby probes have been revealed.
