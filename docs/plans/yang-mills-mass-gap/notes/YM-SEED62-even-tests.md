# YM-SEED62. Conditional variation of one Wilson component

## Result

Use the ordinary periodic SU(2) Wilson law, frame, real probe \(H=H_n\), true raw exterior and common quadratic \(\mathcal U_n\) of SEED61–61b. In particular the sides are \(4s,8s,8s,8s\), the density is proportional to \(e^{-\beta S}\) against product probability Haar with \(S=\sum_f (1-\operatorname{Re} U_f)\) in unit quaternions, and
\[
 \begin{split}
 \delta&=\beta^{-1/2},\quad L=\lfloor\beta^{1/12}\rfloor^2,\quad
 L\le d\le s,\quad T=\min(s,\lfloor\beta^{1/4}\rfloor),\\
 R_0&\le R\le L^{1/4},\qquad
 2\le p\le C_0\sqrt T,\quad b=\delta R^4,\quad
 \tau=\delta^2 R^5/T,\quad \sigma=\tau/R .
 \end{split}
\]
Take fixed \(R_0\) sufficiently large, so \(0<c_*\le c=c_R\le C_*\) by SEED8b (8). Write \(\mu_d\) for the law of H conditional on the raw links anchored at periodic maximum distance at least d and \(\mu\) for its ordinary law. Set \(E_d=E[\cdot\mid\mathcal H_d]\), \(\mathcal C_d=E_d-E\), and define measures on the real line by
\[
 G=N(0,c),\qquad \nu(dx)=\frac{x^2-c}{2c^2}G(dx),\qquad
             \|\lambda\|_m=\int (1+|x|)^m\,d|\lambda|(x).
\]
The variation norm has no factor \(1/2\). For each fixed nonnegative integer m and fixed \(C_0\), at sufficiently large coupling,
\[
 \boxed{\begin{split}
 \left\|\ \|\mu_d-\mu-\delta^2(\mathcal C_d\mathcal U_n)\nu\|_m
                                           \ \right\|_{L^p}&\le C_m\sigma,\\
 \left\|\ \|\mu_d-\mu\|_m\ \right\|_{L^p}&\le C_m\tau .
 \end{split}}                                                       \tag{1}
\]
Thus every bounded readout of a single signed component is covered, including interval indicators chosen after seeing the exterior. The same readout must be applied to both measures in the contrast. The signed measure \(\nu\) has mass zero and tests \(\cos(tx)\) at \(-t^2e^{-t^2c/2}/2\), recovering the sign and normalization of SEED61b. This is a statement about one marginal.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED8b, SEED51, SEED54c–55b, SEED57–61b as cited. Author-side readers checked the tangential variation, Stein sign and variation duality. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED51-prediction SEED54c-cosine SEED55b-sources SEED57b-pairs SEED57e-signed-response SEED61-conditional-moments SEED61b-tilted-response
do
    git show fa84855dd:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Estimate the test supremum inside the outer moment

All paths start at the interior origin in time-first coordinate order. Use the SEED51 time-zero 12-face cochain \(h=R^5 A_{\rm sp}^3\psi(\cdot/R)\), \(H=F_n(h)\), \(c=(\Pi h,h)\). The root site gauge action rotates all the framed faces by a common conjugation. A rotation taking n to \(-n\) fixes every exterior link. Consequently \(\mu_d,\mu\) are symmetric, and it suffices to use even tests.

For a local random variable X use the functional
\[
               D_X(g)=E_d[Xg(H)]-E[Xg(H)] .
\]
The two integrals use the same fixed g. When the test varies, write \(D_X(g)=O_\diamond(a)\) if the supremum of absolute values under consideration is bounded by a common nonnegative exterior function of \(L^p\) norm at most \(Ca\). It suffices to start with any finite test family and to bound the maximum independently of the family. The proof uses only conditional envelopes. In particular the following applies even when each selected function differs from one exterior to the next,
\[
 |D_X(g)|\le C(E_d+E)[|X|(1+|H|)^m]
                   \quad\text{if}\quad |g(x)|\le C(1+|x|)^m .       \tag{2}
\]
Use smooth tests initially, with no uniform derivative bound unless specifically proved. Throughout, \(O_*(a)\) is the SEED61b mixed bound
\(\|(E_d|X|^k)^{1/k}\|_p\le C_{k,C_0}a\) for every fixed \(k\ge2,C_0\). Use fixed enlargements of both orders for products. The same arguments work for any fixed polynomial growth exponent needed along the way.

Use SEED61b §§1–2 literally, with \(P=\partial_{v',n},\ P_0=\partial_{v_D,n}\) the two parallel derivatives and \(Z_P,Z_{P_0}\) their scores. Thus \(D=\lfloor2^{-18}L\rfloor,\ D'=\lfloor D/8\rfloor\) are the cutoff radii of \(v_D,v'\) respectively, with \(v=d_1^*A_4^{-1}h\). In particular
\[
 \begin{split}
 H-Z_{P_0}&=J+\mathcal D,\qquad H-Z_P=W'+Q+\mathcal D=:B',\\
 J&=W+Q,\qquad A=JB'+PJ,\qquad PW=0,\\
 P_0H&=c+\Omega,\qquad PH=c+\Omega',\\
 W,W'&=O_*(b^2),\quad Q,J,B'=O_*(b),\quad \mathcal D=O_*(\delta^2 R^5),\\
 \Omega,\Omega',PQ&=O_*(\delta^2R^4),\qquad A=O_*(b^2).
 \end{split}                                                        \tag{3}
\]
Here Q is the signed two-color quadratic with both potentials cut at D.

In (2) one has \(H=O_*(1)\). Indeed, for even k let \(h_k=(E_d|H|^k)^{1/k}\). Insert \(H=Z_P+B'\) and integrate once against \(H^{k-1}\). Conditional Hölder gives
\[
 h_k^2\le h_k(E_d|B'|^k)^{1/k}
                 +(k-1)(E_d|PH|^{k/2})^{2/k}
\]
after division when \(h_k>0\). The positive root bound and (3) give the assertion, using larger even orders as needed. In particular (2) sends an \(O_*(a)\) coefficient into \(O_\diamond(a)\) with no loss from a fixed polynomial weight.

### 2. Two Gaussian equations

For smooth g of polynomial growth put
\[
 u(x)=(\mathscr Sg)(x)=\frac{e^{x^2/(2c)}}{c}
               \int_x^\infty [g(y)-Gg]e^{-y^2/(2c)}\,dy .
\]
Then \(xu-cu'=g-Gg\), and parity reverses. If \(|g(x)|\le (1+|x|)^m\), then
\[
                 |u(x)|\le C_m(1+|x|)^{m-1},\quad
                 |u'(x)|\le C_m(1+|x|)^m .
\]
For \(x\ge1\) set \(y=x+z\) and integrate with the factor \(e^{-xz/c}\); the lower tail follows by centering. On a bounded interval use the integral directly, then the differential equation. Bounds are uniform in the allowed c.

For even f take \(u=\mathscr S f,\ v_s=\mathscr S u\). Then \(Gu=0\). Conditional and ordinary integration by parts with the first score on u and the second on \(Jv_s\) give the exact formula
\[
 D_1(f)=D_{\mathcal D}(u)+D_{\Omega}(u')+
                 D_A(v_s)+D_{J\Omega'}(v_s').                     \tag{4}
\]
Indeed the first score contributes \((c+\Omega)u'\), with the constant part canceled by \(-cu'\). The remaining \(Ju\) gives \(J(Hv_s-cv_s')\). No derivatives of f occur. Both integrations hold with the exterior frozen since the varying links lie strictly inside d. From (2)–(4),
\[
                         D_1(f)=O_\diamond(b^2).                  \tag{5}
\]
The test \(u'\) in the second term of (4) has controlled growth but an arbitrarily large derivative. A direct point score against it would require a new estimate. We remove that derivative next.

### 3. Integrate in a direction tangent to H

Let \(A_0=\partial_{f_0,l}\) denote the point variation on a face \(f_0\) based within \(K=\lfloor2^{-16}L\rfloor\) from SEED61b (6), with color l and score \(Z_0\). Write
\[
 a=(l\cdot n)\langle d_1v_{f_0},h\rangle,\quad
         |a|\le C/R,\qquad A_0H=a+O_*(\delta R^3).
\]
The following bound is deterministic:
\[
                |P(A_0H)|+|A_0(PH)|+|P(PH)|\le C\delta R^2.       \tag{6}
\]
On all links of the h faces, both cochains and their signed path sums are bounded uniformly. For the point variation use the inverse cube on monotone runs. For P use \(\|v'\|_\infty\le C/R\) over paths of length \(O(R)\). In framed link variables each unscaled vector field differentiates by fixed left and right generators with these coefficients, by the parallel flow of SEED54c §2 for the corresponding color. Two insertions therefore cost C on each framed face even for different colors in the specified order. Include \(\delta^2\), the scaling \(\delta^{-1}\) of F and \(\|h\|_{\ell^1}\le CR^2\).

For \(X=1\) or a single local component \(F_m(g),V_m(g)\) based within K, and any smooth test \(\varphi\) of bounded polynomial growth as above,
\[
 \boxed{\displaystyle
 D_{Z_0 X}(\varphi)=
 D_{A_0X-(a/c)PX+(a/c)HX}(\varphi)+O_\diamond(1/(RT)).}           \tag{7}
\]
Choose a smooth cutoff \(\chi\) in \(PH-c\), one on \([-c/4,c/4]\) and zero outside \((-c/2,c/2)\), with uniformly bounded derivative. On its support put \(r_0=A_0H/(PH)\), extending the product \(\chi r_0\) by zero. Under either expectation, integrating the score times \(\chi X\varphi(H)\) gives the multiplier
\[
                   \chi A_0X+(A_0\chi)X-P(\chi r_0 X)
                                      +\chi r_0 Z_P X
\]
on \(\varphi(H)\). This follows from \(\chi A_0H=\chi r_0 PH\), transferring the entire test derivative back to the other factors. The dropped term \((1-\chi) Z_0 X\) costs \(O_*(\delta^2 R^4)\) since \(|1-\chi|\le C|\Omega'|\) and the score has bounded conditional moments.

On this support \(r_0-a/c=O_*(\delta R^3)\) and \(Pr_0=O_*(\delta R^2)\) by (6). Both cutoff derivatives cost \(O_*(\delta R^2)\). Also \(A_0 X,PX=O_*(1)\) by SEED61b (6) and the direct face derivative in its proof. Use \(Z_P=H-B'\) in the retained term. The net coefficient error costs at most \(C(\delta^2R^4+\delta R^2+\delta R^3+b/R)\) in mixed norms. This is \(O(1/(RT))\) because \(\delta R^4 T\le C\). Apply (2). The estimate on the exceptional set used its probability under the actual law through the mixed moments of \(\Omega'\). It required no reciprocal of \(PH\) there.

### 4. Estimate each source in variation

Let X and \(X'\) now be single local components of F or V. For odd g and even f with the above fixed polynomial envelopes,
\[
         D_X(g)=O_\diamond(1/(RT)),\qquad
                       D_{XX'}(f)=O_\diamond(1/T).                 \tag{8}
\]
First use \(X=V_l(f_0)\). For every differentiable coefficient X and smooth g the second score gives
\[
 D_X(g)-(Gg)D_X(1)=D_{XB'+PX}(\mathscr Sg)
                                    +D_{X\Omega'}((\mathscr Sg)'). \tag{9}
\]
For odd g the left side is \(D_X(g)\). By SEED61b (6), \(PX\) has a bounded deterministic part and an \(O_*(\delta LR)\) error. The constant multiplies the even test \(\mathscr Sg\) in (5). Thus the first estimate for V costs at most
\[
           C[b/\sqrt T+b^2+\delta LR+\delta^2R^4/\sqrt T]
                                                  \le C'/(RT).
\]
For F add (7) with multiplier 1, using (5) on the even test \(xg(x)\). To treat two factors, two residuals cost \(O_\diamond(1/T)\) directly. Each replacement of an ordinary factor by its residual costs the right side of (7) with the other factor as X. Both \(A_0 X\) and \(PX\) have bounded deterministic parts, with errors \(O_*(\delta L)\) and \(O_*(\delta LR)\) respectively by SEED61b (6) and its direct face calculation. Apply (5) and then the first estimate of (8) to \(D_X(x f(x))\). This proves (8), increasing the fixed polynomial envelope when required. In particular it applies to \(f=u'\) in (4).

For three ordinary face components, the test needed is the odd u with controlled first derivative. Replace one factor at a time by its residual. The removed score, integrated directly, gives partner derivatives costing \(O_\diamond(1/(RT)+\delta L)\) by (8) and SEED61b (6). Differentiating u gives coefficient \(O(1/R)\) on an even pair test and \(O_*(\delta R^3)\) error times the two remaining factors and the controlled derivative. Three residuals cost \(O_\diamond(T^{-3/2})\). Thus
\[
                 D_{F_1 F_2 F_3}(u)=O_\diamond(1/(RT)).            \tag{10}
\]
Use the actual coefficient and remainder table SEED61b (4). The cubic tested on u now costs \(C(\delta^2 R^5/(RT)+\delta^3 R^6)\), and each quadratic on \(u'\) or \(v_s\) costs \(C(\delta^2 R^4/T+\delta^3 R^6)\). This covers \(\mathcal D,\Omega,PQ\). The \(J\Omega'\) and \(J\mathcal D\) terms cost at most \(Cb\delta^2R^5\) directly. All these bounds fit \(O_\diamond(\sigma)\).

In \(A=WW'+(W+W')Q+Q^2+J\mathcal D+PQ\), two W factors cost \(O_\diamond(b^4)\). For the mixed term use
\[
 E_d[|(W+W')Q v_s(H)|]\le
     (E_d Q^2)^{1/2}
     \big(E_d [C_m |W+W'|^2(1+|H|)^{2m}]\big)^{1/2}.
\]
By SEED61b (12) with enlarged outer order, the first factor costs \(C\delta R^{3/2}\) and the second \(C_m b^2\). The same bound holds for the ordinary term. The ratio to \(\sigma\) is at most \(C_m\delta R^{11/2}T\le C'_m\). We are left with
\[
                       D_1(f)=D_{Q^2}(v_s)+O_\diamond(\sigma).     \tag{11}
\]

### 5. Which contraction survives

For (11) the two integrations of SEED61b §4 work under each expectation separately. More explicitly, in a pair of color l replace the product at faces a and z by
\[
 G_{az}^{\rm pair}+V_l(a)V_l(z),\qquad
 G_{az}^{\rm pair}=D_a(z)+D_z(a)-\langle D_a,D_z\rangle,
                       \qquad D_a=d_1v_a
\]
where \(D_a\) denotes a counting cochain in this display. Integrate the two score terms from subtracting the residual pair. The derivatives on the other color have zero leading part. On the test the derivative is \(v_s'(H)\) times a perpendicular derivative of H, of mixed order \(O_*(\delta(R+R^2/\sqrt T))\). Therefore (2) applied to all resulting errors, including those on the partner, bounds their summed envelope by \(Cb^2\delta(R+R^2/\sqrt T)\) in \(L^p\) as in SEED61b (9). Only a first derivative of \(v_s\) was used.

The double contraction multiplies \(D_1(v_s)\) by a constant \(O(\delta^2 R^3)\), so (5) pays it. The zero-contraction error in SEED61b §4 and the one-contraction comparison (10) there are mixed moment bounds on actual coefficients. They pass to (2) with the envelope of \(v_s\). In detail the remaining errors divided by \(\sigma\) are bounded up to constants by
\[
  R^6T/L^4+R^{12}T/L^{10}
        +R^4T/L^5+R^4T/L^3+R^{5/2}\sqrt T/L^{3/2}\le C .
\]
They include the tail from replacing the cut matrix with the original infinite matrix on each constant input. Consequently
\[
                   D_{Q^2}(v_s)=
             \delta^2 D_{\mathcal U_n}(v_s)+O_\diamond(\sigma).   \tag{12}
\]

Apply (9) with \(g=v_s\) and X the product of two origin residuals of a common perpendicular color. The constant in each \(PV_l\) vanishes. Thus
\[
  D_X(v_s)-(Gv_s)D_X(1)
      =O_\diamond\big(b/T+\delta LR/\sqrt T+\delta^2R^4/T\big)
      =O_\diamond(1/(RT)).
\]
The two fixed six-dimensional forms in \(\mathcal U_n\) have matrix norm \(O(R^5)\). With (11)–(12) we obtain
\[
               D_1(f)=\delta^2 (Gv_s)\,\mathcal C_d\mathcal U_n+
                                                   O_\diamond(\sigma).
\]
Two Gaussian integrations by parts give the coefficient exactly. The operator \(xu-cu'\) pairs with a Gaussian test z as \(cG[z'u]\). Thus
\[
           G[(x^2-c)f]=2cG[xu]=2c^2 Gv_s.
\]
This also checks the coefficient on \(f(x)=x^2\), where it is one.

The same estimates hold for every finite family of smooth even f under the fixed weight, with the bound on the maximum independent of the family. For any finite signed measure with finite m-th moment, its weighted variation is the supremum over a countable family of smooth compactly supported tests bounded by the weight. Indeed use the duality of finite measures with continuous functions vanishing at infinity on the weighted measure, approximate on compact intervals by smooth functions and rescale to respect the continuous weight, which is at least one. Separability gives a countable family, symmetrized for even measures. The conditional and ordinary measures here have finite moments at every fixed regulator. Take increasing finite maxima, then monotone convergence. This proves the first line of (1). The second follows from SEED61b (1) and the uniform Gaussian moment bound on \(\|\nu\|_m\).

## Not done / not checked

**GAP:** This is variation on one signed component of a specified probe, with an outer moment over exteriors. It does not give a density ratio bound, a supremum over all exteriors, or joint variation over many probe centers or colors. The extensive price, common interface complement, corner, operator errors and trace tails of SEED59b (6) are still present. The issued cutoff at each fixed outer index precedes the same outer returns. No full physical selector or continuum mass gap follows.

## Resume here

For a likelihood on H multiply both the random measure and its ordinary reference by that likelihood, retaining the two normalizers. Price the signed change of the actual posterior, including the small-normalizer event.
