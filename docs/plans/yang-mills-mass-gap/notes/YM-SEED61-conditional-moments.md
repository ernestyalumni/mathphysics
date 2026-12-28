# YM-SEED61. Conditional moments of the local Wilson faces and their scores

## Result

Take the ordinary pure SU(2) Wilson law of SEED51 with sides \(4s,8s,8s,8s\), density proportional to \(e^{-\beta S}\) against product probability Haar and \(S=\sum_f(1-\operatorname{Re}U_f)\) in unit quaternions. Use sufficiently large coupling and
\[
 \delta=\beta^{-1/2},\quad M=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad
 L\le d\le s,\quad T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad
 K=\lfloor2^{-16}L\rfloor,\quad r=\lfloor2^{-20}L\rfloor .
\]
Use the original point variations of radius r and the original common root. Write \(E_d\) for conditioning on the raw links anchored at periodic maximum distance at least d from the root. For fixed \(C_0<\infty\), \(2\le p\le C_0\sqrt T\), any unit color i and each positive face f based at \(x_f\) within \(2K\), I obtain
\[
 \boxed{\begin{split}
 \|V_i(f)\|_p&\le C/\sqrt T,\qquad
 \|V_i(f)-(\mathsf S u_i)(f)\|_p\le C r_f L^{-3/2},\\
 \|(E_d|F_i(f)|^k)^{1/k}\|_p&\le C_k,\qquad r_f=1+|x_f|_\infty .
 \end{split}}                                                       \tag{1}
\]
Here \(F_i(f)\) is the scaled framed face, V its residual after subtracting the point score, and \(\mathsf S u_i\) repeats the six root residuals by orientation. The inner order \(k\ge2\) is arbitrary and fixed. Constants may depend on \(C_0\) and on the fixed cutoff profile. The first two bounds are ordinary moments. The last allows high outer moments of conditional tests containing a fixed number of raw face factors.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED41e, SEED51, SEED53–55, SEED57b, SEED59–60b and their inputs. Author-side readers checked the annular costs, parallel score return and negative-real cap. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED41e-odds SEED51-prediction SEED53-plane SEED54c-cosine SEED55-centered SEED57b-pairs SEED58b-response SEED59-endpoint SEED60-rotation SEED60b-empirical
do
    git show c7e364e31:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Move the face while keeping the frame

Use the time-first signed coordinate paths from the origin with transports \(g_x\) and \(F_i(f)=\delta^{-1}i\cdot\operatorname{Im}(g_{x_f} U_f g_{x_f}^{-1})\). Let \(D_{a,i}\) be the left variation with generator \(a(e)g_x^{-1}i g_x\) on each positive link e at x, with deterministic real cochain a. Use \(\partial_{a,i}=\delta D_{a,i}\) and \(Z_{a,i}=\delta^{-1}D_{a,i}S\). On the lift use the infinite scalar Laplacian \(A_4=d_1d_1^*+d_2^*d_2\) on faces. For \(J=L,T\) write
\[
 \begin{split}
 v_f^J&=\chi^J_f d_1^* A_4^{-1}\delta_f,\qquad
 w_f^J=\chi^J_f d_2 A_4^{-1}\delta_f,\qquad
 e_f^J=\delta_f-d_1 v_f^J-d_2^* w_f^J,\\
 V_i^J(f)&=F_i(e_f^J)+\langle w_f^J,d_2F_i\rangle+
          F_i(d_1v_f^J)-Z_{v_f^J,i}=F_i(f)-Z_{v_f^J,i}.
 \end{split}                                                       \tag{2}
\]
Here \(\delta_f\) is the unit face cochain, and F on cochains denotes linear extension. The translated smooth cutoff about f is one through \(\lfloor2^{-20}J\rfloor\), zero outside twice that radius, with first and second differences \(O(J^{-1}),O(J^{-2})\). Superscript L is suppressed on the prescribed variables.

For either J choose the SEED59 (2) slot with \(\ell=\lfloor J/16\rfloor\), placing the original origin near its center. It fits since \(J\le s\), \(\ell^4\le\beta\). It contains the paths and faces in (2), including fixed incidence margins, since \(2K\le 2^{-15}J\). The signed coordinate tree starts at the original origin throughout. The annular commutator has counting second norm \(O(J^{-2})\) by SEED57b §1. SEED59 (2) and SEED60b (4) give, for \(X=F_i(e_f^J)\),
\[
 \|X\|_p\le C\left[J^{-1/2}+\sqrt{p+\log\beta}/J^2+
                                   \delta(J^{3/2}+pJ)\right].       \tag{3}
\]
Indeed the fourth-power penalty costs at most \(C\beta^{-1}J^3(1+p^2/J)\) in the squared bound. Round moment orders up to even integers when needed. The right side is at most \(C' J^{-1/2}\) since \(L\le T\le 8L^{3/2},\ \delta\asymp L^{-3},\ \delta T^2\le1\) and \(p\le C_0\sqrt T\).

In (2) at \(J=T\), sum the cube and action errors in dyadic shells of distance t **from f**, using \(1+|x-x_f|_\infty\) for incidence base x. Through \(t\le L\), every framed link needed has angle of \(L^{2p}\) norm at most \(C\delta\sqrt{pL}\) by the three straight swaps of SEED60b §1 and SEED60 (1). Each scaled face deviation has \(L^{2p}\) norm \(O(\sqrt p)\) by SEED4 (6). The incidence estimate of SEED60b §2 therefore costs \(C\delta p\sqrt L\) in p-norm. The coefficients have absolute mass \(Ct\) or less per shell by inverse-cube decay. The sum costs
\[
                 C\delta pL^{3/2}\le C'/\sqrt T                    \tag{4}
\]
by \(\delta T L^{3/2}\le C\).

For \(t>L\) the shell and the paths lie within a box of radius \(Ct\) at the origin, truncated to the actual lift as necessary. Apply the squared-link estimate of SEED60b (4) there, with the joint face cost \(C(t^4+p)\) of §2 there. The same incidence Cauchy bound, using the coefficient supremum \(Ct^{-3}\), costs at most
\[
 C\delta\left[t^{3/2}\sqrt{(1+p/t)(1+p/t^4)}+t+p/t^3\right].
\]
The dyadic sum is \(O(\delta(T^{3/2}+pT))=O(T^{-1/2})\). Together these prove the first estimate for the auxiliary \(V_i^T(f)\).

The difference \(a=v_f^T-v_f^L\) vanishes up to distance \(cL\) from f and has inverse third and fourth power decay for its values and differences. On the support enlarged by one, the original root distance is at most a fixed multiple of the distance to f. Hence the two sums in the parallel Hessian proof of SEED60b (6) still cost \(CL^{-4}\) and \(CL^{-1}\). Explicitly, apply the odd-power score identity with the parallel Hessian of SEED55 (6), then SEED60 (1) to each framed link, obtaining
\[
 \|Z_{a,i}\|_p^2\le Cp\left[\|d_1a\|_{\ell^2}^2+
 \delta^2 p\sum_g r_g\left(\sum_{e\in g}|a(e)|\right)^2\right]
                  \le C'(p/L^4+\delta^2 p^2/L)\le C''/T .         \tag{5}
\]
The unweighted cochain bound \(O(\sqrt p/L)\) would lose a power at the upper endpoint. Equation (5) is an ordinary expectation with no exterior multiplier. All auxiliary calculations finish before testing any exterior. This proves the first part of (1).

### 2. Compare adjacent bases at the original cutoff

For adjacent f,g of the same orientation, \(L(e_f-e_g)\) has counting second norm \(O(L^{-2})\) by the extra difference on the cutoff commutator in SEED57b §1. Apply (3) to this scaled cochain in the same slot with \(J=L\), then divide by L. The cost is \(O(L^{-3/2})\). The first norms of \(v_f-v_g,w_f-w_g\) are \(O(\log(2L))\) by summing the inverse fourth power. In the last three terms in (2) the same incidences now have these difference coefficients by linearity and the common frame. Their cost is at most
\[
             C\delta p\sqrt L\log(2L)\le C'L^{-3/2},
\]
since \(p\le C L^{3/4}\). Telescope to the origin in at most \(4r_f\) steps, proving the second estimate in (1).

### 3. Fixed inner moments at the true exterior

For any cochain a supported on anchors strictly inside d, the divergence identity of SEED51 holds with any bounded exterior multiplier. Multiplication by that function commutes with all the varied link integrals. Thus
\[
 E_d[Z_{a,i} X]=E_d[\partial_{a,i}X],\qquad
 E_d Z_{a,i}^{2m}=(2m-1)E_d[Z_{a,i}^{2m-2}D_{a,i}^2 S].
\]
Use smooth X in the varied links. The parallel site rotations cancel in the action trace, so \(|D_{a,i}^2 S|\le24\|a\|_{\ell^2}^2\) by SEED57b (6). Induction gives, almost surely,
\[
                   (E_d|Z_{a,i}|^k)^{1/k}\le C_k\|a\|_{\ell^2}.    \tag{6}
\]
Here \(k\ge2\) is fixed. In particular \(v_f=v_f^L\) qualifies with bounded second norm by the inverse cube. The larger auxiliary cochain is unnecessary in (6).

Write \(\|X\|_{p;k}=\|(E_d|X|^k)^{1/k}\|_p\). Jensen gives \(\|X\|_{p;k}\le\|X\|_{\max(p,k)}\). Use \(F_i(f)=V_i(f)+Z_{v_f,i}\), (6) and the first line of (1) to finish (1). For any fixed number m of factors, successive conditional and ordinary Hölder give
\[
        \left\|\prod_{j=1}^m X_j\right\|_{p;k}
                         \le\prod_{j=1}^m\|X_j\|_{mp;mk}.          \tag{7}
\]
Enlarging \(C_0\) by fixed factors is allowed throughout. No growing inner order is needed.

Finally \(\operatorname{Im}U\) alone misses the negative-real cap. On the nonnegative-real half, \(|U-1|\le\sqrt2|\operatorname{Im}U|\). On the other half use SEED4 (6), which gives probability at most \(512e^{-\beta/2}\) per face. Jensen bounds the mixed norm of its indicator by \((512e^{-\beta/2})^{1/\max(p,k)}\), smaller than every fixed power of \(\delta\) here. Thus for the framed face and for any canonical framed link at x whose swap faces are in the allowed region,
\[
 \|U_f^g-1\|_{p;k}\le C_k\delta,\qquad
 \|1-\operatorname{Re} U_f\|_{p;k}\le C_k\delta^2,\qquad
 \|U_e^g-1\|_{p;k}\le C_k\delta(1+|x|_\infty).                     \tag{8}
\]
Use the exact squared chord for the second bound and telescope the \(O(1+|x|_\infty)\) elementary swaps of SEED53 (9) for the last. These estimates preserve the frame needed for differentiating mixed colors.

## Not done / not checked

**GAP:** The constants in (1) for the conditional face norms control their distribution over exteriors. There is no supremum bound over all pins. The estimates concern local factors and leave the signed height equation, physical interface complement and full mass-gap problem to separate arguments.

## Resume here

Use a common inner cutoff of order L for the probe potentials. Keep every differentiated score strictly inside d. Apply (6) to the distant score difference within this cutoff and (7)–(8) to the local sources before taking the outer moment.
