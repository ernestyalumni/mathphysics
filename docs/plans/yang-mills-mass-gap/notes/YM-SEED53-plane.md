# YM-SEED53. Perpendicular colors in the Wilson prediction error

## Result

Let \(M=\lfloor\beta^{1/12}\rfloor\), with \(\beta\) sufficiently large, \(s\ge M,\ 1\le R\le M,\ C_0R\le d\le s\). For the original SEED51 scalar L on the unselected Wilson torus, I get
\[
 \boxed{\displaystyle
 \|E[L-EL\mid\mathcal H_d]\|_2
 \le C\left[(R/d)^8+R^8/s^6+
           \frac{R^4}{\sqrt\beta}\sqrt{\frac{\log(2M)}{M}}\right].} \tag{1}
\]
Here \(\mathcal H_d\) reads every raw link anchored at periodic maximum distance at least d. This improves the SEED51 term that can add coherently on large grids. It uses the pointwise first-action estimate of R161b (1). The leading nonlinear errors in a fixed color are products of the two perpendicular colors. One factor can be replaced by a local score, whose leading derivative on the other factors vanishes.

## Labels

**Conjectured** pending independent review. **Source-claims** for the inputs below, especially R161b (1) and SEED4 (6). Two author-side readers checked the score approximation and the color expansion separately. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R161b-joint-heat SEED4-first-mask SEED8b-growing SEED51-prediction
do
    git show 7f2edc047:"$N/YM-$f.md" | grep -n '^##'
done
~~~

### 1. Law, probe and two radii

Use positive links with probability Haar and density proportional to \(\exp(-\beta S)\) on sides \(4s,8s,8s,8s\), where \(S=\sum_p(1-\operatorname{Re} U_p)\) counts each face once in unit quaternions. On a lift from the probe center use the coordinate paths of SEED51, first time and then the three spatial directions in order. Put
\[
 U_e^g=g_xU_e g_{x+e}^{-1},\qquad F(p)=\sqrt\beta\,\operatorname{Im}(g_xU_p g_x^{-1}),\qquad
 F_n(u)=\sum_p u(p)n\cdot F(p)
\]
with base x for the indicated edge or face and path product \(g_x\). Write \(F_n(p)=n\cdot F(p)\) for a single face. The 12-face cochain h on time zero is \(R^5 A_{\rm sp}^3\psi(x/R)\), zero elsewhere, with the positive spatial Laplacian and fixed bump of SEED51. Set \(H_n=F_n(h)\) and \(L=\int_{S^2}\cos H_n\,d\sigma(n)\) for probability surface measure. In particular \(\|h\|_{\ell^1}\le CR^2\) on a patch of radius \(O(R)\).

For \(d<\sqrt M\) use SEED51 (1) directly, since \(R^4/\sqrt\beta\le (R/d)^8\). Otherwise use
\[
              T=\left\lfloor\min(d,\beta^{1/8})/128\right\rfloor,
              \qquad B=\lfloor s/10\rfloor .                       \tag{2}
\]
Enlarge \(C_0\) and the lower threshold on \(\beta\) so \(T\ge C_1R\) with ample incidence margin, \(2T<B\) and \(T\ge c\sqrt M\). We have \(T^4\le\sqrt\beta\). Write \(r_x=1+|x|_\infty\). The exponential moment in SEED4 (6) gives a uniform sub-Gaussian tail for \(|F(p)|\) and \(O_k(\beta^{-1/2})\) for each face deviation from 1 in every fixed \(L^k\). All moment norms below use the full Wilson law.

### 2. Replacing one face by a local score

Let \(D_{a,i}\) be the SEED51 variation, left multiplying link e at x in direction \(a(e)g_x^{-1}i g_x\) for a real cochain a and a unit imaginary quaternion i. Set \(Z_{a,i}=\sqrt\beta D_{a,i}S\). Each summand has zero Haar divergence. If the path to x uses e, it ends with the inverse and the variation can be written as right multiplication by a generator independent of that link. Thus
\[
                    E[Z_{a,i}Y]=E[\beta^{-1/2}D_{a,i}Y].           \tag{3}
\]
Use the cutoffs and infinite-lattice operators of SEED51. For p based within \(4T\) of the origin put \(a=\chi_T(\cdot-x_p)d_1^* A_4^{-1}\delta_p\), with \(A_4=d_1d_1^*+d_2^*d_2\) on faces. The cutoff equals one through radius T and vanishes outside \(2T\), with differences \(O(1/T)\). With this choice
\[
 \begin{split}
  (d_1 a)(p)&=1/2,\qquad \|d_1a\|_{\ell^2}^2=1/2+O(T^{-4}),\\
  \|a\|_\infty&\le C,\quad \|d_1a\|_{\ell^1}\le C\log(2T),\quad
       \sum_e r_{x_e}|a(e)|\le C T^2.                             \tag{4}
 \end{split}
\]
Indeed the infinite curl projection \(\Pi=d_1d_1^*A_4^{-1}\) has diagonal \(1/2\) by coordinate symmetry and symbol rank three on six faces almost everywhere. Its column has that same squared norm. The uncut potential and its first differences decay as \(C(1+|x-x_p|_\infty)^{-3}\) and the fourth power in the denominator, respectively. This follows by the dyadic proof of SEED51 (2) with one and two differences in the numerators. Each shell integral is bounded by \(C_J\rho^k(1+\rho|x-x_p|_\infty)^{-J}\) for \(k=3,4\) respectively and \(J>4\). The cutoff changes only a region with \(O(T^{-4})\) squared curl mass, including the cutoff difference. The last sum uses \(r_{x_e}\le 7T\) on the support.

Put \(Z=Z_{a,i},\ Y=F_i(d_1a)\). The estimates of SEED51 (4) apply also in fourth norm, by using eighth moments in the same products. Equations (3) and (4) give
\[
 \begin{split}
 \|Z-Y\|_4&\le CT^2/\sqrt\beta,\qquad \|Z\|_4\le C\log(2T),\\
 E Z F_i(p)&=1/2+O(T/\sqrt\beta),\\
 E Z^2&\le 1/2+C(T^{-4}+T^2\log(2T)/\sqrt\beta).
 \end{split}                                                       \tag{5}
\]
For the last line apply (3) to Y. The derivative error is \(O(T\log(2T)/\sqrt\beta)\), including the whole path supremum of a. Bound \(E Z(Z-Y)\) by the first line.

At the same anchor take each of the six faces and three orthonormal colors with its own a and Z. Translation invariance and \(|\operatorname{Im} U|^2\le2(1-\operatorname{Re} U)\) give
\[
      \sum_{p,i} E F_i(p)^2\le 2\beta ES/|\Lambda|\le9+C/M ,
\]
where \(|\Lambda|\) counts sites. Use R161b (1) with its lower coupling endpoint \(\beta\) and short period \(4s\). Only the pointwise first moment enters. Summing the eighteen residual squares in (5) cancels the 9. Each is nonnegative, so uniformly
\[
                  \|F_i(p)-Z\|_2\le C/\sqrt M .                   \tag{6}
\]
Here \(T^{-4}+T^2\log(2T)/\sqrt\beta=O(1/M)\) by (2). No coordinate isotropy of the finite torus was assumed.

For mutually perpendicular unit colors \(i,j,n\), faces p,q within \(4T\), and \(|t|\le1\), I claim
\[
 \left\|E[F_i(p) F_j(q)e^{itH_n}\mid\mathcal H_d]\right\|_2
                           \le C\sqrt{\log(2M)/M}.                 \tag{7}
\]
In replacing the first factor by Z, restrict \(|F_j(q)|\le C_2\sqrt{\log(2M)}\) and apply (6). On the complement use the fourth norm of the residual from (5) and the fourth norm of the truncated tail of the second factor. Choose \(C_2\) large by SEED4 (6). For Z apply (3) after multiplying by any bounded exterior test. No varied link is in that exterior, so Fubini leaves the test untouched. The direct insertion leading terms of \(\beta^{-1/2}D_{a,i}\) on \(F_j(q)\) and \(H_n\) carry \(i\cdot j\) and \(i\cdot n\), respectively. The errors are \(O(T/\sqrt\beta)\) and \(O(R^3/\sqrt\beta)\) in fourth norm by the insertion and frame estimates of SEED51 (4), which use only \(\|a\|_\infty\) here. The latter error multiplies \(F_j(q)\) of bounded fourth norm. Duality proves (7), allowing even \(p=q\).

### 3. Identify the perpendicular products

Here are the local expansions used before summing. At base x write \(r=r_x\). Each of the following errors has the form
\[
    \frac1{\sqrt\beta}\sum_\nu c_\nu F_i(p_\nu) F_j(q_\nu)
                    +O_{L^2}(r^2/\beta),\qquad
                  \sum_\nu |c_\nu|\le Cr .                       \tag{8}
\]
The pair \(i,j\) can occur in either order in an oriented orthonormal basis \(i,j,n\). All coefficients are deterministic. The errors are the n component of \(d_2 F\) on a cube and the difference between the contribution of one incidence in \(Z_{a,n}\) and the corresponding signed \(F_n(p)\), before multiplying by \(a(e)\). We need only bases within \(2T+O(1)\). All faces in (8) lie within \(4T\).

First, each framed link \(U_e^g\) is a product of at most \(Cr\) framed faces or inverses in this neighborhood. In the coordinate path followed by a positive step move that step left across each later coordinate run. The paths before each swap and after it differ by a face conjugated by the common prefix. For a positive crossed step the prefix is the coordinate path to the face base. For a negative step in axis l from v the conjugating path continues by this inverse edge, and \(g_v U_l(v-e_l)^{-1}=g_{v-e_l}\). The final path reduces by cancellation to the endpoint path. This proves the factorization, also for an inverted link by reversal. Consequently any product P of boundedly many neighboring framed links or inverses satisfies
\[
 \|P-1\|_k\le C_k r/\sqrt\beta,\qquad
       \operatorname{Im}P=\beta^{-1/2}\sum_{\ell}\pm F(p_\ell)
                                +O_{L^k}(r^2/\beta)                \tag{9}
\]
in each fixed finite moment. To bound the linearization error telescope the product, replacing each prefix by 1 at a cost bounded by the sum of pairwise products of deviations. Unit norm keeps this bound independent of higher powers of the length.

For a direct incidence the derivative of the real action gives
\(\pm(\operatorname{Ad}_P n)\cdot F(p)\), where P is the framed face prefix up to the tail of the positive edge. For an inverse occurrence the prefix includes that inverse and the sign is negative. The frame derivative drops out of the real part. The expansion
\[
       \operatorname{Ad}_P n=n+2\operatorname{Im}P\times n+
                                          O(|P-1|^2)
\]
and (9) prove (8) for the incidence. The cross product uses only the two perpendicular components after the scalar pairing.

For the cube with axes \(a<b<c\), compare two sequences permuting the three positive steps from its base,
\[
   abc\to bac\to bca\to cba,\qquad
   abc\to acb\to cab\to cba .
\]
Take the product of one path transport with the inverse of its successor at each arrow, framed at the cube base. The three factors on each route telescope to the same result. The first route uses the ab face at the base, ac shifted by b, and bc at the base. The second uses bc shifted by a, ac at the base, and ab shifted by c. Thus second minus first in the linear imaginary terms gives the alternating cube derivative after correcting the three shifted frames. Each shifted face is conjugated by the single framed prefix link P in its shift direction.

In detail, for the three factors \(Q_l\) of either route put \(G_l=\sqrt\beta\operatorname{Im}Q_l\). The scaled imaginary product equals
\[
               \sum_l G_l+\beta^{-1/2}\sum_{l<k}G_l\times G_k
                                +O_{L^2}(1/\beta).
\]
This follows by quaternion multiplication since \(1-\operatorname{Re}Q_l\) costs \(O(1/\beta)\) in each fixed norm. Replace \(G_l\) by \(F(p_l)\) in the quadratic terms for cost \(O_{L^2}(r/\beta)\) after the prefactor, using (9). In the linear terms undo each shift rotation through its first commutator \(2\operatorname{Im}P\times F(p_l)\) with \(O_{L^2}(r^2/\beta)\) error. Apply (9) and take color n. This gives precisely the other instance of (8).

There is also a parallel improvement, for variations of the test itself,
\[
 \|\beta^{-1/2}D_{a,n}H_n-(d_1a,h)\|_2
                         \le C\|a\|_\infty R^4/\beta .             \tag{10}
\]
Every coordinate prefix is the canonical path to its vertex. Hence \((D_{a,n}g_x)g_x^{-1}\) is n times the signed sum of a along the path, including inverse steps whose positive tails are reached after the step. Its commutator with the framed face has zero n component. For direct insertion the scalar coefficient up to sign is
\(n\cdot\operatorname{Im}[(\operatorname{Ad}_P n)Q]\)
with Q the framed face. Its difference from 1 costs at most
\(C(|P-1|^2+|Q-1|^2+|P-1||Q-1|)\), since \(1-n\cdot\operatorname{Ad}_P n=|n-\operatorname{Ad}_P n|^2/2\) and \(n\cdot(n\times\operatorname{Im}Q)=0\). Now sum with \(\|h\|_{\ell^1}\le CR^2\).

### 4. The signed estimate on the original probe

Take \(v=d_1^* A_4^{-1}h,\ w=d_2 A_4^{-1}h\) and \(v_J=\chi_J v,\ w_J=\chi_J w\) centered at the original root. SEED51 (2) gives
\[
  \|v\|_\infty\le C,\qquad
  \sum_x r_x^l(|v(x)|+|w(x)|)\le C R^{3+l},\qquad l=1,2 .
\]
For \(l=2\) one can use the first weighted bound inside \(C_1R\) and sum \(C R^8 r_x^{-9}\) beyond. By (7) and (8) the conditional second norm
\[
 \left\| E\left[e^{itH_n}
  \left(F_n(d_1v_T)-Z_{v_T,n}+F_n(d_2^*w_T)\right)
                         \mid\mathcal H_d\right]\right\|_2
        \le C\left[\frac{R^4}{\sqrt\beta}
                  \sqrt{\frac{\log(2M)}M}+\frac{R^5}{\beta}\right] \tag{11}
\]
uses summation by parts for the cube term. This is a bound on a conditional expectation in the ordinary second norm. Absolute values inside that expectation would lose the perpendicular cancellation.

SEED51 (3) at B charges \(CR^8/s^6\) for its cutoff remainder by the one-face moment. The part with \(w_B-w_T\) costs \(CR^8/(T^4\sqrt\beta)\) in second norm by SEED51 (4) and the dyadic tail. For the remaining \(F_n(d_1(v_B-v_T))\) apply SEED51 (6)–(7) with inner radius T before the final simplification there. Its second norm is at most
\[
       C\left[(R/T)^8+\frac{R^8}{T^7\beta^{1/4}}+
                         \frac{R^8}{T^4\sqrt\beta}\right]
                                      \le C(R/T)^8 .               \tag{12}
\]
That second integration by parts only differentiates the score's own linear approximation. The two inequalities \(T^4\le\sqrt\beta\) and \(T\le\beta^{1/4}\) justify the last step. By (2), \((R/T)^8\le C[(R/d)^8+R^8/\beta]\). Both \(R^8/\beta\) and \(R^5/\beta\) are absorbed by the last term of (1), since \(R\le M\).

For any bounded real exterior multiplier Y, differentiate \(\Phi(t)=E[Y e^{itH_n}]\). Equations (11)–(12) and the cutoff estimate allow replacing \(H_n\) in the derivative by \(Z_{v_T,n}\) at cost at most the right side of (1) times \(\|Y\|_2\). Apply (3) with Y fixed, then (10). The coefficient \((d_1 v_T,h)=(\Pi h,h)\) is exact by the support margin. Thus \(|\Phi'(t)+t(\Pi h,h)\Phi(t)|\) obeys the same bound for \(|t|\le1\). Integrate from zero to one, subtract the counterpart with multiplier 1 times \(EY\), take the real part and average over n. Duality proves (1).

## Not done / not checked

**GAP:** The improvement requires the cited first-action and unconditional face estimates. The error does not vanish with d alone at fixed coupling. It need not pay for every translate on a physical face when the regulator is removed. No uniform mixing of arbitrary Wilson observables or continuum mass gap follows.

## Resume here

Use (1) in the true boundary-drift Gram, including the common axial mode. Compare the squared Gram trace with the cost of both filtered arms before applying a volume bound.
