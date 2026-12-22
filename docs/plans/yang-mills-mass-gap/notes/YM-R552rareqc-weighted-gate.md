# YM-R552rareqc. Weighted inner gates, collar absorption and Gaussian taper controls

Paper follow-up to YM-R552rareqb at d29361cd2. The binary good-pin indicator may be replaced by the actual lower coefficient of the pinned interior gate, varying with the collar. The weighted joint bound has the same sharp two-projection form, conditional on a positive return coefficient on the true X marginal. A Gaussian control shows why a bounded good-pin region or taper tending to zero at infinity does not by itself yield a positive exact return gap, even in a gapped theory.

The proof below is self-contained. For the classical two-projection framework see P. R. Halmos, *Two subspaces*, Trans. Amer. Math. Soc. 144 (1969), DOI 10.1090/S0002-9947-1969-0251519-5, and Q. Qin, arXiv:2201.12500 (two-component Gibbs samplers and the theory of two projections). These references are bibliographic context, not new source audits. No novelty is claimed for the two-projection algebra or conventional dilation.

No native Yang--Mills coefficient or gap is proved. Paper only, pending independent review.

## 1. Exact weighted comparison

Fix the outer Z=z, use the joint conditional law pi_z(dx,dy) of patch X and collar Y, and let P_X,P_Y be the two conditional orthogonal projections. All means, norms, and conditional expectations below are on this one law. Work initially with bounded real tests; exact inequalities extend in L2. Write w=w(Y,z) for the available inner gate, 0<=w<=g_max, with a common g_max>0. Define

\[
 Q_w=w(Y,z)(I-P_Y),\qquad
 B_w(f)=\mathbb E[w(Y,z)\operatorname{Var}(f\mid Y)],\qquad
 C(f)=\mathbb E\operatorname{Var}(f\mid X).
\]

The weight commutes with P_Y, so Q_w is self-adjoint, positive and bounded by g_max I, and B_w(f)=<f,Q_w f>. Unlike the binary case Q_w/g_max need not be a projection. Both P_X and Q_w preserve the centered space H_0, since P_X preserves the constant and Q_w annihilates it.

Require the true weighted return bound on X-functions

\[
 \langle F,Q_w F\rangle
     \ge c\operatorname{Var}_{\pi_X}F-\delta_z O_F^2,
 \qquad 0<c\le g_{\max},\quad O_F=\operatorname{osc} F .
 \tag{1}
\]

Let gamma>0 be the coefficient paying the collar update and set

\[
 \lambda_\pm=\frac{g_{\max}+\gamma\pm
         \sqrt{(g_{\max}+\gamma)^2-4\gamma c}}{2}.              \tag{2}
\]

If delta_z=0, the joint inequality is

\[
                    B_w(f)+\gamma C(f)
                     \ge\lambda_-\operatorname{Var}_{\pi_z} f.
 \tag{3}
\]

Conversely any positive lower coefficient of the same joint expression gives (1) with a positive coefficient, by restricting to functions F(X), for which C(F)=0. The same converse retains the joint range defect if an inequality with a defect is known. Thus positivity of the exact joint generator and positivity of the weighted return are equivalent. The coefficient (2) is a guaranteed sharp function of g_max,gamma,c; it does not assert the optimal coefficient for every particular law.

### Two proofs and the constant subspace

Put Q=Q_w/g_max on H_0. It is a positive contraction. Its elementary projection dilation on H_0 direct sum H_0 is

\[
 Q'=\begin{pmatrix}
 Q&\sqrt{Q(I-Q)}\\
 \sqrt{Q(I-Q)}&I-Q
 \end{pmatrix},\qquad P'=P_X\oplus0.
\]

Functional calculus gives Q'^2=Q'=Q'^* and P'^2=P'^*. Let R'=I-Q' and embed a centered f as (f,0). Then g_max ||Q'(f,0)||^2=B_w(f) and ||(I-P')(f,0)||^2=C(f). The angle bound between the ranges of P' and R' is at most sqrt(1-c/g_max) by (1). The ordinary weighted two-projection calculation of YM-R552rareqb gives (2)--(3). If one instead dilates on the full space, Q' kills (1,0) and fixes (0,1), while P' fixes (1,0) and kills (0,1). Restricting to H_0 direct sum H_0 avoids any mistaken angle claim on the constant sector. In particular the physical constant in the first component remains a null mode of the generator, and is removed by centering f.

There is a direct proof without dilation. On H_0 let R=(I-Q)^1/2 and put S=g_max R^2+gamma P_X, L=<f,S f>=g_max ||Rf||^2+gamma||P_X f||^2. Then (1) gives

\[
 \|R P_X f\|^2\le(1-c/g_{\max})\|P_X f\|^2
                                      +(\delta_z/g_{\max})O_f^2 .
 \tag{4}
\]

Use ||R^2 f||<=||Rf|| and <R^2 f,P_X f>=<Rf,R P_X f>. In the zero-defect case the square of S f is bounded by lambda_+ L, by the same 2 by 2 scalar matrix argument, now with off-diagonal sqrt(g_max gamma (1-c/g_max)). Cauchy--Schwarz gives L<=lambda_+||f||^2. Subtract from (g_max+gamma)||f||^2 to obtain (3).

### Weak return defect

For 0<s<lambda_-, using (4) the cross term in the square acquires at most 2 gamma sqrt(delta_z) O_f sqrt(L). Young's inequality bounds that by s L+gamma^2 delta_z O_f^2/s. Thus

\[
 L^2\le\|f\|^2[(\lambda_++s)L+\gamma^2\delta_z O_f^2/s].
\]

If L exceeds (lambda_++s)||f||^2, divide the inequality for the excess by L and use ||f||^2/L<=1/(lambda_++s); otherwise the desired conclusion already holds. This proves the weighted weak version

\[
 B_w(f)+\gamma C(f)
    \ge(\lambda_--s)\operatorname{Var}_{\pi_z} f
          -\frac{\gamma^2}{s(\lambda_++s)}\delta_z O_f^2 .      \tag{5}
\]

Equivalently the dilation proof gives this bound by applying the weak hypothesis only to P'(f,0)=(P_X f,0). Its first component has oscillation at most O_f. There is no assumption that the second component of Q' or R' maps bounded functions to bounded functions, nor a weak norm hypothesis on arbitrary auxiliary vectors. Such an assumption would not follow from the original bounded-test gate.

The sharpness over admissible laws with a given c already occurs with constant w=g_max. Let X,Y be fair sign bits with correlation r in [0,1), with positive law (1+rXY)/4. On centered X-functions, c=g_max(1-r^2). The centered subspaces generated by X and Y are lines at cosine r. On their span the two residual projections yield exactly the two eigenvalues (2) (with the usual degenerate interpretation at r=0). An orthogonal complement has eigenvalue g_max+gamma. Thus one cannot increase the guaranteed coefficient using only g_max,gamma,c.

## 2. Actual weighted return and a practical sufficient criterion

On the true marginal pi_X define m(x)=E[w(Y)|X=x], p(x)=m(x)/g_max. The positive self-adjoint Markov compression K=P_X(I-Q)P_X on the X space has the kernel

\[
 K F(x)=(1-p(x))F(x)+
       \int\frac{w(y)}{g_{\max}}\pi(dy\mid x)
                           \int\pi(dx'\mid y)F(x').
\]

This stays at x with the unused probability and otherwise samples from the actual conditional return, accepting the collar with probability w(y)/g_max. Its Dirichlet form is B_w(F)/g_max. Thus the fixed-step contraction, energy-coverage necessity and path comparison of YM-R552rareqb apply with normalized c/g_max and delta_z/g_max. They are not statements about a separate trial joint law.

A weighted coverage-and-angle test avoids hard good/bad classification. Let W=E[w(Y)]>0 and use the tilted joint law nu(dx,dy)=w(y)pi(dx,dy)/W. The conditional law of X given Y is unchanged wherever w>0. Hence

\[
 B_w(F)=W\big[\operatorname{Var}_\nu F
                     -\operatorname{Var}_\nu(\mathbb E_\nu[F\mid Y])\big].
\]

Suppose in this weighted law the bounded conditional predictor obeys

\[
 \operatorname{Var}_\nu(\mathbb E_\nu[F\mid Y])
       \le\rho_w^2\operatorname{Var}_\nu F
                          +\delta_{\rm ang} O_F^2,qquad \rho_w<1.
]

Suppose also that pi_X{m(x)<w_*}<=delta_cov for a common w_*>0. Using a=E_nu F inside its range yields

\[
 W\operatorname{Var}_\nu F
   =\int m(x)|F(x)-a|^2\,\pi_X(dx)
   \ge w_*\big(\operatorname{Var}_{\pi_X}F
                                      -\delta_{\rm cov}O_F^2\big).
\]

Thus (1) follows with

\[
        c=w_*(1-\rho_w^2),\qquad
        \delta_z=c\delta_{\rm cov}+W\delta_{\rm ang}.          \tag{6}
\]

Like the binary return this requires access to sufficient collar gate weight from the interior configurations, not just a high marginal average weight. In particular exact positive c imposes a necessary coverage bound: for F=1_{m<t}, (1) and B_w(F)<=int_{m<t} m d pi_X imply c pi_X(m<t)(1-pi_X(m<t))<=t pi_X(m<t)+delta_z. Section 3.2 of the preceding note applied to m/g_max gives an essential lower coverage when delta_z=0, and controls the mass of a low-coverage exception when delta_z>0. A vanishing averaged deficit on all bounded moving tests is the needed weak estimate.

A simple alternative is an already known unweighted return bound E Var(F|Y)>=kappa_0 Var F-d_0 O_F^2. In that case

\[
 B_w(F)\ge g_{\max}\kappa_0\operatorname{Var}F
        -\left[g_{\max}d_0+
              \tfrac14\mathbb E(g_{\max}-w(Y))\right]O_F^2 .   \tag{7}
\]

The factor 1/4 is the actual conditional range-variance bound. If w is bounded below by w_0>0, the unweighted bound also gives c=w_0 kappa_0 and defect w_0 d_0 directly, regardless of the mean deficit from g_max. Formula (7) is particularly appropriate when a taper gets wider in the returns and the omitted collar frequency tends to zero. A fixed nonzero deficit in (7) remains a fixed local error, and the obstruction in YM-R552rareq applies to using it unaided in the larger-window route.

## 3. Gaussian control: bounded regions, vanishing tapers and a positive floor

Use a bivariate standard normal pair X,Y of correlation 0<rho<1, as occurs for two distinct times of a stationary massive scalar Ornstein--Uhlenbeck chain. A negative nonzero correlation gives the same statements by reversing a sign. Conditional on X=x, Y has mean rho x and variance 1-rho^2. The unweighted conditional predictor has norm rho on centered functions: in the orthonormal Hermite basis it sends degree j to rho^j times degree j. This follows by conditionally averaging the generating function exp(tX-t^2/2), obtaining exp(rho tY-rho^2 t^2/2), and using Hermite completeness in Gaussian L2. The unweighted return inequality therefore has coefficient 1-rho^2. In the stationary OU chain the positive one-stride transfer has eigenvalues rho^j and gap -log rho>0 in stride units.

Take a bounded interval G=[-L,L] in the collar variable, with fixed finite L, and w=g_max 1_G. The conditional good probability tends to zero as |x| tends to infinity, although the ordinary good probability can be arbitrarily close to one by taking L large. More generally suppose w is bounded and tends to zero as |y| tends to infinity. Then m(x)=E[w(Y)|X=x] tends to zero as |x| tends to infinity by Gaussian translation and dominated tail estimates. For F_R=1_{X>R} and v_R=P(X>R),

\[
 \frac{B_w(F_R)}{\operatorname{Var}F_R}
      \le\frac{\sup_{x>R}m(x)}{1-v_R}\longrightarrow0 .       \tag{8}
\]

The numerator bound simply drops the conditional-mean square term in B_w(F_R). Thus the **exact** weighted return gap is zero for any such fixed gate, even in this gapped Gaussian system. The witness is a bounded test of increasingly small but positive variance. For any fixed proposed c>0 the same witness for some finite R forces a positive weak range defect in that fixed law; its smallness should not be confused with a vanishing defect through a regulator limit.

For a smooth explicit calibration take w_L(y)=g_max exp(-y^2/(2 L^2)). Its conditional mean and unconditional deficit are

\[
 m_L(x)=\frac{g_{\max}L}{\sqrt{L^2+1-\rho^2}}
          \exp\left(-\frac{\rho^2 x^2}{2(L^2+1-\rho^2)}\right),
 \qquad
 \mathbb E(g_{\max}-w_L)
       =g_{\max}\big(1-(1+L^{-2})^{-1/2}\big).
\]

These follow by the elementary Gaussian integral. The mean deficit is at most g_max/(2L^2) by convexity of (1+x)^-1/2. Consequently (7) yields

\[
 B_{w_L}(F)\ge g_{\max}(1-\rho^2)\operatorname{Var}F
                           -\frac{g_{\max}}{8L^2}O_F^2.       \tag{9}
\]

Each fixed L has zero exact gap by (8), while any L tending to infinity gives a uniform **weak** coefficient with vanishing range defect. The analogous expanding hard cutoff has defect at most (g_max/4) P(|Y|>L). Finally replacing the taper by w_0+(g_max-w_0)exp(-y^2/(2L^2)) with w_0>0 gives an exact positive coefficient at least w_0(1-rho^2). Its return coefficient cannot exceed w_0 by the tail calculation (8) with m(x) tending to w_0. These are calibrations of the return condition with a fixed physical Gaussian gap. They make no assertion that the Wilson lower gate as a function of its pins has a floor or admits either a widening-tail bound or the angle estimate (6).

## 4. Applying a weighted gate to the actual finite-size patch

With Z=z fixed, suppose the actual pinned inner gate at each y is w(y,z), meaning that

\[
 w(y,z)\operatorname{Var}(f\mid Y=y,Z=z)
         \le E_{X;y,z}(f)+\epsilon_X(y,z)O_f^2
\]

for all relevant bounded inner tests, where E_X is the sum of exact conditional variances of the prescribed physical inner updates. Integrate over the actual collar distribution to get B_w(f)<=E_{X;z}(f)+E[epsilon_X(Y,z)|z] O_f^2. All Y, including those on which w=0, use their true joint law in the return. Suppose gamma C(f)<=E_{Y;z}(f)+epsilon_Y(z) O_f^2 for prescribed collar updates. A single actual update containing the entire collar Y (possibly also some X) pays C by conditional variance monotonicity; for a larger shell made of separate updates the coefficient gamma is an independent shell gate/comparison. It is not implied by the count of shell blocks. Combining (5) gives the patch constant lambda_--s with error

\[
 \left(\mathbb E[\epsilon_X(Y,z)\mid z]+\epsilon_Y(z)
            +\frac{\gamma^2\delta_z}{s(\lambda_++s)}\right)O_f^2.
\]

When (1) has zero defect one uses (3) with s=0 and no last term. All these errors must be uniform over pin-adaptive bounded tests. For the weak finite-window route it suffices that their mean in the true outer distribution tends to zero after the ordered cutoff, period, and opening returns at the fixed patch; exceptional outer pins may be charged bounded trivial defects. If applying the local trial law, the actual/trial pin comparison remains a separate paid input. No bound for each exceptional z separately is required to have a vanishing mean, but mere fixed-test averages are insufficient.

Let M>=1 be the maximal total energy multiplicity of one intended physical update in E_X+E_Y relative to the single-copy target family (also include any later local averaging weights). Then the gate actually supplied is (lambda_--s)/M. The larger family must satisfy the covered-box geometry and interaction separation of R552star, with re-evaluated side lengths. For a target threshold t, the exact no-slack algebraic requirement is

\[
 Mt<\min(g_{\max},\gamma),\qquad
             c>\frac{Mt(g_{\max}+\gamma-Mt)}{\gamma}.          \tag{10}
\]

This follows from (2) by solving the quadratic at Mt, with the specified lower-eigenvalue branch. A strict margin can pay the weak slack s. If c is normalized to g_max, divide the right-hand side by g_max. Both the shell rate and update multiplicity enter the numerical feasibility.

For the covered full-cube certificates R552star at 994556d0e, the exact thresholds are t_6=37388479795/43172762984 (about 0.866020) and t_16=434927078912/2043524571361 (about 0.212832). For illustration with g_max=1, (10) gives the following required lower bounds on c; numbers are rounded approximations of the stated exact formula, not new numerical certificates.

| Shell gamma | Multiplicity M | Side 6 | Side 16 |
| --- | ---: | ---: | ---: |
| 1 | 1 | 2 t_6-t_6^2 (about 0.98205) | 2 t_16-t_16^2 (about 0.38037) |
| 1 | 2 | impossible | 4 t_16-4 t_16^2 (about 0.67014) |
| 1 | 3 | impossible | 6 t_16-9 t_16^2 (about 0.86932) |
| 1 | 4 | impossible | 8 t_16-16 t_16^2 (about 0.97790) |
| 1/2 | 1 | impossible | 2 t_16(3/2-t_16) (about 0.5479) |
| 1/2 | 2 | impossible | 4 t_16(3/2-2t_16) (about 0.9146) |

These thresholds refer to the **final** covered box after the shell is paid. If the enlarged family is not one of the certified boxes, the threshold table cannot be applied merely to the initial interior side. For side six with single-copy energy even a shell coefficient gamma<=t_6 makes the target impossible regardless of the return. Side sixteen has more room but still requires a positive quantitative weighted return and enough shell strength. This is not a proof of the local native gate merely from a few typical collar measurements. The large-box persistence or free root variance step of the earlier program also remains separate.

## Conclusion

A variable lower inner coefficient w can be retained rather than throwing away every lower-quality pin with a binary good event. The necessary positive return condition is on the weighted actual joint law. Its weighted two-projection lower bound, defect passage, and geometry cost are explicit. The Gaussian taper obstruction shows why a fixed bounded good-pin region or fixed weight tending to zero fails an exact all-state return estimate even at positive physical mass. A positive floor, a weakly expanding taper, or a more refined actual-law weighted return inequality could supply the missing input. None has yet been established for the native SU(2) law.
