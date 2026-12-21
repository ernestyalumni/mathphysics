# YM-R552rareqb. Absorb bad inner pins by an actual collar update

Follow-up to YM-R552rareq at 605779ce3. Paper-only result, pending independent review. The earlier obstruction rules out using the average frequency of bad pins alone to obtain a global fixed-defect bound. Here the collar is included in the tested update family, and a quantitative comparison on the actual probability law pays the inner variances at bad pins. This is an abstract joint variance lemma. No such comparison is established for the native Yang--Mills law, and no measurement is made.

## 1. Joint geometry and the good-pin return

Write X for the sites of an inner patch, Y for the neighboring sites whose values supply its collar pins, and Z for the exterior of X union Y. These are disjoint sets of variables. Fix Z=z and use the actual conditional probability pi_z(dx,dy), or the stated local trial conditional when applying the finite-size algebra there. Every variance and conditional expectation in Sections 1--4 uses this one law. Do not replace the joint law by independent samples of the pins.

Let G_z be a measurable set of good collar readings y. Define for a real bounded f(X,Y), with the outer z suppressed,

\[
 C(f)=\mathbb E\operatorname{Var}(f\mid X),\qquad
 B(f)=\mathbb E[\mathbf1_G(Y)\operatorname{Var}(f\mid Y)].
 \tag{1}
\]

The first is the energy of one update of the entire collar with the interior fixed. The second uses the interior update only at good pins. On the joint Hilbert space write P=E[.|X] and

\[
 Q=\mathbf1_G(Y)(I-\mathbb E[\cdot\mid Y]),\qquad R=I-Q.
\]

Multiplication by the good-pin indicator commutes with conditional expectation onto Y. Thus Q is an orthogonal projection, as are P and R. R equals conditional expectation on the good event and the identity elsewhere. Both P and R preserve the constants, ordinary mean, bounds, and the centered subspace. In particular the good-pin term is an exact projection energy even though only some collars are retained. Equation (1) reads B(f)=||Qf||^2 and C(f)=||(I-P)f||^2.

For F depending only on X define, on the actual marginal pi_X,

\[
 (K_G F)(x)=(1-p_G(x))F(x)
       +\int_{G}\pi(dy\mid x)\int\pi(dx'\mid y)F(x'),
 \qquad p_G(x)=\pi(G\mid x).                                   \tag{2}
\]

It is the conditional return that stays at x when the sampled collar is bad and draws a new X from its true conditional law when the sampled collar is good. It is a positive self-adjoint Markov contraction, since on the X subspace it is the compression P R P of the projection R. Its Dirichlet form is exactly

\[
 \begin{split}
 D_G(F)&=\langle F,(I-K_G)F\rangle
        =B(F)=\mathbb E[\mathbf1_G(Y)\operatorname{Var}(F\mid Y)]\\
       &=\tfrac12\int\pi_X(dx)K_G(x,dx')
                                      |F(x)-F(x')|^2 .
 \end{split}                                                       \tag{3}
\]

The proposed return condition is, uniformly over bounded tests of X including tests chosen after the outer z,

\[
 D_G(F)\ge c\operatorname{Var}_{\pi_X}F-\delta_z O_F^2,
 \qquad 0<c\le1,\quad O_F=\operatorname{osc}F .                \tag{4}
\]

This is a variance bound on a **single good-pin conditional return**, not a uniform lower bound on every conditional interior gap.

## 2. Weighted joint comparison

Let g, gamma>0 be coefficients available for the good-pin interior energy and for the collar update. Set

\[
 r=\sqrt{1-c},\qquad
 \lambda_\pm=\tfrac12(g+\gamma\pm
                       \sqrt{(g-\gamma)^2+4g\gamma(1-c)}).
 \tag{5}
\]

If (4) holds with zero defect, then on all bounded joint tests

\[
 g B(f)+\gamma C(f)\ge\lambda_-\operatorname{Var}_{\pi_z}f .     \tag{6}
\]

Conversely, a positive lower bound in (6) implies a positive return gap in (4): test F(X), for which C(F)=0. Thus positivity of the joint comparison and positivity of the good-pin return gap are equivalent. Formula (5) is a guaranteed coefficient, attaining the usual two-projection principal-angle constant on nondegenerate two-dimensional blocks. It does not assert the optimal coefficient of every particular law. At c=1 the guaranteed coefficient is min(g,gamma); at positive small c it is positive of order g gamma c/(g+gamma).

For a direct proof center f and F. The return condition says ||R F||^2<=r^2||F||^2, and hence

\[
 |\langle Rf,Pf\rangle|
     =|\langle Rf,R Pf\rangle|\le r\|Rf\|\|Pf\|.
\]

Let S=g R+gamma P and L=<f,Sf>=g||Rf||^2+gamma||Pf||^2. Squaring S f and bounding the cross term by the displayed angle gives ||S f||^2<=lambda_+ L: this is the largest eigenvalue of the 2 by 2 scalar matrix with diagonals g,gamma and off-diagonal sqrt(g gamma) r, applied to (sqrt(g)||Rf||,sqrt(gamma)||Pf||). By Cauchy--Schwarz L^2<=||f||^2||Sf||^2, so L<=lambda_+||f||^2. Subtract from (g+gamma)||f||^2 to obtain (6).

The proof also pays a weak defect without losing the common coefficient. For (4) with delta_z>=0 and any fixed 0<s<lambda_-, we have

\[
 g B(f)+\gamma C(f)
 \ge(\lambda_- -s)\operatorname{Var}_{\pi_z}f
       -\frac{g\gamma^2}{s(\lambda_++s)}\delta_z O_f^2 .         \tag{7}
\]

Indeed Pf has oscillation at most O_f. The weak return condition therefore bounds ||R Pf|| by r||Pf||+sqrt(delta_z) O_f. The preceding calculation acquires the additional term 2 sqrt(g) gamma sqrt(delta_z) O_f sqrt(L). Young's inequality bounds it by s L+g gamma^2 delta_z O_f^2/s, giving

\[
 L^2\le W\big[(\lambda_++s)L+g\gamma^2\delta_z O_f^2/s\big],
 \qquad W=\operatorname{Var}f .
\]

If L>(lambda_++s)W, divide the inequality for the excess by L and use W/L<=1/(lambda_++s). Otherwise the bound holds without the error. This proves (7). It uses a fixed s, which can be chosen to retain any strict finite-size margin present in (6).

A less sharp elementary variant explicitly uses F(X)=E[f|X]: Var f=C(f)+Var F, and the good-pin projection obeys ||QF||<=||Qf||+||f-F||=sqrt(B(f))+sqrt(C(f)). Thus (4) gives Var f<=C(f)+c^-1(sqrt(B(f))+sqrt(C(f)))^2+c^-1 delta_z O_f^2. The projection-angle proof is preferable when the downstream finite-size threshold is close.

## 3. Sufficient tests for the good-pin return

All criteria in this section refer to (2) on the actual pinned marginal. They allow a fixed nonzero probability of a bad collar; the probability alone is insufficient by YM-R552rareq.

### 3.1. Uniform minorization

If for a.e. x

\[
                 \pi(dy\mid x)\ge c_0\nu_z(dy),
 \qquad \nu_z(G)=1,
\]

with nu_z a probability, then (4) holds with c=c_0 and zero defect. To see this use

\[
 D_G(F)=\inf_{h(Y)}
      \int\mathbf1_G(y)|F(x)-h(y)|^2\,\pi(dx,dy).
\]

The lower product measure c_0 pi_X times nu_z gives at least c_0 Var_pi_X F, since conditional minimization over every h(y) leaves the same pi_X variance. This assumes a common conditional overlap on all x, which is strong and may be impractical for fine fields.

### 3.2. Survival probability and the conditional good-law angle

Let q=pi(G)>0 and nu=pi(.|Y in G). The Y-dependent event has no effect on the conditional law of X at its good y. Suppose under nu the conditional predictor of an X-function satisfies

\[
 \operatorname{Var}_{\nu}(\mathbb E_\nu[F\mid Y])
      \le \rho^2\operatorname{Var}_{\nu}F
                             +\delta_{\rm ang} O_F^2,
 \qquad 0\le\rho<1.
 \tag{8}
\]

This can be obtained from a maximal correlation bound in the conditional **good joint law**, or from a weaker uniform bounded-test estimate. For example, a signed split covariance bound Cov(a(X),b(Y))<=r_1(Var a+Var b)/2+eta for normalized bounded a,b, r_1<1, implies (8) by taking a=F, b=E_nu[F|Y], with rho^2=r_1/(2-r_1) and delta_ang=2 eta/(2-r_1). The conditional expectation is taken in nu, not in an independent reference law.

Allow a lower coverage exception:

\[
 \pi_X\{x:p_G(x)<p_*\}\le\delta_{\rm cov},
 \qquad p_*>0.
 \tag{9}
\]

The new information is the probability of getting a good collar conditional on the **interior configuration**, not the good collar's ordinary marginal probability. If a=E_nu F, then a lies in the range of F and

\[
 q\operatorname{Var}_\nu F
      =\int p_G(x)|F(x)-a|^2\,\pi_X(dx)
      \ge p_*\big(\operatorname{Var}_{\pi_X}F
                                 -\delta_{\rm cov}O_F^2\big).
\]

Together with (3) and the law of total variance in nu, this proves (4) with

\[
 c=p_*(1-\rho^2),\qquad
 \delta_z=c\delta_{\rm cov}+q\delta_{\rm ang}.                \tag{10}
\]

Thus one needs no common good-pin measure minorizing every conditional row. For returned averaged outer-pin defects it suffices that the expectations of delta_cov and q delta_ang vanish, with common p_*,rho and q>0 at the considered pins. Pins on which q=0 can instead be charged the trivial error c/4 for normalized tests. To retain a bound when q depends on the pin, (10) itself must be integrated and have the desired vanishing mean. No uniform lower bound on the original probability of each individual good collar reading is required.

There is a useful partial converse about coverage. Suppose (4) holds with constant c, and let A_t={p_G<t}. Then testing F=1_(A_t) and using D_G(F)<=int_(A_t) p_G d pi_X gives

\[
 c\pi_X(A_t)(1-\pi_X(A_t))\le t\pi_X(A_t)+\delta_z.
\]

Since p_G<=1 and E p_G=q, one has 1-pi_X(A_t)>=(q-t)/(1-t). If delta_z=0 and q>0, taking any t<c q/2 shows pi_X(A_t)=0. With a weak defect and t<c q/4, the same inequalities give pi_X(A_t)<=4 delta_z/(c q). In particular an exact positive return gap cannot hide an interior region with arbitrarily poor access to the good pins, except in the trivial constant X sector. This is a necessary coverage condition, substantially weaker than common row minorization. Testing only the marginal probability of bad pins does not establish it.

### 3.3. Fixed-step return contraction and transport comparisons

Since K_G is a positive self-adjoint Markov contraction, another sufficient quantitative input on the true law is, for one fixed positive integer m,

\[
 \|K_G^m(F-\pi_XF)\|^2
     \le a\operatorname{Var}_{\pi_X}F+b_z O_F^2,\qquad a<1.
\]

By 1-t^(2m)<=2m(1-t) on [0,1], this gives (4) with c=(1-a)/(2m) and delta_z=b_z/(2m). Conversely (4) implies, by 1-t^2>=1-t and oscillation contraction,

\[
 \|K_G^m(F-\pi_XF)\|^2
     \le(1-c)^m\operatorname{Var}_{\pi_X}F+(\delta_z/c)O_F^2 .
\]

Thus a fixed finite number of accepted-or-held conditional returns can serve as the estimate; no bound on all rare individual transition probabilities is asserted. Uniformity over bounded pin-adaptive F is retained.

An alternative finite-space test is a comparison with complete resampling via paths of the good-pin return, potentially paying bad interior regions by transportation through intermediate X states. Let w(x,x')=pi_X(x)K_G(x,x') denote the directed edge conductance. For all ordered demand pairs (x,x') of total pi_X times pi_X mass at least 1-epsilon_z, route their demand along paths of available K_G edges, allowing random paths. Suppose the sum of routed demands times path length times the number of crossings of each directed edge (u,v) is at most C w(u,v), with common C. Then

\[
 \operatorname{Var}_{\pi_X}F\le
              C D_G(F)+\tfrac12\epsilon_z O_F^2.
 \tag{11}
\]

Indeed expand variance as half the sum of squared differences of independent samples, use the squared telescoping Cauchy--Schwarz bound on the retained paths, and the range bound on omitted demand. The same proof works for a measurable path measure if the length-weighted sum of edge measures is dominated by C pi_X(dx)K_G(x,dx') and the discarded endpoint demand has mass at most epsilon_z. This is a possible weaker averaged transport input; probabilities of visiting bad pins alone do not give the path domination. For finite models it can be checked without minorizing each row by a common good law.

## 4. A strict separation from minorization

For an exact test let X be uniform on n>=3 vertices and Y comprise good labels for all unordered edges, and bad labels for all individual vertices. Given X=x, choose with probability q in (0,1) a uniformly random incident edge label, and with probability 1-q the bad label at x. Conditional on a good edge, the X posterior is uniform on its endpoints. The good-pin return stays at x with probability 1-q; after the edge draw it stays with probability 1/2 and goes to each other vertex with probability 1/(2(n-1)). Thus on the centered subspace its eigenvalue is 1-q n/(2(n-1)), and

\[
                        c=q n/(2(n-1))\ge q/2 .
\]

The conditional minorization with a common supported good measure is impossible: every good edge has at least one vertex not incident to it. Nonetheless (6) has a positive coefficient independent of n for fixed q,g,gamma, and the bad collar probability is exactly 1-q.

For a strictly positive finite law, mix this joint law with epsilon times the product of its marginals. The marginals and q are unchanged. The infimum over predictors defining D_G is concave in the joint law, so the new return gap is at least (1-epsilon)c (indeed the product gives an additional positive contribution). For each good edge, its minimum conditional probability over x is epsilon times its original marginal probability, attained by nonincident x. The total common overlap of conditional rows restricted to good pins is exactly epsilon q, hence any minorization constant from Section 3.1 is no larger. The overlap can approach zero while the return criterion stays bounded below. This is an abstract actual-law calibration, not a lattice gauge measure.

## 5. Outer conditioning, collar cost, and the finite-size route

Everything above is at fixed exterior Z=z. Suppose the inner patch bound is known with coefficient g for every good Y=y and arbitrary bounded f, with weak defect epsilon_X(y,z) O_f^2, using the actual allowed inner-block residual energies. Then integrating over good pins and dropping the bad-pin indicator on nonnegative update energies gives

\[
 g B(f)\le E_X(f)+\bar\epsilon_X(z) O_f^2,
 \qquad \bar\epsilon_X(z)=\mathbb E[\mathbf1_G\epsilon_X(Y,z)\mid Z=z].
\]

Here E_X uses all the intended inner updates in the joint patch law at fixed z. If the collar variance is also paid by allowed updates,

\[
 \gamma C(f)\le E_Y(f)+\bar\epsilon_Y(z) O_f^2 ,
\]

then (7) gives the combined patch bound

\[
 (\lambda_--s)\operatorname{Var}_{\pi_z} f
 \le E_X(f)+E_Y(f)+
 \left[\bar\epsilon_X(z)+\bar\epsilon_Y(z)
          +\frac{g\gamma^2}{s(\lambda_++s)}\delta_z\right] O_f^2 .
 \tag{12}
\]

For an exact return (6) take s=0 without the last term. If the same physical update occurs in both energy lists, its multiplicity must be charged; one cannot silently count it only once. A single admissible physical update containing all Y pays C(f) with gamma=1, by integrated conditional variance monotonicity even if the update also contains some X. If Y is an annular collar or union of several updates, that monotonicity gives no inequality bounding its *whole* conditional variance by the sum of separate update energies. Such a bound needs a collar gap, comparison, or adequate overlap. The sets X,Y in this lemma are disjoint coordinate sets even when physical block shapes have overlaps. When conditioning the interior variances on Y and Z, every inner update's full read support must be included. The outer distribution must be the actual one (or the paid trial law comparison as in R552bg), and defects must be uniform over the bounded functions that can be restricted after z. Taking a mean over z of merely fixed-test bounds would repeat the quantifier error in YM-R552rareq.

Equation (12) is a local patch gate, not yet the CMV7root free root variance inequality. For R552bg/bi/star the inner plus collar region has to be a covered finite family of the actual physical updates, with the same separation of distant interaction supports and all translated copies fitting the comparison definition. If adding collar updates enlarges the box, use its new geometric certificate and threshold. Any finite overlap of the energy lists or translated families changes the coefficient by the corresponding energy multiplicity. For a desired gate threshold t<min(g,gamma), the no-defect sufficient algebraic condition lambda_->t is exactly c>t(g+gamma-t)/(g gamma). The weak case needs strict margin to pay s and any such geometric cost. The new return and collar defects can be clipped by the trivial patch-range bound before the actual/trial averaging. A vanishing mean in the ordered cutoff, period and opening limits at each fixed patch then supplies the weak patch input with the appropriate common coefficient; the downstream persistence/free variance premise is still separate.

This is the repair to use instead of a fixed per-patch bad-pin charge. Nonvanishing bad-pin mass is admissible when (4) supplies a positive returned coefficient with a vanishing bounded-test defect. It is the relative absorption that removes it. Neither (8)--(9), a return contraction, nor the path bound (11) is known on the actual induced SU(2) law. Establishing any one with sufficient geometric constants is a new physical/analytic target, and the massless and rare-mode controls of YM-R552rareq exclude a general deduction from the existing structural hypotheses alone.
