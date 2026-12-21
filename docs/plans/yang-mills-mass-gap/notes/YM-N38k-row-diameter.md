# YM-N38k. Sharper signed row-diameter bound

**Status:** paper derivation, awaiting independent cross-family review. No solver or numerical run. Inputs: N38g's true-return mixture and earlier N38b electric ceiling, independently checked N38ja finite-corner cover at 3c97b81c9, and the N41 connected-graph sufficient formulas at 224130978. The new step uses only two normalized nonnegative densities' common L2 bound. It gives no connected-graph moment measurement or continuum estimate.

## 1. The eventwise quadratic

Let \(\lambda\) be a probability measure, let \(F\ge0\) have mean one, and let \(p_x=1+u_x\ge0\) be a row density with mean one. Suppose, for one uniform \(0\le e<1\),

\[
 \|F-1\|_{L^2(\lambda)}^2\le e,\qquad
 \|u_x\|_{L^2(\lambda)}^2\le e .
\]

The normalized tilted row has density \(Fp_x/\langle F,p_x\rangle\) relative to \(\lambda\). Its denominator is at least \(1-e>0\). For an event \(A\) put

\[
 a=\int_A F\,d\lambda,\quad h=F(1_A-a),\quad w=F-1,\quad
 r_x=\frac{\int_A Fp_x\,d\lambda}{\langle F,p_x\rangle}-a.
\]
Both \(h\) and \(w\) have mean zero. The exact identity is
\[
 r_x=\frac{\langle u_x,h\rangle}{1+\langle u_x,w\rangle},
 \qquad r_x=\langle u_x,h-r_xw\rangle .
\]
Consequently
\[
 (1-e\|w\|^2)r_x^2+2e\langle h,w\rangle r_x-e\|h\|^2\le0.
\]
The difference between the two roots of this fixed quadratic is
\[
 \frac{2\sqrt{e^2\langle h,w\rangle^2
                 +e(1-e\|w\|^2)\|h\|^2}}{1-e\|w\|^2}
 \le \frac{2\sqrt e\,\|h\|}{1-e^2}.                            \tag{1}
\]
Hence this upper bounds the difference between any two row probabilities of \(A\). Cauchy--Schwarz in the discriminant was used before replacing \(\|w\|^2\) by \(e\). Taking the supremum over events will give a row total-variation diameter. There is no triangle inequality through the common tilted reference in (1).

An initial bound on \(\|h\|^2\) follows by setting \(b=\lambda(A)\), \(\delta=a-b=\int_A w\), and replacing \(A\) by its complement if necessary so that \(a\le1/2\), \(t=1-2a\ge0\). This changes \(h\) to \(-h\) but leaves both the norm and diameter invariant. Since \(|\delta|\le\sqrt{e\,b(1-b)}\le\sqrt e/2\) and \(\int_A F^2=a+\delta+\int_A w^2\),

\[
 \|h\|^2
 \le\frac{1+e}{4}+\frac{\sqrt e+e}{2}t-\frac{1-e}{4}t^2 .
\]
Completing the square gives
\[
 v(e)^2\le
 \frac{e(1+e+2e^{3/2})}{(1-e)(1-e^2)^2}.
\]
This verifies the initial proposed bound. The following sharper estimate uses the same information without losing the relation between \(\delta\) and the variance on the complementary event.

## 2. Exact uniform bound for the residual norm

**Lemma.** Under the assumptions above, for every event \(A\),
\[
             \|F(1_A-a)\|^2\le\frac{(1+e)^2}{4}.                \tag{2}
\]
This constant is optimal over unrestricted probability spaces and such \(F\) for \(0\le e<1\).

If \(a\) is zero or one, \(F\ge0\) implies \(h=0\) almost everywhere. At \(e=0\), \(F=1\) and the result follows from the variance of an indicator. Assume \(0<a\le1/2\) and \(0<e<1\); the other cases follow by complementing. In particular \(b\in(0,1)\). Put \(z=\int w^2\le e\), \(z_A=\int_A w^2\). The exact decomposition is
\[
 \|h\|^2=a^2(1+z)+t(a+\delta+z_A).
\]
Since the integral of \(w\) on the complement is \(-\delta\), Cauchy--Schwarz there gives \(z_A\le e-\delta^2/(1-b)\). Therefore
\[
 \|h\|^2\le a(1-a)+e(1-a)^2
      +t\left(\delta-\frac{\delta^2}{1-b}\right).               \tag{3}
\]
For \(\delta\ge0\), the last parentheses are
\(\delta(1-a)/(1-a+\delta)\), an increasing function of \(\delta\). For \(\delta<0\) they are nonpositive, and so are bounded by their value zero at \(\delta=0\).

The feasibility condition needed for the nonnegative \(\delta\) is obtained by applying Cauchy--Schwarz on both events:
\[
 \frac{\delta^2}{b}+\frac{\delta^2}{1-b}\le e,
 \qquad (1+e)\delta^2+et\delta\le e\,a(1-a).
\]
The nonnegative root \(\delta_{\max}\) of the equality lies strictly below \(a\). Inequality (3) is at most its value at \(\delta_{\max}\), also for \(\delta<0\) by the previous observation. This upper value is attained by a two-valued density on an abstract event of measure \(b=a-\delta_{\max}\): take \(F=a/b\) on the event and \(F=(1-a)/(1-b)\) outside. It has mean one and variance \(e\), and equality holds in (3).

It remains to bound the residual norm of this extremal two-valued density. Its squared residual is \(a^2(1-a)^2/[b(1-b)]\). Write

\[
 x=1-2b,\qquad s=\sqrt{1-x^2},\qquad
 \delta_{\max}=\sqrt e\,s/2,\qquad
 t=x-\sqrt e\,s .
\]
Since \(0<b\le a\le1/2\), both \(x,s\) are nonnegative. Now
\[
 1-t^2=s[(1-e)s+2\sqrt e\,x],
 \quad
 \|h\|^2=\frac{[(1-e)s+2\sqrt e\,x]^2}{4}
          \le\frac{(1-e)^2+4e}{4}=\frac{(1+e)^2}{4}.
\]
Here the last step is Cauchy--Schwarz and \(x^2+s^2=1\). It is attained in the abstract optimization by \(x=2\sqrt e/(1+e)\) and \(s=(1-e)/(1+e)\), giving \(t=\sqrt e\), hence an admissible \(a=(1-\sqrt e)/2\). This proves the asserted optimality of the **residual norm** bound. It does not assert that (1) is sharp for nonnegative row densities \(p_x\).

Combining (1) and (2) yields the improved diameter bound
\[
 \boxed{\quad v(e)\le\frac{\sqrt e}{1-e},
             \qquad v(e)^2\le\frac{e}{(1-e)^2} .\quad}           \tag{4}
\]
Of course a probability-row diameter is at most one. We use (4) only in the strict-contraction regime.

## 3. Both conditional directions and the N35 comparison

The actual ordinary Wilson return in N38g is important. With elementary symmetric electric Markov kernel \(D\) and spatial multiplication \(h_s\), the transfer is \(h_s D h_s\). For a queried adjacent slice, its two magnetic half-weights give the same reference probability \(\lambda\) of density proportional to \(h_s^2\). The first complementary crossing has the form \(F(y)\propto\int D(y,z)\pi(dz)\) for a positive measure independent of the row variable \(x\); if it ends at a pin there is a point measure. After normalizing its mean under \(\lambda\), symmetry of \(D\) makes this a convex mixture of the normalized electric rows \(p_z(y)=D(z,y)/\mu(z)\), where \(\mu(z)=\int D(z,y)\lambda(dy)\). The lower and upper variance test of N38g therefore ensures both \(F,p_x\) meet the present L2 assumptions. Reverse time has its own positive profile and the same uniform bound. This is the actual-return restriction, not an arbitrary magnetic or pin tilt.

If their two-direction diameters are at most \(v\), each conditional expectation contracts oscillation by at most \(v\). Composition \(K_1=L_1^*L_1\) then contracts oscillation by \(v^2\). In the finite compact graph with strictly positive continuous kernels it is a compact self-adjoint Markov operator; each nonzero eigenfunction has a continuous representative. Applying oscillation contraction to every nonconstant eigenfunction bounds its eigenvalue above by \(v^2\). Constants are preserved. Thus \(K_1\preceq v^2 I\) on centered functions in the actual marginal space. As \(K_2\) is positive and preserves constants, including an ancestor already equal to the early pin, the N35 one-stride comparison follows whenever

\[
 q\ge\frac{v^2}{1-v^2}\quad(v^2<1).
\]
Using (4), it is sufficient to require
\[
             q\ge \frac{e}{1-3e+e^2},
 \qquad e/(1-e)^2<1.                                           \tag{5}
\]
All these maps are increasing on the relevant interval. The argument uses both directions on their correct physical marginal spaces, and no change of period or unnormalized conditional kernel.

For \(q=1/2\), (4) requires \(3e\le(1-e)^2\), equivalently \(e\le(5-\sqrt{21})/2\). The convenient rational target
\[
                         e\le5/24                              \tag{6}
\]
gives \(v^2\le120/361<1/3\) (since \(360<361\)). There is strict margin at \(q=1/2\). This enlarges N38g's sufficient threshold \(1/8\).

### 3.1. Existing finite-graph consequences

* Three-face corner at the isotropic N38ja benchmark: the independently reviewed directed row cover yields \(e<1/8\). Equation (4) gives \(v^2<8/49\), so (5) needs only \(q\ge8/41<1/5\). Thus that exact same row certificate suffices for the one-stride comparison at \(q=1/5\). No new Gram evaluation is needed. Its original physical limitations remain.
* Two-face theta graph at the isotropic N41 benchmark: the existing paper bound yields \(e<581/5000=0.1162\). Equation (5) gives \(q<9/50=0.18\): equivalently
\(50(581/5000)<9(1-3(581/5000)+(581/5000)^2)\).
The left side is 5.81 and the right exceeds 5.98. Hence the comparison holds at \(q=9/50\), conditional on the existing N41 two-face bound and its proof status. This is the connected theta graph; it is separate from the six-face joint target.

### 3.2. A larger analytic magnetic interval

N38g has the earlier N38b purely electric bound
\(e_2\le0.044866443<9/200\) at temporal coupling \(11949/5000\).
Its Cauchy and variance inequalities give
\[
 \mu(x)\ge1-\sqrt{e_2(\int w_s^2\,dm-1)},\quad
 \operatorname{Var}_{\lambda_s}D(x,\cdot)\le e_2\|w_s\|_\infty .
\]
Here \(w_s=d\lambda_s/dm\), distinguished from the residual \(w=F-1\) used above. Use the positive Bessel-series bounds
\(1+s^2/8\le Z(s)\le e^{s^2/8}\). The three independent magnetic chords give
\[
 \|w_s\|_\infty\le
       \frac{\exp(3|s|)}{(1+s^2/8)^3},\qquad
 \log\int w_s^2\,dm\le 3s^2/4+3s^4/64 .
\]
The first right side is increasing for \(0\le |s|\le47/100\), by differentiation of its log; the second plainly is. At \(s=47/100\), the second bound is below \(168/1000\). The elementary exponential bound \(\exp(168/1000)-1<183/1000\) follows by summing the first three terms after the constant and charging the tail from degree four by \(x^4/[24(1-x/5)]<35/10^6\). Hence \(\mu(x)>909/1000\), since \((91/1000)^2>(9/200)(183/1000)\).

For the other bound, \(\exp(47/100)<1601/1000\) follows from the first five terms through degree four and the tail bound \(x^5/[120(1-x/6)]\). Its cube is below \(411/100\). Binomial expansion gives \((1+(47/100)^2/8)^3>217/200\), already using the quadratic term. Thus
\[
 e=\sup_x\frac{\operatorname{Var}_{\lambda_s}D(x,\cdot)}{\mu(x)^2}
 < \frac{(9/200)(411/100)}{(217/200)(909/1000)^2}
 < 5/24
 \qquad(|s|\le47/100).
\]
The last comparison is exactly
\(24(0.18495)=4.4388<4.482574425=5(1.085)(0.909)^2\).
The previous N38g rigorous interval \(|s|\le0.3\) can therefore be enlarged to \(|s|\le0.47\), conditional on the same N38b electric ceiling. Isotropic coverage of the three-face graph instead uses the independently verified full N38ja row cover.

## 4. Relaxed sufficient moment targets for N41 (16)

The physical common-color projection requires the five uniform open-corner moment bounds specified in N41 Section 6c. I retain its actual shared-frame mean \(u_C\), invariant and total row terms \(e_C^0,e_C\), and invariant and total frame residual terms \(w_C^0,w_C\). The exact upper of N41 (16), conditional on that ANOVA and shared-color derivation, is

\[
 \frac{(\sqrt{e_A^0}+\sqrt{u_Bw_A^0})^2
       +(\sqrt{e_B^0}+\sqrt{u_Aw_B^0})^2+(B+J)^2}
      {(1-\sqrt{u_Au_B})^2},
\quad
 B^2=e_A^0e_B^0+(e_A-e_A^0)(e_B-e_B^0)/3,
\quad
 J^2=w_A^0w_B^0+(w_A-w_A^0)(w_B-w_B^0)/3 .
\]

Here no open-corner channel has been removed; the factor \(1/3\) concerns the smallest nontrivial common-color representation in the projected product. Use the following common sufficient thresholds, for **each** of the two corners and every input:

\[
 e_C^0\le0.045,\quad e_C\le0.09,\quad
 w_C^0\le0.07,\quad w_C\le0.22,\quad u_C\le0.05 .                \tag{7}
\]
All decimals in this section are exact rational numbers. To improve the bound on \(B,J\), use both the total and invariant budgets, without independently maximizing the complementary budget. Cauchy--Schwarz gives
\[
 B^2\le\max_{0\le x\le e_0}\bigl[x^2+(e-x)^2/3\bigr]
 \le\max(e^2/3,e_0^2+(e-e_0)^2/3).
\]
Here \(e_0,e\) denote the common upper budgets in (7), not the row coefficient of the final joined graph. For each corner, the total budget can first be increased to \(e\) at fixed invariant term \(x\), since the complement is nonnegative; the endpoint maximum follows by convexity. The same proof with the \(w\) budgets applies to \(J^2\). In (7) this gives

\[
 B^2\le0.0027 <(0.052)^2,\quad
 J^2\le0.22^2/3<(0.128)^2
\]
(the other \(J^2\) endpoint is \(0.07^2+0.15^2/3=0.0124\)). Each axis term is less than \((0.213+0.060)^2=0.273^2\), since \(0.213^2>0.045\) and \(0.060^2>0.05(0.07)\). Hence the full joint row coefficient is strictly below

\[
 \frac{2(0.273)^2+(0.180)^2}{0.95^2}
     = \frac{0.181458}{0.9025}<\frac5{24};
 \qquad 24(0.181458)=4.354992<4.5125=5(0.9025).
\]

By (6) these revised targets suffice for the true-return one-stride N35 comparison at \(q=1/2\) on the two-corner connected graph. They are prospective targets for its directed moments, all under the actual magnetic law and all including the full rim coefficients. They have not been proved for the connected graph, and no failure of a sufficient target refutes the original angle. Existing lower obstructions against the earlier tiny \(u_C\) target are respected by the larger bound in (7).

## 5. Review priorities and scope

Request independent review of the quadratic diameter (1), the sharp residual optimization (2)--(3), and the actual ordinary-return two-direction implication (5). Audit the rational coupling interval and connected target inequalities separately. All are paper computations; no arithmetic program or measurement was run. In particular a smaller sufficient \(q\) at a fixed open finite corner does not establish a fixed-physical-stride cutoff-uniform sign, arbitrary lateral pins, spatial gluing, or any continuum spectral gap.

## 6. Asymmetric profile and row budgets

The event argument also distinguishes the profile variance \(s=\|F-1\|^2<1\) from a row budget \(b\) with \(\|p_x-1\|^2\le b\) and \(bs<1\). Replace \(e\) by \(s\) throughout the residual-norm lemma, and by \(b\) in the event quadratic. In (1) the denominator is then \(1-bs\). Consequently
\[
             v\le\frac{\sqrt b(1+s)}{1-bs}.
\]
If only \(s\le a<1\) is available, the right side increases in \(s\) and \(a\) can be substituted. The two budgets need not coincide when return profiles admit a stronger estimate than arbitrary electric rows.

A separate same-family reviewer found a short Hilbert-space proof of this asymmetric inequality. Let \(f=F-1\), \(s=\|f\|^2\), \(H=p_x/\langle F,p_x\rangle\), and \(u=H-\int H\). Then \(c=\int H=1-\langle f,u\rangle\) and \(\|u\|^2\le b c^2\). Set \(A=I-b f\otimes f\) on the centered space. Completing the square shows
\[
 \left\|u+\frac{b f}{1-bs}\right\|_A^2\le\frac{b}{1-bs}.
\]
For another row \(H'\) and its centered part \(u'\), let \(d=u-u'\). The difference \(H-H'=d-\langle f,d\rangle\) has squared L2 norm \(\|d\|^2+\langle f,d\rangle^2\). In the direction of \(f\), the ratio of this quadratic form to the \(A\)-form is \((1+s)/(1-bs)\); on the orthogonal complement it is one. Thus
\[
 \|H-H'\|
 \le\sqrt{\frac{1+s}{1-bs}}\|d\|_A
 \le\frac{2\sqrt{b(1+s)}}{1-bs}.
\]
The row densities are \(FH,FH'\), so the TV diameter is at most
\(\|F\|_2\|H-H'\|_2/2\), exactly the asymmetric bound above. The case \(s=0\) follows directly from the centered norm bound. The symmetric substitution \(s,b\le e\) again gives (4). This second proof is algebraically independent of the eventwise extremal argument and does not change any regulated-row or physical hypotheses.
