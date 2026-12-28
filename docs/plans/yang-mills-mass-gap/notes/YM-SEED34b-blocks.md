# YM-SEED34b. Grouping the response of the other holes

## Result

For the same information left after l complete dyadic levels, one can charge the induced change of the other holes to the information itself. The multiplier in (8) is proportional to
\(\beta\delta_l^2\Lambda\lceil\log_2 m\rceil^2\)
for m late links. Here \(\Lambda\) prices a conditional exponential moment of the Wilson score on blocks of links. A signed error is allowed and uses just the directions selected by the actual predictions. The estimate applies before the physical label subtraction.

A uniform upper Hessian bound for specified marginal log partition functions implies this moment test. Section 4 derives the reduction with the actual SU(2) action. Section 5 verifies the input on a Gaussian control, including the restriction to cells. No corresponding uniform Wilson Hessian bound is assumed as fact.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry, face moment and score comparison of SEED32–34. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED32-dyadic SEED33-local SEED33b-staples SEED34-score
do
    git show f0b4ff54e:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A chain inside one fixed resolution

Use the ordinary periodic Wilson law, torus and ordered Y links of SEED32 §1. Let T be a reading of the complement of Y, in particular \(T=\bar X\). Keep the initial \(B_Y\), the vector U of m late links and the complete levels \(J_l\) with \(l\ge1\). For \(m=0\) all tail costs vanish. Otherwise set
\[
 \mathscr H_0=(B_Y,J_l),\qquad
 \mathscr H_j=(\mathscr H_0,U_1,\ldots,U_j),\qquad
 \delta=\delta_l=4\cdot2^{-l},\qquad \alpha=\beta\delta^2.
\]
We use sigma fields and the data generating them interchangeably. The information in question is
\[
 I_l= I(T;U\mid\mathscr H_0)
     =\sum_{j=1}^m I(T;U_j\mid\mathscr H_{j-1}).
                                                                    \tag{1}
\]
This chain completes links inside their existing cells. It changes no initial reading and serves only to estimate the aggregate tail. The bit order for the earlier information and for any separate binary derivative test stays fixed.

Use the SEED34 tangent score \(X_j=\sqrt\beta\,\Pi_{U_j}S_j\), its projection \(g_j=E[X_j\mid Y]\), and the full-pin contrast \(Z_j=E[X_j\mid T,Y]-g_j\). Define
\[
 \begin{split}
 M_j&= E[g_j\mid T,\mathscr H_j]-E[g_j\mid\mathscr H_j],\\
 D_j&= E[Z_j\mid T,\mathscr H_j]+M_j,\qquad
 \mathcal F=E\sum_j|Z_j|^2,\quad \mathcal M=E\sum_j|M_j|^2 .
 \end{split}
\]
All scores use the ambient four components per link and the Euclidean square sum. By SEED34 (6) or (7), conditional Jensen and the triangle inequality in the direct sum,
\[
 \sqrt{I_l}\le \sqrt{B\alpha}\big(\sqrt{\mathcal F}
                              +\sqrt{\mathcal M}\big)+\sqrt{\mathcal E}.
                                                                    \tag{2}
\]
Either take \(B=K e^{18\beta\delta},\ \mathcal E=0\), or for \(\alpha\le1\) take
\(B=8K,\ \mathcal E=C_0m\alpha e^{-c_0/\alpha}\)
with the constants there. Indeed each current link has only its own cell constraint after conditioning on all other links. Each scheduled incidence still averages against the original law. Conditioning on the physical label C at this step could change the admissible product of cells.

### 2. The right halves pay once per level

Pad the list by deterministic dummies with zero scores to length \(n=2^d\), \(d=\lceil\log_2 m\rceil\). Continue the filtration constantly. For every nonsingleton block A in the balanced binary partition of \((0,n]\) write
\[
 A=(a,b],\quad h=(a+b)/2,\qquad L=(a,h],\quad R=(h,b].
\]
Define the block increment and its transmitted part by
\[
 \begin{split}
 V_A&=E[g_L\mid\mathscr H_b]-E[g_L\mid\mathscr H_h],\\
 R_A&=E[V_A\mid T,\mathscr H_h],\qquad
 J_A=I(T;U_R\mid\mathscr H_h).
 \end{split}                                                       \tag{3}
\]
The score vector \(g_L\) contains just the entries in L. All links where it is evaluated have been fixed by \(\mathscr H_h\). In particular \(R_A\) has components tangent at those fixed arguments.

For a given j the right siblings at the splits with \(j\in L\) partition \((j,n]\). Summing the corresponding increments gives \(g_j-E[g_j\mid\mathscr H_j]\) exactly. Thus by the tower property
\[
      M_j=\sum_{A:\ j\in L} E[(R_A)_j\mid T,\mathscr H_j].
\]
For each level k of splits the left halves are disjoint, and the right halves are disjoint. Consequently
\[
 \sqrt{\mathcal M}
   \le\sum_{k=1}^d\left(\sum_{A\text{ at }k} E|R_A|^2\right)^{1/2},
       \qquad \sum_{A\text{ at }k} J_A\le I_l.                     \tag{4}
\]
The first inequality uses Jensen within a level and Minkowski across levels. For the second, each \(J_A\) equals the sum of (1) over the corresponding right half, with the **same** earlier data for every summand. No independence of the increments after reading T is used.

### 3. A signed exponential moment test

At fixed \(\mathscr H_h\) let
\[
       L_A(v)=\log E[\exp(v\cdot V_A)\mid\mathscr H_h].
\]
This function uses the original right-half law without T. Evaluate it after selecting \(v_A=R_A/\Lambda\) from \((T,\mathscr H_h)\), where \(\Lambda>0\). Set
\[
 \Delta_A= E\left[L_A(v_A)-\tfrac12\Lambda|v_A|^2\right],
       \qquad \Delta=\left(\sum_A\Delta_A\right)_+ .              \tag{5}
\]
In particular the conditional average in \(L_A\) integrates a new right-half argument with v held fixed. Substituting a random v inside an expectation under the original joint law with T would change the test.

Write P for the right-half law at \(\mathscr H_h\), Q for that law with T also fixed and \(P_v\) for the exponential tilt of P by \(v\cdot V_A\). Then
\[
 J_A-E D(Q\Vert P_{v_A})
       = E[v_A\cdot R_A-L_A(v_A)]
       = \frac{E|R_A|^2}{2\Lambda}-\Delta_A .                      \tag{6}
\]
All the entropies are finite at the fixed cutoff by positivity and boundedness of the Wilson weights, using the actual conditional cell references. Equations (4) and (6) give
\[
 \mathcal M\le 2\Lambda d\left(d I_l+\sum_A\Delta_A\right),\qquad
 \sqrt{\mathcal M}\le\sqrt{2\Lambda}\,d\sqrt{I_l}
                          +\sqrt{2\Lambda d\Delta}.                 \tag{7}
\]
For \(u=\sqrt{2B\alpha\Lambda}\,d<1\) we obtain
\[
 \boxed{\displaystyle
 \sqrt{I_l}\le
 \frac{\sqrt{B\alpha\mathcal F}
          +\sqrt{2 B\alpha\Lambda d\Delta}+\sqrt{\mathcal E}}{1-u}.} \tag{8}
\]
If \(m=1\) there are no blocks and \(M_1=0\). If \(L_A(v)\le\Lambda|v|^2/2\) in all directions for every block almost surely, one may set \(\Delta=0\). More generally, for such bounds with \(\Lambda_k\) varying by level, (4) gives
\(\sqrt{\mathcal M}\le \sqrt{2 I_l}\sum_k\sqrt{\Lambda_k}\).
The unconditional estimate from \(|g_j|\le6\sqrt\beta\) alone gives \(\Lambda_k=36\beta |L|\) by the bounded-range moment bound on the centered conditional expectation in (3). Indeed a unit projection before centering ranges over an interval of length at most \(12\sqrt{\beta |L|}\), and the tilt variance is bounded by one quarter of the squared range. This simple bound still gives a squared sum of order \(\beta m\).

### 4. What the Wilson law must supply

The following comparison converts (5) into a test on partially fixed Wilson integrals. Fix \(\mathscr H_h\). Regard the actual links in L as free **arguments** x of a partition function \(Z_H(x)\) while keeping the other fixed links unchanged. Integrate the Wilson weight over the entire complement \(\Xi\) and the still unknown late links restricted to their current cells. Drop the fixed-argument indicators for L in this definition, including if the displaced arguments would leave their bins. No other bins move. No target is fixed in this integral.

For \(v\) tangent at x, let \(x_t=\operatorname{Exp}_x(t v/\sqrt\beta)\) componentwise on the unit spheres. Write
\[
       P_A(v)=\log Z_H(x_1)-\log Z_H(x)
                              -v\cdot E[X_L\mid\mathscr H_h].
\]
The last term is exactly the directional derivative at zero. We claim
\[
                   L_A(v)\le 12|v|^2+P_A(v).                      \tag{9}
\]
In (3) we may use \(X_L\) in place of \(g_L\) by the tower property. Thus by conditional Jensen the centered log moment of \(X_L\) dominates \(L_A(v)\). At fixed hidden variables let W denote the Wilson weight. The first derivative of \(\log W(x_t)\) at zero is \(v\cdot X_L\). Each differentiated unit link or inverse on a face has speed \(|v_j|/\sqrt\beta\) and acceleration of norm \(|v_j|^2/\beta\). The second derivative of the log weight contributed by that face is bounded in magnitude by
\((\sum_{j\in f\cap L}|v_j|)^2\le4\sum_{j\in f\cap L}|v_j|^2\).
Count six faces per link. Thus
\(v\cdot X_L\le \log[W(x_1)/W(x)]+12|v|^2\).
Exponentiate, average at the original partial pins and center. This proves (9) for arbitrary displacements.

In particular one can replace \(\Delta\) in (8) by
\[
      \left(\sum_A E\left[P_A(v_A)
                     -\tfrac12(\Lambda-24)|v_A|^2\right]\right)_+ . \tag{10}
\]
This is a test only along the chosen displacements, with the original distribution of T and of the fixed links. One sufficient condition for zero price in (10) is
\[
       \operatorname{Hess}_L\log Z_H\preceq C_1\beta I
                  \quad\text{along the segments},\qquad
       \Lambda=24+C_1,\quad C_1\ge0.                              \tag{11}
\]
Indeed the second derivative in t is then at most \(C_1|v_A|^2\). Alternatively at each point on a segment one has exactly
\[
  \operatorname{Hess}_L\log Z_H
     = E_x[\operatorname{Hess}_L\log W]
              +\operatorname{Cov}_x(\nabla_L\log W).               \tag{12}
\]
Here \(E_x\) integrates with the stated cell restrictions at the indicated pins. The score covariance has a **positive** sign. The first term has operator norm at most \(24\beta\) by the face argument. A dimension-free upper bound of order \(\beta\) on the second term would suffice. Locality of the bare Hessian gives no such estimate by itself. The condition (11) involves a marginal with all the other holes present. Convexity of one link at fixed staples would leave the covariance in (12) unpaid.

### 5. A Gaussian check on the block input

Use real coordinates for the control, with a nonsingular Gaussian law for U after any initial exact pins. Write its precision as P with \(0\prec P\preceq C_2\beta I\), and let \(\mu\) be its mean. Allow a product of interval bins for the resolution reading. The full marginal score is \(g=-P(U-\mu)/\sqrt\beta\) before restricting to bins. This is the Gaussian counterpart of \(g_L=\beta^{-1/2}\nabla_L\log p(Y)\) with Haar as reference in the Wilson calculation. Only (3)–(7) and the moment input are being tested here.

Given \(\mathscr H_h\), let F index all remaining coordinates. The conditional law on F is a Gaussian of precision \(P_{FF}\) restricted to its box. The log moment of any centered linear statistic on this box is at most the untruncated variance of that statistic divided by two, at unit tilt. To see this, tilt by t times a linear statistic \(b\cdot U_F\) and complete the square. Apart from the unrestricted linear and quadratic terms, the log normalizer acquires the logarithm of the probability of the box at a mean translated by \(t P_{FF}^{-1}b\). This last function is concave in t. Subtracting its tangent at zero proves the assertion.

For completeness the probability is log concave because the restricted Gaussian density is jointly log concave in the integration variables and the translating parameter. To integrate out one coordinate, compare any two positive slice integrals \(a_0,a_1\) and transport their normalized one-dimensional densities by the increasing quantile map y. For \(0<\theta<1\), change variables in the intermediate slice by \(x\mapsto(1-\theta)x+\theta y(x)\). The Jacobian is at least \(y'(x)^\theta\). Joint log concavity bounds the intermediate density below by the geometric interpolation of the two endpoint densities evaluated at x and \(y(x)\). Since \(y'\) equals the ratio of their normalized densities, integration gives at least \(a_0^{1-\theta}a_1^\theta\). The common interval interiors have positive densities, so the change of variables holds there. Zero slices give the trivial bound. Iterate over the box.

Applying conditional Jensen to (3) and this bound to \(v\cdot g_L\) gives
\[
 L_A(v)\le \frac1{2\beta}
      v^\top P_{LF}P_{FF}^{-1}P_{FL}v
        \le\frac1{2\beta}v^\top P_{LL}v
        \le\frac{C_2}2|v|^2.                                     \tag{13}
\]
The middle step is the Schur complement on \(L\cup F\). The bound persists with arbitrarily small minimum precision eigenvalue. Thus this moment input alone cannot exclude soft Gaussian modes. Their full score and their coarse information still matter.

### 6. Scale and subtraction

At \(m\to\infty\) take \(B=8K,\ \Lambda\) bounded above by a fixed constant, and \(\alpha\le c_2/(1+d)^2\) with \(c_2>0\) sufficiently small for \(u\le1/2\) and \(\alpha\le1\). Then \(m\alpha e^{-c_0/\alpha}=o(1)\). Under
\[
              \alpha\mathcal F=o(1),\qquad
                   \alpha\Lambda d\Delta=o(1),                   \tag{14}
\]
(8) makes the whole tail \(o(1)\). Thus the conditional test can work with
\(\delta_l\) of order \(1/(\sqrt\beta\,\log m)\) where this is small, compared with the sufficient \(o(1/\sqrt{\beta m})\) from the full-complement estimate. The former requires both inputs (14). For an absolute information budget \(\eta>0\), the finite test is that the numerator of (8) be at most \((1-u)\sqrt\eta\).

The total middle term at \(T=\bar X\) is still
\[
       I(T;Y\mid\bar Y)= I(T;J_l\mid B_Y)
                  -I(T;C\mid B_Y)+ I_l .                         \tag{15}
\]
This uses the label once, without differentiating through its boundary. Keep the entire signed combination even if the first two terms alone are negative. Use the same physical width \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), first taking the cutoff at fixed issued outer index and then the same outer returns.

## Not done / not checked

**GAP:** The signed excess in (5) or (10) and the full contrast cost in (14) need actual Wilson estimates. The Gaussian bound (13) supplies neither estimate for Wilson. The coarser information in (15), the other SEED16 (15) terms, and the continuum gap are open.

## Resume here

The Jensen step in (9) pays for all the hidden score fluctuations even if revealing R explains very few. Compare the log partition change with the corresponding change after the right links are also fixed. Their difference is the log conditional likelihood ratio of the new right law. Its second derivative subtracts the two posterior covariances. Check that subtraction under the same target tilt as (6) before estimating either covariance in absolute value.
