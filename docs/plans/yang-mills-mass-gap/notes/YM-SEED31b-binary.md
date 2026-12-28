# YM-SEED31b. Computing the Wilson derivative cost by binary splits

## Result

At the same cutoff, physical labels and skin order as SEED30, use a single finite binary tree on the remaining outer links. On each split the entire noisy observation integral for the Hessian can be done exactly. The answer (6) is a conditional mean of a squared matrix plus a positive multiple of a fourth power. Both depend only on the **two child laws**. The fourth power is of the change in the score across that split. The sum does not charge a fourth power of the whole terminal force.

This is an alternative observation scheme. It gives the same endpoint information, gradient energy and signed spatial moment for a given completed reading as any continuous Gaussian disclosure completing that reading. Its integrated Hessian cost can change. A deterministic quantization of the original links costs at most \(1/(2s^2)\) in total information for the choice in §1. Equations (9)–(12) give a finite sufficient test on the original family. This test does not limit the range of the conditional Wilson integrals.

## Labels

**Conjectured** pending independent review. **Source-claims** for the skin separation, Gaussian information identity and simultaneous divergence estimate in SEED18, SEED28 and SEED30. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED18-ibp SEED28-bochner SEED30-alternating \
         SEED30b-filter SEED31-likelihood
do
    git show 83253fb7f:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Finite output with one tail charge

Use the same Wilson law on the \(4s,8s,8s,8s\) torus, \(\bar Y=(B_Y,C(Y))\), m remaining Y links U, complete \(R_i\) for \(H\le i\le D-1\) and final \(\bar X=(B_X,A(X))\) as in SEED30 §1. Keep \(2\le H\le D-3\) and \(D=\lceil3s/4\rceil-\lfloor s/4\rfloor\). Let J be a finite partition reading of U with chord diameter at most \(\delta\) on each link in a cell. If \(m=0\) all costs vanish. Otherwise
\[
 I(\bar X;Y\mid\bar Y)
    \le I(\bar X;J\mid\bar Y)+(6\beta m\delta)^2/2 .               \tag{1}
\]
Indeed for two complete Y values in the same cell at fixed \(\bar Y\), compare the laws of all complementary links. Their log unnormalized weights differ by at most \(a=6\beta m\delta\) pointwise, by telescoping the products and counting six faces per link. A log change f in \([-a,a]\) gives a relative entropy \(\log E e^f-E f\le a^2/2\). This follows by integrating the second derivative along the exponential tilt, a variance bounded by \(a^2\). Use data processing to \(\bar X\) and convexity in the second law to compare with the true cell mixture. This proves (1) even for cells clipped by the exact label C.

For example split every real quaternion coordinate in \([-1,1]\) into \(2^l\) equal subintervals with fixed endpoint convention, where
\[
                l=\left\lceil\log_2\max(2,24\beta m s)\right\rceil.
\]
Then \(\delta\le4\cdot2^{-l}\) and the last term of (1) is at most \(1/(2s^2)\). The list uses at most \(4ml\) bits. This error is paid once at the final reading. We will use the exact predictors of J at all intermediate widths. We do not transfer their derivatives from predictors of U by an entropy approximation.

### 2. One common tree

Use any deterministic full binary decision tree with leaves the values of J. Write a for an internal node, \(E_a\) for the event of arrival, and \(B_a\in\{0,1\}\) for the child choice. This B is a single bit. The initial node data are \(\bar Y,E_a\). For brevity
\(E^a f=E[\mathbf1_{E_a}f]\)
includes the true arrival probability. The tree and all splits are the same on all skins. They read only Y, without access to hidden fields or to an interior skin.

At a fixed node introduce an independent scalar Brownian channel
\(O_t=t B_a+W_t^0\)
and reveal this bit to completion. The next node starts with the exact previous choices, with fresh independent noise. For the current node use \(\mathcal D_t=(\bar Y,E_a,O_{[0,t]})\), the corresponding conditional mean \(\mu_t=E[B_a\mid\mathcal D_t]\), variance \(\sigma_t^2=\mu_t(1-\mu_t)\), and
\[
    x_{i,t}=E[B_a\mid R_i,\mathcal D_t],\qquad
    F_{i,t}=(x_{i,t}-\mu_t)/\sigma_t,\qquad
    [z]_a=\tfrac12\int_0^\infty E^a[\sigma_t^2 z]\,dt .
\]
Use zero on deterministic histories. The sufficient statistic is the endpoint \(O_t\), with likelihood ratio \(\exp(O_t-t/2)\) for bit one versus zero. As in SEED18 (2), applied conditionally at the node,
\[
 W_{i,a}=[|F_{i,t}|^2]_a
       =E^a\!\left[h(\mu_0)-h(x_{i,0})\right],\qquad
 \widehat W_i=\sum_a W_{i,a}=I(R_i;J\mid\bar Y),                     \tag{2}
\]
with \(h(x)=-x\log x-(1-x)\log(1-x)\). One can also derive the first equality by integrating the entropy drift for each posterior. Since the innovation quadratic variation of a posterior x is \(x^2(1-x)^2dt\), the entropy drift is \(-x(1-x)dt/2\). At completion the entropy is zero. Subtract the two identities using total variance. The last equality in (2) is the chain rule. All node formulas use the same experiment at every i for that node.

### 3. The conditional derivatives at one split

Fix i and the event of arrival. Write \(p=x_{i,0}\), \(v(x)=x(1-x)\). All derivatives are on the SEED30 tangential core of \(R_i\) with its product round metric. Use
\[
       d=\nabla_i\log(p/(1-p)),\qquad B=\nabla_i^2\log(p/(1-p)).
\]
Here B without a node subscript denotes a Hessian. For a fixed early reading the branch weights are integrals over fixed sets in the remaining variables. The Wilson density is positive and smooth in the core. A null branch under the conditional Haar reference remains null for every \(R_i\) and may be dropped. Otherwise both weights are positive. Their log derivatives and log Hessians are uniformly bounded at fixed geometry and coupling by the raw force, its derivative and its squared norm, even if the event is rare.

Use the outward force \(K^+\), the costs \(c_e\) of the positive or negative facet's outward faces, and the two conditional expectations \(E_j\) given \(R_i,\bar Y,E_a,B_a=j\), for \(j=0,1\). Let \(\Sigma_j=\operatorname{Cov}_j(K^+)\). By (1) of SEED31 or direct differentiation,
\[
       d=E_1 K^+-E_0 K^+,\qquad
       B=\Sigma_1-\Sigma_0+
           \beta\,\operatorname{diag}_e\{(E_1-E_0)c_e\,I_3\}.        \tag{3}
\]
The inward law at fixed R cancels, as do the parallel forces. No measure of the complementary links has been changed. Write x for \(x_{i,t}\). Its log odds are the initial log odds plus \(O_t-t/2\), the latter fixed under differentiation. Therefore
\[
 \sigma_t\nabla_i F_{i,t}=v(x)d,\qquad
 \sigma_t\nabla_i^2 F_{i,t}=v(x)\{B+(1-2x)dd^*\}.                    \tag{4}
\]

### 4. Exact cost including the change of the quadratic variation

Given \(R_i,\bar Y,E_a\), the posterior x is a bounded continuous martingale starting at p with \(dx=v(x)dI_t\) for its own innovation. It converges to \(B_a\). For any bounded continuous f on the unit interval,
\[
 \begin{split}
 E\!\left[\int_0^\infty f(x)v(x)^2dt\mid R_i,\bar Y,E_a\right]
        &=v(p)\int_0^1 f(y)\,d\lambda_p(y),\\
 d\lambda_p(y)&=\frac{2\min(p,y)(1-\max(p,y))}{v(p)}dy .
 \end{split}                                                       \tag{5}
\]
Indeed the right side solves \(-g''=2f\) in p with zero endpoint values. Apply Itô to \(g(x)\) and pass to completion. The case \(f=1\) gives the integrable total quadratic variation and shows \(\lambda_p\) is a probability measure. It has moments
\[
       \int y^l d\lambda_p=\frac{2(1+p+\cdots+p^l)}{(l+1)(l+2)}
                      \quad(l\text{ a nonnegative integer}).
\]
In particular the mean of \(1-2y\) is \((1-2p)/3\) and its variance is \(2(1-p+p^2)/9\).

Put \(A_{i,a}=[|\nabla_i F|^2]_a,\ H_{i,a}=[|\nabla_i^2 F|^2]_a\), and let \(P_{i,a}\) denote the signed parallel contribution as in SEED30 (5), using \(L_i^\parallel\) for that face Hessian sum. Equations (4)–(5) give
\[
 \boxed{\begin{split}
 2 A_{i,a}&=E^a[v(p)|d|^2],\\
 2 P_{i,a}&=E^a[v(p)\langle d,L_i^\parallel d\rangle],\\
 2 H_{i,a}&=E^a\!\left[v(p)\left\{
      \left\|B+\frac{1-2p}{3}dd^*\right\|_{\rm HS}^2+
                   \frac{2(1-p+p^2)}9 |d|^4\right\}\right].
 \end{split}}                                                       \tag{6}
\]
Only the true pinned probabilities and two child laws remain. For example a balanced split gives conditional cost \(\|B\|^2+|d|^4/6\) inside braces, even for \(B=0\) at that point. Using \(1-2p\) in the square in place of its occupation average, or dropping the final positive term, would change the integral. As a check on compensation, the Hessian of the terminal log probability of a child j is
\((j-p)B-v(p)dd^*\), and the accumulated matrix in SEED30b (9) is \(dd^*\int_0^\infty v(x)^2dt\). Adding them produces a martingale with noise coefficient \(v(x)\{B+(1-2x)dd^*\}\), in agreement with (6).

Write \(N^J=E[K^+\mid R_i,\bar Y,J]-E[K^+\mid R_i,\bar Y]\). The successive changes of the conditional force mean on the binary tree are \((B_a-p)d\) at the visited nodes. Orthogonality holds also after insertion of any bounded matrix depending only on \(R_i,\bar Y\). Therefore
\[
   \sum_a 2 A_{i,a}=E|N^J|^2,\qquad
   \sum_a 2 P_{i,a}=E\langle N^J,L_i^\parallel N^J\rangle .          \tag{7}
\]
It also holds with the spatial matrix polynomial of SEED30b. In contrast the last line of (6) involves the chosen splits. The occupation identity applies to other continuous disclosures of a single binary variable if the posterior is a continuous martingale ending at the bit and one integrates against its quadratic variation. Equation (4) additionally uses the likelihood ratio being independent of the core argument.

### 5. Regional tests and a finite optimization

By (6), the aggregate Hessian on any selected subset of nodes is at least
\(\sum_a E^a[v(p)|d|^4]/12\) on that subset. Thus for the filtered small-Hessian premise \(\sum_a H_{i,a}\le\beta\sum_a A_{i,a}/4\), a necessary condition when the denominator is positive is
\[
       \frac{\sum_a E^a[v(p)|d|^4]}{\sum_a E^a[v(p)|d|^2]}
                                          \le\frac32\beta .          \tag{8}
\]
This is an obstruction to that particular premise if large changes dominate the force-weighted split law. It gives no lower bound on the best divergence test.

Use the same weights \(w_j=((j+1)/s)^{3/2}\) for \(H\le j\le D-2\), zero otherwise, and \(b_i=w_i+w_{i-1}\). SEED30 applies separately at each node using (2)–(4). In the full divergence calculation the new pins depend only on Y and external noise. In particular the conditional law on the union of the cores still uses the original Wilson action. At fixed node the same complete-skin separation gives the orthogonality in SEED30 (1). No orthogonality between experiments at different nodes is needed. Define
\[
 \begin{split}
    B_{i,a}^{\rm cost}
       &=H_{i,a}+2A_{i,a}+\beta(4A_{i,a}+P_{i,a}),\\
    \mathcal J_{\rm tree}
       &=\sum_a\sum_{i=H}^{D-1} b_i^2 A_{i,a}^2/B_{i,a}^{\rm cost},\\
    \widehat{\mathcal R}
       &=\sum_{j=H}^{D-2}\frac{(j+1)^3-j^3}{s^3}\widehat W_j .
 \end{split}                                                       \tag{9}
\]
The costs are nonnegative by SEED30 (4). Use zero at zero denominator. The same completion of the square, separately for every node and with zero end weights off the range, gives
\[
 \sum_{j=H}^{D-2} w_j^2(\widehat W_j-\widehat W_{j+1})
                       \ge\mathcal J_{\rm tree}.
\]
Allowing separate coefficients at each node can only improve this lower bound compared with pooling costs before optimizing, by Cauchy. Summation by parts and (1) yield
\[
 \boxed{\displaystyle
 I(\bar X;Y\mid\bar Y)\le\frac1{2s^2}
  +\left(\frac{s}{D-1}\right)^3
      \{(H/s)^3\widehat W_H+\widehat{\mathcal R}-\mathcal J_{\rm tree}\}.}  \tag{10}
\]
Here use the specified quantizer. The initial term is no larger than for the full Y reading by data processing, so the SEED18 §5 assumptions suffice. A sufficient relative condition at interior indices with \(W_{i,a}>0\) is
\[
  A_{i,a}/\beta\ge4 W_{i,a}/i,\qquad
  P_{i,a}/A_{i,a}+(H_{i,a}+2A_{i,a})/(\beta A_{i,a})\le4/3 .       \tag{11}
\]
This follows from SEED30 (11). It suffices more generally to have
\[
                   (\widehat{\mathcal R}-\mathcal J_{\rm tree})_+=o(1).
                                                                    \tag{12}
\]
Changing the tree can improve \(\mathcal J_{\rm tree}\) with \(\widehat{\mathcal R}\) fixed. For a proposed set S of leaf labels and a nontrivial partition \(S=S_0\sqcup S_1\), use \(E_a=\{J\in S\}\), \(B_a=\mathbf1_{\{J\in S_1\}}\) there. Write \(g(S_0,S_1)\) for the single-node contribution in (9), summed over i and including arrival probability. It depends only on this split, because knowing all the previous choices leading to S conveys exactly that event. Thus the best value among deterministic trees on the same labels is given by the finite recursion
\[
   G(\{j\})=0,\qquad
   G(S)=\max_{S=S_0\sqcup S_1}
             \{g(S_0,S_1)+G(S_0)+G(S_1)\}.                         \tag{13}
\]
This follows by maximizing the two disjoint subtrees separately. The whole sum over skins is formed **before** selecting a split. Optimizing a different tree at every skin would invalidate the alternating argument. The recursion can be enormous even when the bit depth of the original quantizer is modest.

### 6. A larger scalar trial space on the same nodes

There is a way to optimize the cost inside a split while preserving (2). At a given node and skin take a deterministic polynomial q and use the field
\(q(x)\nabla_i F_{i,t}\)
in the simultaneous divergence. Its derivative is the Hessian of a scalar function of x, since \(\sigma_t\) is fixed under core derivatives. Specifically it is
\[
        \frac{v(x)}{\sigma_t}
              \{q(x)B+[(1-2x)q(x)+v(x)q'(x)]dd^*\}.
\]
This pays for the change in q when the links move. Define
\[
 \begin{split}
  c(q)&=\tfrac12 E^a\!\left[v(p)|d|^2\int q\,d\lambda_p\right],\\
  k(q)&=\tfrac12 E^a\!\left[v(p)\int\!
  \left\{\|q B+(v q)'dd^*\|^2+
     q^2\big((2+4\beta)|d|^2+\beta\langle d,L_i^\parallel d\rangle\big)
  \right\}\,d\lambda_p\right].
 \end{split}                                                       \tag{14}
\]
Inside the integrals q and \((v q)'\) are evaluated at the integration variable. By (5) these are the pairing and the upper cost in SEED30 (4). They are finite at fixed degree. Although the field has a factor \(1/\sigma_t\), its value and derivative after multiplication by \(\sigma_t\) are bounded by a constant times \(v(x)\) at each fixed geometry, and (5) gives square integrability.

In the summand of (9) replace \(A_{i,a}^2/B_{i,a}^{\rm cost}\) by \(\sup c(q)^2/k(q)\) over a fixed finite degree bound. The optimum is \(c^*K^\dagger c\) in coefficient coordinates, where K is the symmetric matrix of the form k and the dagger inverts on its range. Indeed K is positive semidefinite by (4) of SEED30 and its null space annihilates the pairing by the same integration by parts. The moment formula after (5) integrates all the polynomials analytically. Constants are included. The tree recursion still applies because the choice is deterministic at the given split and skin.

As an algebraic check consider the scalar coefficients at \(p=1/2,\ B=0,\ d\ne0\) with a fixed nonnegative value of \((2+4\beta)|d|^2+\beta\langle d,L_i^\parallel d\rangle\). Set \(r=1-2y,\ q=1+\eta r^2\). Under \(\lambda_{1/2}\) the moments of \(r^2,r^4\) are \(1/6,1/15\), respectively. The first derivative in \(\eta\) of the factor \((\int q)^2\) equals that of \(\int q^2\) at zero. In contrast \((v q)'=r(1-\eta+2\eta r^2)\) gives derivative \(-1/15\) for its integrated square at zero. Thus a small positive \(\eta\) improves the scalar quotient in this example. This checks the derivative and the scope of the simple floor (8). It is a pointwise algebra example. The actual quotient uses the expectation in (14) before optimization.

## Not done / not checked

**GAP:** Neither (11) nor (12) has been established in the running Wilson law. The finite number of tree nodes does not bound their integrated costs. The charge in (1) controls information only. The procedure changes the observation history explicitly and does not assert any particular relation between the Hessian in (6) and the cost of simultaneous raw observation in SEED31. At fixed physical size \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), take the cutoff first at fixed issued outer index and then the same outer returns. Other terms of the first mask, the other masks and the continuum gap remain open. The separate Poisson trial retains its own incoming price.

## Resume here

For a proposed order compare \(\Sigma_1-\Sigma_0\) in (3) with \(dd^*\) at the same split. The negative cross term is available only with its actual sign. A useful test must also bound the aggregate of the fourth powers or lower the cost with (14). Any claim based on a few branches needs a bound for the omitted mass in (12).
