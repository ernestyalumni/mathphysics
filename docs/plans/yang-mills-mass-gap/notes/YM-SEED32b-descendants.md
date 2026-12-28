# YM-SEED32b. Force and Hessian bounds for all finer dyadic splits

## Result

Let \(a=m\beta\delta_l^2\) be the scale in SEED32, and \(n_i\) the number of core links on an interior skin. For sufficiently small a and \(\beta\ge1\), sum the actual binary derivative costs in SEED31b over all descendants of level l, to any finer level. With absolute constants they satisfy
\[
        A_i^{>} /\beta\le C n_i a,\qquad
        \sum_{\rm fine}|P_{i,u}|/\beta\le16 A_i^{>}/\beta,\qquad
        H_i^{>} /\beta^2\le C n_i^2 a .
\]
There is no price per level and no minimum cell probability in these bounds. The stronger version (12) keeps covariance operator norms under the true parent law. The information charge in SEED32 already allows all these splits to be omitted at \(a=o(1)\). The absolute derivative estimates here have a different use. They bound the cost of retaining fine splits in a pooled test, or the derivative error while passing through an increasing sequence of finite trees. At the crude geometric price, \(s^7a=o(1)\) suffices for this latter weighted cost to vanish.

The earlier nodes are still required in SEED32 (7). Nothing here asserts small cost at the first branching scales.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED29–32. The PI supplied the centered split feature. Parallel same-family derivations contributed the likelihood moments and martingale fourth-power identity. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED29-parallel SEED30-alternating SEED31-likelihood \
         SEED31b-binary SEED32-dyadic
do
    git show a6e48ebea:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. One complement and one product reference

Use the original periodic SU(2) Wilson law, Y wall and stem prefix \(B_Y\), m remaining unit quaternions U, label \(C(Y)\), complement \(\Xi\) and bit order of SEED32. Take \(m>0\). The empty case has zero costs. Fix a skin \(R_i\), \(H\le i\le D-1,\ H\ge2\), in the range of SEED30. Fix the initial data
\[
                        \mathcal B=(R_i,B_Y,J_l)
\]
**before** including C. We will account for C at the beginning of the subtree. Let \(\mu\) denote the conditional law of \(\Xi\) at this root, including the fixed reading \(R_i\), and \(\lambda\) the product of the normalized one-link Haar restrictions to the specified dyadic cells. Put \(\delta=\delta_l\). For \(\Xi=x\) let \(h_x\) denote the density of U against \(\lambda\). With the mixed density p and the posterior ratio r,
\[
 p(u)=\int h_x(u)\,\mu(dx),\qquad
 r(x,u)=h_x(u)/p(u),\qquad
       P(d x\mid\mathcal B,U=u)=r(x,u)\,\mu(dx).                    \tag{1}
\]
Here x is sampled from the true root marginal. In particular it has not been sampled by drawing all late links independently. Write \(\mathbb E_\times\) for true root average followed by \(\mu(dx)\lambda(du)\). The conditional product of the two actual marginals introduces the additional factor \(p(u)\).

### 2. Likelihood moments on the actual root law

For \(0<a=m\beta\delta^2\le1/40000\) we claim
\[
      \mathbb E_\times\,p(u)|r(x,u)-1|^q\le C_q a^{q/2},
                         \qquad q=2,4,8 .                          \tag{2}
\]
All constants below are independent of the geometry, position and initial reading after the stated averages. The bound is **not** a uniform assertion at each fixed root.

At fixed root and x let \(D_x\) be the sum over late links of squared coordinate oscillations of \(\log h_x\) on the whole product cell. In contrast to the single-link comparison in SEED32, the other entries of any face here may have varied within their cells. Against any representative \(u_*\) in the product cell the two face products compared in one coordinate are within \(\delta\) of one another and within \(4\delta\) of the representative product. By the squared chord formula,
\[
 \operatorname{osc}_e\log h_x\le
       \beta\delta\sum_{f\ni e}(\sqrt{2c_f(x,u_*)}+4\delta).
\]
Each face list contains six entries. Cauchy and \((b+c)^2\le2b^2+2c^2\) give
\[
 D_x\le144a Z_*+1152a^2/m,\qquad
 Z_*=\frac1{6m}\sum_{e\in U}\sum_{f\ni e}\beta c_f(x,u_*) .          \tag{3}
\]
The left side is independent of the representative. Choose it from the actual conditional Wilson law given the root and x. Jensen over the \(6m\) incidences and the unconditional SEED29 §4 moment then give
\[
             \mathbb E_\times \exp(D_x/(288a))
                               \le 2^{3/2}e^{4a}.                  \tag{4}
\]
There is no independence assumption on the faces, including repeated faces.

Center \(\log h_x\) under \(\lambda\) and denote it by g. Revealing that product one entry at a time gives a martingale whose increment ranges conditionally over an interval no longer than the coordinate oscillation. This uses independence of the remaining cell coordinates under the reference. Integrating the variance bound for each log moment generator gives
\(\lambda e^{tg}\le e^{t^2 D_x/8}\)
for real t. In this notation \(\lambda f=\int f\,d\lambda\). Since \(h_x=e^g/(\lambda e^g)\) and the denominator is at least one,
\[
 \lambda h_x^{-k}\le e^{k(k+1)D_x/8},\qquad
 \lambda|h_x-1|^k
    \le 2^{k+1}\sqrt{k!}\,(D_x/2)^{k/2} e^{k^2D_x/4}               \tag{5}
\]
for positive integers k. For the second inequality, center \(e^g\) by comparison with 1 in \(L^k\), use \(|e^g-1|\le|g|e^{|g|}\), then Cauchy with
\(\lambda|g|^{2k}\le2k!(D_x/2)^k\)
from the two-sided exponential tail and
\(\lambda e^{2k|g|}\le2 e^{k^2D_x/2}\).
The zero-oscillation case is immediate.

For \(k\le16\), (4)–(5) bound the averaged negative moment by a constant and the centered moment by \(C_k a^{k/2}\). Indeed the largest exponential rate needed is 64 and \(1/(288a)\ge128\), leaving at least half the exponent in (4) for the power of \(D_x/a\). Jensen in x gives the same estimates for p. Finally
\[
  \mathbb E_\times p|r-1|^q
   \le(\mathbb E_\times|h_x-p|^{2q})^{1/2}
                   (\mathbb E_\times p^{-2(q-1)})^{1/2}.
\]
This proves (2), including the actual posterior denominator.

### 3. Center once for the whole subtree

Keep the root fixed. Let \(K=K^+\) be the raw outward force on the selected core, \(k=E_\mu K\), and put
\[
       V=K-k,\qquad
       \Phi=VV^*+\beta\operatorname{diag}_e(c_e I_3).              \tag{6}
\]
Here \(c_e\) is the outward face cost of SEED31. These variables are all functions of the common \(\Xi\) at this root. Indeed the outward face extends by just one lattice step while the Y distance is at least two, including the anchors of the normal connectors on negative facets.

At each root reveal C using any fixed binary encoding first. Then continue the exact SEED32 order from \(J_l\) through \(J_{l'}\) for any \(l'>l\). This enlargement is used only to bound a sum of nonnegative costs. After the C bits the actual conditional laws, including arrivals, are the requested ones. All martingales below use the conditional law of \((\Xi,U)\) at the root. Write
\[
             m_u=E[V\mid u],\qquad M_u=E[\Phi\mid u]
\]
at any visited node u, with the root understood throughout. Thus \(m_{\rm root}=0\). The subscript u now denotes a tree node. For a binary split with probability p of child one let
\[
 d=m_1-m_0,\quad B'=M_1-M_0,\quad v=p(1-p),\quad t=1-2p,\quad
 A'=m_ud^*+dm_u^*+\tfrac23 tdd^* .
\]
The p here is a branch probability. Use ordinary positive-probability nodes. At a null child use zero cost. The jump of \(m_u\) is \((j-p)d\) and that of \(M_u\) is \((j-p)B'\) on choosing j. The log odds Hessian B in SEED31b (3) has
\[
                B+\tfrac13 tdd^*=B'-A'.                           \tag{7}
\]
To see this, the difference between the two child second moments of V equals their covariance difference plus
\(m_ud^*+dm_u^*+tdd^*\).
Derivatives of the centering k are never used. This is an algebraic identity for the two conditional moments at each actual root value.

Let \(S=\sum_{\rm visited}(j-p)A'\), and write \(E_*\) for expectation conditional at the root, summing contributions only along a sampled path. Write \(H_{\rm all}\) and \(A_{\rm all}\) for the root-conditional sums of the right sides of the last and first lines of SEED31b (6), respectively, divided by two. These quantities refer to the costs after evaluation of the integrated formulas, with no further integration by parts at fixed R. Include the C tree. Martingale orthogonality and (7) give
\[
 \begin{split}
   2A_{\rm all}&=E_*|m_{\rm leaf}|^2,\\
   2H_{\rm all}&=E_*\|M_{\rm leaf}-M_{\rm root}-S\|^2+T_*,\\
        T_*&=E_*\sum_{\rm visited}\tfrac29 v(1-v)|d|^4.
 \end{split}                                                       \tag{8}
\]
The norm on matrices is Hilbert–Schmidt. The C tree may be deleted from the left sides for an upper bound after this calculation.

There is a useful fourth-moment subtraction. With \(W_*=E_*|m_{\rm leaf}|^4\),
\[
 W_*-E_*\|S\|^2=
 E_*\sum_{\rm visited} v\left\{
       2(m_u\cdot d+t|d|^2/3)^2+\frac{1-v}{3}|d|^4
                      \right\}\ \ge\ \tfrac32 T_* .               \tag{9}
\]
Indeed the centered Bernoulli increment has moments \(v,vt,v(1-3v)\) of orders two through four. Expanding the fourth power at a node gives conditional increase
\[
 v\{2|m_u|^2|d|^2+4(m_u\cdot d)^2+
            4t(m_u\cdot d)|d|^2+(1-3v)|d|^4\}.
\]
Subtract \(v\|A'\|^2\), complete the square and use \(t^2=1-4v\). Summing gives (9). In particular, if \(D_*=E_*\|M_{\rm leaf}-M_{\rm root}\|^2\), then
\[
                        2H_{\rm all}\le(\sqrt{D_*}+\sqrt{W_*})^2. \tag{10}
\]
Use the triangle inequality in (8), then \(E_*\|S\|^2+T_*\le W_*\). This pays the fourth powers of individual splits and all changes of the parent means at once. There is no factor counting the levels of the tree.

### 4. The root covariance price

For an x feature F in a finite-dimensional Hilbert space put
\[
       \kappa_F=\|\operatorname{Cov}_\mu(F)\|_{\rm op},\qquad
       u_*=\int p(u)\!\int |r(x,u)-1|^2\,d\mu(x)\,d\lambda(u),
 \quad v_*=\int p(u)\!\int |r(x,u)-1|^4\,d\mu(x)\,d\lambda(u).
\]
The integration variables again refer to (1). At each u the squared change of the conditional mean of F from the root to that exact u is at most
\(\kappa_F\int |r(x,u)-1|^2d\mu(x)\).
This follows by pairing the centered feature with a unit vector in the direction of that change and using Cauchy. At fixed root, the leaf is a function of U. Consequently Jensen gives
\[
       E_*|m_{\rm leaf}|^2\le\kappa_V u_*,
       \qquad D_*\le\kappa_\Phi u_*,
       \qquad W_*\le\kappa_V^2 v_* .                               \tag{11}
\]
No information on the tail of a particular child likelihood ratio has been assumed. Equation (2) and Jensen under \(p(u)\mu(dx)\lambda(du)\) at fixed root give \(\|u_*\|_{L^2}\le C a,\ \|v_*\|_{L^2}\le C a^2\) on the actual root law.

Now let \(A_i^>, H_i^>\) denote the actual sums of SEED31b (6) energies and Hessian costs at skin i strictly after the complete level l through \(l'\), including the true label C in the initial reading as required. The C nodes used for the upper estimates are excluded. Average (8)–(11) over the roots. By Cauchy on the parent law and by \(\|L_i^\parallel\|\le16\) for the signed spatial term,
\[
 \boxed{\begin{split}
     A_i^>&\le C a \|\kappa_V\|_2,\qquad
              \sum_{\rm fine}|P_{i,u}|\le16A_i^>,\\
     H_i^>&\le C\left(a\|\kappa_\Phi\|_2+
                                a^2\|\kappa_V\|_4^2\right).
 \end{split}}                                                      \tag{12}
\]
Use the nonnegative integrated rates on the original histories after C is complete. Equations (8)–(10) apply conditionally since the expressions in (6) of SEED31b are pointwise functions of the child probabilities and moments at \(R_i\). In particular we do not condition a divergence formula on its own differentiated value. The bounds are uniform in \(l'\), and pass to all finer nodes by monotone convergence for the three nonnegative sums.

### 5. Geometric and physical sizes

Use the unconditional face moment once more. For any fixed \(r\ge1\),
\[
 \big\||K|^2\big\|_{L^r}
 \le2\beta^2\sum_{e\ {\rm core}}\|c_e\|_{L^r}
 \le C_r n_i\beta .
\]
Here \(|K_e|^2=\beta^2(2c_e-c_e^2)\) as in SEED31 (7). Conditional Jensen and centering give the same order for \(\||V|^2\|_{L^r}\). Thus \(\|\kappa_V\|_4\le C n_i\beta\). From (6), \(\|\Phi\|^2\le2|V|^4+6\beta^2\sum_e c_e^2\), so for \(\beta\ge1\) we get \(\|\kappa_\Phi\|_2\le C n_i^2\beta^2\), with zero at empty core. This proves the bounds in the result.

For example sum the scalar upper costs of the gradient trial over just the fine nodes. With \(b_i=w_i+w_{i-1}\) and \(B_{i,u}^{\rm cost}\) as in SEED31b (9),
\[
 \sum_i b_i^2\left(\frac{A_i^>}{\beta}+
                 \sum_{\rm fine}\frac{B_{i,u}^{\rm cost}}{\beta^2}\right)
          \le C \sum_i b_i^2 a (n_i+n_i^2)\le C a s^7 .            \tag{13}
\]
This uses \(O(s)\) skins with \(n_i=O(s^3)\) and bounded \(b_i\). It controls both terms in the linear trial of SEED31 (13) or fixed bounded multiples of the same scaled fields. It is not an error estimate on an inverse of a nearly singular quadratic cost. If optimizing on the earlier nodes, simply use zero coefficients on the later ones and apply SEED32 (6) directly.

For instance at \(m\ge1\), with \(g\to\infty\), the common depth
\[
        l=\left\lceil\log_2\max(2,4g s^{7/2}\sqrt{m\beta})\right\rceil
\]
makes (13) vanish. With the root prices retained in (12), the stronger sufficient budget for a vanishing left side in (13) is
\[
     \sum_i b_i^2\left\{
        a\frac{\|\kappa_V\|_2}{\beta}
        +a\frac{\|\kappa_\Phi\|_2}{\beta^2}
        +a^2\frac{\|\kappa_V\|_4^2}{\beta^2}
                         \right\}=o(1).                            \tag{14}
\]
The relative threshold of the unfiltered test on a node with \(W_{i,u}>0\) is still SEED31b (11). Small absolute charges do not prove that its gradient has the necessary size. For the information target alone, SEED32 needs only \(a=o(1)\) to omit every finer node.

## Not done / not checked

**GAP:** Product cells enter in the reference before adding the finite C tree. Neither uniform likelihood moments over exact pins nor small response on coarse cells follow from (2). For \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take cutoff first at fixed issued outer index and then the same prescribed outer returns, with the start of SEED32. The earlier signed test SEED32 (7) and all other required inputs for a continuum mass gap remain open.

## Resume here

At larger cells an entire product level may have \(m\beta\delta^2\gg1\). One would like to apply the local moment estimate to a smaller group of links. The other late links cannot simply be pinned for free. Compare the marginal derivative terms before and after that conditioning, or control their dependence in the induced marginal law.
