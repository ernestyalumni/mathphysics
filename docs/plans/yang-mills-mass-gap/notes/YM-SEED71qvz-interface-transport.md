# YM-SEED71qvz. Changing the Wilson coupling at fixed cell size

## Result

Use the continuous periodic SU(2) Wilson law on \((4s,8s,8s,8s)\), \(s\ge8\) fixed, at nonnegative bare parameter t. For any whole mask of SEED71qvw let \(u_t\) be its half triangular discrimination. There are three reductions.

* The same conditional-product comparison is exact on the interface alone, including the reduction of the raw earlier pins. This holds also on the antipodal grid at a common alphabet.
* The cost of changing t can be bounded by one ordinary Wilson mean square, allowing a velocity on each link. The visible **interface** velocity must be autonomous and preserve the side structure. All remaining components are free. Optimizing just these free components removes precisely the score variance conditional on the interface.
* At small t an explicit choice of visible velocities cancels all score orders below s. There are absolute constants \(c,C>0\) giving
\[
                    u_t\le C s(Ct)^{2s+2}
                          \qquad(0\le t\le c).                     \tag{1}
\]
The constants here are crude. The separate strong-coupling control of SEED2 §4 reaches a useful specified interval. We include (1) to check the transport construction in an interacting theory. The required control at growing coupling is open.

For comparison, §6 shows that the Hellinger distance of the **full** fields can approach its maximum under relative parameter changes tending to zero. This is an obstruction to a particular error budget only.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry, tensor statistic, face softening and seed implications cited below. Three author-side readers checked the base argument through §6, before the sharper constants and covering criterion. An author-side reader suggested the coupling comparison by conditional affinity. The PI checked the reduction of the pins and the staple obstruction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED41e-odds SEED71qvw-reciprocal-tensors SEED71qvx-cycle-envelope SEED71qvy-native-scale R157-signed-wilson-action
do
    git show 341f64789:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Removing the exposed bulk

Use P for the earlier pins, X for the target cell and D for the distance-two shell. All are sets of raw links. Let \(\mathcal I\) consist of the exposed links in faces meeting the complement of the particular exposed set, taking the union over \(PXD,PX,PD,P\). For each set include only its own exposed links. This is the interface of SEED71qvw §3. Put
\[
                 U=\mathcal I\cap P,\quad V=\mathcal I\cap X,
                      \quad Y=\mathcal I\cap D .
\]
We use the same symbols for sets and their arrays. Their total size is at most \(C s^3\).

Let \(\pi_t\) denote the full normalized Wilson law, \(p_t\) its marginal on \(U,V,Y\) and
\[
             q_t=(p_t)_U (p_t)_{V\mid U}(p_t)_{Y\mid U}.
\]
The original comparison on \(P,X,D\) is lifted from \(p_t,q_t\) by the **same** conditional kernel in both laws. To see this, the densities before normalization are \(w A\) and \(w B_1 C_1/D_1\) in SEED71qvw (6). All capitals use only the interface. The pure factor \(w=w_P w_X w_D\) splits into three weights. A face in \(w_X\) that contains a P link also contains an X link, so this P link belongs to U by the cut at \(PD\). The cut at \(PX\) does the same for \(w_D\). No face touches both X and D. Therefore the three weights have respective arguments \(P,\ (U,X),\ (U,D)\). At fixed interface the remaining links of the three groups are restored independently by normalizing these weights over their respective bulks. This proves common restoration. Further, the original joint conditional \((X,D)\mid P\) depends on P only via U. Hence its original conditional product projects exactly to \(q_t\). In particular
\[
                u_t=\frac12\int\frac{(p_t-q_t)^2}{p_t+q_t}.        \tag{2}
\]
All these facts need only the positive product base measure, giving the same conclusion on a fixed positive product grid. Dropping earlier pins in a general conditional-product statistic would require its own proof.

### 2. The interface modulus

Let \(h(p,p')=1-\int\sqrt{p p'}\). For any two interface laws and their conditional products,
\[
   h(q,q')\le h(p_{UV},p'_{UV})+h(p_{UY},p'_{UY})-h(p_U,p'_U)
            \le2h(p,p') .
\]
Indeed disintegrate over the common U coordinate and use \(1-ab\le(1-a)+(1-b)\) on the two conditional affinities. The function
\((x^2-y^2)/\sqrt{2(x^2+y^2)}\)
has gradient of norm at most \(\sqrt2\), by polar coordinates, and extends continuously at zero. Its \(L^2\) norm on \((\sqrt p,\sqrt q)\) is \(\sqrt u\). Thus
\[
                 |\sqrt u-\sqrt{u'}|\le\sqrt{12 h(p,p')}.          \tag{3}
\]
This also works after separate invertible changes of coordinates preserving the conditional product. In particular each side may use its own change depending on U, and U may undergo its own bijection. The density ratio and (2) are invariant under a common change within each comparison.

### 3. A signed residual evaluated on one Wilson field

Let \(S=\sum_f c_f\), \(c_f=1-\operatorname{ReTr}(U_f)/2\), so \(d\pi_t\) is proportional to \(e^{-t S}\) times product Haar. Use the unit round metric on each link. On a parameter interval \([a,b]\) choose smooth time-dependent fields v with
\[
 v_U=v_U(U),\qquad v_V=v_V(U,V),\qquad v_Y=v_Y(U,Y).
\]
The t arguments are suppressed. Allow unrestricted smooth components on the other links, including the exposed bulk. Write
\[
   \mathcal D_t v=\operatorname{div}v-t\,vS,\quad
   R_t=-S+E_t S+\mathcal D_t v,\qquad
   r_t=E_t[R_t\mid\mathcal I].
\]
Here \(vS\) is the directional derivative. Then
\[
 \boxed{\displaystyle
   |\sqrt{u_b}-\sqrt{u_a}|
    \le\sqrt{3/2}\int_a^b\|r_t\|_{2,\pi_t}\,dt
    \le\sqrt{3/2}\int_a^b\|R_t\|_{2,\pi_t}\,dt .}                  \tag{4}
\]
Indeed the full flow projects exactly to the interface flow by uniqueness, and that flow has the product-preserving form of §2. Pull the measures back to the initial coordinates by the inverse flows. The full log derivative there is \(R_t\) evaluated at the current point, by the Jacobian derivative. The interface log derivative is \(r_t\) there, by differentiating against interface tests. The \(L^2\) speed of the square root of its density is \(\|r_t\|_2/2\). Apply (3) and the triangle inequality for the square-root densities. Taking v zero allows just the interface information \(\operatorname{Var}_t(E_t[S\mid\mathcal I])\) under the square root in (4).

The best completion of fixed visible velocities realizes the first norm exactly. For a smooth function g with \(E_t[g\mid\mathcal I]=0\), solve \(\mathcal D_t w=g\) with only noninterface components. Multiply by the full density. The resulting right side has integral zero in the other variables for every interface value. Telescope by successively averaging the other variables in Haar, writing it as terms of mean zero in one link each. For any such term f in coordinate u, take
\[
    \mathcal R f(u)=-\int_G\int_0^1 f(u e^{aX})\,uX\, da\,dg,
              \qquad X=\log g,\quad G=SU(2)
\]
with \(|X|\le\pi\) and any fixed convention at \(-1\). In this display \(\pi\) in the norm bound denotes the number. The field \(uX\) is divergence free and differentiates the integrand along the a path. Thus \(\operatorname{div}\mathcal R f=f\) and \(\|\mathcal R f\|_\infty\le\pi\|f\|_\infty\). Differentiation never acts on the logarithm. Divide the resulting fields by the positive full density. This gives w smoothly in the pins and t. Apply it with \(g=r_t-R_t\). Conversely any hidden divergence has conditional mean zero by integration. Thus the removable part is exactly the conditional fluctuation.

For an actual full trial, integration by parts gives
\[
 E_t R_t^2=\operatorname{Var}_t S+2E_t[vS]+E_t[(\mathcal D_t v)^2] .
\]
The variance integrates to \(E_a S-E_b S\). Hence a sufficient bound on the increment in (4) is
\[
 \left\{\frac32(b-a)
   \left[E_aS-E_bS+\int_a^b
      \big(2E_t[vS]+E_t[(\mathcal D_t v)^2]\big)\,dt\right]\right\}^{1/2}.
                                                                    \tag{5}
\]
All terms are ordinary Wilson means. One must include the signed cross term. For a finite real span \(v=\sum_i z_i v_i\) at any t put
\(G_{ij}=E_t[(\mathcal D_t v_i)(\mathcal D_t v_j)]\), \(b_i=E_t[v_i S]\).
A null direction for G annihilates the linear term by integration by parts. The minimum squared residual is \(\operatorname{Var}_t S-b^{\mathsf T}G^\dagger b\), by square completion. For a smooth family of basis fields, the regularized coefficients \(-(G+\eta I)^{-1}b\) are smooth at each fixed \(\eta>0\). Their ordinary quadratic cost converges to this minimum pointwise as \(\eta\downarrow0\), even at a rank change, and is bounded by \(\operatorname{Var}_t S\) by comparison with zero in the penalized problem. Dominated convergence applies on compact intervals. A fitted trial can always be evaluated in the original quadratic. This identity gives no error bar on a nearly canceling subtraction. For a proposed interval the sum of the starting upper bound on \(\sqrt{u_a}\) and (4) or (5) must lie below the desired square-root threshold.

### 4. An exact conditional decomposition

Fix a deterministic order of the interface links, first U then V then Y. Write \(p_i\) for the density of link i under p given all earlier ones, and \(q_i\) for the corresponding density under q. For U and V these agree. For Y the latter is the true Wilson conditional with V omitted. In all cases these are densities relative to one-link Haar.

Make the visible velocities triangular also inside each group. At i choose the field
\[
 v_i=q_i^{-1}\mathcal R_i\!\left[-\Big(\partial_t+
                              \sum_{j<i}v_j\cdot\nabla_j\Big)q_i\right].
\]
The argument has Haar mean zero because each earlier field is independent of i. Induction shows that Y velocities ignore V, since the derivatives of \(q_i\) in V vanish there. This solves the continuity equation for each conditional and so for q. It is an exact prescription at every finite parameter. It need not be efficient.

With \(D_i=\partial_t+\sum_{j\le i}v_j\cdot\nabla_j\), we have
\[
 r_t=\sum_{i\in Y} D_i\log(p_i/q_i),\qquad
 \|r_t\|_2^2=\sum_{i\in Y} E_t[(D_i\log(p_i/q_i))^2].              \tag{6}
\]
Indeed the i contribution to the true transported log density is
\(D_i\log p_i+\operatorname{div}_i v_i\). Its q analog is zero. The true contribution has conditional mean zero at the true earlier history by normalization and Haar integration by parts. This proves orthogonality. In particular the estimate sums squares of **differences**, treating the two forecasts at the same history. A large conditional score for an individual forecast is compatible with a small result.

For this choice of velocities one can also use the constant \(1/2\) in place of \(\sqrt{3/2}\) in (4). In the pulled-back coordinates q is fixed. The derivative of the function in §2 in its first argument alone is \(\sqrt{z/2}(3-2z)\) at \(z=x^2/(x^2+y^2)\), between zero and one. Use the square-root speed of p alone.

### 5. Uniform cancellation for sufficiently small coupling

Here are details for (1), including a volume-independent radius. In a partition integral with arbitrary pins allow every face its own complex coefficient of modulus at most R and write its weight as \(1+g_f\). Allow also one pin to move by left multiplication by \(e^{zX}\) for a unit Lie algebra direction X and complex \(|z|\le1\). Continue normalized traces by the trace polynomial with inverse links, using determinant one. Each face encounters this link at most once. Its price has modulus at most \(1+e\), so \(|g_f|\le a_R=e^{(1+e)R}-1\).

Join faces sharing any link. The maximum degree is at most 20. Write \(Z_B\) for the integral with face set B. For any \(f\in B\) split the expansion of the product by the connected component C containing f among factors where \(g\) is used. With \(\mathcal N[C]\) the closed neighborhood, this gives
\[
 Z_B=Z_{B\setminus\{f\}}+
   \sum_{\substack{C\subset B\ \mathrm{connected}\\ f\in C}}
                  E_{\rm Haar}\!\left[\prod_{c\in C}g_c\right]
                         Z_{B\setminus\mathcal N[C]} .
\]
Disjoint components involve disjoint integrated coordinates, also with the pins fixed. There are at most \(21^{2k}\) connected sets of size k rooted at f, using a spanning-tree traversal of length \(2(k-1)\). Choose \(R>0\) with
\(\sum_{k\ge1}(21^2 2^{21}a_R)^k<1/2\).
Then every partition is nonzero and every ratio \(Z_B/Z_{B\setminus\{f\}}\) differs from 1 by at most \(1/2\). Induct on the size of B starting at \(Z_\varnothing=1\). Each smaller inverse deletion ratio costs at most two, and the neighborhood in the summand costs at most \(21 k\) such deletions. This proves the assertions, and the log of each ratio continued from zero has modulus at most one.

The logarithm of a one-link conditional is the difference of the log partitions with and without that link pinned. Delete its at most six incident faces from each. The remaining integrals coincide, so the log conditional has modulus at most 12 in the same region. This argument also applies when the moving pin is the link under test, by omitting that motion when the link is integrated. Hence the coefficients of order k in the common t expansion and their first derivatives in any one pin are bounded by \(C R^{-k}\) by Cauchy's formula in t and the pin parameter.

There is an additional support restriction. The multivariate Taylor series of the log partition has only connected nonconstant monomials in the face coefficients. Indeed restrict to the faces in the monomial and factor over their connected components. A term in the log conditional must use some face at i, by deletion of all other face variables and cancellation otherwise. A derivative in a pin requires an incidence at that pin too. In particular only \(C(k+1)^4\) possible link indices can enter the gradient of the order k coefficient, since each face spans anchor distance at most one in the circular maximum metric. Finally the difference \(\log(p_i/q_i)\) for \(i\in Y\) can have only terms touching V as well as i, since it compares two versions of the same conditional with and without those pins. The distance from any X anchor to any D anchor is at least \(s+1\). Even a connected sequence with repeated faces needs total order at least \(s+1\).

For \(0\le t\le c\) with c small enough these bounds imply, uniformly over pins and orders,
\[
 \|\log q_i\|_\infty\le C t,\quad \|\partial_t\log q_i\|_\infty\le C,
 \quad\sum_{j\le i}\|\nabla_j\log q_i\|_\infty\le C t .
\]
The last inequality follows by summing the geometric series with the factor \((k+1)^4\). In §4 this bounds \(\|v_i\|_\infty\) by
\(C_0(1+t\max_{j<i}\|v_j\|_\infty)\), including the ratio of the maximum to minimum of \(q_i\). Decrease c to get a uniform bound by \(2C_0\). For the log difference, start the differentiated series at order \(s+1\). Absorbing the polynomial in k into a fixed exponential gives
\[
         \|D_i\log(p_i/q_i)\|_\infty\le C(Ct)^s,\qquad i\in Y .
\]
Thus (6) controls the actual interface norm by \(C s^{3/2}(Ct)^s\). Integrate (4) from the Haar product at zero, keeping the factor \(1/(s+1)\), and square, giving (1). Only the Taylor cancellation and the small-coupling realization here require this analyticity radius.

### 6. A raw overlap obstruction at large t

One very cheap candidate for the modulus in (3) is the Hellinger loss of the full field. Its affinity at parameters \(t,t'\) is \(Z((t+t')/2)/\sqrt{Z(t)Z(t')}\). There are absolute positive constants \(c,t_0\) such that for \(t'\ge t\ge t_0\),
\[
   \operatorname{Aff}(\pi_t,\pi_{t'})
       \le \exp\!\left(-c s^4\frac{(t'-t)^2}{(1+t')^2}\right).           \tag{7}
\]
The same upper bound even holds on the raw exposed joint law of \(P,X,D\) before the interface reduction.

Choose \(N\ge c s^4\) separated parallel links strictly inside X with all incident faces inside X and no shared face, for example a spacing-three subgrid of the anchors at least two steps from each side. Condition on the other exposed links in the raw case or all other links in the full case. Each selected link has an independent density proportional to \(e^{t b_i\cdot u_i}\) in unit quaternions. The vectors \(b_i\) are sums of six unit staples fixed by the conditioning in either case. If \(|b_i|<3\), the sum of the six face prices is at least 3 for every value of the link. If fewer than half the staples have norm at least 3, the price on the entire deterministic set of \(6N\) faces is at least \(3N/2\). SEED41e (3) and Markov give probability at most \(2^{9N} e^{-3tN/4}\) for this event under the first law and the corresponding bound at \(t'\) under the second. Its contribution to the affinity of the conditioning variables is exponentially small by Cauchy.

On the good set use the one-link log partition
\[
             F_b(v)=\log\int e^{v b\cdot u}\,du .
\]
For \(3\le|b|\le6\) and \(v\ge t_0\), \(F_b''(v)\ge c/(1+v)^2\). Indeed at \(a=v|b|\) the variable \(x=a(1-b\cdot u/|b|)\) has density proportional to \(e^{-x}\sqrt{x(2-x/a)}\) on \([0,2a]\). The intervals \([1/4,1/2]\) and \([1,2]\) have uniformly positive mass for \(a\ge3\), by bounding the total integral above and the individual integrals below. Thus \(\operatorname{Var}(b\cdot u)\ge c/v^2\). The midpoint convexity deficit gives conditional affinity per good link at most \(\exp[-c(t'-t)^2/(1+t')^2]\). Multiply over the good links to obtain \(e^{-a}\) as an upper bound there, with \(a=c_0 N(t'-t)^2/(1+t')^2\) and \(0<c_0\le1\). At \(t_0=20\) the exceptional geometric-mean mass is at most \(e^{-8N}\). Integrating gives
\(e^{-a}+(1-e^{-a})e^{-8N}\le e^{-a}\exp(a e^a e^{-8N})\le e^{-a/2}\),
proving (7) including arbitrarily small parameter changes.

In particular if \(s^2(t'-t)/(1+t')\to\infty\), this full or raw exposed error budget tends to maximal loss, even for some pairs with \(t'/t\to1\). This argument uses the interior bulk. It gives no corresponding obstruction for (4) with optimized velocities or for actual differences of u.

### 7. A finite covering criterion at a common cell size

Fix \(0<\epsilon\le1/2\), \(\beta\ge20\) and \(t\in[\beta,2\beta]\). On this same torus put
\[
 \Phi(t)=\frac{t-\beta}{\beta}
          +\frac{\beta}{s^4}(E_\beta S-E_t S).
\]
This is strictly increasing from zero to at most an absolute constant. Indeed \(dE_t S/dt=-\operatorname{Var}_t S\), and \(E_\beta S\le C s^4/\beta\) by the same face estimate used in §6. For \(t<t'\) within the interval,
\[
  \int_t^{t'}\sqrt{\operatorname{Var}_v S}\,dv
  \le\sqrt{(t'-t)(E_t S-E_{t'} S)}
  \le \tfrac12 s^2(\Phi(t')-\Phi(t)).
\]
Thus nodes spaced by at most \(\epsilon/s^2\) in this coordinate give error at most \(\epsilon\) on \(\sqrt u\) between any node and every point up to the next, by (4) with zero velocity. The same \(O(s^2/\epsilon)\) nodes suffice for all eight masks. This counts exact nodes. Certifying an actual partition would need upper bounds on the action drops, in addition to the comparisons at those nodes.

This order is necessary for coverings based on requiring raw Hellinger loss at most \(\epsilon^2\) from a node in the interval. By (7) such a node covers coupling displacements at most \(C\beta\epsilon/s^2\), using \(-\log(1-\epsilon^2)\le2\epsilon^2\). No lower bound on the number of nodes for the interface estimate follows.

## Not done / not checked

**GAP:** Equations (4)–(6) require control all the way across the claimed parameter interval. A small diameter of the coupling interval relative to t, or agreement of the leading logarithm on two families, supplies no such control. The positive estimate (1) stays at small t. No bound at the issued growing coupling or physical mass-gap claim. No measurement or formal replay.

## Resume here

For transferring a proposed whole-mask value from a comparison coupling to the actual one at the same s, a trial in (5) can be evaluated without conditional densities. Compare the bound with the available square-root margin in **each** mask. For large intervals a sharper goal is the sum of the signed conditional discrepancies in (6), using their exact squared norm. For a thermal comparison directly at \(K_{4s}\), R157 has a separate signed action integral.
