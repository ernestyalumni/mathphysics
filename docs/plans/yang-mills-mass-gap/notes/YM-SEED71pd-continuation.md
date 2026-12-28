# YM-SEED71pd. The conditional cost of the translated observations

## Result

Use the one-bit experiment, geometry and fixed translated array of SEED71pc. In particular \(H\ge1\) is fixed, \(\beta,s\to\infty\) with \(\log(2+\beta)=o(s)\), and \(N\asymp_H s^3\). Use the original observed law \(\mathbb P\), including the independent layer sign channel, with initial observations \(\mathcal J_0\) of everything except the N holes. Record the holes one at a time, giving histories \(\mathcal J_i\). For every bottom multiplier g of SEED71pc, give the reference the original initial marginal and then use its own continuation. Denote its density relative to \(\mathbb P\) by \(\hat w_g\).

For a common measurable \(0\le z\le1\) on the terminal readings set
\(z_i=E_{\mathbb P}[z\mid\mathcal J_i]\), \(t=E_{\mathbb P}z\),
\(D_g^c(z)=E_{\mathbb P}[z\log(z/(z_0\hat w_g))]\), using zero where z vanishes. Let \(p_i,q_{g,i}\) be the one-hole forecast densities relative to Haar under the original and reference laws at the same prefix. Put \(d_{g,i}=D_{\rm KL}(p_i\Vert q_{g,i})\). I obtain
\[
 \begin{split}
 c_H t-o(1)&\le D_g^c(z)/s^3\le C_H t+o(1),\\
 \left|D_g^c(z)-\sum_{i=1}^N E_{\mathbb P} z_{i-1}d_{g,i}\right|
                        &\le C_H\sqrt N+1/e,\\
 \left|\log(\hat w_g/\hat w_{g'})\right| &\le C_H\beta s^2 .
 \end{split}                                                       \tag{1}
\]
The last estimate holds pointwise off a common null set, also on every prefix with the corresponding projected densities. The constants are uniform over the stated g and z. The last estimate uses a lateral cut in the hidden variables. It applies to the continuation of the translated test and does not replace SEED71pb's estimate for the likelihood of all visible data starting from \(\mathcal H_0\).

For \(z=m^2\) the weighted predictable sum divided by \(s^3\) therefore tends to zero exactly when the original connector information does. The coefficient is the conditional expectation of the terminal square. Replacing it by the square of an earlier forecast can lose the entire contribution from later observations. No small upper estimate on the weighted sum is proved.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71d, m, n and pc. The PI independently checked the one-link density comparison and martingale fluctuation bound, and suggested specifying a common version of the kernels. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71d-blanket SEED71i-odd-kernel SEED71m-collar SEED71n-compensation SEED71pc-translated-test
do
    git show ad156acb1:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Common conditional laws

At each volume fix the product Haar disintegration at the chart \(B=(P,W,[K])\) and O of SEED71n. The chart only reads P and the target variables. Unconstrained variables off the chart have their product Haar fibers in this base measure. Fix the versions there, with invariance under the finite paired flip group as in SEED71d (average the base kernels over that group if necessary). Take the ordinary Wilson density, the one with the specified time step deleted, and the latter multiplied by
\[
            A_g(U)=\exp[-\beta\mathcal B_g(U)]
\]
on the internal bottom links of \(C=[0,s-1]^3\). Normalize at the prescribed observations. For the signed observations first include independent fair representative signs. Equivalently, at every prefix use one original full-field conditional kernel, tilt by the positive SEED71n weight \(W_g\) there, and divide by its conditional integral. The \(\mathcal H_0\) normalizer cancels in these later kernels. All integrals over any supplied holes can use product Haar densities since those links do not enter the chart.

This constructs the versions simultaneously. For fixed nonmoved variables the local column identities are identities of the remaining finite integrals. In the translated region \(A_g\) is constant in all those moves. The a.s. statements for the underlying Haar disintegrations and the common ordinary observations can thus be imposed once, without taking a union of exceptional sets over g.

### 2. A deterministic area bound for the continuation

Let v denote a full **raw** assignment to V. Each of two compared kernels at fixed \(\mathcal H_0\) has an unnormalized visible density \(Z_g(v)\), obtained by integrating the hidden variables with the same base disintegration and the same deleted time step. Negating any complete layer of v and applying the corresponding hidden flip preserves the chart, all retained mixed and internal terms, and every \(A_g\). The only changed factors use only the visible and O variables by SEED71m §3. Thus the quotient \(Z_g/Z_{g'}\) is unchanged on the entire sign orbit. The quotient of the two sign-averaged unnormalized densities has exactly this same value, since it is a ratio of sums over that orbit.

Take a spatial rectangular box inside the enlargement of SEED71pc §1, containing the array with a margin proportional to s. For example use
\[
       -13s/16\le x_a\le-3s/16,\qquad
             3s/16\le x_j,x_b\le13s/16 .
\]
Put in the local hidden set all positive links with anchors in this box at times \(2s-H,\ldots,2s-1\). They are free, disjoint from the chart, and the correction on C uses none of them. Classify the retained plaquettes that touch both this set and another hidden link outside it. No such interaction passes through the bottom time step since it was deleted. At the top, links anchored at \(2s\) are all supplied in O or v. Consequently each shared interaction lies within a bounded spatial distance of a lateral side. There are at most \(M\le C_Hs^2\) of them. Every retained plaquette involving a hole has all its hidden anchors in the local set, including the inward mixed face. All its other entries are observed. The outward neighbor lies in O.

Delete these M shared interactions only in the integral comparison. Each omitted factor lies in \([e^{-2\beta},1]\). The resulting integral factors as
\[
 Z_g(v)=A(v)\,B_g(v_{\rm init})\,b_g(v),\qquad
                       e^{-2\beta M}\le b_g(v)\le1.                \tag{2}
\]
Here \(v_{\rm init}\) omits the holes, and the dependence on O and B is suppressed. Put all hole-dependent factors on the local side. The local integral A is common to the multipliers, and the exterior integral \(B_g\) does not use the hole values. The chart constraint belongs wholly to that exterior. The two-sided estimate uses the same positive base integral, with no expansion of the bottom functional.

In the sign-averaged quotient one can evaluate the raw quotient on the exposed representatives themselves, by the first paragraph. With these initial entries fixed, its oscillation in log over the holes is at most \(4\beta M\) by (2). Normalizing over the holes divides by a weighted average of the same quotient, so
\[
           e^{-4\beta M}\le\hat w_g/\hat w_{g'}\le e^{4\beta M}.
                                                                    \tag{3}
\]
Projection preserves the bounds. This proves the last line of (1), and gives \(|D_g^c(z)-D_{g'}^c(z)|\le4\beta M t\) even for an arbitrarily small t. The corresponding second moments \(\int m^2/\hat w_g\,d\mathbb P\) compare in both directions with the same exponential factors. These assertions are for the references with common **initial** data, including all nonhole visible entries.

### 3. Price of one forecast at a true reading

Write \(\ell_i=\log(p_i/q_{g,i})\) evaluated at the i-th exposed hole. We will show under the actual law that
\[
     E_{\mathbb P}\ell_i^2\le C_H,\qquad
     E_{\mathbb P}\left(\sum_i\ell_i^+ -C_Hs^3\right)_+=o(s^3).    \tag{4}
\]
There is no pointwise bound on the inferred orientation in the original conditional distribution. The proof estimates the comparison at a sample drawn from the original augmented field.

At fixed representatives and every other link the new raw link has density proportional to \(\exp(-\beta\sum_{p\ni x}c_p)\) with all six ordinary faces in both laws. The deleted step is below it since \(H\ge1\), and the correction never uses the link. The field in the exponent has length at most \(6\beta\), so the normalized density is at most \(C\beta^{3/2}\) by the SU(2) Haar cap estimate of SEED71 §2, for \(\beta\ge1\). For the lower bound keep just the outward face in the normalizing integral. The integral is then at most
\(\int e^{-\beta(1-\operatorname{Re}u)}\,du\le C\beta^{-3/2}\).
Thus the density evaluated at u is at least
\[
                 c\beta^{3/2} e^{-\beta\sum_{p\ni x}c_p(u)} .      \tag{5}
\]
These bounds are valid inside the exact posterior mixture given the past. The uniform peak bound passes to \(p_i\), and (5) gives \(q_{g,i}\ge c\beta^{3/2}e^{-12\beta}\) even at wrong orientations.

Use the original augmented construction. Let A be the event of correct estimated orientations with the initial reserve check D of SEED71pc. Then \(\Pr(A^c)\le\epsilon_s=s e^{-c\beta s^2}\). On A the comparison probability of the correct representative signs at the current prefix is at least \(1-\epsilon_s\), uniformly in g by SEED71pc §1. Pay only this branch in the lower bound. In it the supplied value u in (5) is the original raw link and earlier pins have their original values. The outward and four tangential plaquettes are the original ones because every other longitudinal neighbor is already pinned by the spacing. Let \(P_x^0=|u-R_x|^2\), twice the outward price, with \(R_x\) the outward template. The remaining face price is
\[
      \tfrac12|u-U_{x,1}|^2\le P_x^0+|U_{x,1}-R_x|^2
\]
in the vertical frames of SEED71m, with \(U_{x,1}\) at the first inward depth. The incoming law of this entry is the marginal at the prefix **before** adding u.

In (5) average over the comparison posterior of the remaining links at that prefix and representative, and use Jensen on the exponential. The column estimate SEED71m (7) on the translated enlargement bounds the expected scaled second term, by the telescope to the template. A deterministic upper envelope on the original field is
\[
 C_H\sum_y e^{-c_H{\rm dist}(x,y)}J_y^0+C_H\beta s^3 e^{-c_H's},
 \qquad
 J_y^0=1+\beta\left(|U_{y,0}^{\rm true}-R_y|^2+K_y\right),         \tag{6}
\]
where \(K_y\) is the sum of incident squared template face chords. All summation sites are in the enlarged region with a fixed template margin. The pinned-price input used by the reference is at most this original price, including when the current column is free. Values from the full original field only enlarge the estimate. Fixing and then averaging the extra vertical and side variables still gives (6) because the local bound is uniform in them. No reference probability of a typical exterior is needed.

It follows on A that
\[
 \ell_i^+\le C_H\left(1+\beta\sum_{p\in T_x}c_p^{\rm true}
           +\sum_y e^{-c_H{\rm dist}(x,y)}J_y^0
           +\beta s^3 e^{-c_H's}\right),                           \tag{7}
\]
where \(T_x\) consists of the five outward and tangential faces together. Here the upper and lower \(\beta^{3/2}\) factors cancel. On \(A^c\) use \(C+12\beta\) from the uniform bounds.

The true single-face moments and summability in (6) bound the second moment of the right side of (7). Also
\(\mathbb P(\ell_i<-t\mid\mathcal J_{i-1})\le e^{-t}\)
by integrating \(q_{g,i}/p_i\), so \(E[(\ell_i^-)^2\mid\mathcal J_{i-1}]\le2\). This proves the first assertion in (4).

For the second, sum the envelope over the distinct holes. The summed convolution coefficient at each y is bounded by a constant. Each face occurs with bounded multiplicity in the template and top costs. The sum is bounded by \(C_H(s^3+\beta\sum_{p\in T} c_p^{\rm true})\) for a deterministic list T of at most \(C_Hs^3\) distinct ordinary plaquettes, since \(\log(2+\beta)=o(s)\). The simultaneous softening estimate SEED41e (3) used for SEED71m (8) gives an exponentially small probability \(C e^{-c s^3}\) of exceeding a sufficiently large multiple of \(s^3\). Indeed one can split into finitely many orientation classes, use the half-tilt exponential bound on each and take a union. The original exceptional orientation probability also tends to zero. The second norm of \(\sum_i \ell_i^+\) is \(O_H(N)\) by the first assertion, so Cauchy on these exceptional events proves (4).

### 4. A predictable cost with the terminal weight

At the true observations, \(-\log\hat w_g=\sum_i\ell_i\). Write
\[
     D_g^c(z)=E_{\mathbb P} z\log(z/z_0)+E_{\mathbb P} z\sum_i\ell_i .
\]
The first term is between zero and \(1/e\) by conditional Jensen and
\(0\le -z_0\log z_0\le1/e\). By (4) the second term is at most
\(C_Hs^3 t+o(s^3)\) since \(z\le1\). This gives the upper estimate in the first line of (1). The lower estimate is SEED71pc (7) with its one common event. These bounds hold also for weights depending on the regulator.

The forecast density ratio has exact drift
\(E_{\mathbb P}[\ell_i\mid\mathcal J_{i-1}]=d_{g,i}\).
The sum of the centered increments has second norm at most \(C_H\sqrt N\) by orthogonality and (4). Test it against z and use the tower property on each predictable term. This proves the second line of (1). The fluctuation error can also use \(C_H\sqrt{Nt}\), and the initial entropy cost can use \(-t\log t\).

To spell out the sign interpretation, write \(S^\dagger=S\prod_r\xi_r\) on the original augmented space. By SEED71d (1) the raw sign mean given O, B and all raw V equals the sufficient-shell forecast. By SEED71i (2) it is odd under each whole-layer negation. Hence
\[
 m_i=E[S^\dagger\mid\mathcal J_i],\qquad m_N=m(\bar V).
\]
Indeed after fixing the signs the extra product cancels the changes of representative in the raw mean. Put \(z=m_N^2\). Orthogonality of the bounded martingale increments, also conditional on each prefix, gives
\[
 \begin{split}
 z_{i-1}
    &=m_{i-1}^2+
      E\!\left[\sum_{l=i}^N(m_l-m_{l-1})^2
                                       \,\middle|\,\mathcal J_{i-1}\right],\\
 \sum_i E z_{i-1}d_{g,i}
    &=\sum_i E m_{i-1}^2d_{g,i}
      +\sum_{l=1}^N E\left[(m_l-m_{l-1})^2\sum_{i\le l}d_{g,i}\right].
                                                                    \tag{8}
 \end{split}
\]
Both terms are nonnegative. In particular an upper estimate using the prefix sign squares alone would have to price the entire second term. A terminal-only fair bit, independent of all earlier readings and first learned on the last step, puts the whole cost there. This example concerns the accounting in (8).

By SEED71i (1), \(t/2\le I(S;D\mid B)\le(\log2)t\) in the original experiment. Equations (1) and (8) characterize vanishing of this information by the sum of the two displayed costs being \(o(s^3)\) for any one of the stated references. They do not furnish this estimate.

At the issued coupling on the test torus, \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and \(\beta/s\to0\) by R549 §2 as used in SEED71p §6. Thus (3) has a vanishing per-site log price even between zero compensation and the full massless multiplier. Take the cutoff at fixed issued index first and then the original outer returns.

## Not done / not checked

**GAP:** The area comparison controls only the continuations outside the support of the compensation. The first two estimates in (1) identify the scale of the signed cost. A bound of order \(s^3\) is insufficient, and no subvolume bound on (8) is established. There is no conclusion about a physical gap.

## Resume here

A signed estimate must keep the terminal variance in (8), or use an equivalent test that avoids replacing a posterior square by the square of a projection. One can also restrict (3) to a smaller set of holes if a new spatial estimate requires a localized experiment.
