# YM-SEED71qve. Initial axes and an obstruction outside the physical symmetry class

## Result

Work at the true radial separator of SEED71qvc,d. Take an interval strictly inside \((0,s)\) and the odd h of SEED71qvd. Denote the initial axis list by n and the normalized edge law (2) there by \(\mathcal E_n\).

For all deterministic n there is a real, visible, almost surely unit-modulus function \(f_n(X)\) satisfying
\[
        E_{\mathcal E_n}|f_n(x)+f_n(y)|^2
              \le C[e^{-c M}+M e^{-c\beta h}].                      \tag{1}
\]
This rules out the uniform version of SEED71qvd (8) over all visible functions, at the physical length there. It also rules out an odd-walk estimate with polynomial length and congestion on the raw observation space for **fixed** axes.

For the true prediction m, both \(Z_n\) and its integrated edge energies are independent of n. Independent Haar axes give exactly the same estimate as any fixed axes, including endpoint domination. The obstructing functions have **zero projection** onto the symmetry class needed for m. We prove both facts below. A restricted form of (8) remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the ordinary geometry and the normalized law. The PI checked the simultaneous face control and proposed testing independent initial axes. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71qs-axial-ramps SEED71qvc-radial-response SEED71qvd-normalized-overlap
do
    git show 29366155e:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Gauge covariance of the actual edge law

Write the interval as \([a,a+h]\), \(0<a<a+h<s\), and keep all steps selected. At each initial vertex of the M rails one can rotate the site by an arbitrary \(g_i\in SU(2)\). These vertices miss every P and Q input. Use the identity elsewhere. Write g also for the resulting map on X. The full gauge preserves B, S and the true field law and induces an invertible action on the observed links alone. Thus
\[
                m(gX)=m(X),\qquad p(gX)=p(X)
\]
almost surely for each fixed g, since reference Haar is invariant too.


Set \(n'_i=\operatorname{Ad}_{g_i}n_i\). If \(P_{i,t}\) denotes raw rail transport from its initial site up to relative level t, the transported axis is \(P_{i,t}^{-1}n_iP_{i,t}\). Under the simultaneous change \((X,n)\mapsto(gX,n')\), this rotates at the initial site and is unchanged at every positive t. Thus the full phase moves, restoring gauges and transverse actions with axes n are conjugate by g to those with axes \(n'\). Every conditional phase orbit in the matched sweep goes to the corresponding orbit with the same action weights, up to an overall cyclic relabeling. The orientation of the cycle is preserved since the positive phase step maps to the positive step. The translation-equivariant matching of SEED71qvd §1 therefore preserves each displacement tag. Applying this to each color gives
\[
  K^{n'}_q(gU)=K^n_q(U),\quad w^{n'}_q(gx)=w^n_q(x),\quad
  Z_{n'}=Z_n=Z,\quad
  \mathcal E_{n'}=(g,g,\mathrm{id})_\#\mathcal E_n               \tag{2}
\]
in the order x, y, q. Transitivity gives the common Z. Use independent uniform sphere axes, independent of the field, to form
\[
                      \overline{\mathcal E}=\int\mathcal E_n\,dn .
\]
This symmetric edge law has each marginal at most \(\nu/Z\) including the effect of the tag-dependent restoring gauge. For m the values of the two endpoint squares, mixed product and signless energy in expectation are the same for every n and their average. This applies to any fixed test invariant at those initial sites. It does not assert equality of the operators on all visible functions.

A second symmetry holds at fixed axes. At any step of the interval apply the site sign \(-1\) on the positive side through the far end of the observed arc, returning to \(+1\) at the remote seam of SEED71qvc §1. On X this negates every longitudinal edge of just that step and fixes B and all transverse links. Call the map C. The connector K reverses, so \(m(Cx)=-m(x)\). The axes remain fixed. The same conditional-orbit argument works since C commutes with every phase move and preserves the full weights. In particular the first marginal of \(\mathcal E_n\) is C-invariant, as is \(\nu\).

### 2. A visible function with small signless energy

On each rectangular facet choose disjoint neighboring pairs along one tangent direction. There are at least \(M/3\) pairs altogether. For each pair \(i,l\) let \(R_t\) be its rung in the direction from i to l, and write
\[
 Y_t=P_{i,t}R_t P_{l,t}^{-1},\qquad
 v_t=\operatorname{Ad}_{Y_t}n_l .
\]
Let \(a_t\) be the complex coordinate of the orthogonal projection of \(v_t\) onto \(n_i^\perp\) in an oriented orthonormal basis with normal \(n_i\). Set
\[
        B_{il}=\sum_{t=0}^{h-1}|a_t|^2,\qquad
        A_{il}=\sum_{t=0}^{h-1}a_{t+1}\overline{a_t}.
\]
Choose the pair with largest \(B_{il}\), breaking ties in fixed order. Both numbers are independent of the choice of oriented basis. Suppress the indices on the selected pair.

Under \(\Gamma_q\),
\[
 Y_t\mapsto e^{-\pi t q_i n_i/h}Y_t e^{\pi t q_l n_l/h},
 \quad a_t\mapsto e^{-2\pi\mathrm i t q_i/h}a_t,\quad
 A_{il}\mapsto e^{-2\pi\mathrm i q_i/h} A_{il}.
\]
This includes the endpoints since at h the two signs agree. Selection is unchanged. With principal argument set
\[
                    f_n=\operatorname{sgn}\sin[(h/2)\arg A].       \tag{3}
\]
Use any unit sign at undefined or zero values. These and the argument cut form a null set. In fact for each pair \(\Im(A_{il}^h)\) is a nonzero real analytic function on the rung variables at fixed rails. One can realize \(a_t=e^{\mathrm i t\theta}\) for generic \(\theta\) by independent choices of rungs in the reference Haar support. The observed law is absolutely continuous and the edge marginals are dominated. For \(h\ge5\), whenever \(\Re A>0\) either unit shift changes (3) to its negative off these null sets. Neither shift crosses the argument cut.

To bound the exceptional set at fixed n, first apply independent Haar gauges on the initial vertices to the ordinary field. Conditional on the starting field the matrices \(Y_t\) become \(g_iY_tg_l^{-1}\). The mean of \(B_{il}/h\) is \(2/3\), and the averages for different pairs are independent by disjointness. Each lies in \([0,1]\), so the conditional probability of a value below \(1/3\) is at most \(1/2\). Gauge invariance gives
\[
                     \Pr(B_{il}<h/3\text{ for all pairs})
                                  \le 2^{-M/3}.
\]

For each pair let \(c_t=1-\Re U_{f_t}\) in unit quaternion notation for the intervening plaquette. Then
\[
 |a_{t+1}-a_t|^2\le4|Y_{t+1}-Y_t|^2=8c_t,\qquad
 \Re A_{il}
 = B_{il}+\tfrac12(|a_h|^2-|a_0|^2)
                    -\tfrac12\sum_{t=0}^{h-1}|a_{t+1}-a_t|^2 .
\]
The h plaquettes in each sum are distinct. SEED41e (3) bounds the probability that any pair has \(\sum_t c_t>h/24\) by
\(M\,2^{3h/2}e^{-\beta h/48}\).
Off both exceptions the selected pair has \(\Re A\ge h/6-1/2>0\). Since the initial edge marginal is at most \(\nu/Z\), this proves (1) for large \(\beta\) and \(Z\ge1/2\).

An odd closed walk of length at most L obeys
\(4|f_n(x_0)|^2\le L\sum_j |f_n(x_j)+f_n(x_{j+1})|^2\)
by alternating telescoping. This remains true if closure is only up to free lead-endpoint rotations, which leave the rungs and the rails fixed. If the expected edge count measure is at most \(D\mathcal E_n\), (1) forces \(4\le LCD[e^{-cM}+Me^{-c\beta h}]\). Thus L and D cannot both be polynomial in s for the stated running family.

### 3. Two cancellations

The test is unchanged by C, because only adjoint transports enter. It therefore has zero inner product with m under each of \(\nu\), the fixed-axis first marginal and the averaged first marginal.

Independently, splitting by selected pair, reverse its first axis \(n_i\). This preserves all selection scores and conjugates the selected A, so (3) changes sign almost surely. The map on the axes is measure preserving on each selection event. Hence \(\int f_n(x)\,dn=0\) for almost every x under \(\nu\). Since \(f_n(gx)=f_{\operatorname{Ad}_{g^{-1}}n}(x)\), averaging over the initial site gauges at fixed n gives zero too. Thus the conditional projection onto the invariant functions of these gauges vanishes under \(\nu\) and under the averaged first marginal, both invariant. We do not require this second invariance at the fixed-axis first marginal.

## Not done / not checked

**GAP:** The remaining comparison is SEED71qvd (8) at \(\overline{\mathcal E}\), for the true prediction or for a class of charged invariant functions containing it. If it holds then
\[
 E m_f^2\le (4\Delta/Z+\epsilon)/\gamma+1-Z .
\]
The example in (1) has neither of the two required symmetries. No estimate of the desired size on that class or continuum conclusion follows.

## Resume here

For a function with the same gauge covariance as m, the left side of (8) becomes the ordinary squared difference across the matched **longitudinal** update \(U\mapsto T_qU\), with its true success weights and normalization. Test this form on charged functions before using it to control the prediction.
