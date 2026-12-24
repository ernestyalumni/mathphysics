# Referee report on YM-GLUE15, sections 1 to 4

Model: Kimi K3.1 Pro. Asked on December 24, 2026 (UTC) to find an error in the version at commit c5eefe2f, given together with sections 1 and 2 of YM-GLUE4. Unedited answer below.

---

## 1. Facts (a) and (b); sequential updates

**Verdict: correct.**

For \(a_W=\sup|v_W|\),
\[
a_W\le \sum_{X:X\cap W\ne\varnothing}\sup|V_X|
\le |W|\,\eta .
\]
Consequently, the density of \(\gamma_W^S\) with respect to \(\gamma_W^0\) is at least \(e^{-2a_W}\ge p_W\). Thus \(\gamma_W^S-p_W\gamma_W^0\) is a positive measure of mass \(1-p_W\), giving the stated kernel \(\nu_W\).

For (b), after normalization the total-variation bound is indeed
\[
\operatorname{TV}\le \tanh(D/2)\le D/2.
\]
Here \(D/2\) is the sum of \(\sup|V_X|\) over terms meeting both \(W\) and \(\Delta\). Choosing \(l\in X\cap\Delta\), one has \(\operatorname{diam}X\ge d(l,W)\), and hence
\[
D/2\le \eta\sum_{l\in\Delta}e^{-\kappa d(l,W)}.
\]
There is no missing factor of \(2\).

Sequential updating is necessary in general: a term \(V_X\) can couple two blocks updated in the same step, so their simultaneous conditional product need not preserve \(m_S\). Each separate heat-bath update does preserve \(m_S\). For \(S_0\), the schedule makes the order irrelevant.

## 2. Lemma

**Verdict: correct with a small formal repair.**

The weight hypothesis should be written explicitly as
\[
\omega(e)\le e^{\lambda d(e,x)}\omega(x)\qquad\text{for all links }e,x,
\]
rather than leaving \(l\) formally unquantified.

With this reading, the block estimate and its summation are correct. The pin contributions are finite and local; the remaining sums are uniformly finite because \(\lambda<\kappa\). Earlier outputs in a step cannot be \(S_0\)-pins of a later block, so within-step influence uses only the \(\eta\)-term. If \(Z\) denotes the cumulative weight of newly created differences, then
\[
Z\le c_1D+c_2\eta Z,
\]
and the final weight is at most \(D+Z\). Thus one step multiplies it by at most \(1+2c_1\), and \(qT+1\) steps give a volume-independent \(C_2\).

The gauge minimum is used when reducing a general initial pair to one-link changes through an optimal gauge transformation and covariance. The coupling estimate itself proves a stronger **raw weighted-mismatch** estimate, which needs no gauge covariance.

## 3. Proposition

**Verdict: correct, provided the raw-weight version of the Lemma is stated explicitly.**

The distance arithmetic is correct:
\[
d(W,l)\ge 2R+3-h,\qquad d(\partial W,l)\ge2R+2-h\ge R+2,
\]
using \(h\le R\). Hence an outside-\(I\) update is not a cone update and has no pin in \(F_l^+\).

Since \(F_l\subset F_l^+\), replacing \(F_l^+\) by \(1\) makes the modified outside updates independent of all reachable sets. Also \(W\cap F_l^+=\varnothing\), so (b) applies to the modification. The constant \(c_3\) in (1) is finite uniformly in the volume: for \(l'\in F_l^+\),
\[
e^{\lambda d(l,W)}e^{-\kappa d(l',W)}
\le e^{\lambda(R+1)}e^{-(\kappa-\lambda)d(l',W)}.
\]

On the coin event,
\[
\mathbb P(G^c)\le\sum_{i\in I}(1-p_{W_i})
\le \sum_{i\in I}2|W_i|\eta\le c_4\eta ,
\]
with \(I\) bounded independently of the volume.

On \(G\), the common part is autonomous and identical from \(U\) and \(U'\). Every backward ancestor relevant to the cone histories or the cost lies in \(I\) and therefore uses \(\gamma^0\); its law is consequently the box \(S_0\)-law. Conditioning on the finite common variables \(B\) and extending the \(S_0\) coupling is valid. The weighted cost is at most
\[
e^{\lambda(R+1)}R_T(S_0)\,\omega(l).
\]

Off \(G\), the bounded source from \(I\), followed by the raw-weight propagation estimate, gives \(C_1\omega(l)\). This is also why the displayed citation of the Lemma needs the small repair above: the modified kernels are not gauge covariant, but the raw estimate still applies to them.

The resulting bracket and the choices first of \(\lambda\), then of \(\eta_0\), are correct. Covariance of \(Q_S\) itself suffices for the final one-link path argument.

## 4. Clustering

**Verdict: correct.**

If an update does not meet \(A'\), then \(g\) is unchanged by that update and \(K(g\phi)=gK\phi\); invariance of \(m_S\) therefore gives invariance of \(m^g\). Gauge invariance of \(g\) is not needed.

There are at most \(qT|A'|\) updates meeting \(A'\), because the blocks within each step are disjoint. For such a block,
\[
\omega(W)\le |W|e^{\lambda\operatorname{diam}W}
e^{-\lambda d(A,A')}.
\]
Telescoping against the process in which these updates are omitted, followed by the contraction inequality, gives
\[
W\le C_2c_6|A'|e^{-\lambda d(A,A')}+\rho W,
\]
and hence the displayed bound.

Gauge invariance of \(f\) is what ensures \(|f(U)-f(V)|\le\operatorname{osc}(f)d_\omega(U,V)\). This argument applies verbatim to gauge-invariant winding and Polyakov loops; no additional locality assumption on \(f\) is missing.

## 5. Theorem and quantifiers

**Verdict: correct as displayed.** The constants are fixed for the base action \(S_0,T,\) schedule and \(\kappa\), and then work uniformly for all admitted \(V\) and all admitted tori.

The informal final sentence should say “a neighborhood of **each such base action**.” A single neighborhood of the entire set of base actions, with constants uniform across all base actions, does not follow.
