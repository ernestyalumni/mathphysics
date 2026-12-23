# YM-K31C: exact heat-bath controls and certificate requirements

## Status and scope

**Rigorous exact controls and conditional rational arithmetic; N41F11 artifacts not replayed.**

This packet derives a native SU(2) `beta=0` coupling control, a one-plaquette linear-response
control, and a reversible-chain contraction control. It also checks the final rational comparison
reported by N41F11, conditionally on that note's inputs. It does not independently regenerate the
joined rows, modular certificates, simplex covers, or full-spin tails. No numerical measurement
was performed.

Sources inspected were `YM-W2-layer-strong-coupling.md` and
`YM-N41F11-complete-connected-corner.md`. Independent cross-family review and artifact reduction
remain pending.

## 1. SU(2) heat-bath control at zero coupling

Write `chi(U)=Tr U` for the fundamental SU(2) character and use the Wilson weight

\[
 d\mu_\lambda\propto \exp\{\lambda\sum_p\chi(U_p)\}\prod_e dU_e .
\]

Here `lambda` is explicitly the coefficient of `chi`; if the action is written
`(beta/2)Tr U_p`, then `lambda=beta/2`. Haar orthogonality gives

\[
 \int\chi(U)\,dU=0,\qquad \int\chi(U)^2\,dU=1.
\]

**Proposition 1.1.** Suppose two configurations differ only at link `e`. At `lambda=0`, update
`e` in both configurations with the same Haar draw. Their conditioned boundaries are identical,
the single-link conditional law is Haar independently of all staples, and the output
configurations agree pathwise. Their output total-variation distance is exactly zero.

A certificate or implementation asserting a nonzero exact discrepancy for this control is
therefore falsified; a nonzero upper bound is merely non-sharp.

If a different link `f` is updated at zero coupling, its updated marginal again agrees pathwise
under a common Haar draw, while the original disagreement at `e` remains unchanged. This
distinguishes updated-link agreement from full-configuration agreement.

## 2. Direct different-link influence can be linear

Collect the staples around an updated link `f` into ordered products `A_1,...,A_m`, using
inversion or right translation where necessary. The conditional density relative to Haar is

\[
 p_{\mathbf A}(V)=Z_\lambda(\mathbf A)^{-1}
 \exp\{\lambda\sum_{r=1}^m\chi(VA_r)\}
 =1+\lambda\sum_{r=1}^m\chi(VA_r)+O(\lambda^2)
\]

for a fixed finite graph.

* If `f` and the originally disagreed link share no plaquette, no `A_r` depends on that link and
  the single-update conditional law is exactly unchanged.
* If they share a plaquette, direct dependence can first appear at order `lambda`, not
  necessarily at order `lambda^2`.
* In a spin-`j` response channel, products of fewer than `2j` fundamental characters cannot
  contain spin `j`; character orthogonality excludes terms below order `lambda^{2j}`. This is a
  first-possible-order statement, not a claim that the coefficient is always nonzero.

For one plaquette,

\[
 p_A(V)=Z_\lambda^{-1}e^{\lambda\chi(VA)},\qquad
 Z_\lambda=\int e^{\lambda\chi(V)}\,dV .
\]

For `A=I` and `A=-I`, respectively,

\[
 \mathbb E_I[\chi(V)]=\lambda+O(\lambda^2),\qquad
 \mathbb E_{-I}[\chi(V)]=-\lambda+O(\lambda^2),
\]

using the two Haar moments above. The response difference is `2 lambda+O(lambda^2)`. Changing one
boundary link from `B` to `-B`, with the other staple links chosen so that initially `A=I`,
realizes this pair. Thus a blanket assertion that direct different-link influence starts only
quadratically is false. Conversely, a universal nonzero linear coefficient is also false: it can
vanish without a shared plaquette, for special boundary changes, or in higher-spin channels.

This calculation does not derive W2's reported strong-coupling coefficient or theorem.

## 3. Exact reversible-chain contraction control

On `X={+1,-1}` with `pi=(1/2,1/2)`, take

\[
 P=\begin{pmatrix}3/4&1/4\\1/4&3/4\end{pmatrix}.
\]

Detailed balance holds. On every centered function `f=(c,-c)`,

\[
 Pf=\frac12f,\qquad
 \operatorname{Var}_\pi(Pf)=\frac14\operatorname{Var}_\pi(f).
\]

Hence the exact centered `L^2` operator norm is `1/2`, certified by

\[
 P|_{\pi^\perp}=\frac12I,\qquad I-P_0^*P_0=\frac34I\succ0.
\]

The two rows also have total-variation distance exactly `1/2`. Any certificate claiming a
strictly smaller exact constant for this control is false; this distinguishes an exact quantity
from a merely sufficient upper bound.

## 4. Conditional N41F11 rational check

N41F11 reports, for its fixed finite graph,

\[
 e_{\rm join}<\frac5{24},\qquad
 K_1\le\frac{e_{\rm join}}{(1-e_{\rm join})^2}I
\]

on centered functions, together with the diameter condition

\[
 q\ge\frac{e_{\rm join}}{1-3e_{\rm join}+e_{\rm join}^2}.
\]

Conditional on those inputs, rational arithmetic gives

\[
 \frac{5/24}{1-3(5/24)+(5/24)^2}=\frac{120}{241}<\frac12.
\]

Moreover, for `h(e)=e/(1-3e+e^2)`, the denominator is positive on `[0,5/24]` and
`h'(e)=(1-e^2)/(1-3e+e^2)^2>0`, so the endpoint bound applies to every admitted
`0<=e_join<5/24`.

Since `e/(1-e)^2` is increasing on `0<e<1`,

\[
 K_1<\frac{120}{361}I<\frac13I
 =\frac{q}{1+q}I\quad(q=1/2).
\]

Using only `K_2>=0`,

\[
 (1+q)K_1-K_2\le\frac32K_1<\frac12I=qI.
\]

Conditioning on each admitted pin `b` gives `D_{2,b}<=(3/2)D_{1,b}`. This checks only the final
arithmetic. It supplies no nontrivial estimate on `K_2`, no two-step contraction, and no
independent verification of the acquired inputs.

## 5. Independently checkable certificate schema

A verifier that does not trust the original acquisition program needs at least the following.

### Original measure and scope

* The 12-site, 17-link, six-oriented-face incidence data, time-ring pins, terminal window, shared
  edge, and transfer direction.
* Isotropic `beta_t=beta_s=11949/5000`, Haar normalization, Wilson-action normalization, and the
  precise `L_j,K_j,D_{j,b}` Hilbert spaces, centered tests, and norms.

### Gauge quotient

* The site-gauge action, quotient/gauge-fixing map, fundamental-domain/Jacobian justification,
  and pushforward of the original pinned Wilson measure.
* Identification of the genuine shared edge after reduction.
* Treatment of the single common simultaneous conjugation of both corner outputs; two independent
  residual rotations are not equivalent.
* Exact reduced/Fourier maps, normalizations, and the six one-corner moments.

### Directed rows and coupling semantics

* Source law, target law, pin, ancestors, direction, and normalization for every joined row.
* Exact directed pinned Wilson marginals, common pin/exterior, shared-edge and common-rotation
  laws, projected electric law, magnetic half-weights, and normalized return profile.
* The return profile's convex-mixture representation and the treatment of unequal ancestor
  corners through the joined estimate.
* Full electric representation with cap-two and tail errors separated. Product couplings,
  independent residual gauges, or a cap-two surrogate without tail enclosure are insufficient.

### Exact arithmetic and domain cover

* Rational entries or rigorous intervals, scaling/denominator conventions, directed rounding,
  and propagation of entry error to the joined-row operator norm.
* Prime list, modular slots, CRT modulus, rational-reconstruction bounds, uniqueness proof, and
  held-out evaluations.
* Exact chart maps, denominator positivity, simplex vertices/subdivisions, ancestor sectors,
  overlap coverage including closed boundaries, Bernstein coefficients, retry partitions, and
  exact merge coverage. A digest proves artifact identity, not coverage or sign.

### Full-spin tails and final implication

* The cap definition, surrogate/omitted decomposition, omitted-row norm, shared-frame mean
  difference, uniform mean lower bound, ANOVA weights, and propagation into the final joined-row
  formula.
* Exact rational derivation of `e_join`, `K_1`, and `q`, with a separate statement that `K_2>=0`
  is the only second-step input.

At least two falsifying controls should remove a required shared face and perturb a required
coefficient to a negative value; an independent verifier must reject both. The beta-zero,
one-plaquette linear-response, and reversible-chain controls provide additional semantic checks.

## Truth-label audit and resume

Even complete artifact verification would establish only the stated finite graph, one elementary
step, fixed coupling, and admitted pins. It would not establish arbitrary lateral spatial pins,
volume-uniform overlapping-block comparison, a thermodynamic limit, a fixed physical stride, or
a continuum mass gap.

Resume by independently regenerating the gauge-quotient pushforward and directed joined rows,
then replaying the modular reconstruction, all root/simplex covers, full-spin tails, and final
rational implication with separate exact/interval arithmetic. Require the controls above to pass
before issuing a verification verdict. Until that independent reduction exists, this packet is
an analytic control note, not an N41F11 audit receipt.
