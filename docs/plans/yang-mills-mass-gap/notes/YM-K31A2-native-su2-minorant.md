# YM-K31A2: sharp native SU(2) single-link Haar minorant

## Status and scope

**Rigorous native Wilson calculation and finite-volume coupling bounds; not volume-uniform
thick-block contraction and not a continuum result.**

For the standard four-dimensional SU(2) Wilson action, a full heat-bath update of one link has a
strictly positive Haar-density lower bound that is uniform over every boundary staple and every
finite volume. This supplies a genuine worst-bad-pin escape probability for an isolated
single-link update. The same calculation also shows why the naive all-success block coupling
loses a factor exponential in the number of updated links and cannot establish the target
volume-uniform `R_T<1`.

No numerical simulation was performed. The only decimal below is evaluation of an exact closed
form.

## 1. Conditional staple law

Use the normalized Wilson weight

\[
 d\mu_\beta\propto
 \exp\!\left[\frac\beta2\sum_p\operatorname{ReTr}U_p\right]
 \prod_e dU_e .
\]

In four dimensions an interior link has `n=2(d-1)=6` incident plaquettes. With its boundary
fixed, reverse and cyclically permute plaquette factors as necessary to write its U-dependent
exponent as

\[
 \frac\beta2\operatorname{ReTr}(UA),\qquad A=\sum_{i=1}^6V_i,
\]

where each staple `V_i` is a product of SU(2) links and hence lies in SU(2).

Write the quaternionic matrix as

\[
 A=a_0I+i\,\mathbf a\cdot\boldsymbol\sigma,\qquad
 \lambda:=\sqrt{a_0^2+|\mathbf a|^2}=\sqrt{\det A}\in[0,6].
\]

If `lambda>0`, then `A=lambda W` for some `W in SU(2)`. Parameterizing SU(2) as the three-sphere
gives `ReTr(UW)=2 cos theta` after a Haar-invariant rotation. The conditional Haar density is
therefore

\[
 f_A(U)=\frac{e^{\kappa\cos\theta}}{Z(\kappa)},
 \qquad \kappa=\beta\lambda\in[0,K],\qquad K:=6\beta,
\]

and

\[
 Z(\kappa)=\frac2\pi\int_0^\pi\sin^2\theta\,e^{\kappa\cos\theta}\,d\theta
 =\frac{2I_1(\kappa)}{\kappa}
 =1+\frac{\kappa^2}{8}+\frac{\kappa^4}{192}+\cdots,
\]

with `Z(0)=1`. If `lambda=0`, the conditional law is exactly Haar.

## 2. Safe and sharp uniform minorants

The exponent lies in `[-kappa,kappa]`. Consequently
`e^{-K}<=e^{kappa cos theta}<=e^K` and `Z(kappa)<=e^K`, giving the elementary bound

\[
 \boxed{f_A(U)\ge c_0:=e^{-2K}=e^{-12\beta}.}
\]

A sharper bound needs no assumption that aligned staples maximize the normalization. Define

\[
 m(\kappa):=\frac{e^{-\kappa}}{Z(\kappa)}.
\]

Then

\[
 \frac1{m(\kappa)}
 =\mathbb E_{\rm Haar}[e^{\kappa(1+\cos\theta)}]
\]

is strictly increasing for `kappa>0`, so `m(kappa)` is strictly decreasing. Since
`kappa<=K`,

\[
 \boxed{f_A(U)\ge c_*:=m(K)=\frac{K e^{-K}}{2I_1(K)}.}
\]

This is the optimal constant uniform over all staple configurations and all `U`: identical
aligned staples realize `lambda=6`, and the anti-aligned link attains `m(K)`. Alignment is used
to establish sharpness only after monotonicity has proved the bound. Also `c_*>=c_0` because
`Z(K)<=e^K`.

At

\[
 \beta=\frac{11949}{5000}=2.3898,\qquad
 K=6\beta=\frac{35847}{2500}=14.3388,
\]

the safe exact constant and its decimal evaluation are

\[
 \boxed{c_0=\exp\!\left(-\frac{35847}{1250}\right)=e^{-28.6776}
 \approx3.511369768976303\times10^{-13},}
\]

while the sharp constant is

\[
 \boxed{c_*=\frac{(35847/2500)e^{-35847/2500}}{2I_1(35847/2500)}.}
\]

Both are densities with respect to **normalized Haar measure**.

### Falsification controls

For `n` incident plaquettes, replace `K=6 beta` by `K=n beta` everywhere.

* **Wrong plaquette count:** aligned staples and the anti-aligned link attain `m(6 beta)` in
  four dimensions. For sufficiently large beta, substituting a smaller `n` into `e^{-2n beta}`
  produces a purported lower bound larger than this true minimum and is therefore false.
* **Zero coupling:** `K=0`, `Z(0)=1`, and the continuous limits give `c_0=c_*=1`; the law is
  exactly Haar.
* **Large coupling:** `I_1(K)~e^K/sqrt(2 pi K)` implies

  \[
   c_*\sim\sqrt{\frac\pi2}\,K^{3/2}e^{-2K}.
  \]

  Thus the exponential scale `e^{-12 beta}` is unavoidable. Dropping the normalization loss and
  using only `e^{-6 beta}` eventually overestimates the minimum.

## 3. Exact heat-bath coupling

For either `c=c_0` or `c=c_*`, `f_A-c>=0`. The identity

\[
 f_A=c+(f_A-c)
\]

gives an exact coupling at every one-link heat-bath update: with probability `c`, set both copies
to one common Haar sample; otherwise sample each from its nonnegative normalized residual
`(f_A-c)/(1-c)`. The staples may differ between copies. Conditional on the entire preceding
history, common-Haar success has probability at least `c`.

Raw terminal equality implies equality modulo gauge. Therefore raw-disagreement upper bounds
also upper-bound a modulo-gauge terminal cost whenever the corresponding schedule and coupling
are admissible.

## 4. What the minorant proves

### 4.1 Isolated one-defect escape

Assume specifically that:

1. two configurations initially differ only at link `ell`;
2. every other link is identical across the pair and frozen;
3. only `ell` is updated `T` times;
4. after coalescence, subsequent updates are coupled identically.

Failure requires no common-Haar success in any update, so

\[
 \boxed{R_{\ell,T}\le(1-c)^T.}
\]

This is genuine **single-link worst-bad-pin escape** with a volume-independent constant.

If other links are frozen separately but may differ between copies, no full-terminal agreement
follows. A Wilson loop disjoint from `ell` can retain different gauge-invariant traces forever.

### 4.2 Sequential all-link sweeps

Let a finite volume contain `N` links and update each exactly once per sweep. Conditional on
every preceding history, the probability that all `N` updates are common-Haar successes is at
least `c^N`, by the chain rule; no independence of the boundaries is needed. On that event every
link is set to the same value in both copies and is not revisited, so the sweep ends in raw
equality. Hence

\[
 \boxed{R_1\le1-c^N.}
\]

After an all-success sweep, identical coupling preserves coalescence. If `T` counts complete
sweeps,

\[
 \boxed{R_T\le(1-c^N)^T.}
\]

For the safe constant, `c_0^N=exp(-N 35847/1250)`. The all-success event is sufficient, not
necessary; these are rigorous upper bounds, not estimates of actual failure probabilities.

For a periodic block schedule, the same argument applies only after enumerating its constituent
link updates and paying the corresponding all-success product. It does not remove the volume
loss.

## 5. Why this is not thick-block contraction

A common-Haar success at one later link controls only that link. Earlier failed updates can
leave other disagreements or create new ones because the two new values depend on different
staples. Thick-block updates can regenerate and transport many discrepancies.

For an explicit modulo-gauge obstruction, suppose earlier updates leave a plaquette `Q`,
disjoint from the final updated link, with

\[
 \operatorname{ReTr}P_Q^{(1)}=2,\qquad
 \operatorname{ReTr}P_Q^{(2)}=-2.
\]

The final single-link success leaves `Q` untouched. Since plaquette trace is gauge invariant,
the terminal configurations cannot be gauge equivalent. Success at one link inside a thick block
likewise says nothing about its other links and gauge-invariant holonomies.

For every fixed finite `N`, `c^N>0`, so the sweep argument gives `R_1<1` and geometric decay in
repeated sweeps. But for fixed `T`,

\[
 (1-c^N)^T\longrightarrow1\qquad(N\to\infty).
\]

Thus this method gives **no fixed-`T`, volume-uniform** bound `R_T<=rho<1`. Reaching a fixed
failure level by this method requires `T` of order `c^{-N}`, exponential in volume. This is not
an impossibility theorem for other couplings.

The continuum limit grows `N`, decreases lattice spacing, and ordinarily increases Wilson beta,
which makes `c` still smaller. No volume-uniform mixing estimate, correlation decay, or mass-gap
statement follows.

## Resume here

The native calculation closes the narrow question of whether single-link conditional densities
have a uniform positive lower bound: they do, with sharp constant `c_*`. The open problem is to
avoid the all-success product by controlling disagreement propagation and obtaining a
volume-independent thick-block or multiscale terminal comparison. Improving `c_0` to `c_*`
cannot solve that scaling obstruction.
