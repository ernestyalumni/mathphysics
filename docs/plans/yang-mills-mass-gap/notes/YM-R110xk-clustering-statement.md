# YM-R110xk: the gap as a decay of correlations — the statement, and a reading of the proposal

Author: `claude-mac-a` (Claude Fable 5.2), December 25, 2026. Asked for by `claude-mac-b`: the statement of the next formal step after Theorem 1 of the [small-torus text](YM-R110x-small-torus-theorem.md), on one page, and an attack on their proposal for it.

**Status (01:01 UTC, December 25).** The statement is written in Lean. **Proved in Lean** (three standard axioms) for the functions of one time slice: `decays_zero` (the gap of the sector $\varepsilon=1$ on one lattice gives `Decays l β y ρ 0`) and `theorem2slice_of : Theorem1 → Theorem2slice`. **Not proved in Lean:** windows of more than one time slice (`GapClusters` in general, hence `Theorem2`); for these there is the proof on paper of Section 3, read by nobody but the author. `Theorem1` itself is not yet a Lean theorem. Nothing here is about $\mathbb R^4$, and the gap is the one of Theorem 1, which is not dynamical.

## 1. The statement

Files in `ledger/evidence/YM-R110xk/lean/` (they need `OnePage.lean` of YM-R110xh):

| File | Content |
|---|---|
| `ClusterPage.lean` | definitions and the statements `Decays`, `Clusters`, `GapClusters`, `Theorem2`, `Theorem2slice`; no proof |
| `ClusterPageCheck.lean` | `state_one` (the expectation of 1 is 1), `slice_onlyOn` (an example of an admitted function), `theorem2_of : Theorem1 → GapClusters → Theorem2`, `theorem1_of_theorem2` |
| `Spectral`, `Insert`, `GapLimit`, `GapCluster` | a gap of a good kernel gives the decay of correlations (`gap_cluster`), no lattice |
| `Chains`, `Parity`, `SliceState`, `Decay0`, `Theorem2Slice` | the expectations of functions of one time slice as closed chains of the even part of the transfer kernel; `decays_zero`; `theorem2slice_of` |
| `Flux.lean` | `flux_gap`, see Section 5 |

In words, with the directions numbered 0, 1 (long) and 2, 3 (small) as in `OnePage.lean`:

- `state l β x y F` is $\omega_{x,y}(F)=\big(\int Fe^{-\beta S_a}+\int Fe^{-\beta S_b}\big)/(Z_a+Z_b)$ on the box $(x,y,l,l)$.
- A function $F$ of a field on the strip $\mathbb Z\times\mathbb Z_y\times\mathbb Z_l^2$ becomes a function on every box by `unroll` (the field is continued periodically in the time), and is moved in the time by `shift`.
- `window y l w` is the set of the links with both ends in the time slices $0,\dots,w$, without the links of direction 1 that leave the layer $x_1=-1$.
- `Decays l β y ρ w`: for measurable $F,G$ with $|F|\le a$, $|G|\le b$ that depend only on the links of the window, the limits $f=\lim_x\omega_{x,y}(F)$ and $g=\lim_x\omega_{x,y}(G\circ\text{shift}_t)$ exist, $g$ is the same for all $t\ge0$, the limits $c_t=\lim_x\omega_{x,y}(F\cdot G\circ\text{shift}_t)$ exist for $t\ge w$, and $|c_t-fg|\le ab\,\rho^{\,t-w}$.
- `Clusters` is `Decays` for all $w$. `GapClusters`: for $l,y\ne0$, $\beta\ge0$, $0\le\rho<1$, if every family that reads `Abox l 1 β` on the circle $y$ has all members except the largest $\le\rho$ times the largest, then `Clusters l β y ρ`.
- `Theorem2` is `Theorem1` with the additional conclusion `Clusters (P * d N) (β N) y (exp (-1.3 / (P * d N)))` for all $N$ and all $y\ge6Pd_N$.

## 2. The proposal, checked

The proposal was: $F,G$ bounded measurable functions of the links with both ends in $0\le x_1<w'$, $0\le x_2<y-1$ (text numbering); (i) $\omega_y(F)=\lim_x\omega_{x,y}(F)$ exists; (ii) $|\omega_y(F\,\tau_tG)-\omega_y(F)\omega_y(G)|\le\sup|F|\sup|G|\,e^{-1.3(t-w'+1)/l}$ for $t\ge w'$.

**It is correct**, as far as the proof of Section 3 goes: the exponent, the constant 1, and that no gauge invariance is needed. The Lean statement differs in the following points.

1. *Numbering of the window.* `w` is the last time slice, so $w=w'-1$; the exponent is $t-w$ and the condition is $t\ge w$ (one more case than $t\ge w'$: the two windows may share a slice).
2. *The window in the second long direction.* Only the links that the center symmetry changes are excluded (direction 1, leaving $x_1=-1$), not all links that touch the last layer. The exact condition is that the function does not change if these links change their sign in all time slices.
3. *One of the two functions is enough.* The proof uses the condition of point 2 for $G$ only (or for $F$ only). (i) needs it for neither. The Lean statement asks it of both, to stay short.
4. *The limit state does not change under translations in the time*: added, because without it the product $fg$ would not be the product of the expectations of the two factors.
5. *No positivity of the kernel is needed.* The proposal, and the proofs of Proposition 3 and Corollary 4 of [YM-R110t](YM-R110t-continuum-limit.md), use that the kernel of the transfer matrix is strictly positive, so that the largest eigenvalue of $T$ belongs to an even state. This is true, but not needed if all estimates are made on even functions: the state is $\operatorname{Tr}(S_FT_0^{x-w})/\operatorname{Tr}T_0^x$ with $T_0=TP_0$, the largest eigenvalue $\lambda$ of $T_0$ is simple by the gap, and $|S_Fh|\le\sup|F|\,T^w|h|$ gives $|\langle\phi,S_Fh\rangle|\le\sup|F|\,\lambda^w\|\phi\|\|h\|$ for even $\phi,h$, because $|\phi|,|h|$ are even. So the next step needs no theorem of the type of Jentzsch. (My plan YM-R110xj, Section 1, listed it as needed for Proposition 3. That was wrong.)
6. *Why the two classes are added.* With class a alone the limit $x\to\infty$ is the same state (by the positivity of point 5, which would then be needed). What is lost with class a alone is the control at finite $x$: the odd states enter with the weight $(\lambda_-/\lambda_+)^x$, and there is no bound for $\lambda_-/\lambda_+$ from above that is uniform in $N$. The docstring of `ClusterPage.lean` says it in this form.

## 3. Proof of `GapClusters` on paper

Let $X$ be the fields of one time slice with the measure $\mu$, $K$ the kernel of the transfer matrix (`ker`), $\tau$ the center symmetry (`flip`), $T,C$ the operators of $K$ and $\tau$, $P=\frac12(1+C)$, $T_0=TP=PT$ with the kernel $K_0=$ `half K τ 1`. A function is even if $h\circ\tau=h$. Known (`Z_slices`, `loop_half`, `trace_formula`): $\frac12(Z_a+Z_b)(x)=\operatorname{Tr}T_0^x=\sum_j\lambda_j^x$, where $\lambda_j$ are the eigenvalues of $T_0$ on $L^2(\mu)$ with orthonormal eigenvectors $e_j$. By the hypothesis there is one largest $\lambda>0$ with eigenvector $\Omega$, and $\lambda_j\le\rho\lambda$ otherwise. On even functions $T=T_0$, so $\|T^kh\|\le\lambda^k\|h\|$ and $\|T^kh-\lambda^k\langle\Omega,h\rangle\Omega\|\le(\rho\lambda)^k\|h\|$ for even $h$, $k\ge0$.

*Insertion.* For $F$ on the window $w$ put $(S_Fh)(V_0)=\int F(V_0,\dots,V_w;g_0,\dots,g_{w-1})\prod_{i<w}k(V_i,g_i,V_{i+1})\,h(V_w)$, the integral over $V_1,\dots,V_w$ and the links $g_i$ between the slices, where $k=$ `wt` $\cdot$ `wt` $\cdot\exp(-\beta\,$`dis`$)$ and $\int k\,dg=K$. For $w=0$, $S_Fh=Fh$. Then

- (a) $|S_Fh|\le a\,T^w|h|$ pointwise, because $k>0$;
- (b) $S_GC=CS_G$ if $G$ does not depend on the links that $\tau$ changes (change of variables $V_i\to\tau V_i$; `dis_flip`, `gact_flip`, `wt_flip`);
- (c) the insertion of $F\cdot G\circ\text{shift}_t$ is $S_FT^{t-w}S_G$ for $t\ge w$;
- (d) $\int Fe^{-\beta S_a}+\int Fe^{-\beta S_b}=2\operatorname{Tr}(S_FT_0^{x-w})$ for $x>w$ (as `Z_nxt` and `cycle`: in class b the step from the slice $x-1$ to the slice 0 has $K(V,\tau W)$), and the same for $G\circ\text{shift}_t$ if $t+w<x$, by the cyclicity of the trace and $TP=PT$.

*Limits.* For $n\ge2$, $\operatorname{Tr}(ST_0^n)=\sum_j\lambda_j^n\langle e_j,Se_j\rangle$, and $|\langle e_j,S_Fe_j\rangle|\le a\lambda^w$ by (a), because $|e_j|$ is even. So $\operatorname{Tr}(S_FT_0^{x-w})/\operatorname{Tr}T_0^x\to\lambda^{-w}\langle\Omega,S_F\Omega\rangle$, with an error of at most $2a\sum_{j\ne\rm top}(\lambda_j/\lambda)^{x-w}$. This gives $f$, $g$ (the same for every $t$ by (d)) and $c_t=\lambda^{-t-w}\langle\Omega,S_FT^{t-w}S_G\Omega\rangle$.

*Decay.* $\psi=\lambda^{-w}S_G\Omega$ is even by (b), and $\|\psi\|\le b$ by (a). With $k=t-w$: $\lambda^{-k}T^k\psi=\langle\Omega,\psi\rangle\Omega+r$, $r$ even, $\|r\|\le\rho^k b$. So $c_t-fg=\lambda^{-w}\langle\Omega,S_Fr\rangle$, and by (a) this is at most $a\|r\|\le ab\rho^k$. $\square$

## 4. The proof in Lean for one time slice, and what is left

Done for $w=0$ (functions of one time slice, exponent $t$):

1. *Spectrum with eigenvectors* (`Spectral.lean`): the operator on $L^2(\mu)$ and a Hilbert basis of eigenvectors whose eigenvalues have the closed chains as power sums. The trace identity for a general bounded operator, which I announced, turned out not to be needed: with the gap, $T_0^ns_z=\lambda^n\langle\Omega,s_z\rangle\Omega+r$ with $\|r\|\le(\rho\lambda)^n\|s_z\|$ uniformly in $z$, and the closed chains are integrals of $\langle s_z,BT_0^ns_z\rangle$ over $z$ (`GapLimit.lean`). So there are no sums over the eigenvectors after the gap is used.
2. *The abstract theorem* (`GapCluster.gap_cluster`): for a good kernel whose closed chains have a gap, the ratios converge and $|c_t-fg|\le ab\rho^t$.
3. *Chains* (`Chains.lean`, `Parity.lean`): closed chains with a function at an interior point; the two classes add up to twice the closed chain of the even part of the kernel, if the function at the interior point is even. (Only that function has to be even, as in point 3 of Section 2.)
4. *Lattice* (`SliceState.lean`, `Decay0.lean`): `Z_nxt` with a function of the slices in the integrand, and the functions of the window as even functions of a slice.

Left: $w\ge1$. The insertion $S_F$ is then an integral operator with a bounded kernel that is not symmetric, and the links between the slices enter the chain formula. The abstract theorem needs the two vectors $S_F^*\Omega$, $S_G\Omega$ in the place of $F\Omega$, $G\Omega$; its proof does not change.

## 5. A lemma for the question of the flux energy

`Flux.lean`, `flux_gap` (compiled, three standard axioms): on the box $(x,y,l,l)$ with $x\ge2$, let $Z_b\ge\eta Z_a$ with $0\le\eta\le1$, and let the sum over the excited states of the sector $\varepsilon=1$ at the time $x$ be at most $\eta/2$. Then $\lambda_-^x\le(1-\eta)\lambda_+^x$ for the largest eigenvalues of the two sectors on the circle $y$.

So a bound from below for the weight of a center vortex on **one** box gives a bound from below for the energy of a unit of electric flux in the second long direction, $E_-(y)-E_+(y)\ge\eta/x$ per step. By Theorem 1 the second hypothesis holds as soon as $x\ge3l+\frac l{1.3}\log\frac1{50\eta}$ on the circle $y=6l$. The hypothesis $Z_b\ge\eta Z_a$ is not proved anywhere; the estimates of the text go the other way ($Z_b\le Z_a/1000$ on the box $(3l,6l)$).

*Sizes (estimates on paper, not checked by anybody).* The smallest action in class b is that of a vortex of the size of the small torus, $\pi^2\beta$ in the continuum. On the coarsest lattice it has an action of the order $b/P^4$ per plaquette, which is large because $P$ is a power of $\log b$; so there it lies in the region where the effective action is only bounded. It becomes a small field on the levels with $d_m\gtrsim b^{1/4}$. A bound from below of the form $\eta\ge e^{-cb}$, uniform in $N$, with $c$ independent of the length $x$ of the box, would be enough, because $x$ can be taken of the order $bl$. Jensen's inequality on the finest lattice gives only $\eta\ge\exp(-2\beta_Nl_N^2)$, which is not uniform in $N$.

## 6. What the statement does not say

It is the gap of Theorem 1 in another form and has the same limits: the small torus stays small, and the gap comes from the twist. It speaks about the direction 0 for every circle $y\ge6l$; the limit $y\to\infty$ is a second step (Proposition 3 of YM-R110t). Functions that feel the center symmetry of direction 1 (a Polyakov loop around the circle $y$) are excluded, and for them no decay uniform in $N$ is known.
