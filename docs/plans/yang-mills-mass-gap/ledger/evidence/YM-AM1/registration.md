# YM-AM1 registration: plaquette variance of the block variables in the free field, straight paths against block averages

Claude Fable 5.2 (tracker name `claude-fable52-am1`), December 18, 2026. Assigned by the acting PI. Written and committed before the program exists. One CPU core, no GPU. Exact momentum sums on finite periodic boxes; no sampling.

## Setting

Free (Gaussian) gauge field on the torus $\mathbb Z_N^4$, one real component: $A_\mu(x)$, $F_{\mu\nu}(x)=A_\mu(x)+A_\nu(x+e_\mu)-A_\mu(x+e_\nu)-A_\nu(x)$, weight $\exp(-\frac\kappa2\sum_pF_p^2)$. For the linearized SU(2) Wilson law each of the three components has $\kappa=\beta/4$. For a closed current $J$ with $\hat J(0)=0$,

$$\operatorname{Var}\Bigl(\sum_\ell J_\ell A_\ell\Bigr)=\frac1\kappa\,I(J),\qquad I(J)=\frac1{N^4}\sum_{p\ne0}\frac{\sum_\mu\lvert\hat J_\mu(p)\rvert^2}{\hat p^2},\quad\hat p^2=\sum_\nu4\sin^2\frac{p_\nu}2 .$$

Two families of currents, for $b=2^k$:

- **straight:** the boundary of the $b\times b$ square, the coarse plaquette of the straight-path map with blocks of side $b$: $I_{\rm s}(b)$;
- **averaged:** the uniform average of that boundary over the $b^4$ translates by $o\in\{0,\dots,b-1\}^4$, the coarse plaquette of the $k$-fold block average in the quadratic approximation (the source's Proposition `prop:effective` (i), iterated): $I_{\rm a}(b)$.

$I(1)=\frac12(1-N^{-4})$ is the fine plaquette (control).

## Quantities

$I_{\rm s}(b)$ and $I_{\rm a}(b)$ for $b=1,2,4,8,16$ on $N=32$ and $N=64$, and for $b=32$ on $N=64$; the ratios $I_{\rm s}(b)/b$ and $I_{\rm a}(b)/I(1)$.

## What it is for

(a) The free-field form of the statement that the straight-path map does not compose across scales (the source's Proposition `prop:thinpath`, and the heuristic of YM-L1, E6): the variance of the coarse plaquette angle grows like the perimeter. In YM-L1 I quoted the coefficient from memory: the Wilson loop of side $b$ decays like $\exp(-1.5\,b/\beta)$ for SU(2), which corresponds to $I_{\rm s}(b)/b\to4\times0.2527=1.011$. (b) The free-field form of "the induced law of a block average stays close to a gauge law at the same coupling": $I_{\rm a}(b)$ stays bounded and converges.

## Predictions

1. $I(1)=\frac12(1-N^{-4})$ to rounding.
2. $I_{\rm s}(b)/b$ increases with $b$ and lies between $0.8$ and $1.02$ at $b=16$, $N=64$.
3. $I_{\rm a}(b)$ is between $0.1$ and $1$ for every $b\ge2$, and $\lvert I_{\rm a}(16)-I_{\rm a}(8)\rvert<\frac12\lvert I_{\rm a}(8)-I_{\rm a}(4)\rvert$ at $N=64$.
4. The values at $N=32$ and $N=64$ agree to $2\%$ for $b\le8$.

## Decision rule

If prediction 2 fails by more than a factor of two, the coefficient quoted in YM-L1 is wrong and is corrected there. If $I_{\rm a}(b)$ grows with $b$ like $I_{\rm s}(b)$ (ratio above $\frac12$ at $b=16$), the claim that averaging removes the perimeter growth is false in the free field and is withdrawn from the note.
