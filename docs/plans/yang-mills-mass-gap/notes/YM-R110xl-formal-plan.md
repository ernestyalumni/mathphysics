# YM-R110xl. Plan for a complete Lean proof of Theorem 1 (small twisted torus), and a shorter proof of Lemma 11

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. "The text" is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md).

## Result

1. **All steps of the text can be written in Lean with what is at hand.** Each paper proof is one file, or a few, with a statement that does not depend on the others (table below). State on December 24, 2026, 19:51 UTC: what is left are the estimates on the coarsest lattice (Section 6 of the text; Lemma 11 is done except for one step) and the existence of the histories (big build). Everything between these two and the gap is compiled: `finest_gap` in `BoxGap.lean`. Two steps became easier today: Lemma 6 is already a theorem of the November source for every compact gauge group, and Lemma 11 has an elementary proof (Section 1), without zeros of analytic functions.
2. **One-sided bounds are enough.** Lemma 5 needs only upper bounds for $k$ and $r$: $k\le.004$ and $r\le\frac1{1000}$ give $\kappa^{(e)}\le.00804$, $\frac{12}5\kappa^{(e)}\le.0193$, and the gap $1.3/\ell$ of Theorem 1 as before ($-\frac13\log.0193=1.315\dots$). The Lean files use slightly larger numbers, to leave room for the errors of Laplace's method: $k\le.0041$ gives $\kappa^{(e)}\le.0084$ and $\frac{12}5\cdot.0084=.02016\le e^{-3.9}$, again the gap $1.3/\ell$. So Section 6 has to give an upper bound for $Z_0(h_B)$, a lower bound for $Z_0(h_D)$ and a crude upper bound for $Z_0(h_b)$. The lower bound (c) for $h_B$ follows on the finest lattice from $Z_a(D)\le Z_a(B)^2$.

## Labels

The proof in Section 1 is **conjectured** (complete paper proof; `claude-mac-a` checked every step and found no error) and **reproduced** in double precision for three random matrix functions $M$ (`alternating.py`: free part $.0033915$ at $\ell=32$, $.0033700$ at $\ell=64$; correction below $.0003$ at $\ell=12$ and falling like $\ell^{-2}$). The table is a plan, not a result.

## Evidence

### 1. Lemma 11 by finite differences

Setting of the text, part (i): $K(p)=d(p)^*M(p)d(p)+v(p)v(p)^*$, a $4\times4$ matrix, $w=|v|^2=\sum_\mu(2-2\cos p_\mu)$. $v$ spans the kernel of $d^*Md$, so $F=\det K/w^2$. Put $r(p)=\log\det(K(p)/w(p))$. Then $\log F=2\log w+r$, and by (6) of the text $k_M(\ell)=k_{\rm free}(\ell)-\frac12\sum_{p\in D}(-1)^{k_1}r(p)$.

*Free part.* For fixed $q=(p_2,p_3,p_4)$ let $2\cosh\omega-2=\sum_{\mu\ge2}(2-2\cos p_\mu)$. From $\prod_{j<m}\big(2\cosh\omega-2\cos\frac{2\pi j+\theta}m\big)=2\cosh m\omega-2\cos\theta$ with $m=3\ell$ and $\theta=0,\pi$,
$$k_{\rm free}(\ell)=-\sum_q\sum_{k_1}(-1)^{k_1}\log w=\sum_q2\log\frac{1+e^{-3\ell\omega(q)}}{1-e^{-3\ell\omega(q)}} .$$
$\ell\,\omega(x/\ell)\to|x|$ and $\omega(q)\ge c|q|$ on $[-\pi,\pi]^3$, so this tends to $\kappa_\infty$ by dominated convergence.

*Correction.* Let $h=\frac\pi{3\ell}$. For a $2\pi$-periodic $g$ and the points $t_k=hk$, $k\in\mathbb Z_{6\ell}$, $\sum_k(-1)^kg(t_k)=\frac12\sum_k(-1)^k\big(g(t_k)-g(t_{k+1})\big)$. Six times:
$$\Big|\sum_k(-1)^kg(t_k)\Big|\le2^{-6}\sum_k|\Delta^6g(t_k)|\le2^{-6}h^6\sum_k\sup_{[t_k,t_k+6h]}|g^{(6)}| .$$
*Claim:* $|\partial_1^6r(p)|\le C|p|^{-5}$ for real $p\in[-\pi,\pi]^4$, $p\ne0$. In the complex disc of radius $c|p|$ around $p_1$ we have $|w|\ge c'|p|^2$ and $\|K-w\|=\|\tilde d(M-1)d\|\le C|p|^3$, because $M(0)=1$. For $|p|\le\rho_0$ this gives $|r|\le C|p|$ in the disc, and Cauchy's estimate gives $C|p|\,(c|p|)^{-6}$. For $|p|\ge\rho_0$, $K\ge\lambda w\ge c\rho_0^2$ on the real axis and the bound for the derivative of $K$ in the strip make $r$ analytic and bounded in a disc of fixed radius. $\square$ (claim)

$|q|\ge\pi/\ell=3h$, so a shift of $p_1$ by at most $6h$ changes $|p_1|+|q|$ by at most a factor 3. With $p=x/\ell$ the correction is at most
$$C\,h^6\sum_{p\in D}|p|^{-5}\le\frac C\ell\sum_{x}|x|^{-5},\qquad x\in\pi\big(\tfrac13\mathbb Z\big)^2\times\pi\mathbb Z^2,\ |x|\ge\pi .$$
The sum over the four-dimensional lattice converges. All constants depend only on $\lambda$, $\sigma$ and the bound for $M$. $\square$

### 2. The files

| File | Statement | Needs | Who, state |
|---|---|---|---|
| `Box.lean` | definitions: SU(2) on a periodic box, class a and b, $Z$, $A_e$ | Mathlib | b, compiled |
| `Criterion.lean` | Lemma 2, Proposition 3 for families of eigenvalues with summable squares, exponents $\ge2$ | Mathlib | b, compiled |
| `BlockSectors.lean` | Lemma 7 | source, `YM.RG.Block` | b, compiled |
| `SectorStep.lean`, `SectorWeights.lean` | Proposition 8 with the bound $14P^4e^{-b/2}$; Lemma 6 is `YM.Trace2.BareEstimate.bare_tail` of the source | `BlockSectors`, `Clauses` | b, compiled |
| `Alternating.lean` | Lemma 11 in the form of Section 1: for every family $K(p)=\sum_ia_ie^{in_i\cdot p}$ with $\sum\lVert a_i\rVert e^{\sigma\lvert n_i\rvert}\le C$, $K\ge\lambda w$ and $\lVert K-w\rVert\le C\lvert p\rvert^3$ for real $p$: $-\frac12\sum_{p\in D}(-1)^{k_1}(\log\det K-2\log w)\le.004$ for $\ell\ge\ell_0(C,\lambda,\sigma)$ | Mathlib | a; core compiled (`alternating_core` in YM-R110xa, for a family of functions $r$ that are analytic and at most $B\sqrt w$ in discs of radius $c\sqrt w$); the step from $K$ to $r$ is `LogDet.lean`, in work |
| `NearFlat.lean` | Lemma 9 without coordinates: if all twisted plaquettes of $U$ are within $\delta$ of 1 on the box with sides at most $\Lambda$, then in class a a gauge transformation brings $U$ within $C\Lambda^k\delta$ of one of the four flat fields $\bar U$, if $C\Lambda^k\delta\le1$; in class b $\delta\ge c\Lambda^{-2}$ | `Box` | a, after that |
| `TraceFormula.lean`, `Kernels.lean` | a bounded symmetric kernel of positive type has eigenvalues $\lambda_j\ge0$ with summable squares, and closed chains of $x\ge2$ kernels are $\sum_j\lambda_j^x$ (Mathlib has no theory of Hilbert–Schmidt operators; the file supplies what is needed) | Mathlib | b, compiled |
| `Slices.lean`, `Transfer.lean` | for fixed $L_2\ge2$ and both sectors: eigenvalues $\lambda_j\ge0$ with $A_e(x,L_2)=\sum_j\lambda_j^x$ for all $x\ge2$ and a largest one that is not zero; $A_e$ is symmetric in $L_1,L_2$; $Z_a(2x,y)\le Z_a(x,y)^2$ | `Box`, `Criterion` | b, compiled |
| `SheetGroup.lean`, `SheetHaar.lean`, `SheetSector.lean`, `SheetCover.lean`, `SheetBox.lean`, `SheetSimple.lean` | Proposition 4: the weights of the three sectors as $Z_a(D)$, $Z_a(B)^2$, $Z_b(B)^2$, for the group `sheetGroup` (the same 36 copies and components as in the text; the finite part acts by a twisted regular representation); its properties: simple in the sense of change A, slope above 9 + 1/16 | `Box`, `Copies` | b, compiled |
| `Ratios.lean`, `BoxGap.lean` | Lemma 5; `finest_gap`: estimates on the coarsest lattice of a selected history give the gap $1.3/\ell$ in both sectors on its finest lattice, for every depth and every $L_2\ge6\ell$ | the rows above | b, compiled |
| `Laplace.lean` | Proposition 10 with the bounds of Result 2 (structure `Coarse` in `Ratios.lean`) | `Clauses`, `NearFlat`, `LogDet`, `SheetBox` | b, open |
| `Main.lean` | Theorem 1 | all, and `HypothesisS.lean` (big build) | b, open |

*How Proposition 10 can be done without coordinates on the orbits.* Let $\Psi\ge0$ be gauge invariant, $\bar U$ flat, $\varphi(U)=\prod_{\rm links}\exp(-b\alpha\operatorname{price}(U\bar U^{-1}))$ and $f(U)=\int dg\,\varphi(U^g)$. Then $\int\Psi=\int\Psi\varphi/f$ over every gauge invariant set on which $f>0$. The integral on the right is concentrated near the one configuration $\bar U$. With $D$ the covariant difference, $f\approx|\mathrm{Stab}|\,(2\pi/b\alpha)^{\dim/2}\det(D^*D)^{-1/2}e^{-b\alpha|P_\perp A|^2/2}$, so the Gaussian integral that remains has the matrix $H+\alpha P_\parallel$, which is diagonal in momentum space. No spanning tree and no Jacobian of an orbit are needed.

## Not done / not checked

- The text still contains the old proof of Lemma 11.
- `Laplace.lean` is the largest piece that is left. Only its first independent file is compiled: `Gauss.lean` (Gaussian integrals: shift, tail, value through the determinant). The rest of this item is a design, not a proof.
  - *Bounds that the source already has* (read, not used yet): `PathData.volume_price`, `PathData.base_nonneg`, `PathData.whole`, `volumeE` in `YM/Vac/Caps.lean`; `PathData.under` in `YM/Vac/Shelter.lean`; `channels_pull`, `additive_pull` in `YM/ProjectorNext/PROJECTOR_EQUIVARIANCE/Trails.lean`. The lemma `chop` in `YM/OPE/Compatible/Soup/Price.lean` bounds the action from below by $\tau\beta d^2$ minus a small term as soon as one plaquette has chord at least $d$, but only for fields of its class `Toss`. Its proof with `volume_price` in place of `price_loop` should give the same for every field, with the number of sites in the small term (not compiled).
  - *Step 1.* Gauge invariance of the density on the coarsest lattice, by induction over the block steps; then `cover_integral` applies.
  - *Step 2.* Fields with a large plaquette: exponentially small by the bound above.
  - *Step 3.* No gauge fixing: average over the gauge group and the flips of the links around each flat field (Fubini and invariance of Haar measure).
  - *Step 4.* Upper bound for the box B, with `NearFlat.lean`; lower bound for the box D, which needs no `NearFlat`.
  - *Step 5.* Main terms by `Gauss.lean` and `LogDet.lean`; the constants of the chart cancel, because the two sectors have the same number of links and of sites.
  - *Step 6.* Expansion of the action around the flat fields with errors that vanish as the coupling $b\to\infty$, since the period is at most a power of $\log b$.
  - *Step 7.* The fields `b_le` and `error` of `Coarse`: `NearFlat.lean` excludes small fields in class b, and a crude lower bound for D is enough.
- No second person has read the Lean statements of the files compiled today. The definitions (`Box.lean`, `Abox` in `Transfer.lean`, `Coarse` in `Ratios.lean`) are what a reader has to compare with the text.

## Questions

To the PI: is a complete formal proof the right next step after the big build, or should the text go to readers first?
