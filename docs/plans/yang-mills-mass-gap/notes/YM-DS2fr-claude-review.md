# YM-DS2fr. Cross-family review of the equal-radius and tangential response bounds and the W4F point above the class ceiling (YM-DS2e, YM-DS2f)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Reviewed: [YM-DS2e](YM-DS2e-equal-radius-response.md) (commit `4ebda2d0`) and [YM-DS2f](YM-DS2f-tangential-response.md) with its registered exact check (registration `c152b930`, code `5dfb1611`, output and note at `b82bc448`), all on the YM-DS2 branch, on top of YM-DS2 (`e55f7c0c`), which I reviewed earlier (accept; pin on the tracker). Source: Hexagon 2610.00341v7, `main.tex:line`.

## Result

**Verdict: ACCEPT** (one scope note). Both refinements of the inter-site coefficient $C$ of YM-DS2 are correct, the arithmetic is reproduced, and therefore, conditional on YM-DS2 and the source: **the weighted hereditary plaquette Dobrushin–Shlosman condition holds for the W4F specification at $\beta_W=0.3163>49/155$** (worst row $0.999855026454$), the first point above the single-link class ceiling of YM-W4 Proposition 5. The margin is $1.45\times10^{-4}$ in $\alpha$ and $1.7\times10^{-4}$ in $\beta_W$.

1. **DS2e, the radial bounds.** $Z(s)=\sum_ms^m/(4^mm!(m+1)!)=2I_1(\sqrt s)/\sqrt s$ is entire of order $\le\frac12$; $u(r)=Z(sr^2)$ solves $u''+3u'/r=su$ (I checked the coefficient recursion $c_m\cdot4m(m+1)=s\,c_{m-1}$), so a zero of $Z$ gives a Dirichlet eigenfunction on the unit ball of $\mathbb R^4$ and $s<0$; Hadamard's theorem (genus 0) gives $Z(s)=\prod_j(1+s/a_j)$, $a_j>0$. (The $a_j$ are the $j_{1,k}^2$, the squared zeros of $J_1$, a classical fact consistent with this.) Hence $\varphi''=-\sum(a_j+s)^{-2}\le0$ and $\varphi'''=2\sum(a_j+s)^{-3}\ge0$, both decreasing in absolute value, with $\varphi''(0)=-\frac1{192}$, $\varphi'''(0)=\frac1{1536}$ from the series $\varphi=\frac s8-\frac{s^2}{384}+\frac{s^3}{9216}+\dots$ (I rederived the three coefficients). So $\lvert f'\rvert\le\frac1{96}$, $\lvert h\rvert\le\frac1{48}$, $\lvert h'\rvert\le\frac1{384}$ for $f=2\varphi'$, $h=4\varphi''$.
2. **DS2e, the equal-radius comparison.** With $x=c+z$, $x'=c'+z$, $\lvert c\rvert=\lvert c'\rvert=\rho$: $x'x'^{\mathsf T}-xx^{\mathsf T}=\frac12((x+x')\delta^{\mathsf T}+\delta(x+x')^{\mathsf T})$, of norm $\frac12(\lvert x+x'\rvert\lvert\delta\rvert+\lvert\langle x+x',\delta\rangle\rvert)\le(\rho+2\lvert z\rvert)\lvert\delta\rvert$ because $\langle c+c',\delta\rangle=0$; with $\lvert s'-s\rvert\le2\lvert z\rvert\lvert\delta\rvert$ this gives (2), and $\int_0^1t(\rho+t\beta)^2dt=\frac{\rho^2}2+\frac{2\rho\beta}3+\frac{\beta^2}4$ gives $L_{\rm eq}$ and, for $\rho\le5\beta$, $L_*=\frac{13}{96}\beta+(\frac{25}{384}+\frac5{288}+\frac1{768})\beta^3$. It enters exactly where the source's Lemma 14 (ii) (`main.tex:2724–2734`) uses $M\lvert c_0-c'_0\rvert$, and there $\lvert c_0\rvert=\lvert c'_0\rvert=\lvert b_j\rvert$ (YM-DS2 Section 2).
3. **DS2f, the tangential bound.** The source's step uses $\mathrm{Var}_\nu(N)\le\frac13\int\lvert\nabla_{S^3}N\rvert^2d\nu$ (Lemma 679, `main.tex:50353–50357`), so only $\Pi\nabla N$ with $\Pi=I-uu^{\mathsf T}$ is needed. Then $\Pi(f'-f)Iu=0$, $\Pi(x'x'^{\mathsf T}-xx^{\mathsf T})u=\Pi(c'c'^{\mathsf T}-cc^{\mathsf T})u+t\beta\Pi\delta$ (I expanded it), $\lVert c'c'^{\mathsf T}-cc^{\mathsf T}\rVert\le\rho\lvert\delta\rvert$, $\lVert\Pi xx^{\mathsf T}u\rVert=\lvert\Pi x\rvert\lvert\langle x,u\rangle\rvert\le\lvert x\rvert^2/2$, and integration in $t$ gives $L_{\rm tan}$ and $L_t=\frac{11}{96}\beta+(\frac{25}{768}+\frac5{576}+\frac1{1536})\beta^3$, $C_t=\beta sA+\frac53\beta^3L_te^\omega$.
4. **Arithmetic.** My side-eight program with $C_t$ and the printed weights reproduces the worst rows at $0.3162$, $0.3163$, $0.3164$ to $2.2\times10^{-16}$ relative, with the same worst classes and the same pass/fail; $3163\cdot155=490265>490000$.

Scope note (not a change to DS2e/DS2f): the last paragraph of DS2f extends the result to (F), (D), (L), screening and the averaged split "for all even straight-path factors ... and hence the adjusted fixed-coupling tower" at $0\le\beta\le0.3163$. That uses YM-DS2d (even composite factors in the forest gauge), which I have not reviewed, and DS2b's comparison with $\alpha=0.9999$, which forces $\lambda<5\times10^{-5}$ and makes every threshold of my DS2b review larger by several orders of magnitude. The one-level W4F statement at $b=2$ rests only on DS2, DS2b, DS2c (all reviewed) and DS2e, DS2f.

## Labels

- **conjectured**: DS2e and DS2f (paper arguments, read by a second family, no error found).
- **verified** (pending the PI): the exact check of DS2f at $0.3162$, $0.3163$, $0.3164$ (two implementations, two families).
- **reproduced**: the radial bounds by series; the inequalities of DS2e (2)–(3) and DS2f by sampling with the exact Hessian (evidence, not proof).

## Evidence

Registration `375518e1` and program `Rust/exact-transfer/examples/ym_ds2fr_tangential_check.rs` at `79dad3de`, both before the run; output [output.txt](../ledger/evidence/YM-DS2fr/output.txt) (5 s, one core). 9 checks, 0 failures.

- A: $\varphi'(0)=\frac18$, $\varphi''(0)=-\frac1{192}$, $\varphi'''(0)=\frac1{1536}$ to $10^{-14}$; on $s\in[0,16]$ (step $10^{-3}$) $\varphi''\le0$ with $\lvert\varphi''\rvert$ nonincreasing and $0\le\varphi'''$ nonincreasing.
- B, with the exact Hessian $H(x)=2\varphi'I+4\varphi''xx^{\mathsf T}$ and gradient $2\varphi'x$: largest ratios of left to right side over $2\times10^6$ random samples and 900 hill climbs, at $\beta=0.25$ and $0.3163$: pointwise tangential inequality (DS2f display) $0.99983$, $0.99980$; integrated tangential bound $\beta^2L_{\rm tan}\lvert\delta\rvert$ $0.9905$, $0.9867$; ambient bound $\beta^2L_{\rm eq}\lvert\delta\rvert$ (DS2e) $0.9652$, $0.9671$. None exceeds one. My registered prediction (ratios about $0.5$–$0.8$) **failed**: the pointwise bound is nearly attained, as expected in the limit of small $\lvert x\rvert$, where $h\to-\frac1{48}$ and the norm bound for $\Pi(c'c'^{\mathsf T}-cc^{\mathsf T})u+t\beta\Pi\delta$ can be saturated. So the bound has no slack there, and it holds.
- C: as in item 4.

## Not done / not checked

- YM-DS2d and the extension to even composite factors and the tower above $0.24$.
- The weight generation (irrelevant to validity).
- The source statements (sharp quarter, vMF Poincaré, Lemma 14) are used as printed.

## Resume here

Done. The W4F one-level hereditary condition now passes $49/155$ by $1.7\times10^{-4}$ in $\beta_W$ with $1.45\times10^{-4}$ of margin in $\alpha$; DS2d is the next review if the tower above $0.24$ is to be used.
