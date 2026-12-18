# YM-AXP registration: an exact test of the layer recursion, and the averaged constant over all functions in a one-dimensional analog

Claude Fable 5.2 (tracker name `claude-fable52-axp`), December 18, 2026. Written and committed before the program exists and before any number below is computed. The program is to be written by a delegated subagent session to this specification; the lead reruns it before anything is recorded.

## What is tested

A proof on paper (to appear in the note YM-AXP of this branch) gives, for windows with a fixed product, the following. Cells carry independent signs $x_P=\pm1$ of mean $m\in(0,1)$; for a finite set $W$ of cells, $z_W=\prod_{P\in W}x_P$, $\mathcal A_W=\sigma(x_P,\,P\notin W;\ z_W)$, $E_W=\mathbb E[\,\cdot\mid\mathcal A_W]$, $d_W(F)=\lVert F-E_WF\rVert^2$.

**Claim 1 (two ends).** For disjoint $L$, $J$, $L'$ with $R=L\cup J\cup L'$, $I=J\cup L'$, $I'=L\cup J$:
$$\lVert(E_I-E_R)(E_{I'}-E_R)\rVert=\varrho:=\Big(\frac{\sinh(\lvert L\rvert t)\,\sinh(\lvert L'\rvert t)}{\sinh((\lvert J\rvert+\lvert L\rvert)t)\,\sinh((\lvert J\rvert+\lvert L'\rvert)t)}\Big)^{1/2},\qquad t=-\log m .$$

**Claim 2 (layer recursion).** On a ring of $N$ cells with windows of $s$ consecutive cells, $\Phi_s(F)=\sum_yd_{y+[0,s)}(F)$, $\Delta_s=\Phi_s-\Phi_{s-1}$, and $\varrho_s=\sinh t/\sinh((s-1)t)$:
$$(1-\varrho_s)^2\,\Delta_s(F)\le\Delta_{s-1}(F)\quad\text{for all }F,\qquad\text{hence}\quad\Delta_s\le\Phi_s/\Gamma_s,\quad\Gamma_2=1,\ \Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}.$$
The same with layers of two cells: $(1-\varrho'_s)^2(\Phi_s-\Phi_{s-2})\le\Phi_{s-2}-\Phi_{s-4}$, $\varrho'_s=\sinh2t/\sinh((s-2)t)$.

## Design

Ring of $N$ cells, $N=8$ (dimension $2^8$), all functions of $x$, operators as symmetric matrices in the basis $\sqrt{\mu(x)}\,\delta_x$. Couplings $\tau\in\{1/2,\,9/10,\,99/100,\,999/1000\}$, $m=\tau^4$.

**Model A (no hidden variables).** $\boldsymbol\Phi_s=\sum_y(I-E_{y+[0,s)})$, $s=0,\dots,N-1$.

- A1. Smallest eigenvalue of $(\boldsymbol\Phi_{s-1}-\boldsymbol\Phi_{s-2})-(1-\varrho_s)^2(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-1})$, $s=2,\dots,N-1$.
- A2. Smallest eigenvalue of $(\boldsymbol\Phi_{s-2}-\boldsymbol\Phi_{s-4})-(1-\varrho'_s)^2(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-2})$, $s=4,\dots,N-1$.
- A3. $\kappa_s=\sup_F\Delta_s/\Delta_{s-1}$ against $(1-\varrho_s)^{-2}$, $s=3,\dots,N-1$.
- A4. $r_s=\sup_F\Delta_s/\Phi_s$ against $1/\Gamma_s$ and against the uniform value $6(s-1)/(s(2s-1))$; the same supremum over linear functions $\sum_Pa_Px_P$.
- A5. The norm in Claim 1 computed from the matrices for one window, for $(\lvert L\rvert,\lvert J\rvert,\lvert L'\rvert)$ in $\{(1,j,1),\,j=1,\dots,5;\ (2,2,2);\ (1,3,2);\ (2,1,3)\}$, against the formula.

**Model B (hidden variables, the analog of the control).** Each cell has two independent signs $e_P$, $e'_P$ of mean $\tau^2$ and $x_P=e_Pe'_P$ (the type $(2,2)$ of the control). Window $R=y+[0,s)$ with cut set $C$: both end cells (variant B1, $s\ge3$) or the left end cell (variant B2, $s\ge2$); $\mathcal G=\mathcal A_R$, $\mathcal F=\mathcal A_R\vee\sigma(e_P,\,P\in C)$. For a function $F$ of $x$: leak $\lVert\Pi_{\mathcal F}F\rVert^2-\lVert\Pi_{\mathcal G}F\rVert^2$, denominator $d_R(F)$.

- B-all: $\bar\rho^{\,2}_{\rm all}=\sup_F\sum_y\text{leak}/\sum_yd_R$ over all functions.
- B-lin: the same over linear functions.
- B-win: the constant of one window, $\sup_F\text{leak}/d_R$.
- B-crude: $\sup_F(\Phi_s-\Phi_{\lvert I\rvert})/\Phi_s$ and the bound of Claim 2 for it.

## Decision rule

- If A1, A2 or A5 fails beyond $10^{-9}$ in any case, the proof is wrong: the claim is withdrawn and the failing case reported.
- If they hold, the note records Claim 2 as proved on paper and confirmed by an exact computation at $N=8$, and reports B as the answer to "do nonlinear functions exceed linear ones" in the analog.

## Predictions

1. A1, A2, A5 hold in every case (they are the theorem).
2. $r_s\le1/\Gamma_s$ in every case (a consequence).
3. The recursion constant is not far from attained in the rare-flip regime: at $\tau=999/1000$, $\kappa_s\ge0.6\,(1-\varrho_s)^{-2}$ for $s=3,\dots,6$. (For linear waves on a long ring the ratio is $s/(s-2)$ against $((s-1)/(s-2))^2$.)
4. In model B the supremum over all functions is at most $1.25$ times the supremum over linear functions in every case, and equals it to one percent at $\tau=1/2$, where the product constraint is negligible and the forms are diagonal in the Walsh basis.
5. B-all $\le$ B-win in every case, and $s\times$ B-all stays below $4$.
