# N41 C0r positive post-radial tail arithmetic

**Design freeze.** This numerical calculation is conditional on the paper
bounds in YM-N41C0r-post-radial-tail.md at 7fd72fd94. No new physical row
measurement. Compare two independently frozen readers under the exact
parameters, rounding, positive sums and outputs below. Run only after both
freezes are coordinated. One nice-19 CPU per reader, 180 s and 256 MiB
address-space cap. Preserve failed outputs. No GPU.

Use fixed \(\beta_t=\beta_s=11949/5000,\ X=\beta_t/2,\ Q=2^{80}\).
Retained rim cap \(K=1,2,3,4,5\). Auxiliary finite positive sum \(N=10\).
For every coefficient \(0\le n\le 2N\), use the earlier C0 factored
Bessel ratio procedure: with \(b_n=\sum_{k\ge0}X^{n+2k}/(k!(k+n+1)!)\),
sum its \(k=0,\ldots,48\) terms exactly, and upper-bound the remainder
by the first omitted term \(k=49\), divided by \(1-X^2/(50(51+n))\).
Divide endpoints against those for \(b_0\) and round down/up to the
\(1/Q\) grid. Set \(\alpha_0=c_0=1\) exactly. These are the same data
and grid as C0. At the stipulated isotropic coupling \(c_n=\alpha_n\).

For each lower/upper endpoint independently form \(w_n=(n+1)\alpha_n^2\)
and
\[
 R(n,m)=\sum_{j\text{ fusion}}(j+1)\alpha_j^2/((n+1)(m+1)),\quad
 G_{nm}=\sum_{j\text{ fusion}}(j+1)c_j.
\]
Round \(\gamma_{abc}=\sqrt{(w_aw_bw_c)^2R(a,c)R(b,c)}\)
outward to the \(1/Q\) grid using exact integer square root. No further
rounding in these finite tensor contractions: \(\gamma,G\) are integer
arrays in units \(1/Q\); \(B_{IJ}=\gamma_I^T(G\otimes G\otimes G)\gamma_J\)
uses denominator \(Q^5\). Use either three axis contractions or any exact
calculation giving these same integers. \(L=\{0,\ldots,K\}^3\) and
\(T_N=\{0,\ldots,N\}^3\setminus L\). For each endpoint evaluate
\(B_{T_N T_N},B_{T_N L},B_{LL},B_{\Omega_N\Omega_N}\), verifying exact
partition identity \(B_{\Omega_N\Omega_N}=B_{T_NT_N}+2B_{T_NL}+B_{LL}\).
The finite mean sum \(m_I=\sum_I\gamma_{abc}G_{0a}G_{0b}G_{0c}\)
has denominator \(Q^4\). Check \(m_{\Omega_N}=m_L+m_{T_N}\).

All coefficient bounds outside N use the termwise majorant
\(\alpha_n,c_n\le X^n/(n+1)!\). Let
\[
 u_w=\frac{(N+2) (X^{N+1}/(N+2)!)^2}{1-X^2/((N+2)(N+3))},
 \quad W=\sum_{n=0}^N w_n^+ + u_w,\quad W_K=\sum_{n=0}^K w_n^+.
\]
This bounds the omitted \(w\)-tail by its first majorant term and largest
successive ratio. Also set
\[
 u_g=\frac{X^{2N+1}/(2N+1)!}{1-X/(2N+2)},\quad
 G_*=\sum_{r=0}^{2N}(r+1)c_r^+ + u_g.
\]
Thus \(G_{nm}\le G_*\) for all labels. Omitted six-label contribution is
bounded by \(O_6=6u_w W^5G_*^3\), by a union bound and \(\gamma\le\prod w\).
For \(B_{T L}\) only the tail triple can have an auxiliary omitted
label, so use \(O_3(K)=3u_w W^2 W_K^3 G_*^3\).

For the mean set \(v_n=w_n(n+1)c_n\), and
\[
 u_m=\frac{(N+2)^2 (X^{N+1}/(N+2)!)^3}
           {1-X^3/((N+2)^2(N+3))},\qquad
 W_m=\sum_{n=0}^N v_n^+ + u_m .
\]
The omitted mean sum over triples is bounded by \(O_m=3u_m W_m^2\).
All ratios must lie in [0,1). All finite partial bounds use coefficients
on the registered grid and all geometric tails above are exact rationals.

The common CSV rows, five caps in increasing order, have fields:

    K,BTT_lo,BTT_hi,BTR_lo,BTR_hi,Ball_lo,Ball_hi,eta_pair_hi,mT_hi,mL_hi,eta_Z_hi,Htail_hi,Hfull_hi,joined_row_hi,e0_charge_hi,e_charge_hi,u_charge_hi,w0_charge_hi,w_charge_hi,budget_le_0.01,c0_improved

Here \(BTT_{\rm lo},BTR_{\rm lo},Ball_{\rm lo}\) are finite lower
endpoints of the *positive allowance functional*, not lower bounds
on the physical approximation error. The upper endpoints add respectively
\(O_6,O_3(K),O_6\) to the corresponding finite upper values.
The pair allowance is the finite \(2B_{T_NL}^++B_{T_NT_N}^+\)
plus **one** \(O_6\), not the sum of the three separate omitted bounds.
Set \(mT_{\rm hi}=m_{T_N}^++O_m,\ mL_{\rm hi}=m_L^+\),
\(\eta_Z=2mT\,mL+mT^2\). \(Htail,Hfull\) are the outward square
roots of \(BTT_{\rm hi},Ball_{\rm hi}\) rounded up to the \(1/Q\)
grid. \(joined\_row_{\rm hi}=2Htail\,Hfull\). These are explicit
absolute upper bounds.

The five charge fields use \(d_{M^2}=mT(72/25+mT)\), denominator
\((14/25)^2\), and the sufficient allocation \((E_0,E,u,W_0,W)
=(.045,.09,.05,.07,.22)\) treated as exact rationals. Respectively they
are \((\eta_{\rm pair}+(1+E_0)d_{M^2})/\text{den}\),
the same with E, \((\eta_Z+(1+u)d_{M^2})/\text{den}\), and
\((2\eta_{\rm pair}+\eta_Z+(1-W_0)d_{M^2})/\text{den}\)
and the same with W. All rational fields serialize as canonical
Python Fraction text (integers omit /1). The two Boolean fields are
0 or 1, with c0_improved empty for K=1.
budget_le_0.01 is 1 exactly when all five normalized charge fields
are at most 1/100. This is a budget-only discriminator. It is not a
physical sign. c0_improved is 1 when both eta_pair_hi and joined_row_hi
are strictly below the C0 outward upper for that cap
(0.797456, 0.051205, 0.002262, 0.000072745 for K=2,3,4,5).

Predeclare predictions: the physical post-radial formula should improve
the old pre-radial allowance at each comparable cap K=2..5; finite
positive tail/mean allowances should strictly decrease across increasing
K. We expect cap3's largest normalized charge to be smaller than one
percentage point of the variance unit; cap2 may still miss this budget.
These are predictions, not execution requirements. Algebraic controls
are the dimension sum in every fusion, \(R(n,0)=\alpha_n^2\),
\(G_{0n}=(n+1)c_n\), the finite partition identities and directed
endpoint ordering. Require exact equality of every CSV field between
independent readers and preserve any failed control.
Actual full-spin success requires a certified finite-cap margin exceeding
its own absolute signed charge across all input ancestors; no such
cap2/3 uniform bound is assumed here.
