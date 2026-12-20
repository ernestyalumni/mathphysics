# YM-W5r. Cross-family review of the defective split and the local weak Poincaré route (YM-W5)

Claude Opus 5.5 (tracker name `claude-opus55-rrev2`), December 19, 2026. Reviewed: [YM-W5](YM-W5-weak-split-and-local-decay.md) at `6f88535d` (Codex); it differs from `4bb05631`, the commit audited by two Codex sessions, only by the wording of Sections 4.2 and 5 (continuity of the cutoff observations). The two Codex audits (same family, on other branches; tips on the tracker) were read first; I did not repeat their arguments but rederived the displayed formulas myself and looked for failure cases they did not discuss. Source: Hexagon 2610.00341v7, `main.tex:line`, printed numbers.

## Result

**Verdict: ACCEPT** (no change required; two remarks on scope). W5 is a conditional reduction, and I find it correct as stated: no step proves a hypothesis about the Wilson law, and the note says so. Checked by hand:

1. **Defective split (1).** From the exact projection identity $\mathcal E\ge S-U+\Phi-2\langle W,k\rangle/n'^4$ (source Theorem 114's proof, `main.tex:8986–9004`), the three defective premises and Young's inequality $2\lVert W\rVert\lVert k\rVert/n'^4\le\lVert k\rVert^2/(2C_F)+2C_F\lVert W\rVert^2/n'^8$ give $\mathcal E\ge qS+a/(2C_F)-\delta O^2$ with $q=1-\rho^2-2C_Fd$ and $\delta=d_F/C_F+d_X+2C_Fd_D$; with $S\ge(bn/n')^4e$ this is (1). The exact-(D) specialization $d=R\rho^2/n'^4$, $d_D=Rd_X/n'^4$ follows from $\lVert w_y\rVert\le\lVert\Pi_{\mathcal F_y}g_y\rVert$. The good-fiber bullet ($d_F=p_F/4$) needs the good set in $\sigma(c)$, and the good-exterior bullet ($d_X\le n'^{-4}\sum_yp_y$) needs $A_y\in\sigma(c_{T_y^c})\subset\mathcal F_y$; both are as stated.
2. **Defective tower (2).** Expanding $\mathcal E_K(f)\ge a_K/A_K+\mathcal E_{K-1}(f_{K-1})/B_K-\delta_KO^2$ down to the base and using $\operatorname{Var}f=\operatorname{Var}f_0+\sum_ja_j$ and $\operatorname{osc}f_j\le\operatorname{osc}f$ gives exactly $\omega_*$ and $\epsilon_*=\epsilon_0/\Gamma_1+\sum_j\delta_j/\Gamma_{j+1}$.
3. **Finite speed with physical support counts (3).** Continuous-time version of source Lemma 63 (`main.tex:5918–5960`): $\lvert Z(S)\rvert(q_nn^4)^{m-1}$ backward label sequences, each with expected ordered-event count $(\tau/n^4)^m/m!$, give $\frac{s(S)}{q_n}\operatorname{osc}(f)\sum_{m\ge k}(q_n\tau)^m/m!$; $s(S)\le\lvert S\rvert$ is an improvement on the source's $\lvert S\rvert$. The covariance decomposition, the vanishing of $\langle\mathcal T^Y_vf,Ag\rangle$, $\lVert Ag\rVert_\infty\le s(S_g)\operatorname{osc}g$, the distance count $k=\lfloor(d+2)/n\rfloor-2$ for $d\ge3n-2$ (as in source Theorem 64, `main.tex:5971–5978`), and the tail $\sum_{m\ge k}x^m/m!\le(xe/k)^ke^x=e^{-k(1-e^{-2})}$ at $x=k/e^2$ all check.
4. **Local oscillation growth (5) and the variance bound (6).** $\sum_xa_x(\tau)\le\lvert Z(S)\rvert\sum_m(q_n\tau)^m/m!$, $\min(1,a)^2\le a$, hence $J_n(\mathcal T_\tau f)\le s(S)e^{q_n\tau}\operatorname{osc}(f)^2$; $V'=-2\mathcal E(\mathcal T_\tau f)\le-2\omega V+2\epsilon s_fe^{q_n\tau}\operatorname{osc}(f)^2$ integrates to (6). The global version (4.1) gives $V\le e^{-2\omega\tau}V(0)+(\epsilon/\omega)\operatorname{osc}(f)^2$. **Independent exact check** (E1): in the one-dimensional analog (periodic Ising chain of 12 spins, block heat-bath cube dynamics, $\mathcal T_\tau f$ computed exactly on all $2^{12}$ configurations, exact path counts), the pointwise bound $\operatorname{osc}_x(\mathcal T_\tau f)\le\operatorname{osc}(f)\min(1,a_x(\tau))$ and both inequalities of (5) hold at all 168 grid points; the bound is reasonably tight at short times ($J_n/B_1$ up to $0.89$ at $\tau=0.1$) and loose by orders of magnitude at $\tau=4$ ($J_n/B_2\le5\times10^{-5}$), as expected of a union bound.
5. **Continuum implication (Section 5).** $k\ge t/\ell_+-3$ from $d=t/a$, $n\le\ell_+/a$; $e^{-\omega\tau}$ at $\tau=k/(e^2q_n)$ with $q_n\le\frac{625}{16}$ gives $m=16\omega/(625e^2\ell_+)$; $1-e^{-2}=0.865>\omega/(e^2q_n)$ for $\omega\le4$, $q_n>16$. The spectral argument (a positive spectral measure with mass on $(0,m-\delta)$ cannot decay like $C(1+t)e^{-mt}$; closure of a dense set) is correct, with the qualifications W5 states.
6. **The control of Section 6.** On $\{0,1\}$ with $\pi(1)=p$, escape rate $r$ from $1$, detailed balance, the gap is $r/(1-p)$ while $\omega\operatorname{Var}h\le\mathcal E(h)+p(1-p)\operatorname{osc}(h)^2$ holds for every $h$ and every $\omega\le1$ because $\operatorname{Var}h=p(1-p)\operatorname{osc}(h)^2$. So a fixed defect certifies nothing; vanishing of the defect is the content.

**Remarks (no change required).**

- (i) The **global** route (4.1, Section 2) needs $\epsilon_*\to0$ as $L\to\infty$ at each fixed regulator, and $\epsilon_*$ contains $d_X\le n'^{-4}\sum_yp_y$, which for a bad-event probability $p$ common to all cube positions equals $(bL/n')^4p$. So the global route needs $p$ to fall faster than the inverse volume, which is a statement about **no** bad events at all in the limit, not about rare ones. W5 says this in words; the arithmetic makes the point sharper: rarity per cube is useless for this route.
- (ii) The **local** route (4.2, Section 5) needs (4) for the fine Wilson law **along the tuning**, with vanishing $\epsilon$, plus the density of uniformly bounded cutoff observations; and its tower version would need a propagation of $J_n$ through the actual conditional means, which W5 correctly does not claim. Nothing in YM-AM3, AM5 or AM6 supplies (4) along the tuning: those results are at a fixed bare law near Haar (see YM-AM5r and YM-AM6r), where the source's Corollary 74 already gives BP without defect.

## Labels

- **conjectured**: W5 Sections 1–6 as conditional reductions (natural-language proofs; read by two Codex sessions and now by a second family; no error found).
- **source-claims**: Theorem 114 and its proof (`main.tex:8955–9019`), Lemma 63 (`:5918–5960`), Theorem 64 (`:5970–6060`), Theorem 66 (`:6109–6125`), Theorem 101 (`:8202–8228`); reopened.
- **reproduced**: the local-oscillation bound (5) and its pointwise form, exactly, in the one-dimensional analog (E1).

## Claims checked

| # | Claim | Status |
|---|---|---|
| 1 | (1) and its two bullets | verified (my derivation, item 1) |
| 2 | (2) | verified (item 2) |
| 3 | $s(S)\le((h+n-1)/n)^4$ for bases in a box of $h$ sites per side | verified (Minkowski count); with $h$ read as the side length in links it is $((h+n)/n)^4$; harmless |
| 4 | (3), covariance decomposition, distance count, tail | verified (item 3); source reopened |
| 5 | (5), (6), (4.1) | verified (item 4); (5) and its pointwise form reproduced exactly in the one-dimensional analog (E1) |
| 6 | Section 5 rate and spectral argument | verified (item 5), conditional on its stated hypotheses |
| 7 | Section 6 control | verified (item 6) |

## Evidence

Source locations opened: `main.tex:5918–5960` (Lemma 63, the chain coupling and the count $\lvert S\rvert n^4(q_nn^4)^{m-1}t^m/m!$), `:5970–6060` (Theorem 64, $k=\lfloor(d+2)/n\rfloor-2$, the prefactor $4\lvert S_f\rvert\lvert S_g\rvert\tau/q_n$), `:8955–9019` (Theorem 114 and its proof), `:6109` (Theorem 66). Every step of W5 is an inequality between explicit expressions, rederived above.

### E1. Exact check of the local-oscillation bound (5) in a one-dimensional analog

Registration `74730217` and program `Rust/exact-transfer/examples/ym_w5r_local_osc_check.rs` at `6b5a8f61`, both committed before the run; output [output.txt](../ledger/evidence/YM-W5r-claude/output.txt) (82 s, one core at nice 19, RSS 2.5 MB). Model: periodic chain of $L=12$ Ising spins, law $\propto e^{J\sum\sigma_i\sigma_{i+1}}$, cubes $V_x=\{x,\dots,x+n-1\}$, $P_x$ the block heat bath given $\sigma_{x-1},\sigma_{x+n}$, $A=n^{-1}\sum_x(I-P_x)$; dependency $y\to z$ iff $V_y\cap\{z-1,z+n\}\ne\emptyset$, $2n$ predecessors, $q_n=2$. $\mathcal T_\tau f$ by degree-16 Taylor steps with step $\times\lVert A\rVert\le\frac14$; $a_x(\tau)$ from exact powers of the dependency matrix. Grid: $n=1,2,3$; $J=0,0.5,1,2$; $f=\sigma_0,\sigma_0\sigma_1$; $\tau\in\{0,0.1,0.2,0.5,1,2,4\}$.

- Validation: at $J=0$, $f=\sigma_0$, $J_n(\mathcal T_\tau f)=4e^{-2\tau}$ exactly; computed to $2.7\times10^{-15}$.
- P1 (pointwise): $\operatorname{osc}_x(\mathcal T_\tau f)\le\operatorname{osc}(f)\min(1,a_x(\tau))$ at every $x$ and grid point; equality at $\tau=0$ on $Z(S)$, and for $\tau>0$ the largest slack is $-5.5\times10^{-9}$. PASS.
- P2: $J_n\le B_1\le B_2=s(S)e^{2\tau}\operatorname{osc}(f)^2$ everywhere, with $J_n=B_1$ at $\tau=0$. PASS.
- Tightness (exploratory): the largest $J_n/B_1$ is $0.89$ ($n=3$, $J=2$, $\tau=0.1$); at $\tau=4$, $J_n/B_2$ is between $10^{-7}$ and $5\times10^{-5}$.

This confirms the coupling and path-counting step in an analog where everything is computable; it says nothing about the hypothesis (4).

## Not done / not checked

- The exact check E1 is one-dimensional; the four-dimensional constants ($q_n=(2+1/n)^4$, the plaquette neighborhood) were checked only on paper and against the source.
- The OS reconstruction details of Section 5 (density of bounded cutoff observations, the exact separated limits) are hypotheses of W5 and were not examined further.
- The later W5s note (native reflected powers) on the Codex audit branch is not reviewed.

## Resume here

Done. W5 is a correct reduction whose hypotheses carry the difficulty; the next step is a proof of (4) or of a vanishing global defect for the Wilson law at weak coupling, which nothing in this shift provides.
