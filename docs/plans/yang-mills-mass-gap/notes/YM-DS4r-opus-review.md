# YM-DS4r-opus — Cross-family review of the DS4/DS4b independent-link elimination

Reviewer: Claude Opus 5.5 (tracker name `claude-opus55-ds4rev`), December 20, 2026, for the acting PI. Author: Codex. Reviewed pins: DS4 `fe2bb4305` with its larger-radius extension `4c802f6b5`; DS4b `10c2d24b0`; first search registration `9b7871428`, code `fef9dc4e0`, result `e28e444a2`; refined registration `5ee43eedb`, code `7d0b41d6a`, result `a97554ede`; explicit comparison constants DS4c `b96ee6128` with size arithmetic `cb60f1d34`/`8875e177e`/`07e7bc90b`; capped split DS4d `8fc09581a` with size arithmetic `562ebf3cf`/`864a28c89`/`5a0403c38`. The DS4 and DS4b notes at `5a0403c38` are identical to their pinned versions. Scope: review priorities 1–4 of the brief, the claim boundary, and the two size calculations. Priority 5 (independent recomputation of the final exact rows, eliminated patterns and weights) belongs to a separate reviewer and was not done here.

## Result

1. **Conditional independent elimination (priority 1): ACCEPT.** The exact elimination, the radial rewrite with orthogonal maps $O_j$, the treatment of frozen eliminated links and the count $r_h\le6$ are correct for every frozen pattern on a fitting torus of side at least three (period-two patterns need even sides, at least four).
2. **Three response contributions (priority 2): ACCEPT.** The list of dependencies of a survivor conditional on a boundary survivor is complete. Each of $t_h$, $C_h$, $D_h$ (DS4 form) is a valid $W_1$ Lipschitz coefficient, and the tilt and Poincaré bounds apply to the interpolations exactly as claimed, with total remainder oscillation at most $r_h\omega$.
3. **DS4b refinement (priority 3): ACCEPT.** The tangential inequality (1), the integrated constant $L_{\rm diff}$, the radius-sensitive bound (2), the radial oscillation $121\beta^4/384$, the 64-bin outward enclosure and the bound $e^x\le1+x+x^2$ on $[0,1]$ are correct.
4. **Heredity and full-law comparison (priority 4): ACCEPT.** The order of the two maxima (enlarge to all original survivors after the active replacements, then maximize over active eliminated sets) is correct and necessary (explicit example below). The weighted survivor comparison, the injection constants, the range-two geometry and the conditionally independent recovery give the hereditary full Wilson comparison in exactly the form used by the reviewed DS2b–d arguments.
5. **Claim boundary: ACCEPT.** All notes restrict to fixed coupling. **Finite cube thresholds (`07e7bc90b`): ACCEPT.** **Capped split thresholds (`5a0403c38`): ACCEPT.** All are conditional on DS4/DS4b, on the reviewed DS2b–d, and, for W4F, on the DS2c/d dictionary.

I found no mathematical error. Non-blocking editorial suggestions are listed at the end. Registered floating-point validations (all pass) show that the DS4 bounds are close to sharp for linear test functions: the observed one-site responses reach 0.996, 0.92 and 0.98 of the direct, same-plaquette and distinct-plaquette bounds.

## Labels

- Results 1–5 above: **conjectured** in the sense of the truth standard (natural-language proofs of new statements), now with an independent cross-family review that accepts them. Nothing is kernel-checked.
- The source vMF facts used (sharp quarter, vMF Poincaré constant 1/3, Lemma q-lem:moments (ii)–(iii), Lemma tilt): **source-claims**; statements opened and checked against their use, proofs not redone.
- The DS2e entire-function bounds $-1/192\le\varphi''\le0\le\varphi'''\le1/1536$ and the DS2f tangential constant $L_t$: previously reviewed (DS2fr); re-derived algebraically here and **reproduced** numerically (checks A–C).
- Coefficient values $t,C,D$ at $\beta=0.32$, $r=6$ and the DS4c/DS4d size integers: **reproduced** (independent double-precision recomputation, check E and G).
- Checks A–F: floating-point validations, not certificates.

## Review by priority

Per-claim marks: **V** = I followed the proof and it is correct; **I** = independently computed; **S** = checked against the opened source; **N** = not checked.

### 1. Conditional independent elimination

| Claim | Mark |
|---|---|
| Given survivors and frozen links, the active $j\in J_V$ are independent vMF with field $b_j=\beta\sum_{p\ni j}(\text{conjugated staple})$, $\lvert b_j\rvert\le6\beta$ | V, S (source field convention main.tex:50317–50351, conventional $\beta=4\times$ source $\beta$) |
| Integration gives one term $g(b_j)=\log Z(\lvert b_j\rvert^2)$ per active $j$; every plaquette contains at most one active $j$ | V |
| A frozen $j\in J\cap P$ is an ordinary fixed variable; its plaquettes become direct linear terms | V |
| $g(c_j+\beta O_jx)=g(c_j'+\beta x)$, $c_j'=O_j^{-1}c_j$, $\lvert c_j'\rvert=\lvert c_j\rvert\le5\beta$ | V |
| $r_h=\lvert J\cap N(h)\rvert\le6$, and using the original $r_h$ is conservative for every $P$ | V |

The orientation check requested in the brief. Write the plaquette as a cyclic word in $y_j$, $y_k$, $x=y_h^{\pm1}$ and a fourth link $y_f$, each possibly inverted. If the word is $y_jy_ky_hy_f$, the field from $p$ on $y_j$ is $\beta\,\overline{y_kxy_f}=\beta\,\bar y_f\bar x\bar y_k$, so $O_jx=\bar y_f\bar x\bar y_k$, an orthogonal map of $\mathbb R^4$ (conjugation is a linear reflection, left and right multiplication by unit quaternions are rotations). Radiality and invariance under conjugation give $c_j'=\bar y_k\bar c_j\bar y_f$. If the word is $y_jy_ky_fy_h$, the same computation gives $c_j'=\bar y_f\bar y_k\bar c_j$. In both cases a change of $y_k$ to $y_k'$ changes $c_j'$ by exactly one unit-quaternion factor, so $\lvert\Delta c_j'\rvert\le\lvert c_j\rvert\,\lvert y_k-y_k'\rvert$, and $\lvert y_k^{-1}-y_k'^{-1}\rvert=\lvert y_k-y_k'\rvert$ covers inversion. This holds for every cyclic position of $k$ relative to $h$, adjacent or not.

The strongest failure case of "a pair of distinct partners shares exactly one plaquette" is a side-two torus, where the plaquettes at $x$ and $x+\hat\nu$ in the $(\mu,\nu)$ plane share both links $(x,\mu)$ and $(x+\hat\nu,\mu)$. Side three suffices, and the notes assume side at least four. W4F fixed links in a plaquette of $j$ are unit factors, so $\lvert c_j\rvert\le5\beta$ is unchanged.

### 2. The three response contributions

Completeness. In the survivor marginal, a boundary survivor $k$ enters the conditional of $h$ only through (a) a direct plaquette containing $h,k$ and no active eliminated link, and (b) a term $g(b_j)$ with $j\in J_V\cap N(h)\cap N(k)$. Since $h,k$ each share exactly one plaquette with $j$, case (b) splits into $h\in p(j,k)$ (contribution 2) and $h\in N(j)\setminus p(j,k)$ (contribution 3). In contribution 2 the other five staples of $j$ do not contain $k$, so only $O_j$ moves and $\lvert c_j'\rvert$ is preserved. In contribution 3, $k$ is not in the plaquette $q$ of $j$ containing $h$, so $O_j$ for $q$ is fixed and $c_j'$ moves by at most $\beta\delta$, possibly changing its norm. If $h$ is also a partner of $k$ through a third plaquette, that plaquette gives a separate direct or contribution-2 term; the column formula counts both, which is correct by the triangle inequality. **V.**

| Claim | Mark |
|---|---|
| Remainder $R_c(u)=\beta^2\int_0^1(1-t)H(c+t\beta u)(u,u)\,dt\in[\beta^2\lambda_*/2,\beta^2\tau/2]$, so $\operatorname{osc}\le\omega$ per factor; total $\le r_h\omega$; convex combinations of two remainders keep $\omega$ | V |
| Lemma tilt: $\operatorname{Cov}_\lambda\le\operatorname{Cov}_\nu+(e^{r_h\omega}-1)e^{r_h\omega}\,\mathrm{sd}_\nu f\,\mathrm{sd}_\nu\langle x,h\rangle$, with $\mathrm{sd}_\nu f\le3^{-1/2}$ and $\mathrm{sd}_\nu\langle x,h\rangle\le\tfrac12\lvert h\rvert$ for every base field | V, S (main.tex:2660–2681; 50386, Lemma q-lem:moments (iii): largest covariance eigenvalue $A/\kappa\le1/4$ for every $\kappa$) |
| Sharp quarter $\operatorname{Cov}_{\nu_c}(f,\langle x,h\rangle)\le\lvert h\rvert/4$ for every $c$ | S (main.tex:50473–50480) |
| Contribution 1: $t_h=\beta s_h$ | V |
| Contribution 2: linear part $\beta\lvert\nabla g(c')-\nabla g(c)\rvert=\beta(A(\rho)/\rho)\lvert c'-c\rvert\le\beta A\delta$; remainder via the DS2f tangential bound, $\lvert c'-c\rvert\le5\beta\delta$; $C_h=\beta s_hA+\tfrac53\beta^3L_tE_h$ | V, I (L_t re-derived) |
| Remainder covariance $\le E_hL/3$: $\operatorname{Var}_{\kappa_t}N\le E_h\operatorname{Var}_\nu N\le E_hL^2/3$ (density of $\kappa_t$ w.r.t. $\nu$ at most $E_h$), same for $f$ | V, S (main.tex:2732–2733) |
| Contribution 3 (DS4 form): $D_h=\beta^2s_h\tau+\beta^3ME_h/3$ (all intermediate arguments in the $6\beta$ ball) | V |
| One-at-a-time replacement of the changed terms keeps every intermediate law a tilt of a vMF law with oscillation $\le r_h\omega$ | V |

Numerical test of the strongest cases (check F, a test not in the author's packet): one-site laws with $r\in\{1,6\}$ eliminated terms, $\lvert c_i\rvert\in\{0,2.5\beta,5\beta\}$ aligned, alternating, orthogonal or random, direct field $\lvert a\rvert\in\{0,(6-r)\beta\}$ in several directions, at $\beta=0.32$ and $0.37$. The exact derivative of $\mathbb E\langle x,v\rangle$ (a lower bound for the $W_1$ rate) never exceeds the bound. Largest observed/bound ratios: direct $0.9962$, same-plaquette $0.9247$, distinct-plaquette $0.9767$ (all at $\beta=0.32$, $r=1$). So the same-plaquette saving $C<t$, which drives the universal certificate, is real and not an artifact of a loose bound, and $C$ and $D$ are within ten percent of sharp for linear tests.

### 3. DS4b refinement

| Claim | Mark |
|---|---|
| $P_u(DH(x)[\delta])u=q[(x\cdot u)P_u\delta+(\delta\cdot u)P_ux]+2q'(x\cdot\delta)(x\cdot u)P_ux$ (the $f'$ term is killed by $P_u$) | V |
| The map $\delta\mapsto(x\cdot u)P_u\delta+(\delta\cdot u)P_ux$ has norm exactly $\lvert x\rvert$: $TT^*=(P_ux)(P_ux)^{\mathsf T}+(x\cdot u)^2I_{\rm tan}$ has largest eigenvalue $\lvert x\rvert^2$ | V |
| $\lvert(x\cdot u)P_ux\rvert\le\lvert x\rvert^2/2$; with $\lvert q\rvert\le1/48$, $\lvert q'\rvert\le1/384$ this gives (1) | V, I (check B: largest ratio 0.99999, approached as $\lvert x\rvert\to0$) |
| $\nabla_u\partial_tR_{c_t}(u)=\beta[H(c_t+\beta u)-H(c_t)]\dot c_t=\beta^2\int_0^1DH(c_t+s\beta u)[\dot c_t]u\,ds$ (symmetry of $D^3g$); integrating (1) with $\lvert x\rvert\le\rho+s\beta$ gives $L_{\rm diff}$ term by term | V, I (check C: largest ratio 0.987) |
| (2): along the straight path $c_t$, $\frac{d}{dt}\kappa_t(f)=\operatorname{Cov}(f,\langle x,\beta H(c_t)\dot c_t\rangle)+\operatorname{Cov}(f,\partial_tR_{c_t})$, with $\lVert H(c_t)\rVert=A(\rho)/\rho\le(1+\sqrt{\rho^2+9})^{-1}$ and $\lvert\dot c_t\rvert\le\beta\delta$; intermediate laws are admissible one-site laws ($\lvert c_t\rvert\le5\beta$) | V, S (main.tex:50384–50386, Lemma q-lem:moments (ii)–(iii)) |
| $\omega_{\rm rad}=121\beta^4/384$: $R_c(u)=\varphi'(\rho^2)\beta^2+[\varphi(S)-\varphi(\rho^2)-\varphi'(\rho^2)(S-\rho^2)]$, bracket in $[-(S-\rho^2)^2/384,0]$ by concavity and $\lvert\varphi''\rvert\le1/192$, $\lvert S-\rho^2\rvert\le\beta^2+2\beta\rho\le11\beta^2$ | V, I (check D: true oscillation at most 0.72 of $\omega_{\rm rad}$) |
| 64-bin enclosure: decreasing factor at the lower bin end with the lower square root, increasing polynomial at the upper end; the maximum over bins dominates the supremum | V (code `refined_search.py`), I (check E: dominates a 200001-point supremum by 0.10% at 0.32 and 0.15% at 0.37) |
| $e^x\le1+x+x^2$ for $0\le x\le1$ (since $\sum_{n\ge2}x^{n-2}/n!\le e-2<1$), $\sqrt{1/12}\le289/1000$, both monotone in the right direction; the code asserts $x\le1$ | V |
| Larger-radius constants (`4c802f6b5`): $\lambda_*\ge(8-u)/u^2$ for every radius with $u<8$ ($A'\ge1-A^2-3A/\kappa$ evaluated at $A=\kappa/u$, and $\kappa^2=(u-4)(u+2)$); $\lvert\nabla g\rvert\le r/u$; $P\in[-r/16,0]$, $\Gamma\in[0,r^3/192]$ of opposite signs, so $M\le\max(r/16,r^3/192)=r/16$ for $r^2\le12$ | V, S (main.tex:2792–2870), I (check A) |

Which constants actually carry the final numbers. At both $\beta=0.32$ and $0.37$, the oscillation used is $\omega_{\rm rad}$ (smaller than the Hessian-gap $\omega$), and the distinct-plaquette coefficient used is the 64-bin value (smaller than the $M$-based one). So the larger-radius $\lambda_*$ and $M$ extensions are valid but not load-bearing. The final certificates rest on: $\omega_{\rm rad}$; the gradient bound $A(5\beta)\le5\beta/(1+\sqrt{25\beta^2+9})$; $L_t$ (DS2f); $L_{\rm diff}$ and the $\lVert H\rVert$ bound (DS4b); the DS2e entire-function bounds; and the source sharp quarter, Poincaré and tilt lemmas. My independent values at $\beta=0.32$, $r=6$, $t=0.081907530394901$, $C=0.031904000183736$, $D=0.006654503919191$, agree with `result-refined.md` to $10^{-12}$. With these values $2(C-t)+15D=-1.895\times10^{-4}<0$. (Exact exponential: $-1.890\times10^{-4}$.)

### 4. Heredity and the full-law comparison

| Claim | Mark |
|---|---|
| For fixed $P$ and active set $J_V$, the actual column of $k$ is a sum of nonnegative terms: $w_ht_h$ or $w_hC_h$ for free direct partners, and $w_hD_h$ for free mediated partners; independence of $J$ prevents double replacement | V |
| Adding back frozen original survivors only increases it; the full-survivor sum equals $\mathrm{base}(k)+\sum_{j\in J_V\cap N(k)}\Delta_j(k)\le B(k;w)$ | V |
| $B(\cdot;w)$ is positively homogeneous and monotone in $w$ (maximum over active subsets of nonnegative-coefficient linear forms) | V |
| Monotonicity in $\beta$ with endpoint constants held: each active-subset sum has nondecreasing coefficients; DS4b's (2) increases in $\beta$ at fixed $\rho$ and its range of $\rho$ grows | V |
| Response range at most two in midpoint max distance (partners at distance $\le1$) | V |
| Injection: source in $H$ has weighted column $\le\alpha w_{j_0}$; source in $J$ has only direct effects on at most 18 partners with coefficient $\le T$ | V |
| Weighted one-site comparison (2), recovery $d_j\le(\beta/4)[\sum_{h\in H_V\cap N(j)}d_h+1_{j_0\in N(j)}\delta_{j_0}]$, at most six eliminated partners per survivor or source, and the unweighted constant $K_\ell=(1+6te^\ell)Ie^{2\ell}/(1-\alpha e^{2\ell})+6te^\ell$ with $I=\zeta\max(\alpha,18T)$ (DS4c (1)) | V |
| Interface with DS2b–d: the output is the unweighted hereditary comparison $W_1(T)\le K_\ell e^{-\ell\operatorname{dist}(j_0,T)}\delta_{j_0}$ for every frozen pattern, including frozen eliminated links, which is what DS2b §2–5 and DS2c/d use; augmented W4F forest edges and marks only enlarge $P$ | V (DS2b, DS2c, DS2d read; their own arguments not re-reviewed) |

Why the order of maxima matters. Take the universal pattern at $\beta=0.32$, an active $j\in N(k)$, and freeze the two other survivors $h_1,h_2$ of $p(j,k)$. The true contribution of $j$ to the column of $k$ is the mediated part $15D\approx0.0998$. A bound that first drops the frozen $h_1,h_2$ from the direct sum and then adds $\max(0,\Delta_j)$, with $\Delta_j$ still containing their savings, would give $\max(0,2(C-t)+15D)=0$. That is invalid. The author's order gives $2t+\max(0,\Delta_j)=0.164\ge0.0998$, which is valid. DS4 §3 states this correctly.

Exact conditions under which the comparison holds: SU(2) Wilson action with conventional coupling $0\le\beta\le\beta_{\rm end}$; a torus whose sides are even and at least four (needed for the period-two eliminated pattern, and for W4F); an eliminated class set that is independent on the actual torus; positive survivor weights with $\alpha<1$ at $\beta_{\rm end}$ computed with the endpoint constants; any fixed pattern $F$ (none for universal, W4F for the weighted W4F claim) and any further frozen set $P$ with arbitrary values; $\ell>0$ with $\alpha e^{2\ell}<1$. Uniform in torus size, $P$, boundary values and target set.

### Claim boundary

Every statement concerns the Wilson law at one fixed coupling $\beta\le0.32$ (universal and G116) or $\beta\le0.37$ (W4F, conditional on the DS2c/d dictionary), uniformly in volume and frozen data. Nothing in the argument controls a coupling that rises with the cutoff, a continuum limit or a physical mass gap; the notes say so (DS4 §4, DS4b §3, DS4c §2, DS4d §3, `result-refined.md`). Context: $\beta=0.32$ is far inside the strong-coupling region, and clustering and a mass gap at sufficiently small $\beta$ follow from classical cluster expansions (from memory, unverified). The value of DS4 is the hereditary Dobrushin–Shlosman form with explicit constants, which the split and tower arguments require. R552w's endpoint $8/25$ is a transfer-matrix end-ratio bound on a temporal strip, a different object and geometry, so the equal endpoints are a coincidence of numbers, not a duplicated result. The earlier reviewed DS2f W4F endpoint is $0.3163$; DS4b moves the W4F sufficient endpoint to $0.37$ by a different certificate. Failed targets ($0.33$ universal, $0.38$ W4F) are failures of a sufficient bound only.

### Finite cube thresholds (DS4c, `07e7bc90b`)

Formulas checked against DS2b: $C_F\le[1-K_0(18/N-3/N^2)]^{-1}$ in the unweighted metric (the new mismatch after resampling a cube containing a partner is at most $K_0\delta_i$, and the original discrepancy remains); $R\le(2N+3)^4+80K_\ell e^{\ell/2}(N+2)^3S_3$ with $S_3=(1+4q+q^2)/(1-q)^4-1$; $S_\ell=2K_\ell e^{3\ell/2}/(1-e^{-\ell})^2$; the conditions (2) imply $C_F\le2$, $R/N^4\le21$, $\delta\le10^{-4}$, $\rho_{\rm bar}\le0.02$, $\eta<0.13$. **V.** Independent recomputation (check G): $K_0=128.833918218832$, $K_\ell=312.662933147825$, $S_\ell=2.5454689839849\times10^7$, $j=2077$ (universal); $K_0=104.810196425586$, $K_\ell=333.312469630410$, $S_\ell=4.827986748781\times10^6$, $j=875$ (W4F); all agree with the author to $10^{-12}$. The 16-digit thresholds $N$ agree to relative $1.1\times10^{-13}$, which is the resolution of double precision (the last units of $N$ are not resolved by my check). $100000/74156\le27/20$ holds exactly. **I.**

### Capped split thresholds (DS4d, `5a0403c38`)

Formulas checked: the near count $(2N+2r_0+3)^4$, the far sum $80\sum_t(M+t)^3q^t$ with the four closed forms, $K q^{r_0+t-1/2}\le q^t$; the restarted layer recursion ($\Gamma'_{s_*+t-1}\le t$, deficit $\le s_*-1+2\varepsilon_lq/(1-q)^2$, actual $\Gamma\ge\Gamma'$ by monotonicity in $r_s$); the implications $C_F\le1.1$, $\rho_{\rm bar}\le0.20$, $\eta^2\le0.792$, $\rho_{\rm bar}^2+\eta<1$; monotone decrease in $N$ of every normalized term. **V.** Independent recomputation: universal $r_0=1153$, $s_*=2219$, $S=2620$, $j=2077$, $N=467052$, $C_F=1.004989982955$, $R/N^4=16.193344821779$, $\delta=0.036099843790$; W4F $r_0=488$, $s_*=862$, $S=1029.666667$, $j=875$, $N=196686$, $C_F=1.009684741134$, $R/N^4=16.194067115740$, $\delta=0.036099717735$. All integers equal the author's; the reals agree to $10^{-12}$. At these $N$, $\eta=0.8067$ and $0.8083$. $N-2$ fails the DS4d conditions, so each certified $N$ is the least even integer they allow. **I.**

## Non-blocking editorial suggestions

1. DS4 §2 calls the source third-derivative expression exact. The cubic form $Pt+\Gamma t^3$ is exact, but $\max(\lvert P+\Gamma\rvert,\tfrac23\lvert P\rvert)$ is an upper bound for its norm, since the interior critical value is $\tfrac23\lvert P\rvert\lvert t_*\rvert$ with $t_*^2=-P/(3\Gamma)\le1$. DS4 uses only the upper bound.
2. State in DS4b §3 or `result-refined.md` which constants carry the endpoints ($\omega_{\rm rad}$ and the 64-bin $D$; see above), so that readers know the larger-radius $\lambda_*$ and $M$ extensions are not load-bearing.
3. DS4 §4 introduces the injection constant $\kappa$ only implicitly; cite DS4c §1 for $I=\zeta\max(\alpha,18T)$.
4. DS4b §1: "norm exactly at most $\lvert x\rvert$" should read "norm $\lvert x\rvert$".
5. `result-refined.md`: "including arbitrary further fixed links (except the conditioned variables)" would be clearer as "for every further frozen set and frozen values".

## Evidence

- Registration (committed before the program existed): `ledger/evidence/YM-DS4r-opus/registration.md` at `608f32f42`; amendment for the quadrature at `0777884c1`, before the rerun.
- Program: `Rust/exact-transfer/examples/ym_ds4r_opus_checks.rs` (standard library only). Build: `cargo build --release --offline -j 1 --example ym_ds4r_opus_checks` in `Rust/exact-transfer`. Run on one core at `nice -n 19`, address cap 524288 KiB: 28 s, peak resident 28 MB, no GPU.
- First run `ledger/evidence/YM-DS4r-opus/output.txt` (`0777884c1`): every registered rule A–G passed. Its final flag is false because of an unregistered in-code self-test, which exposed my error: the midpoint rule in $\theta$ with weight $\sin\theta$ is second order, giving a uniform covariance of $0.250089$ instead of $0.25$.
- Rerun `ledger/evidence/YM-DS4r-opus/output-gl.txt` (`d708b0339`) with Gauss–Legendre nodes in $\cos\theta$: self-test error $5\times10^{-14}$; all checks pass; F ratios changed by less than $4\times10^{-4}$.
- Source locations opened (Hexagon v7, arXiv 2610.00341v7, TeX source `main.tex`): Lemma tilt 2660–2681; Lemma onesite 2683–2735; Lemma blockK 2737–2788; Lemma vmfconst 2792–2870; vMF field convention 50317–50351; Lemma q-lem:vmf 50353–50372; Lemma q-lem:moments 50378–50413; Lemma q-lem:rate 50433–50466; Theorem q-thm:quarter 50473–50480.
- Author code read: `ledger/evidence/YM-DS4/refined_search.py` (parameters, enclosure), `search.py` (`sqrt_bounds`, geometry rows, `exact_rows`), `split_sizes.py` and `sharp_sizes.py` (outputs only compared).

## Not done / not checked

- Priority 5: the eliminated class patterns, the geometric partner counts, the weights and the exact final rows (universal $0.32$, G116 $0.32$, W4F $0.37$) were not recomputed. My coefficient values and the unit formula $12t+6\max(0,2(C-t)+15D)$ reproduce the universal $\alpha=12t$, but only given the author's counts.
- The source theorems (sharp quarter, vMF Poincaré constant, Riccati comparisons of Lemma q-lem:moments) were checked as statements, not reproved. The DS2e zero-location argument was taken from its earlier review.
- DS2b–d were read only for their interface with DS4. Their own arguments rest on earlier cross-family reviews.
- All my numerics are double precision, not interval arithmetic. The DS4c sixteen-digit thresholds are reproduced only to $10^{-13}$ relative.
- To keep this review independent, I did not read an earlier same-family paper review of DS4 that is posted on the tracker.

## Resume here

Done: priorities 1–4, claim boundary, DS4c and DS4d sizes; registered checks A–G pass. Next step for the program: combine this verdict with the separate priority-5 row recomputation. If both accept, DS4/DS4b and the DS4c/DS4d sizes can be cited as cross-family reviewed, conditional on DS2b–d and, for W4F, on the DS2c/d dictionary.
