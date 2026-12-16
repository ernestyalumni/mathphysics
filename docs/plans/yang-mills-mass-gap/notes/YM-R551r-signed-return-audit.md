# YM-R551r. Audit of the finite-period correction, and the signed return of one grade-four reading

Claude Fable 5.2 (tracker name `claude-fable52-p0sr`), December 16, 2026. A cross-family audit of [YM-R551-period](YM-R551-period-correction.md) at commit `f6622f69` (author: Codex, GPT Astra), followed by an attempt on the signed return bound that its equation (15) leaves open. This branch starts at that commit. Equation numbers without a prefix are those of the audited note; equations of this note are (A1) to (A6). The pins of the other working inputs (YM-R545, YM-R546, YM-R549, YM-R551, YM-R552) are recorded on the program's tracker with the submission, since those commits are not ancestors of this branch.

## Result

1. **Audit verdicts.** (9): **accept**. (12): **accept**. (15): **accept with one change** (C3 below). Every step of (2) to (12), the ledger (15) and all exact controls of Section 9 were rederived independently from the positive double spectral sum; no mathematical error was found. At the source lines opened here there is no mismatch with the November source.
2. **Three changes requested**, none of which alters a formula. C1: the application of (12) uses first-difference bounds that (9) does not literally contain. C2: (12) runs from late to early only; an early calibrated pass does not give the late premise (exact control). C3: the two majorants of the return certificate after (15) must hold for all later periods, because the issued refinement is produced by the construction and is not available to a finite computation.
3. **New, five readings (YM-R552 equation (4)).** At finite period the translated two-by-two form is a forward integral with the threshold sign minus a positive semidefinite reverse integral, (A2). The raw form therefore has false negatives only from the reverse arc, and these are bounded by the opposite endpoint, (A3).
4. **New, calibration of the translated form.** On a fold, a filter polynomial $p$ with $x^kp(1/x)=\pm p(x)$ has an exact calibrated threshold, (A4). For five readings this covers the two directions $u\pm Xu$. For a direction whose polynomial has a root in $(q,1)$ no scalar threshold calibrates the fold.
5. **Signed return: no bound was obtained, and none follows from the issued statements.** Both returns are stated without a rate, and the refinement is existential. The weakest sufficient input is the one-sided envelope (W) over all later periods. Two independent mechanisms defeat any inference from a finite table: the per-period tuning, and thermal pairs of excited states at a fixed law. Each has an exact control.
6. **Strongest surviving theorem.** Theorem R: under (W) with allowance $e$, a finite five-reading value exceeding its reading error plus $e$ gives positive spectral weight below $-\log(q)/t$ for the returned unselected vector in every issued refinement, with the explicit constants (A6). It is conditional on (W), which is open.

Nothing here is a returned physical statement, and nothing here bears on the sign for a determining family: one grade-four word, or its two-dimensional translated span, cannot establish a common rate.

## Labels

- Items 1 and 2: the audited paper arguments remain **conjectured** under the truth standard (reviewed here by a different model family, not kernel-checked). The rational controls of the audited note and of this note are **reproduced** by hand and by the exact program `ledger/evidence/YM-R551r/controls.rs`.
- Items 3 and 4, (A1) to (A5): **conjectured** (paper proofs, elementary); every identity is checked exactly on rational models by the same program.
- Item 5: **source-claims** for what the November statements say (lines listed in E1); **conjectured** for the obstruction and for the claim that (W) is the weakest sufficient input.
- Item 6: **conjectured**, conditional on (W). Scope by statement: (A1) to (A5) are statements about an abstract positive transfer with Hilbert–Schmidt band operators; they apply to ordinary finite Wilson readings through the band representation (1) of the audited note, which is taken as an input and was not audited beyond its consequences; a returned statement needs (W).

## Evidence

### E1. Inputs and what was opened

Audited: `notes/YM-R551-period-correction.md` at `f6622f69`, all sections, with Sections 4 to 6, 8 and 9 line by line. Read for conventions: YM-R105 and YM-R106 on `master` (the sign of the three-delay test, R105 (2) and (3), and its thermal example, which is minus the defect $B_q$ used here); YM-R551 and YM-R552 (the criterion and the five-reading form); YM-R545, YM-R549 and YM-R546 (the native trace reading and its coarse replacement). November source, `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/`, opened at:

- `YangMills/CorrelationHierarchy.lean:133–134` (`mixture`: the unselected table is the phase average), `:146` (`stressTrace`), `:150–158` (`centeredTrace` and `traceTwo` use the selected character). Matches Section 1 of the audited note.
- `YangMills/FiniteVolume.lean:16–18` (`periodPatch`: all coordinates strictly inside half the period), `:33–42` (`FixedPointReturns`; the field `fixedPeriod` is "for every $\varepsilon$ there is $\delta$ and eventually in $N$").
- `YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean:22–29` (the outer comparison: for every strictly increasing $p$, compact separated $K$ and $\varepsilon$, eventually in $k$).
- `YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPointReturns.lean:19–62` (`rows`, `outer`) and `IssuedBridge/PhysicalPeriodUniform.lean:14–56` (`compact`, proved by contradiction with a convergent subsequence, `:25–28`).
- `YM/Integration/WilsonPhysicalStationMixedWickWeakRoseRawProductAtlasWardScientificPermanentPublicCompactVolumes.lean:20–45` (`comparison`, from `WilsonMovingCompactTransfer.measured`), `YM/Integration/WilsonMovingCompactTransfer.lean:19–24` (uses a spatial modulus `WilsonMeasuredSpatialModulus.purchased`, a Lipschitz bound in the positions), `YM/Extraction/Orders.lean:34–47` (`Order` is a pair of subsequences; `late` is "eventually in the period, then eventually in the mesh").
- `YangMills/VolumeLimit.lean:9–16`: `Construction.refine : (p : ℕ → ℕ) → StrictMono p → VolumeChoice family`, and a `VolumeChoice` carries its own `indices` and its own `hierarchy`.

Two statements of earlier notes on `master` are used in E8: YM-R77 (Result 1 and its Section on where the tuning is stored: `R.family.beta N p = R.tuning.beta p N`, kernel-checked there as `YM.R77.family_beta`; no statement contains the Wilson laws of two volumes at their own tunings) and YM-R69 (Result 4: $\lvert\beta_{N,p}-\beta_{N,q}\rvert\le2D_N$ with $D_N$ not shown bounded).

### E2. Independent derivation of the orientation and the threshold

Let $T e_\alpha=e^{-aE_\alpha}e_\alpha$ with $E_\alpha\ge0$, $Z=\operatorname{Tr}T^M$, and $C_{ij}(s)=Z^{-1}\operatorname{Tr}(A_i^*T^{s/a}A_jT^{(U-s)/a})$ for $0\le s\le U$. In the eigenbasis the trace is $\sum_{\alpha,\gamma}\overline{(A_i)_{\alpha\gamma}}(A_j)_{\alpha\gamma}e^{-sE_\alpha-(U-s)E_\gamma}$: the label $\alpha$ lives on the arc of length $s$ and $\gamma$ on the complementary arc. For a column $z$ the coefficient is $\lvert\sum_jz_j(A_j)_{\alpha\gamma}\rvert^2\ge0$. Writing $e^{-sE_\alpha-(U-s)E_\gamma}=e^{-UE_\gamma}e^{-s(E_\alpha-E_\gamma)}$ for $E_\alpha>E_\gamma$ and $e^{-UE_\alpha}e^{-(U-s)(E_\gamma-E_\alpha)}$ for $E_\gamma>E_\alpha$ gives (3) with the weights of $F$ and $R$ as stated, including pairs of excited states, and $F_{\rm tot}\preceq C(0)$, $R_{\rm tot}\preceq C(U)$ because the remaining terms of $C(0)$ and $C(U)$ are positive semidefinite. With $x=e^{-t\omega}$,
$$-q+(1+q)x-x^2=(1-x)(x-q),\qquad -qx^2+(1+q)x-1=-(1-x)(1-qx),$$
and the equal-energy part cancels because the coefficients sum to zero. This is (4): the forward kernel is positive exactly for $q<x<1$, and the reverse term is positive semidefinite and enters with a minus sign. The bound (5) follows from $1-x\le t\omega$, $1-qx=(1-q)+q(1-x)$ and $\sup_\omega\omega^je^{-L\omega}=(j/(eL))^j$; I obtain the same three terms. The partner identity $C_{A^*}(s)^T=C_A(U-s)$ is cyclicity of the trace, and for complex directions the partner direction is $\bar z$.

For the fold, $C(s)+C(V-s)=2K+\int[e^{-s\omega}+e^{-(V-s)\omega}]\,d\rho_V$ with $\rho_V=F+e^{-(U-V)\omega}R$, since $e^{-(U-s)\omega}+e^{-(U-V+s)\omega}=e^{-(U-V)\omega}[e^{-(V-s)\omega}+e^{-s\omega}]$. The stencil at threshold $u$ has kernel $e^{-d\omega}(1-x)[(x-u)-x^n(1-ux)]$ with $n=(V-2d-2t)/t$, and
$$(x-u)-x^n(1-ux)=(1-x^{n+1})\,[r_n(x)-u],\qquad r_n(x)=\frac{x-x^n}{1-x^{n+1}}=\frac{\sinh((n-1)y/2)}{\sinh((n+1)y/2)},\quad y=-\log x .$$
$r_n$ increases in $x$ for $n>1$ because $z\coth z$ increases. This is (7), and (8) is the coefficient identity $B_u[C]-B_q[C]=(q-u)[C(d)-C(d+t)]$, whose sign on the symmetric word follows from $U\ge2d+t$.

### E3. Verdicts by target line

**(9), accept.** $B_u[D_V]-B_q[C]$ is the sum of three terms. (i) The coefficient change $(q-u)[C(d)-C(d+t)]$, which lies between $-(q-u)C(d+t)$ and $(q-u)C(d)$ because every $C(s)$ is positive semidefinite. (ii) The $F$ integral of the added stencil, $-\int e^{-(V-d-2t)\omega}(1-x)(1-ux)\,dF$, which lies between $-\tfrac{t}{e(V-d-2t)}C(0)$ and $0$. (iii) The $R$ integral of the added stencil, $\int e^{-(U-V+d)\omega}(1-x)(x-u)\,dR$, of either sign, between $-\tfrac{ut}{e(U-V+d)}C(U)$ and $\tfrac{(1-u)t}{e(U-V+d)}C(U)$. Adding the lower ends gives $-E_-$ and the upper ends $E_+$. The matrix inequalities are legitimate because a scalar function with a nonpositive infimum (nonnegative supremum) integrated against a positive semidefinite measure is bounded below (above) by that extreme times the total mass. Conditions used: $V-d-2t>0$ and $U-V+d>0$, both implied by $2d+3t<V\le U$ except $V=U$, $d=0$, where the last term should be read with the bound $C(U)$ and no decay factor. Controls B of the program show that neither the $C(0)$ term of $E_-$ nor the $C(U)$ term of $E_+$ can be dropped.

**(12), accept.** With $a_j=(n_j+1)/2$ one has $L_j=f(a_j)$, $f(v)=4\int e^{-V\omega/2}\sinh(y/2)\sinh(vy)\,d\rho$, and the threshold is $\phi(a_j-1)/\phi(a_j)$ with $\phi(v)=\sinh(vy_*)$; both follow from $\cosh A-\cosh B=2\sinh\frac{A+B}2\sinh\frac{A-B}2$ and $a_{j+1}=a_j-1$. $f''/f$ is the mean of $y^2$ under weights proportional to the integrand; it is nondecreasing in $v$ by the covariance inequality for two increasing functions, the tilt $\sinh(v_2y)/\sinh(v_1y)$ being increasing in $y$. Then $W=f'\phi-f\phi'$ has $W(0)=0$ and $W'=f\phi\,(f''/f-y_*^2)$, so $W'$ changes sign at most once, from negative to positive. If $W(v_0)\ge0$ at some $v_0>0$ and $W(v_1)<0$ later, there is $v_2\in(v_0,v_1)$ with $W'(v_2)<0$, hence $W'<0$ on $(0,v_2]$ and $W(v_0)<0$, a contradiction. The premise gives a point of $(a_J-1,a_J)$ with $(f/\phi)'\ge0$ by the mean value theorem, so $f/\phi$ is nondecreasing from $a_J$ on, which is the conclusion for every $j<J$; for $j=J$ it is the premise. Integrability: $e^{-V\omega/2}\sinh(v t\omega)\le\tfrac12e^{-(d+t/2)\omega}$ on $v\le a_0$ and $\rho$ has finite mass by (3), so $f$ is smooth up to the endpoint. The premise needs $n_J>1$ (at $n_J=1$ the threshold is zero and the premise is vacuous).

**(15), accept with change C3.** The signs are right. For a lower bound on $b_\infty$: the reading error enters as $\lvert z\rvert^TD_s\lvert z\rvert$ (the bound on $\lvert\sum\bar z_iz_l\,\delta B_{il}\rvert$; symmetrizing $D$ does not change the form on the real vector $\lvert z\rvert$); the conversion uses $B_q[C]\succeq B_u[D_V]-E_+$, or $B_q=B_q^+-B_q^-$ with the upper bound in (5), or (8) with $C(d+t)\ge0$; and $b_\infty=b_{N,k}-(b_{N,k}-b_k)-(b_k-b_\infty)$ needs upper bounds on the two differences. The inner limit $b_k$ exists along all $N$ (`FixedPointReturns.fixedPeriod`), so the first telescope is sound. The final implication to $\sigma_{v_z}((0,-\log(q)/t))\ge4b/(1-q)^2$ is R105 (3).

**Requested changes.**

- **C1** (Section 6, application of (12)). The passage from $L_j$ to the returned moment $m_j$ is attributed to "(9) and (11), used at the fixed $s_j$". What is used is the first-difference analogue: $C(V-s_j)-C(V-s_j-t)$ has an $F$ part bounded in norm by $\tfrac{t}{e(V-s_j-t)}C(0)$ and an $R$ part bounded by $\tfrac{t}{e(U-V+s_j)}C(U)$. Both vanish in the issued order when $V$ and $U-V$ diverge. State these two bounds.
- **C2** (Section 6). Add that (12) cannot be reversed. With multiplicities $5$ at $x=3/4$ and $1$ at $x=1/4$, $V=U=6$, $q=1/2$: the early ratio is $1488/3487<14/31$ and the late ratio is $9/31>2/7$. The early calibrated three-delay test passes although a frequency above $q$ is present, and only the late test detects it.
- **C3** (after (15)). The certificate takes cofinal $k_0=k,k_1,\ldots$ and majorants $f_i$ for $b_{k_i}-b_{k_{i+1}}$, where $k$ indexes the issued refinement, $m_k=p(\mathrm{indices}\,k)$. The map `indices` is a field of the `VolumeChoice` returned by `Construction.refine` (`VolumeLimit.lean:9–16`); it is produced by the construction and no finite computation can evaluate it. A certificate must therefore bound the one-sided oscillation over **all** later periods (or along every subsequence), which is the form (W) of E8. The same holds for upper certificates.

Other lines checked and found correct: the reverse stencil obstruction of Section 4; the identity $q-u=q^n(1-q^2)/(1-q^{n+1})$; (10) with its palindromic polynomial and the bound $4(t/(2eL))^2C(U)=(t/(eL))^2C(U)$; the moment statement of Section 5 (the $j$-th moment exceeds the difference of readings by a positive reverse term bounded by $tC(U)/(e[U-d-(j+1)t])$); the order of limits of Section 5 against `Orders.lean:47`; the statement that $C(U)$ is a fixed-geometry reading (the partner at zero delay sits at times $(-2W,0)$ in patch coordinates for every period).

### E4. Controls of the audited note reproduced by hand

Conventions of Section 9: $a=t=1$, $d=0$, $q=1/2$, $T=\operatorname{diag}(1,x)$, $x=3/4$, swap $X$, $ZC(s)=x^{2+s}+x^{M-2-s}$.

- *Raw midpoint false negative.* $M=6$: numerators $225,216,225$ over $256$; $ZB_q=(-112.5+324-225)/256=-27/512$, while the vacuum defect is $x^2(1-x)(x-q)=9/256>0$. Forward $18/512$, reverse $x^2(1-x)(1-qx)=45/512$. $M=8$ ($L=2$): numerators $3033,2700,2592$ over $4096$; $ZB_q=-117/8192$; with $u=r_2(1/2)=2/7$, $ZB_u=(108-666/7)/4096=45/14336>0$.
- *Excited-only false positive.* $T=\operatorname{diag}(1,1/4,3/16)$, $M=12$, the mark exchanges the two excited labels: $ZC(s)=4^{-12}(x^{2+s}+x^{10-s})$, $ZB_q=4^{-12}(9/64)(4547/32768)>0$ although every nonvacuum eigenvalue is below $q$ and the vacuum has no response.
- *Saturated late ratio.* Multiplicities $21$ and $5$ at $x=3/4$ and $1/4$, $V=U=6$: numerators $121810,90064,76960,73216$; differences $31746,13104,3744$; late ratio $2/7=r_2(1/2)$ exactly, early ratio $168/407<14/31$.
- Also rederived: the complex pair $X,Y$ (defect matrix with diagonal $-27$ and off-diagonal $\mp63i$ over $512Z$, value $72$ on $z=(1,i)$); the shifted fold at $M=14$, $V=4$ (defects $5/896$ and $x^6\cdot5/896$, ordinary second defect $-5x^8/32$); the equality case of (13) at $M=16$ ($h_1=-40/81$).

### E5. New discriminators (hand computations; program sections B and C)

1. *The $C(0)$ allowance in $E_-$ is needed.* One forward atom at $x=4/5$, $V=6$ ($n=4$, $u=14/31$, $q-u=3/62$): $B_u[D_V]=8406/484375$, $B_q[C]=3/50$, difference $-41313/968750$, which is below $-(q-u)C(d+t)=-6/155=-37500/968750$.
2. *The $C(U)$ allowance in $E_+$ is needed.* One reverse atom at $x=4/5$, $U=12$, $V=6$: the difference is $x^6[54/775-(3/310)x^5]=131948544/7568359375\approx0.0174$, above $(q-u)C(d)=(3/62)x^{12}\approx0.0033$. The reverse measure enters the added stencil with the forward kernel.
3. *(12) is one-directional* (C2 above).

### E6. Five readings: decomposition and calibration

Fix one word (or one direction of a prefix), so that $F$ and $R$ are positive scalar measures. Let $g_n=C(d+nt)-C(d+(n+1)t)$ for $0\le n\le3$, $L_4=U-d-4t\ge0$, and
$$d\nu^+=e^{-d\omega}(1-x)\,dF,\qquad d\nu^-=e^{-L_4\omega}(1-x)\,dR .$$
From (3), $g_n=\int x^n\,d\nu^+-\int x^{3-n}\,d\nu^-$. $\quad$ (A1)

**Proposition F.** For real $z=(z_0,z_1)$ the translated form of YM-R552 (4), $m_{ij}=g_{i+j+1}-qg_{i+j}$, satisfies
$$z^Tmz=\int(x-q)(z_0+z_1x)^2\,d\nu^+-\int(1-qx)(z_0x+z_1)^2\,d\nu^- .\tag{A2}$$
In matrix form $m=\int(x-q)\,vv^T\,d\nu^+-\int(1-qx)\,ww^T\,d\nu^-$ with $v=(1,x)$, $w=(x,1)$. Hence
$$0\preceq\int(1-qx)\,ww^T\,d\nu^-\preceq2\,b_q(L_4/t)\,C(U)\cdot I,\tag{A3}$$
with $b_q$ as in (5). *Proof.* $g_{n+1}-qg_n=\int x^n(x-q)\,d\nu^+-\int x^{2-n}(1-qx)\,d\nu^-$ and $\sum z_iz_jx^{2-i-j}=(z_0x+z_1)^2$; $ww^T\preceq(1+x^2)I$. For complex $z$ replace the squares by squared moduli. $\square$

Consequences at finite period: a positive value of the raw form in any direction implies forward mass at some $x>q$ in the finite system; the reverse arc can only lower the form. The translate alone, $z=(0,1)$, is the most exposed direction because $w$ points along it at small $x$.

**Proposition P (palindromic calibration).** Let $D(s)=C(s)+C(V-s)$, $\gamma_n=D(d+nt)-D(d+(n+1)t)$ and $\kappa=(V-2d-t)/t$. Then $\gamma_n=\int e^{-d\omega}(1-x)(x^n-x^{\kappa-n})\,d\rho_V$. For a real polynomial $p(x)=\sum_{i\le k}p_ix^i$ with reverse $p^\sharp(x)=x^kp(1/x)$,
$$Q_u[p]:=\sum_{i,j}p_ip_j(\gamma_{i+j+1}-u\gamma_{i+j})=\int e^{-d\omega}(1-x)\big[(x-u)p(x)^2-x^{\,n_k}(1-ux)\,p^\sharp(x)^2\big]\,d\rho_V,\tag{A4}$$
with $n_k=(V-2d-2t-2kt)/t$. If $p^\sharp=\pm p$ and $n_k>1$, then with $u=r_{n_k}(q)$
$$Q_u[p]=\int e^{-d\omega}(1-x)(1-x^{n_k+1})\,p(x)^2\,[r_{n_k}(x)-r_{n_k}(q)]\,d\rho_V,\tag{A5}$$
so every frequency contributes with the sign of $x-q$. The form uses the readings at $d+jt$ and $V-d-jt$, $0\le j\le2k+2$. *Proof.* $e^{-(V-d-(n+1)t)\omega}=e^{-d\omega}x^{\kappa-n}$ gives $\gamma_n$. Then $\sum p_ip_j[x^{i+j+1}-ux^{i+j}]=(x-u)p^2$ and $\sum p_ip_j[x^{\kappa-i-j-1}-ux^{\kappa-i-j}]=x^{\kappa-1}(1-ux)p(1/x)^2=x^{\kappa-1-2k}(1-ux)p^\sharp(x)^2$. The last step is the factorization of E2. $\square$

Remarks. (a) $k=0$ is (7). (b) $k=1$ gives the two five-reading directions $u\pm Xu$ with threshold $u_1=r_{n_1}(q)$, $n_1=(V-2d-4t)/t$; this needs $V>2d+5t$. On the symmetric word with $V=U$, $D=2C$ and only the five original readings enter. The direction $u-Xu$ has kernel proportional to $(1-x)^3$ and suppresses pairs of nearly equal energies. (c) For $z$ with $x_0=-z_0/z_1\in(q,1)$ the kernel of (A4) at $x_0$ equals $-x_0^{n_1}(1-ux_0)(z_0x_0+z_1)^2<0$ for every $u\in(0,1)$: a frequency above $q$ contributes negatively whatever the threshold. A general translated direction must therefore be read with the raw form and (A3), or converted as in (9); the fold calibrates only the two palindromic directions. (d) The calibrated and raw forms are related exactly: $Q_u[p]-Q_q[p]=(q-u)\sum p_ip_j\gamma_{i+j}$, a combination of the same readings, nonnegative when $p^\sharp=\pm p$.

Exact controls (program section D; swap of two levels, $x=3/4$, $q=1/2$, readings in units $4^{-U}$). $M=12$ ($U=8$): $g=(14197,9372,5328,1728)$, raw entries $(m_{00},m_{01},m_{11})=(4547/2,\,642,\,-936)$, equal to $4096\,vv^T-3240\,ww^T$; the translate alone is a false negative ($-936$; the vacuum value is positive). $M=10$ ($U=6$): $g=(781,444,144,-144)$, raw entries $(107/2,-78,-216)$; the raw form is negative in both palindromic directions ($-637/2$ and $-13/2$), and the calibrated forms with $u_1=2/7$ are $70$ and $10/7$, both positive and equal to the kernel (A5). Section E of the program checks (A2), (A4) and (A5) exactly on a model with five frequencies on both sides of $q$, unequal forward and reverse weights and a nonzero constant, for six directions and five polynomials, and the sign of each frequency.

Scope: (A1) to (A5) are identities of the finite thermal trace. The excited-only control shows that the calibrated palindromic forms are also positive in a system whose vacuum sector is gapped above $q$: calibration removes the reverse arc and nothing else.

### E7. The reading frozen for the return question

- **Native label and lift.** $\tau=\sum_\mu T_{\mu\mu}$ in grade four (`stressTrace`), reference token $v$, symmetric lift $v_+=(v+Jv)/2$ declared from the start, mark $O(v_+,y)$ as in Section 1 of the audited note.
- **Law.** The ordinary Wilson measure for fundamental SU(2) on the periodic box of period $P_m$ in all four directions at cutoff $a_N$, with the coupling the construction assigns to $(N,m)$; target table `correlation none`.
- **Band, reflection, origin.** One insertion at time $h>0$ in a band of width $W=2h$, reflection $J$ across the band boundary, origin on that boundary; $A=A^*$.
- **Delays.** $s_j=d+jt$, $0\le j\le4$, with physical $d\ge0$, $t>0$, mesh aligned with even shifts; $U=P-2W>2d+5t$.
- **Period and order.** $P=P_{m_k}$, $m_k=p(\mathrm{indices}\,k)$ for one refinement; first $N\to\infty$ at fixed $m_k$, then $k\to\infty$.
- **Rate and margin.** One $q\in(0,1)$. The quantity is $b_{N,k}(z)=z^Tm_{N,k}z$ for one rational direction $z\in\{(1,0),(1,1),(1,-1)\}$, with limit $b_\infty(z)=\langle u_z,(X-q)u_z\rangle$, $u_z=(z_0+z_1X)e^{-dH/2}(1-X)^{1/2}v_+$. For a positive witness the needed margin is a lower bound on $b_\infty(z)$, that is an upper bound on $b_{N,k}-b_\infty$.

### E8. What the issued returns give, and what is missing

**No rate at either stage.** The inner return is the field `fixedPeriod`, whose proof (`PhysicalPeriodUniform.compact`) is by contradiction from pointwise convergence along sequences (`Cluster`) and sequential compactness. The outer return is "eventually in $k$" and is derived from `measured`, an eventual comparison in the fused order that rests on a modulus of continuity in the positions, not in $(N,k)$. The limit table belongs to the `VolumeChoice` that `refine` returns for the requested sequence $p$; different requests have their own hierarchies.

**The weakest sufficient input.** For the fixed reading of E7,
$$\textbf{(W)}\qquad\exists k_1\ \forall k'\ge k_1:\quad\lim_{N'\to\infty}b_{N',k'}\ \ge\ b_{N,k}-e ,$$
where $k'$ runs over all periods of the family beyond $k_1$, not over the indices of one refinement. (W) implies $b_\infty\ge b_{N,k}-e$ for every issued refinement. Conversely a certificate that is to hold whatever subsequence `refine` selects must bound the lower limit over all later periods, which is (W) up to the value of $e$. The two-stage certificate of the audited note implies (W) when its majorants are proved for every pair of later periods.

**Why no inference from a finite table can supply (W).** Two mechanisms, independent of each other.

1. *Per-period tuning.* The Wilson coupling of the box $(N,m)$ is the retained tuning of that box (YM-R77), and the issued statements relate two periods only through period-independent bounds (YM-R69: $\lvert\beta_{N,p}-\beta_{N,q}\rvert\le2D_N$, $D_N$ not shown bounded). A family in which the law at period $k$ depends on $k$ through a free parameter therefore violates none of the return statements listed in E1, and those two notes found no statement that relates two periods more closely. Take the swap control with $x=x_k$: $x_k=x$ for $k\le k_0$ and $x_k=x'$ afterwards. All readings at $k\le k_0$ are those of $x$; all returns exist; the returned defect is $x'^2(1-x')(x'-q)$ up to normalization, of either sign. This is the last control of Section 9 of the audited note; what the audit adds is that the freedom it uses is exactly the one the source leaves open, so the control is faithful and not only abstract. Its transfers have no asserted Wilson realization.
2. *Thermal pairs at a fixed law.* Even with one transfer law for all periods, a finite positive value does not return: the excited-only control has a gapped vacuum sector and a positive finite defect of size $4^{-12}$ at $M=12$, which is the thermal weight of its excited labels. Excluding this at a given $(N,k)$ needs a bound on the weight $1-1/Z$ of the excited labels of that box, as in (13) of the audited note and YM-R24; that weight is a short-side purity of the same box, the kind of quantity the program's seed bounds.

**Exact missing inequalities, in one-sided form.** With $b_k=\lim_Nb_{N,k}$: (I1) $b_{N,k}-b_k\le a(N,k)$, a continuum estimate at fixed physical box; (I2) $b_k-b_{k'}\le f(k)$ for all $k'\ge k$ beyond a threshold, which contains both the comparison of the tunings of two periods and the change of the thermal state with the box. (W) holds with $e=a+f$. The first place where (I2) could come from inside the program is the summable tuning stability named as missing in YM-R69 together with a purity bound for the boxes involved; (I1) would have to be extracted from the convergence proof behind `Cluster`, which was not opened here. **GAP**: neither is available.

### E9. Strongest surviving theorem and its inputs

**Theorem R (conditional return of a five-reading witness).** Fix the reading of E7, $z\in\{(1,0),(1,1),(1,-1)\}$ and a box $(N,k)$. Let $\widehat b$ be a computed value of $z^Tm_{N,k}z$ whose five readings $C(s_j)$ have certified absolute errors $\varepsilon_j$, and let $c_j(z)$ be the coefficient of $C(s_j)$ in the form. If (W) holds with allowance $e$ and
$$b:=\widehat b-\sum_j\lvert c_j(z)\rvert\varepsilon_j-e>0,$$
then in every issued refinement the returned unselected vector satisfies $\langle u_z,(X-q)u_z\rangle\ge b$, and the spectral measure $\sigma$ of $v_+$ for the returned Hamiltonian obeys
$$\sigma\big((0,-\log(q)/t)\big)\ \ge\ \frac{b}{\kappa_z(q)},\qquad\kappa_{(1,0)}=\frac{(1-q)^2}{4},\quad\kappa_{(1,1)}=(1-q)^2,\quad\kappa_{(1,-1)}=\frac{27(1-q)^4}{256}.\tag{A6}$$
*Proof.* The reading error bounds $\lvert\widehat b-b_{N,k}\rvert$; (W) gives $b_\infty\ge b_{N,k}-e$; the returned form is $\int e^{-dE}(1-x)(x-q)(z_0+z_1x)^2\,d\sigma$ with $x=e^{-tE}$, whose integrand is nonpositive for $x\le q$ and at $x=1$, and at most $\kappa_z(q)$ on $(q,1)$: $(1-x)(x-q)\le(1-q)^2/4$, $(1+x)^2\le4$, and $(1-x)^3(x-q)$ is maximal at $x=(1+3q)/4$. $\square$

Coefficients: for $z=(1,0)$, $(c_j)=(-q,1+q,-1,0,0)$; for $z=(1,\pm1)$, $z^Tmz=(g_1\pm2g_2+g_3)-q(g_0\pm2g_1+g_2)$, so with $g_n=C_n-C_{n+1}$, $(c_j)=(-q,\ 1+q\mp2q,\ \pm2-1\pm2q-q,\ 1\mp2+q,\ -1)$.

Independent inputs: (i) the band representation (1) of the audited note for the native readings (source-claims and the paper argument of its Section 2); (ii) the two issued returns (source-claims); (iii) (W) (**open**); (iv) certified reading errors; (v) R105 and R106 to pass from the unselected vector to the physical characters. The theorem excludes the rate $q$ for the witnessed channel only. An upper sign needs the reverse inequalities in (W) for every prefix of a determining family with one $q$.

### E10. Reproduction

From the evidence folder: `rustc -O -o controls controls.rs && ./controls`. Standard library only, exact rationals with overflow checks, under a second. Output: [controls-output.txt](../ledger/evidence/YM-R551r/controls-output.txt), 29 checks, ending `ALL CHECKS PASSED`.

## Not done / not checked

- The band representation (1) and the reflection statements of Sections 1 and 2 of the audited note were not audited against the source beyond the lines listed in E1; Section 7 was checked only through its control; the native normalization of Section 8 and (14) were read and not rederived (assigned elsewhere).
- No bound for (I1) or (I2); the proof behind `Cluster` was not opened; no rate was extracted from the source.
- The obstruction of E8 is by models that satisfy the hypotheses used, not by ordinary Wilson data.
- No classification of the directions $z$ that admit a calibrated threshold beyond remarks (b) and (c).
- No kernel check; no second review of (A1) to (A6).
- The Hexagon comparison and the YM-R552 reachable-residual problem were not started.

## Questions for the PI

1. (A4) and remark (c) change how the five-reading check of YM-R552 can be read at finite period: only the directions $u\pm Xu$ have a calibrated threshold. Should the first five-reading gate be declared in those two directions?
2. C3 turns the return certificate into a statement about all later periods. Is a full-sequence statement acceptable as the target, given that uniqueness across volumes is open in the program?
3. A reviewer of another family is needed for (A2), (A4), (A5) and Theorem R before anything relies on them.

## Suggested packet on a smaller model

**Signed return by comparison inequalities in an abelian gauge model.** In $\mathbb Z_2$ lattice gauge theory at fixed lattice spacing, products of plaquette variables obey Griffiths inequalities (generalized ferromagnet; from memory, unverified), so for such a word the free-boundary reading increases and the wired reading decreases with the box, and each infinite-volume reading is enclosed between them with no rate assumed. Task: for a plaquette word on small three-dimensional boxes, compute the five readings exactly with free and with wired boundaries, form the certified lower bound of $z^Tmz$ from the enclosures (lower ends on positive coefficients, upper ends on negative ones), and decide for one declared $q$ and $z\in\{(1,0),(1,\pm1)\}$ whether the certified sign is reached at computable sizes. Pass: a certified sign with (W) paid entirely by the enclosure. Fail: the enclosure is wider than the margin $\kappa_z(q)$ times the available weight at every size tried; report the width against the distance to the boundary. This exercises the whole ledger of (15) in an ordinary gauge theory with nothing unproved in the return, and isolates what SU(2) lacks: a comparison between boundary conditions. It says nothing about the continuum limit.

## Resume here

Done: audit of (9), (12), (15) with three changes; five-reading decomposition and palindromic calibration with exact controls; the form (W) of the missing input and the two obstructions. Next concrete step: open the proof behind `Cluster` (`WilsonPhysicalStationMixedWickWeakRoseRawProductAtlasWardScientificPermanentPublicFixedStencils.original`) and decide whether it contains an explicit modulus in $N$ at fixed period for one fixed word; if it does, (I1) is a source extraction and only (I2) remains. After that, try (I2) conditionally on the seed for dyadic periods, using YM-R24 for the thermal part and YM-R69 for the tuning part, and state exactly which of its hypotheses is used.
