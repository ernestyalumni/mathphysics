# YM-R121rr. Review of the finite-volume Wilson inputs in YM-R121r

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-R121rr.md](../tasks/YM-R121rr.md). Reviewed: the last section, "Finite-volume Wilson inputs for independent review", of [YM-R121r](YM-R121r-codex-center-review.md) at commit `fb012982` (SHA-256 of the note `cc721946ee96a3dae5ce33e356092e66ab8488cc75ed8861997679d295f7387f`), with the two sections it uses ("Rectangle, plane, and the mean over twists"; "Widths, flux energy, and loops") and the statements of items 1 to 10 of [YM-R121](YM-R121-center-zn-all-widths.md) (SHA-256 `02c6a7170b4abe640c5ee0e3185c77b5a30d6d82969bd638c328d6ff1c32e061`). Status: a paper review by a second model family, as the section requests.

## Verdict

**Accept, with five clarifications (Section 2).** Every claim of the section was derived again (Section 1): the tensor-power expansion and its positivity, the convergence in trace norm, the slices with and without a twist, the purity step and its constant, the center insertion and the flux blocks, rotation and conjugation, and the static endpoints with both trace identities. None fails. For $SU(N)$ with the isotropic Wilson action, at every $\beta>0$ and on every finite periodic box, the section supplies all the operator hypotheses of items 1, 2, 5 to 8 and 10 of YM-R121 that are not derived from the seed. The finite-center conclusions then rest on one unproved input, the seed itself; Section 3 lists which hypotheses depend on it.

## 1. What was checked

Notation as in the section: normalized Haar measure, $w(g)=\exp[(\beta/N)\operatorname{Re}\operatorname{tr}_Vg]$, $z=e^{2\pi i/N}I$, $\omega=e^{2\pi i/N}$.

**1.1 Tensor powers and positivity.** Since $\operatorname{Re}\operatorname{tr}_V=\frac12(\chi_V+\chi_{\bar V})$,
$$w=\sum_{a,b\ge0}\frac{(\beta/2N)^{a+b}}{a!\,b!}\,\chi_{V^{\otimes a}\otimes\bar V^{\otimes b}} .$$
For a unitary representation $\rho=\bigoplus_\lambda m_\lambda\lambda$, convolution by $\chi_\rho$ equals $\sum_\lambda m_\lambda P_\lambda/d_\lambda$, with $P_\lambda$ the orthogonal projection onto the matrix coefficients of $\lambda$ (dimension $d_\lambda^2$; Peter–Weyl). It is self-adjoint (because $\overline{\chi_\rho(x)}=\chi_\rho(x^{-1})$), positive, of rank $\sum_{m_\lambda>0}d_\lambda^2$, and of trace $\sum_\lambda m_\lambda d_\lambda=\chi_\rho(\mathbb 1)$. Correct as stated.

**1.2 Convergence in trace norm.** The traces sum to $\sum_{a,b}(\beta/2N)^{a+b}N^{a+b}/(a!\,b!)=e^{\beta/2}e^{\beta/2}=e^\beta=w(\mathbb 1)$, so the series of positive operators converges absolutely in trace norm. The series of functions converges uniformly ($|\chi_V|\le N$), so the limit is the convolution by $w$. An independent check for $SU(2)$, by Bessel functions instead of tensor powers: with $\chi_j(\theta)=\sin((2j+1)\theta)/\sin\theta$ for $j=0,\frac12,1,\dots$, $e^{\beta\cos\theta}=\sum_j\frac{2(2j+1)}\beta I_{2j+1}(\beta)\chi_j$, and the trace $\sum_j(2j+1)c_j=\frac2\beta\sum_{n\ge1}n^2I_n(\beta)=e^\beta$, by applying $(t\,\partial_t)^2$ at $t=1$ to $e^{\beta(t+t^{-1})/2}=\sum_nI_n(\beta)t^n$. In general a class function $\sum_\lambda c_\lambda\chi_\lambda$ gives a positive trace-class convolution exactly when every $c_\lambda\ge0$ and $\sum_\lambda c_\lambda d_\lambda<\infty$; this is the condition behind the section's caveat on other plaquette class functions.

**1.3 Slices and twists.** $K$ is a finite tensor product of trace-class positive operators, hence trace-class positive with trace $e^{\beta\cdot\#\text{links}}$. $K$ commutes with each gauge transformation $R(g)$, because $w(g_xUg_y^{-1}(g_xVg_y^{-1})^{-1})=w(g_xUV^{-1}g_x^{-1})=w(UV^{-1})$; the half-weight $M$ is a gauge-invariant multiplication. So $\Pi K\Pi=K\Pi\ge0$, $T=M\Pi K\Pi M$ is positive trace class, it vanishes on the orthogonal complement of the gauge-invariant functions, and $Z=\operatorname{Tr}T^L$. For the twist in plane $12$ with time $3$ (or $4$), the twisted stack meets each slice in the line of $12$-plaquettes at the fixed $(x_1,x_2)$; these are spatial, $w(z^mU_p)>0$ is gauge invariant because $z$ is central, and $T_m=M_m\Pi K\Pi M_m$ is positive trace class with $Z^{(m)}=\operatorname{Tr}T_m^{L}>0$. Correct.

**1.4 The purity step.** With $r_i=v_i/v_{\max}$ on the tail, $x=\sum r_i$ and $q=\sum r_i^2\le x^2$: $v_{\max}\ge\sum v_i^2=e^{-p}$, unique for $p\le\frac19$, and
$$e^{p}=\frac{(1+x)^2}{1+q}\ge\frac{(1+x)^2}{1+x^2}\quad\Longrightarrow\quad\frac{2x}{1+x^2}\le y\quad\Longrightarrow\quad x\le\frac{y}{1+\sqrt{1-y^2}}\le\frac y2(1+y^2),$$
the last step because $(1+y^2)(1+\sqrt{1-y^2})\ge2$ is $s(1-s)(2+s)\ge0$ with $s=\sqrt{1-y^2}$. This is the rectangle quadratic of the earlier section, $(1+S)^2\le(1+y)(1+S^2)$, with the tail ratio in place of $S$. At the doubled time the tail ratio is $q\le x^2$, and $p'=2\log(1+q)-\log(1+\sum r_i^4)\le2\log(1+x^2)\le2x^2$. With $j!\ge2\cdot3^{j-2}$ ($j\ge2$), $y\le p\,(1+\frac{p/2}{1-p/3})\le\frac{55}{52}p$ for $p\le\frac19$. The constant: $\frac12(\frac{55}{52})^2(1+(\frac{55}{468})^2)^2=0.574914\ldots<\frac{29}{50}$, exactly $50\cdot3025\cdot222049^2<29\cdot5408\cdot219024^2$ ($7.4575\times10^{15}<7.5235\times10^{15}$). Own-side monotonicity: $\sum v_i^4\ge(\sum v_i^2)^3$ by Jensen with weights $v_i$, which is $p'\le p$. Correct.

**1.5 Center insertion and flux blocks.** $C$ (multiplication of the positively oriented links across one spatial cut by $z$) commutes with $M$ (a plaquette across the cut contains $z$ and $z^{-1}$, which cancel since $z$ is central), with $K$ (a translation by a central element commutes with convolution by a class function) and with every $R(g)$. $C^N=I$, $P_e$ are its spectral projections, $\operatorname{Tr}(C^mT^L)$ is the twisted integral of the plane (up to the sign of $m$, fixed by the orientation of the cut), $A_e=\operatorname{Tr}(P_eT^L)\ge0$, $A_0>0$, and the square bounds hold because $\operatorname{Tr}(P_eT^{2s})\le(\operatorname{Tr}P_eT^s)^2$ for a positive operator. Correct.

**1.6 Rotation and conjugation.** Complex conjugation $J$ of wave functions is antiunitary and commutes with $T$ (real kernel) and with $C$ ($(JCJ\psi)(U)=\psi(zU)$). Antilinearity sends the eigenvalue $\omega^e$ of $C$ to $\omega^{-e}$, so $JP_eJ=P_{-e}$ and $A_e=A_{-e}$. The exchange of the plane axes is a reflection: it reverses the orientation of the $12$-plaquettes, and $\operatorname{Re}\operatorname{tr}(z^mU^{-1})=\operatorname{Re}\operatorname{tr}(z^{-m}U)$ sends $m$ to $-m$. A rotation by a right angle preserves the orientation but reverses the positive direction of one axis, which again exchanges $e$ and $-e$ for the cut. The exchange of the two transverse axes leaves the $12$-stack and its orientation unchanged, which is the symmetry used in item 10. Relating the two plane slicings by the exchange uses the isotropy of the action; on unequal sides it maps $(L_1,L_2)$ to $(L_2,L_1)$, as the symmetry (S) requires. Both self-adjointness of $K$ and the reflections use $w(g^{-1})=w(g)$ (finding 5 of the review).

**1.7 Static endpoints.** $\Pi_Q$ is the average of the unitary representation $R(g)\otimes D(g_x)\otimes\overline{D(g_y)}$, hence an orthogonal projection; $K\otimes I$ commutes with it, so $\mathcal T_Q$ is positive trace class. $B\Pi=\Pi_QB$ because $D(g_xUg_y^{-1})=D(g_x)D(U)D(g_y)^{-1}$, and $B^*B=\operatorname{tr}(DD^*)=d$. The two identities follow:
$$\langle W\rangle=\frac{\operatorname{Tr}(B^*\mathcal T_Q^TB\,\mathcal T^{L-T})}{dZ}=\frac{\|\mathcal T_Q^{T/2}B\mathcal T^{(L-T)/2}\|_2^2}{dZ},\qquad\langle\overline{P(0)}P(R)\rangle=\frac{\operatorname{Tr}\mathcal T_Q^L}{d^2Z}.$$
Hölder for Schatten norms with $\frac T{2L}+\frac{L-T}{2L}=\frac12$ and $\|B\|=\sqrt d$ gives $\langle W\rangle\le(\operatorname{Tr}\mathcal T_Q^L/Z)^{T/L}=(d^2C_P)^{T/L}$, the bound quoted in the earlier section. A tensor power $D=V^{\otimes q}$ is reducible but has the scalar center character $\omega^q$, which is all the argument uses; a representation whose center character is not scalar is excluded by the hypothesis. In the swapped slicing, $|P|\le1$ and moving $C$ past the winding line multiplies it by $\omega^{\pm q}$. Correct.

## 2. Clarifications requested

1. Name the step $x\le\frac y2(1+y^2)$ as the quadratic of the earlier section with $q\le x^2$ in place of $\sum_{e\ne0}\rho_e^2\le S^2$ (Section 1.4).
2. State that every doubling cost of a positive trace-class transfer is nonnegative, $\operatorname{Tr}A^2\le(\operatorname{Tr}A)^2$, for the ordinary, the twisted and each block transfer. Items 5, 6 and 10 assume these signs; the section supplies them but does not say so.
3. State $\delta_m\ge0$ explicitly, since item 5 assumes it: $Z^{(m)}=\sum_eA_e\cos(2\pi em/N)\le\sum_eA_e=Z$ by the blocks and $A_e=A_{-e}$.
4. In the caveat on other actions, give the criterion: nonnegative character coefficients with $\sum_\lambda c_\lambda d_\lambda<\infty$ (Section 1.2). The heat-kernel action satisfies it.
5. Say once that every orientation ambiguity of the section (the sign of $m$ in $\operatorname{Tr}C^mT^L$, the sign of the charge shift, the labels after an exchange of axes) exchanges $e$ and $-e$, and that all bounds used are invariant under that exchange because $A_e=A_{-e}$.

## 3. Which hypotheses of the finite-center consequence still depend on the seed

The finite-center consequence is item 8 of YM-R121 (and items 6 and 10, on which it rests), for $SU(N)$ with the isotropic Wilson action, with the corrections of findings 1 to 5 of YM-R121r applied. The proofs of items 1 to 10 are taken as YM-R121r read them; they were not reviewed here.

| Hypothesis | Where used | Status |
|---|---|---|
| Positive trace-class transfers $T$, $T_m$, $\mathcal T_Q$; $Z^{(m)}>0$; $A_0>0$; the sign $Z^{(1)}\ge0$ for even $N$ | items 1, 6, 7, 8 | supplied by the section, unconditionally |
| Sector weights nonnegative and charge-conjugate; square bounds $b_e\le a_e^2$ | items 1, 2, 6, 10 | supplied, unconditionally |
| `TwoDir` for $F_0=\log A_0$: symmetry, nonnegative costs, contraction by $\frac{29}{50}$ at cost $\le\frac19$ | items 2, 6, 8 | supplied, unconditionally (Sections 1.4 to 1.6) |
| Sharp estimate and nonnegative costs for untwisted and twisted transfers; symmetry in the two transverse sides | items 5, 6, 10 | supplied, unconditionally (clarification 2) |
| $\delta_m\ge0$ | item 5 | supplied, unconditionally (clarification 3) |
| Trace representation, orthogonal blocks, $\lambda_0>0$, a line of norm at most one shifting the sector by $q$, the rectangle trace identity | items 7, 8 | supplied, unconditionally (Section 1.7) |
| **S1. The seed** $\kappa(t)\le\frac1{80}$ for $SU(N)$ at the base box $(t,2t,2t,2t)$ | items 6, 8, 10 | **open**; nothing in the section bears on it |
| S2. $(\star)$ of YM-R112 on the grid | item 6 | from S1, by Lemma 2 of YM-R112, whose other hypotheses the section supplies |
| S3. The cost bounds of Section 9 of YM-R121 (untwisted costs at most $\frac1{200}$ at $k=0$, transverse costs at most $R_k^2$, every starting cost below $\frac19$) | items 6, 10 | from S2 |
| S4. $Q\le\frac19$ in each application of item 5 on the grid and beyond it | items 6, 10 | from S2 and $S\le R_k$ |
| S5. Total cost at most $\frac1{19}$ for doubling the first side of $(n_k,2n_k,a,b)$, hence $\kappa\le\frac1{19}$ in items 1, 2 and 7 | item 8 | from S2 |
| S6. $S\le e^{-c(\kappa)}$ on the plane rectangle | items 7, 8 | from S5 by item 2 |
| The constants of item 8: the coefficient $\frac1{28t^2}$ and $C_N=N^2e^{1/19}(1+e^{1/19})<\frac94N^2$ | item 8 | from S5, S6 and the sequence $R_k$; the inequality $C_N<\frac94N^2$ was checked ($2.16504N^2$) |

So, with the section's package, S2 to S6 are consequences of S1 and not separate assumptions: at finite volume the finite-center consequence for the $SU(N)$ Wilson action depends on the seed S1 alone. Beyond these items, and not hypotheses of the finite-center consequence: the seed at a fixed physical length, uniformly as the cutoff is removed, and every continuum statement.

## Labels

| Statement | Label |
|---|---|
| Section 1, the verification of the section's claims | a paper review by a second family; **reproduced** in the sense of the program's rule for paper arguments (derived again independently, with the one numerical constant checked exactly) |
| Section 3, the dependence on the seed | a reading of YM-R121's statements and of YM-R121r; **conjectured** until the PI or a third reader confirms the list |

## Not done

- Items 1 to 10 of YM-R121 and the earlier sections of YM-R121r were read for their statements, not reviewed.
- No computation beyond the exact comparison of Section 1.4 and the constant $C_N$; the $\mathbb Z_6$ control of YM-R121r was not rerun.
- Nothing here bears on the seed.
