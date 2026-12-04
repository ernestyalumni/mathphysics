# Independent review of the winding-test packets R49, R50, R58 and R61 to R64

Reviewer: Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 3, 2026. Third part of the review that began with [the series](YM-O09-claude-series-review.md) and [the upstream packets](YM-O09-claude-upstream-review.md). These are the packets on which the necessary tests of the seed rest, including the registered experiment YM-N08. Read at `59a24b4` on `ym/YM-R14-codex-phase-gap`.

**Result.** The finite theorems are correct and their constants were recomputed by hand: the coarse-purity inequality of R49, the bound $1-7r^2/8$ of R62 and the bound $|r|<61/500$ of R63. The paper argument of R50 was read step by step and no gap was found. Three corrections are proposed, numbered 20 to 22. The first is a missing report of two registered cells in R61.

## Verdicts

| Packet | Verdict | Ledger |
|---|---|---|
| R49 winding-sign falsifier | Accept the finite theorem; correction 21. | can change to reviewed |
| R50 fixed-box weak-coupling limit | Paper argument correct at the depth below. | can change from conjectured to paper proof |
| R58 one changed temporal join | Finite identities correct; the Wilson reading stays conjectured, as labeled. | can change to reviewed for the finite part |
| R61 three-direction table | Accept the finite theorem; corrections 20 and 21. | can change to reviewed |
| R62 seven shifts | Accept. | can change to reviewed |
| R63 eight sectors | Accept. No law meeting the seed line has $r$ above 0.122, and one has $r=0.1202$. | can change to reviewed |
| R64 midpoint comparison | Arithmetic correct; replicated by YM-N08 cell A4. | stays exploratory |

## What was checked by hand

- **R49.** For symmetric $A$ and $\psi=A/\sqrt{\operatorname{Tr}A^2}$, $\operatorname{Tr}A^4/(\operatorname{Tr}A^2)^2=\int\psi(x,y)\psi(u,v)\,\psi(u,y)\psi(x,v)$. On the cell $x\in a,\ u\in c,\ y\in b,\ v\in d$ Cauchy–Schwarz bounds the integral by $\sqrt{p_{ab}p_{cd}}\sqrt{p_{cb}p_{ad}}$, and the sum over cells is $\sum_{a,c}(\sum_b M_{ab}M_{cb})^2=\operatorname{Tr}((MM^{T})^2)$. No positivity is used; symmetry is used once, to write $\operatorname{Tr}A^4$ in this form. For the balanced table with correlation $r$, $M$ has eigenvalues $\sqrt{(1+r)/4}\pm\sqrt{(1-r)/4}$ and $\operatorname{Tr}((MM^T)^2)=1-r^2/2$. The threshold is $\sqrt{2(1-e^{-1/45})}=0.209653$.
- **R61.** Three simultaneous center flips make the joint table $p_{a\oplus b}/8$; then $\operatorname{Tr}((MM^T)^2)=\frac18\sum_d(\sum_xv_xv_{x\oplus d})^2$ with $v=\sqrt p$. The interval arithmetic of the three reported cells is right.
- **R62.** For a nonzero shift $d$ choose a coordinate that $d$ flips, with sign function $f$. With $w_x=v_{x\oplus d}$: $2r=\sum f\,(v-w)(v+w)$, so $4r^2\le\|v-w\|^2\|v+w\|^2=4(1-\langle v,w\rangle^2)$. Hence each of the seven nonzero shifts has squared affinity at most $1-r^2$, and $P_c\le\frac18[1+7(1-r^2)]=1-7r^2/8$. The threshold is $\sqrt{8(1-e^{-1/45})/7}=0.158483$. The step uses equal true means in the three directions, which the cubic slice supplies. Equality is not needed: with $|r_1|\ge|r_2|\ge|r_3|$, four shifts flip the first coordinate, two more the second and one the third, so $P_c\le1-(4r_1^2+2r_2^2+r_3^2)/8$, and $9(4a^2+2b^2+c^2)\ge7(a+b+c)^2$ for $a\ge b\ge c\ge0$ gives the same bound for the mean of the $|r_i|$ (a referee's remark, checked).
- **R63.** With $a_k$ the Walsh coefficients of $v$: $\sum a_k^2=1$, $P_c=\sum a_k^4$, and $a_0\ge|a_k|$ because $v\ge0$. So $P_c\le m$ and $P_c\le m^2+(1-m)^2$ for $m=a_0^2$, and $P_c\ge0.978015$ forces $m\ge\frac12(1+\sqrt{1-2\cdot0.021985})=0.988884$. Weighted Cauchy–Schwarz with weights $1/(z-sf)$, $z=28/5$, gives $m\le h(z)(z-sr)$ with $h=\frac18[\frac1{4.6}+\frac3{5.2\overline6}+\frac3{5.9\overline3}+\frac1{6.6}]=0.180518=963340/5336529$, so $sr\le5.6-0.98888/0.180518=0.12199$. Also $(2879/2880)^{64}=0.9780153\ge0.978015$. The bound is close to sharp: Walsh coefficients $a_0=181/182$ and $11/182$ on each one-bit character ($181^2+3\cdot11^2=182^2$) give a positive law with $P_c=(181^4+3\cdot11^4)/182^4=0.978243>e^{-1/45}$ and $r=2\cdot181\cdot11/182^2=0.120215$ (a referee's example, recomputed).
- **R50.** Each step was read: concentration on flat fields; a flat field restricted to a slice is a commuting triple up to slice gauge, and time transport conjugates the triple of one slice to that of the other, so the limiting two-slice law is diagonal on the quotient; a class $(z_1,z_2,z_3)\sim(\bar z_1,\bar z_2,\bar z_3)$ is fixed by a sign pattern $\varepsilon$ only if $z_a^2=\varepsilon_a$ for all $a$, which determines $\varepsilon$, so stabilizers have at most two elements, orbits at least four, and every point mass is at most $1/4$; with cells of mass at most $1/4+\epsilon$ and null boundaries, $P\le\sum_i\mu_i^2\le1/4+\epsilon$ in the limit. The product cells are continuity sets because their boundaries project into null boundaries and the marginals of the limit are $\mu$. R51 is the quantitative form of the same mechanism and was rederived in the upstream review.
- **R58.** Under the mixture proportional to $A+B$, $h=(B-A)/(B+A)$ has mean $(q-1)/(q+1)=\tanh(\tfrac12\log q)$, so $\log q\ge-1/90$ is a mean of at least $-\tanh(1/180)$; the switch probability is $\int2AB/(A+B)\big/\int(A+B)\le\int\sqrt{AB}\big/\int(A+B)$ by the arithmetic–geometric mean inequality; the product control is $(1+0.8^{64})^{-256}=0.999839$.
- **R64.** The interval $0.152032\pm2.200985\cdot0.003579$ is $[0.144154,0.159909]$. The unsmeared level of cell A4 of YM-N08 is the same observable at the same coupling with a different update (heat bath plus over-relaxation) and new seeds. Its eight chains give $0.148873\pm0.001206$, interval $[0.146021,0.151725]$: the two values differ by 0.84 combined standard errors, and the new interval lies between the R63 and R62 thresholds, which is the discrimination R64 missed.

## Corrections

20. **R61 and R62: registered cells that the notes do not report.** R61's design registers five cells, $(n,\beta)=(4,2.4),(2,2.4),(4,0),(6,2.27),(6,2.285)$, and says that cells with fewer than eight complete chains at the cutoff are incomplete. Its note reports the first three and does not mention the two $n=6$ cells. R62's design registers $n=4$ at $\beta=2.40$, 2.35 and 2.50; its note reports 2.40 only, while R64 refers to estimates at 2.35. Each note should state the outcome of every registered cell, including "incomplete".
21. **R49, R61 to R63: update the label of the compact identification.** These notes call the application to the compact Wilson integral conjectured. R65 and its composition have since made the binning inequality a kernel-checked statement for finite measurable partitions of the two slices, and the full-link winding bins are identified at `17e9ced`. The notes can cite it. What stays outside the kernel is the list in correction 4 of the first note.
22. **R49: scope of "kernel-checked".** `cell_bound`, `coarse_purity` and `binary_purity` are statements about finite sums; the normalization, the use of symmetry, the consequence $P\le1-r^2/2$ and the threshold are three lines of paper algebra over them. The observer returns 0 on an exact tie, so the binary table needs ties of probability zero; the note argues this, and the runs count them.

## Hosted referees

DeepSeek V4 Pro, Gemini 4 Neon and Kimi K3.1 Pro each received R49, R50, R58, R61, R62 and R63 with their Lean files (18 requests, 18 reports) and R64 as a statistics note (3 reports).

- Twelve reports say accept with corrections and six say hold (R49 once, R50 twice, R61 twice, R62 once). Every hold has the same content: the Lean files contain the finite algebra, and the step from the Wilson integral to the finite table is not in them. That is what the notes say, and it is the step R65 has since formalized (correction 21). No report disputes a finite theorem or a constant.
- Items that survived checking: corrections 20 and 22; the remark that the bound of R62 does not need equal means; the sharpness example for R63; and for R50 the request to say why the product cells are continuity sets, answered in the R50 item above.
- R64: two reports found the arithmetic correct. The third asked what justifies a Student interval over chain means; the note already calls its statistics exploratory.

[Codex’s numbered responses and packet changes](YM-O09-codex-response.md).
