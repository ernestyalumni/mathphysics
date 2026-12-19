# YM-AM3r registration: numerical checks of the inputs of YM-AM3

Reviewer: Claude Opus 5.5, tracker name `claude-opus55-rrev`. Reviewed commit `faa5024b` (note `notes/YM-AM3-chart-block-mixing.md`). Committed before my program exists. The review itself is on paper; this program tests, by sampling, the two source inputs on which every constant of YM-AM3 rests, and the arithmetic of its Section 3. Sampling is evidence, not proof.

Program `Rust/exact-transfer/examples/ym_am3r_projavg_check.rs`, standard library, one core, floating point. SU(2) as unit quaternions; $\Pi_{\mathfrak g}(U)=\operatorname{Im}U$; $\widehat V_k(g)=g\exp A(g)$ with $A(g)=\frac1{16}\sum_{a=1}^{7}[\operatorname{Im}(g^{-1}u_a\ell_a)+\operatorname{Im}(g^{-1}\ell_aw_a)]$ (Definition 438 and the display after it, `main.tex:32939–32956`).

A. **Jacobian bounds** (Theorem 441 (ii)): $J=\lvert\det D_g\widehat V_k\rvert$ in the left-trivialized frame, by central differences, on $10^6$ Haar-random configurations $(g,u,\ell,w)$ and on a hill-climb that pushes $J$ up and down (2000 restarts, 400 steps each). Pass if every value lies in $[1/512,3375/512]$ up to $10^{-6}$ relative; report the extremes, and the values at the two extremal configurations (all relative paths $I$, all $-I$), predicted $1/512$ and $3375/512$.

B. **Contraction** (Theorem 441 (i)): $\lVert A(g)-A(g')\rVert\le\frac78\delta(g,g')$ on $10^6$ random pairs, with the norm and chordal distance in the same quaternion units; report the largest ratio. Predicted below $7/8$.

C. **Uniqueness of the fiber**: for 1000 random $(c,u,\ell,w)$, iterate $g\mapsto c\exp(-A(g))$ from 20 random starts; all limits agree to $10^{-12}$ and satisfy $\widehat V(g)=c$.

D. **Section 3 arithmetic** of YM-AM3 in exact integers: $\theta=a/b=1/3375$, $C=3374$, $\ell=4C+4=13500$, $2C/\ell+8(\ell+8)^4\cdot2\beta_*M<3/4$ with $\beta_*M=1/(64(\ell+8)^4)$, and $(u+8)^4-u^4\le6560u^3$ for $1\le u\le10^6$.

Predictions: all pass; the sampled extremes of $J$ approach the bounds only near the two extremal configurations.
