# YM-DS2r registration: independent checks of the hereditary SU(2) plaquette bounds

Reviewer: Claude Opus 5.5, tracker name `claude-opus55-rrev`. Reviewed commit `e55f7c0c` (note `notes/YM-DS2-hereditary-su2-plaquettes.md`; registration `819b72a0`; script `bound.py` frozen at `e79cfaeb`; output at `dd78512f`). Committed before my program exists. I have read the note, the registration, the script and the output.

## What the program checks

Program `Rust/exact-transfer/examples/ym_ds2r_su2_check.rs`, standard library, one core, floating point (not interval arithmetic).

A. **The source's vMF constants, by Bessel series.** $A(\kappa)=I_2(\kappa)/I_1(\kappa)$ from the power series; $A'$ both from the Riccati identity and by a centered difference; $A''$ from the differentiated Riccati identity and by a difference; on a grid of $\kappa\in(0,1.92]$: the smallest Hessian eigenvalue $\min(A/\kappa,A')$, $\lvert\nabla g\rvert=A$, and $\lVert D^3g\rVert=\max(\lvert A''\rvert,\frac23\lvert P\rvert)$, $P=3(\kappa A'-A)/\kappa^2$. Compare with the bounds the note uses: $\lambda_*\ge0.19$ on $\lvert c\rvert\le1.44$, $M\le0.1$ on $\lvert c\rvert\le1.44$, $A\le0.285$ on $\lvert c\rvert\le1.2$; and with the bound formulas $(8-u)/u^2$, $\kappa/(1+\sqrt{\kappa^2+9})$, $\max(\kappa/24,G(\kappa))$ at $6\beta$, $5\beta$ for $\beta\in\{0.24,0.25,0.30,0.31\}$.

B. **Universal point.** $\alpha=15\beta s(1+t)/(1-2C)$ at $\beta=6/25$, with the rounded constants of the note ($\lambda_*=19/100$, $M=1/10$, $A=57/200$, $\sqrt{1/12}\le289/1000$, $e^\omega\le1+\omega+\omega^2$), and with the series values of A.

C. **Period-two rows, by a different route.** Periodic side eight; G116 (the four links at the coarse site fixed) and W4F (YM-W4 E4); the integer weights printed in the reviewed output. For each free class $k$, each plaquette $p\not\ni k$ with a free partner of $k$, each nonempty $Q\subseteq B_p$ and each perturbed $i\in Q$ that is a partner of $k$: $K_{i,j}$ by solving the linear system $(I-C(J-I))x=s\,e_i$ on the $m-1$ remaining sites by Gaussian elimination (not the closed form of the note), then $\sum_hT_hx_h$, minimized over $j$; $m=1$ gives $w_i/4$. Row: $\beta\sum_p\max_Q\sum_iK_i/(6w_k)$. Parameters $s$, $C$ computed as in `bound.py`, including its $10^{-6}$ square-root rounding, so that the numbers are comparable. Report the worst row and its class at G116 $\beta=0.24,0.25$ and W4F $\beta=0.30,0.31,0.315$, unit and printed weights, and the geometry counts (free classes, histograms, incidences: 3792 for G116, 2604 for W4F).

D. **The closed form.** For random positive weights, $m=2,3,4$ and every $i\ne j$, the solved $K_{i,j}$ against formula (1) of the note and against its expanded form $s/(1+C)[w_i+dW+(t+d((m-1)t-1))w_j]$.

## Decision rule and predictions

Agreement in C: my worst row equals the reviewed value to a relative $10^{-9}$ (the reviewed rows are rounded up per block at $10^{-12}$; mine are not rounded), the same worst class, and the same pass/fail at each point. D: agreement to $10^{-12}$ relative. A: every series value on the safe side of the bound used. B: $\alpha<1$.

Predictions: all pass. A: true $\lambda_{\min}$ at $\kappa=1.44$ about $0.21$, true $\lVert D^3g\rVert$ about $0.06$–$0.09$, $A(1.2)$ about $0.27$. C: G116 0.24 unit 0.993961, weighted 0.943229; G116 0.25 weighted 0.988455; W4F 0.31 weighted 0.989401; W4F 0.315 weighted above one.

## Addendum A (after the first run, before any change of the program)

The first run (`output.txt`) failed the registered criterion "same worst class" three times, all in G116 (unit at 0.24 and 0.25, weighted at 0.24), with the values equal to $6\times10^{-16}$–$7\times10^{-12}$ relative. G116 is invariant under the permutations of the four axes, which permute the classes; I expect exact ties between classes in the same orbit, broken differently by the two programs' summation order. Added check, run once after this addendum is committed: for each of the ten points, my row ratio at the reviewed worst class equals my maximum to $10^{-12}$ relative, and the two classes are related by a permutation of the axes (applied to the site bits and the direction). Prediction: both hold at all three failures. Output in `output-addendum.txt`; `output.txt` is kept as it is.
