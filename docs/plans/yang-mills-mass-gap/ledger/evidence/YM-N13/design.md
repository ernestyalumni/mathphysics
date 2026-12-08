# Three center-twist ratios on a box beyond the model threshold

**Preregistered simulation, written before any configuration of this study existed.** Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 8, 2026. It continues [YM-N09](../../../notes/YM-N09-twist-ratios.md) with the same quantity and estimator, and takes its plan from the costing of [YM-N09b](../../../notes/YM-N09b-three-ratio-design.md).

## Question

A short-side cost $\kappa\le1/45$ on the box $(2n)^3\times n$ requires, for the ratios $r_1,r_2,r_3$ of the partition functions with one, two and three center-twisted planes to the untwisted one,
$$1-r_k\le0.02222\ \ (k=1,2,3),\qquad U=\frac{1+3r_1^2+3r_2^2+r_3^2}{8}\ \ge\ e^{-1/45}=0.97802 .$$
YM-N09 found the first condition violated on every box up to $x=n\,a\sqrt\sigma=1.75$ and undecided at $x=1.90$ (cell F6, $1-r_1=0.0260(46)$). No box has been measured on which either condition is satisfied. The scalar model of YM-N09, which has no free parameter and passed its registered tests up to $x=1.90$, places the thresholds at $x=1.90$ (one ratio) and $x=2.03$ (three ratios). This study measures all three ratios on one box beyond both.

A cell at $x=2.05$ was costed in YM-N09b and not run, because the model margin there is small against the attainable error. At $x=2.30$ the model gives $1-r_k=0.00084$, $0.00163$, $0.00236$ and $U=0.99756$ (`twist_reduce scalar 2.3`), a margin of 0.0195 in $U$.

## Cell

H6: $n=6$, lattice $12^3\times6$, SU(2) Wilson action, $\beta=2.2841$, the coupling at which the scale table used since YM-N06 gives $a\sqrt\sigma=2.30/6$ (interpolation linear in the logarithm between $\beta=2.2$ and $2.3$, rounded to four decimals, as for the earlier cells). By the estimate used in YM-N09 (its cell at $x=1.35$ corresponds to a temperature near $1.04\,T_c$), the short side corresponds to about $0.6\,T_c$. The lattice is coarse ($a\sqrt\sigma=0.383$): coarser than every $n=6$ cell of YM-N09, and within the range of its $n=4$ cells (0.34 to 0.44).

Labels `H6-a0`, `H6-a01`, `H6-a012` for one, two and three twisted planes.

## Estimator and quadrature

As in YM-N09: $\log r=-\beta\int_{-1}^{1}\langle X\rangle_z\,dz$, with $z$ the coupling sign of the stack plaquettes and $X$ the sum of $a_0(U_p)$ over the stacks; one independent simulation of `twist_node` per node; primary estimator the link-integrated one, the plain one reported.

**The rule is new.** The integral is taken with a composite rule: Gauss–Legendre with six nodes on each of $[0,\tfrac14]$ and $[\tfrac14,1]$, mirrored to negative $z$; 24 nodes (`twist_three nodes`). The rule is symmetric, so the odd part of $\langle X\rangle_z$ cancels exactly. Reason: a conclusion "satisfied" is endangered by a quadrature that underestimates $-\log r$, and the 12-point rule of YM-N09 underestimates the integral of an even part peaked at small $\lvert z\rvert$ (by 16% for a peak $1/(1+z^2/z_0^2)$ of width $z_0=0.1$). For the same peaks the composite rule has relative error $+0.0005$ at $z_0=0.03$, $-0.0008$ at $0.05$, below $10^{-4}$ from $0.1$ on, and $+0.019$ at $0.02$ (YM-N09b, `ledger/evidence/YM-N09b/budget.txt`, section 1d). Its innermost node is at $\lvert z\rvert=0.0084$. With the optimal allocation of updates its statistical cost equals that of the 12-point rule within one percent for the noise profile of D6 (same table); with equal exposure at every node, as here, its variance should be somewhat lower, because the 12-point rule puts a quarter of its weight on its noisiest node. The planning figures below assume no gain. The measured inner intervals of F6 (YM-N09c, YM-N09d) and of D6 (YM-N10) showed no structure narrower than this rule resolves.

## Runs

For each label: 24 nodes, replicas 0 to 3 (even: hot start, odd: cold start), 875,000 measured updates after a burn-in of 3,000, one over-relaxation sweep per update, blocks of 100. That is 96 runs and the total exposure of F6 per label; 288 runs in all. Seeds $150\,000\,000+10\,000\,p+100\,j+r$ for $p$ twisted planes, node $j$ and replica $r$, as printed by `twist_three jobs <axes> <first replica> <replicas>`; no earlier study of the program used a seed in that range. Replicas 0 and 1 run on the desktop GPU and replicas 2 and 3 on the laptop GPU, three runs at a time on each, with the executables of F6. Order on each machine: `a0`, then `a01`, then `a012`.

Planning figures, not predictions: about 11.5 hours per label on the desktop and 13.5 on the laptop (the rates of F6), so about 34 and 41 hours in all. Expected standard error of $\log r_1$ about 0.005 (F6: 0.0047); for two and three planes up to $\sqrt2$ and $\sqrt3$ times that if the stacks fluctuate independently; then the error of $U$ is about 0.006, a third of the model margin.

A smoke test (288 runs of 1,010 updates with seeds 990,000,001 to 990,000,288, which are not registered seeds) was run on the desktop GPU before this registration to check the programs. Its values are not data of this study.

## Statistic and decisions

`twist_three report <folder>`. Standard errors as in YM-N09: for each node the blocks of its four replicas are pooled, the standard error of the mean is multiplied by $\sqrt{2\tau}$ if the largest integrated autocorrelation time $\tau$ of the block series exceeds $1/2$, and the error $s_k$ of $\log r_k$ is the weighted quadrature sum over the nodes.

- *One ratio* (the rule of YM-N09): a label **satisfies** the one-ratio condition if the interval $1-r\pm1.96\,r\,s$ lies wholly at or below 0.02222, **violates** it if wholly above, and is **undecided** otherwise.
- *Three ratios*: with the first-order error $s_U=\tfrac18\sqrt{(6r_1^2s_1)^2+(6r_2^2s_2)^2+(2r_3^2s_3)^2}$, the cell **satisfies** the three-ratio condition if $U-1.96\,s_U\ge e^{-1/45}$, **violates** it if $U+1.96\,s_U<e^{-1/45}$, and is **undecided** otherwise.

A label enters a decision only if every node has exactly four complete runs. A run is used if and only if its file ends with the completion marker, its header matches its job line (sides, $\beta$, axes, $z$, seed, replica, burn-in, updates) and it has exactly 8,750 block rows with consecutive indices and three numerical fields each. A run that fails is started once more with the same job line; the failure is recorded. Partial files are never used.

**Readings.** Two, fixed now. Stage 1: when the 96 runs of `H6-a0` are complete, that label is read alone (prediction 1 and the first halves of predictions 3 and 4). Stage 2: when all 288 runs are complete, the full report (predictions 2 to 4). The runs of stage 2 proceed whatever stage 1 shows. If a machine has to be given up, the reading is made with what is complete, the reducer marks it partial, and no decision is drawn from it.

## Predictions

1. `H6-a0` satisfies the one-ratio condition.
2. The cell satisfies the three-ratio condition.
3. For each label the plain and the link-integrated estimates of $\log r$ differ by less than three times the larger of their two errors. (The audit YM-N09r showed that this convention understates the difference in units of its own error; it is kept for comparability with YM-N09.)
4. Each $-\log r_k$ lies within $0.002+2s_k$ of the scalar-model value ($0.00084$, $0.00163$, $0.00237$).

Not predicted: the order of $r_1,r_2,r_3$, which the expected errors cannot resolve.

## What the outcomes would mean

- Predictions 1 and 2 hold: this is the first box on which the registered necessary flux conditions are satisfied. It brackets the flux threshold between $x=1.75$ and $x=2.30$ on these coarse lattices and is consistent with the model threshold. It is not evidence that the seed holds there: the sector without flux also contributes to $\kappa$ and is not measured, and the statement concerns one lattice box, not the continuum.
- Undecided: no conclusion; the note reports the intervals.
- A violation: the scalar model fails beyond its threshold, and the flux sectors alone still exclude the seed at $x=2.30$ on this lattice. That would move the smallest admissible length of the seed upward and would need a second cell at larger $x$.

Sizes rest on the scale table; the coupling is at the coarse end of the table's range.

## Diagnostics reported with the reading (not registered decisions)

For each label: hot against cold starts, replicas 0–1 against 2–3 (the two machines), first against second half of every run, each as a difference of $\log r$ in units of the combined error; the even part of $\langle X\rangle_z$ at the twelve positive nodes; the largest autocorrelation time.
