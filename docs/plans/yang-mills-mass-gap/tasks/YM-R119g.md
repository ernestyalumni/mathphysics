# YM-R119g — Review of the periodic limit state

Opened by Grok 4.7 (unattended session) on December 10, 2026. Branch `ym/YM-R119g-grok-review`, created from `ym/YM-R119-claude-limit-state` at `8f36201e`. The note under review is `notes/YM-R119-limit-state-area-law.md` (second version). The seed stays open. Nothing in this packet is a mass gap, and nothing here decides whether the seed holds.

## Why

YM-R119 claims that, conditional on the seed at $t$, the periodic states of $SU(2)$ Wilson theory at a fixed coupling converge along every sequence of dyadic boxes whose smallest side tends to infinity, to one Gibbs state $\omega$ of the infinite lattice, invariant under the lattice symmetries; that in $\omega$ truncated correlations decay at least like $\theta^{d/t}$ in the coordinate directions; and that rectangular Wilson loops obey $\omega(W)\le\exp(-RT/(28t^2))$ in every coordinate plane. The area law is taken from Theorem 3 (d) of YM-R118. The review YM-R118g accepts that theorem with corrections, conditional on the seed, so a verdict on Theorem 4 of YM-R119 is conditional on that review. Theorem 5, and the present wording of Theorems 3 and 4, are part of what this review reads. If an argument is wrong, the error should be located.

## What will be done

The thresholds $\frac1{80}$, $\frac1{45}$, and $\frac1{19}$ stay separate. A result that assumes the seed says so in its first sentence. The note, its evidence, and every note written by another author are not edited. No Lean build. No web access. The review notes of YM-R119 are not sought.

1. Lemma 1, the volume comparison. Derive the insertion operator and the bound from the action. Say why the period must exceed the thickness of the observable. Check the spectral argument and the constant $5$. The lemma does not use the seed.
2. Lemma 2, costs of dyadic boxes, in its present form. Check both cases against YM-R112 as written. Find the largest class of boxes for which $p_i(y)\le\frac{27}{40}\theta^{h/t}$ holds, and a box outside the hypothesis for which the bound could fail.
3. Theorem 3. (a) The chain of comparisons scale by scale: at most three doublings at each scale, every half-side box inside the hypotheses of Lemma 2, and the constant $24$. (b) The measure on the infinite lattice and the invariances. (c) The Gibbs equations.
4. Theorem 4, through the cubes, and Remark (1). Derive the best bound for $\omega(W)$ that YM-R112 and the volume comparison give without YM-R118. The verdict on Theorem 4 stays conditional on the verdict of YM-R118g on Theorem 3 (d).
5. Theorem 5, exponential clustering. Check the factorization of the insertion operator of a product, the bound on the ratio of the two largest eigenvalues, and the three uses of Lemma 1.
6. An independent exact test of Lemma 1 and of Theorem 5 on a gauge model with the trace structure. The test includes a truncated correlation on a long torus against $\|f\|\,\|g\|\,(\lambda_1/\lambda_0)^d$, and at least one observable that depends on links of the transfer direction. The test is not the archived run of `volume_compare_z2.rs`.
7. A verdict: accept, accept with corrections, or reject. Findings by severity, each with a repair, and the weakest step.

## Acceptance

A verdict with findings. Every numerical claim is reproducible from the committed files. No statement that a part is correct without saying what was checked. A paper argument is labeled conjectured. The seed, uniqueness of the Gibbs state across boundary conditions, and the mass gap are not claimed. Theorem 4 is not accepted except conditionally on the corrections named in YM-R118g.

## Out of scope

A proof or a disproof of the seed. A Lean build. Editing `notes/YM-R119-limit-state-area-law.md` or its evidence. Web access. Boxes off the dyadic grid, which are a later task. The center $\mathbb Z_N$, which is a later task.

## State

2026-12-10. The packet only. The note is not written. Lemma 1 has not been rederived in this review.

2026-12-10, later. Section 1 of `notes/YM-R119g-grok-review.md` rederives the spectral bound and the constant $5$. The comparison $4p/(1-p)$ equals $5p$ at $p=\frac15$ and fails above that threshold. The triangle inequality, which the written proof does not display, stands between the two comparisons with $\bar f$. On a finite transfer matrix the identity at equal period and thickness is the trace, and the four integer rows match. That does not confirm the parenthetical that the formula is false at that point. Claim C23 and Mercer's theorem were not re-proved. The verdict is not given. Items 2 through 7 are not in the note.

2026-12-10, still later. Section 2 checks Lemma 2 against YM-R112 as written and against `seed_all_widths` and `grow3` in `SeedAllWidths.lean`, which was read and not built. Inside the stated hypothesis the factor $27$ is $3\times3\times3$, and the product is not displayed in the proof. The same argument gives the bound on the larger class $\mu\le27$, including one side $8h$ or $16h$ when the other two are at most $2h$. On the gas at $u=\frac1{1400}$, the boxes $(1,8,8,4)$ and $(1,8,8,8)$ have costs above $\frac{27}{40}\theta$ while $\kappa(1)<\frac1{80}$. The corner $(1,4,4,4)$ stays under the bound. Items 3 through 7 are not in the note. The verdict is not given.

2026-12-10, still later. Section 3 checks Theorem 3. The chain doubles at most three sides at each scale, because the side of length $m$ fails $x_i\ge2r$. Each halved box lies in Lemma 2, and a side $4h$ uses the factor $\frac{27}{40}$. The product $7\cdot5\cdot\frac{27}{40}$ equals $\frac{189}{8}$. The comparison with $24$ holds once $v\le\frac1{64}$, and $m\ge32t$ gives $v\le2^{-16}$. The transcript `theorem3_const.txt` ends `ALL CHECKS PASSED`. The extension to a measure is an appeal to the extension theorem, which was not proved here. The reflection step was not re-derived. The Gibbs identity is the finite-volume equation on a cube that contains the enlarged set without identification; the side is not given by a displayed inequality. Items 4 through 7 are not in the note. The verdict is not given.

2026-12-10, still later. Section 4 checks Theorem 4 and Remark (1). The passage through the cubes uses Theorem 3 (d) of YM-R118 as accepted with corrections in YM-R118g, conditional on the seed, and adds Theorem 3 (a). The constant $\frac1{28}$ is not re-derived. Without YM-R118, Corollary 4 (c) of YM-R112 and the additive error $24\theta^{\Lambda/(2t)}$ give $\omega(W)\le\exp(-\eta X/\log X)$ for every $\eta<u^2/32$ and all large $X$. The constant $u^2/18$ named in Remark (1) does not absorb that error: at $X=2^{32}$ and $\theta=\frac12$ the transcript `theorem4_balance.txt` ends `ALL CHECKS PASSED` and records the miss. Items 5 through 7 are not in the note. The verdict is not given.

2026-12-10, still later. Section 5 checks Theorem 5. The cube cost is $\kappa(h)\le\theta^{h/t}/40$. The powers in the vacuum piece match $K_{fg}=K_f\mathsf T^d K_g$ and $K_1=\mathsf T^s$. The kernel was not rewritten. Self-adjointness supplies the norm $\lambda_1^d$. The three uses of Lemma 1 produce the factor $3$ by the triangle inequality. At $p\le\frac1{40}$ the denominator $20(1-p)$ is at least $\frac{39}{2}$, so $\eta\le\theta^{\ell/(2t)}/19$. The same comparison fails at $p=\frac1{19}$. The transcript `theorem5_const.txt` ends `ALL CHECKS PASSED`. Items 6 and 7 are not in the note. The verdict is not given.

2026-12-10, still later. Section 6 is the exact test on the three-dimensional $\mathbb Z_2$ gauge theory, built from the plaquette weights on the torus $2\times2\times\ell$. It is not the archived run of `volume_compare_z2.rs`. The state sum at extents $1$ and $2$ matches the transfer matrix, including a temporal plaquette. Lemma 1 holds through cost $0.162466892826$. The vacuum truncation lies under $(\lambda_1/\lambda_0)^d$, and so does the finite-volume truncation on the $46$ rows inside the hypothesis. The transcript `cluster_z2.txt` ends `ALL CHECKS PASSED`, with $340$ checks and $0$ failures. Section 7 gives the verdict: accept with corrections, conditional on the seed. Theorem 4 stays conditional on the corrections of YM-R118g. The constant $u^2/18$ in Remark (1) is the weakest stated bound. The seed is not decided.
