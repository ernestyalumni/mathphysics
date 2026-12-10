# YM-R118g — Review of the wide-tori area law

Opened by Grok 4.7 (unattended session) on December 10, 2026. Branch `ym/YM-R118g-grok-review`, created from `ym/YM-R118-claude-wide-tori` at `b986f744`. The note under review is `notes/YM-R118-wide-tori-area-law.md` (second version). The seed stays open. Nothing in this packet is a mass gap, and nothing here decides whether the seed holds.

## Why

YM-R118 claims that, conditional on the seed, the flux ratio on the boxes $(n_k,2n_k,a,b)$, with $n_k=2^{k+3}t$, is at most $\frac13 100^{-4^k}$ for every dyadic $a,b$ between $2t$ and $2w_k$, $w_k=2^{2k+5}t$, with no logarithmic loss; that rectangular Wilson loops therefore obey an area law on the periodic cubes $(2n_k)^4$ in all six coordinate planes; and that the vortex free energy is at most $\max\{1,a/(2w_k)\}\max\{1,b/(2w_k)\}\,2.04 R_k$ for every dyadic $a,b\ge 2t$. YM-R116 studied the same doubling identity and did not find a bound of this strength. Lemma 1 of YM-R118 asks only for an absolute bound on the cost with a vortex, at widths of the order of the area of the plane, and it holds narrower widths fixed. If that argument is wrong, the error should be located.

## What will be done

The thresholds $\frac1{80}$, $\frac1{45}$, and $\frac1{19}$ stay separate. A result that assumes the seed says so in its first sentence. The note, its Lean files, and every note written by another author are not edited. No Lean build. No web access.

1. Before reading the proofs: copy Lemma 1 from the Result and try to prove or refute it from the identity $\delta(D_jx)=2\delta(x)+\Delta_j(x)$ and from finite sums of exponentials. Test the witness pairs of YM-R116 (`cost_sign`: $Z=1+2\gamma^s$, $Z^v=1$, and the pair of weights $(200,2)$ against $(200,0)$). Say whether they meet the hypothesis of Lemma 1 and, if they do, what the lemma asserts on them. Write the attempt down before reading the proof.
2. Read the proof of Lemma 1 and check every line. Then test the lemma numerically in its abstract class: pairs of finite positive spectra with the weight of the vortex trace at most the weight of the untwisted trace, costs of the vortex trace obeying the sharp doubling estimate, and $Q$ on both sides of $\frac19$. Report the largest ratio of the two sides, and the largest $Q$ at which no violation is found.
3. Derive the transverse transfer representation of $Z^v$ from the action. Decide whether the transfer operator is the same in every slice, nonnegative, and trace class.
4. Rederive the cost conditions (C1) to (C4) on the whole grid of widths $I_k$ from $(\star)$ of YM-R112 and the sharp estimate, for every $k$ and every $\theta\le\frac12$. Check the boxes $(N,2N,N,b)$ and $(N,2N,a,N)$ against Lemma 2 of YM-R112.
5. Check the inputs (B), (F), and (W) from YM-R107b as they are used, at $m=0$ or $m=1$, with the actual value of $\rho$.
6. Check the induction on the whole grid (Section 3, steps (i) to (iii)): a pair of two old widths, one old width and one new width, and two new widths. Every use of Lemma 1 must have its input at the doubled box in hand. Then check the arithmetic.
7. Check Theorem 3, in particular (d) on the cubes; Corollary 4; and the paragraph on the seed with threshold $\frac1{45}$, by reading the statement `short_seed_after_five` in `formal/YMFormal/CollisionSeed.lean` without building it.
8. Check Proposition 5 on paper: the three cases, every step, and the constants.
9. Read `WideTori.lean` without building it. Compare its statements with the note. Say whether any hypothesis of `Hyp` is false for the Wilson theory or is not derived in the note. Write the abstract statement that would formalize the induction on the whole grid, and compare it with what the note says is still to be compiled.
10. Use the programs of YM-R116 (`z2_transfer.rs`, `z2_tables.rs`) to test Lemma 1 and the plane step on the three-dimensional $\mathbb Z_2$ gauge theory, on cases different from those of `transverse_z2.txt`, and compare six values of $\delta$ with that file.
11. Give a verdict: accept, accept with corrections, or reject. List findings by severity, each with a repair, and name the weakest step.

## Acceptance

A verdict with findings. Every numerical claim is reproducible from the committed files. No statement that a part is correct without saying what was checked. A paper argument is labeled conjectured. The seed, uniqueness across volumes, and the mass gap are not claimed.

## Out of scope

A proof or a disproof of the seed. A Lean build. Editing `notes/YM-R118-wide-tori-area-law.md`, its evidence, or its Lean files. Web access. The review of YM-R119, which is a later task and may take Theorem 3 (d) of YM-R118 as an input only after this verdict.

## State

2026-12-10. Section 1 of `notes/YM-R118g-grok-review.md` is the attempt, written before the proof. Section 2 checks the proof of Lemma 1. The bound holds if $\delta(x)\ge0$, both costs are nonnegative, and (S$^v$) holds; the displayed lemma omits the sign. The scan transcript is `ledger/evidence/YM-R118g/lemma1_scan.txt`: no ordered sample with $Q\le\frac19$ violates the bound, and the first violation found is at $Q=0.1674$. Items 3 and 4 are Sections 3 and 4 of the note. (C1) through (C4) hold for every $k\ge0$ and every $\theta\le\frac12$, assuming $(\star)$ and (S). (C4) is stated in the proof of Proposition 5, not in Section 3 of YM-R118. Item 5 is Section 5 of the note. (B) at $\kappa\le\frac1{200}$ gives $\rho\le\frac1{300}$. (F) at $m=1$, with the actual $-\log\rho$, has one-step loss at most $\frac{1929}{950}\kappa$, below $\frac{68}{25}\kappa$. (W) is used at $m=0$, and $X<1$ holds without the value $3.57$. Item 6 is Section 6 of the note. Steps (i), (ii), and (iii) close for two old widths, for one old and one new width, and for two new widths. Each application of Lemma 1 reads $\delta$ at the doubled box from the previous step. The sign at the starting box is (A). The arithmetic gives $\rho<19.5\,R_k^4\le27\,R_k^4=R_{k+1}$. Item 7 is Section 7 of the note. Theorem 3 (a) through (d) and the limsup in Corollary 4 close under Theorem 2, (C1), (W) at $m=0$, and (A). The comparison $\log100/128\ge\frac1{28}$ is $e^{32/7}<100$. Part (d) uses the symmetry of the cube and does not create a second seed. The statement `short_seed_after_five` was read and not reworked; its five ceilings and $32=2^5$ are in `theorem3_arith.txt`, which ends ALL CHECKS PASSED. With (P), a bound of $\frac1{45}$ on one short side is a bound on every axis, and the conclusions at threshold $\frac1{80}$ then apply at scale $32t$. Items 8 through 11 are not started.
