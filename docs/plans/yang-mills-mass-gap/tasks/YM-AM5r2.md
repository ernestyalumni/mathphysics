# YM-AM5r2 | Independent review queue for the projected Haar Wilson-response and analytic-tower extensions

## Assignment and pinned inputs

These are paper-proof candidates and exact arithmetic designs, not accepted theorems. The reviewer's job is to try to disprove their central claims. Follow the program's agent protocol and work on a separate review branch without changing the author branches. Read the pinned contents with `git show`; if integration has rewritten commit identities, verify the corresponding contents using the recorded integration map. Record the reviewed pin and new review tip in the tracker and review note, with concrete checkable reasons for accept, changes, or reject.

The relevant candidate branch is `ym/YM-AM5-codex-local-projected-rg`. Its connected earlier dependencies are AM5a `374294bca`, AM5b `d3b8dd67a`, AM5c `426bb0878`, AM3 `faa5024b2`, AM4 `7e486bd10`, AM6 `dba655de2`, and the AM2r review `43b5a8e4d`. Review of AM5a–c is already a separate packet. Each following subtask is individually assignable; the final tower review depends on the relevant accepted preceding arguments.

Use the registered Hexagon v7 source supplied by the PI. Open the original block tree, Definition 438, Theorem 441, and Proposition 444 directly. The particular source locations in the notes refer to the registered source version. Use no private paths or identifying material in public files.

## Priority 1. Wilson quadratic response and nonlocality

Assigned reading:

- AM5d `116f022ef`, `notes/YM-AM5d-quadratic-wilson-response.md`.
- AM5e `27d8df8f2`, `notes/YM-AM5e-uniform-wilson-quadratic-response.md`.
- AM5f `54deb7f66` plus clarification `b8da0c081`, `notes/YM-AM5f-nonlocal-quadratic-wilson.md`.

Blind proof reader tasks:

1. From the source's actual ordered block tree and projected path formula, rederive which links of the two adjacent fine plaquettes are tree identities, active inside links, active crossings and ordinary crossings. Derive the conditional one-pair law, the Haar orthogonality identity and the exact cancellation of the common vertical edge. Check that conditioning on the single coarse pair is enough for the finite tested expectation. Verify separately the active path scalar bounds from the Hessian of minus cosine.
2. Try to find a counterexample to AM5e's two parity filters or exhaustive companion list. Include both orientations in which additional higher and lower transverse offsets are possible, adjacent companions on each side, below companions, a noncoplanar companion, a far aligned companion, diagonal pairs and a minimal fitting periodic torus. Check the predicted six counts $(5,7,11,10,14,20)$ and the derivative normalization, including the factor of two for ordered Wilson pairs.
3. Derive the open-line Haar path-coordinate chain independently, with a freely chosen seed. Verify the order of the noncommuting path factors in AM5f (2) and (9). Compute the scalar and imaginary blocks of the single-pair map $M_c$ and its true adjoint multiplier. Recompute the Haar sphere integration by parts twice, and check the lower constant $34277/147456$ in the Hessian contraction, the normalization $1728$ in (7), and the strict universal upper bound $1/100$.
4. Check AM5f's remote Wilson test and the cancellation of all alternate offset classes, especially when the upper horizontal crossings are active and the two squared plaquettes are separated by exactly two coarse positions. Try to construct a distinct pair of projecting fine plaquettes whose crossing parity matches the test. Derive the covariance of the remote test under coarse Haar. Verify the finite-to-infinite relative-variance difference summability (14) and the argument that any alternate absolutely summable relative-energy interaction has the same tested coefficient. The conclusion is an obstruction to a bounded-radius quadratic action, while an exponential interaction tail remains possible.

Independent exact-reader lane, suitable for separate shorter sessions:

- Implement the frozen unexecuted geometry and one-pair integration design in AM5e Section 5. Reader A constructs the mark supports from fine link coordinates and enumerates candidates touching the coarse test. Reader B derives or independently enumerates the parity-filtered pairs from a full fitting torus. Both must give the registered counts without hand-entering them as the algorithm.
- For the coefficients, one reader can use direct exact quaternion-polynomial sphere moments, another the root-to-identity Haar substitution and radial moment generating series. Carry the cosine/sinc Taylor truncation and corresponding interval errors as specified there. Cross-check at least one pair of every nonempty geometry row and compatible direction, and extend to the two-path adjoint scalar of AM5f (4). An unresolved sign or disjoint rigorous intervals is a failure to investigate.
- Arithmetic is an optional independent check of the proofs, subject to the measurement protocol. Freeze the separate readers and decision rules before data. A geometry or scalar arithmetic match alone does not review the analytic conditional-law arguments.

## Priority 2. Stronger conditional line comparison and one-step split

Assigned reading:

- AM5g `48439b24c`, `notes/YM-AM5g-improved-haar-line-comparison.md`.
- AM5h `4d75ae6fc`, `notes/YM-AM5h-line-update-wilson-split.md`.
- AM5i `f5899f7a4`, `notes/YM-AM5i-wilson-residual-neighborhood.md`.

Independent proof checks:

1. Starting from Theorem 441, derive the root inverse singular-value bounds with the norm of the actual quaternion path sum in place of its absolute worst-case bound. Check the uniform integrated pair bound of AM5g, including the exact sphere directional moments, independence conditional on fixed inside columns, lower Jensen estimate and rational upper series $285078219209483/70368744177664$. Recompute that rational expression independently. Try inside columns that make all paths align. Check the exact restricted pinning class and every listed downstream use.
2. Re-derive the endpoint reveal coupling for inside columns and the subsequent conditional private-variable coupling. Verify both directions, especially that a right-boundary change can directly change the foregoing pair's private variables. Check the count 23 and that free coarse coordinates integrate to a factor one. Confirm this improvement applies to the stated pinning class; the older bound remains the available argument for independently pinned inside/private components.
3. In AM5h test whether conditioning other directional lines really leaves every fine Wilson factor in the claimed pair form. Inspect any fine plaquette with a reconstructed root, with parallel links at different transverse offsets, and with a link at a block corner. Try to produce a factor involving a private crossing of the next pair rather than only its inside column. Recount the affected links per cell (17), fine plaquettes per cell (102), maximum line supports per plaquette (4), and the 96 assigned plaquettes per pair bound.
4. Review AM5h's segmented marginal TV coupling, weighted line response and whole-line replacement sum. Compute the reversed-endpoint mismatch indexing and check the exact geometric sum in (4). Exercise a fitting periodic line with one boundary segment and both ends potentially changed, and partially prescribed coarse coordinates within the segment. Check the weighted ratio $17748/25000$ and uniform source injection 59. Verify that the resulting comparison is enough for AM3/AM6 F, S, L, D and split, including all-function maximal correlation and resampling normalizations.
5. For AM5i verify stability under residual factors with supports larger than the local Wilson range. Check the inside-line interval comparison with arbitrary exponential-dominated weights, its source response after pinning new whole cells, and the order of choices of $R,R'$ and residual radius in (4)–(7). In particular test windows that cover most or all of the torus, conditional complement comparisons when the base coupling has boundary mismatches, and the zero-cost complement case. Recompute (9) for residual factors intersecting many directional lines. Check the adjusted exponent margin in (11) and the periodic relative-action identification without assuming uniqueness of the induced law. The larger Wilson-plus-residual family's invariance under repeated RG has not been demonstrated.

## Priority 3. All-order polymer expansion and exact finite controls

Assigned reading:

- AM5j `64287e908` plus clarification `b8da0c081`, `notes/YM-AM5j-projected-wilson-cluster-expansion.md`.
- AM5k `20f13b0d8`, `notes/YM-AM5k-centered-wilson-polymer-bounds.md`.

The review should attempt the following counterchecks.

1. Verify that integrating either inside endpoint gives density one for every prescribed coarse link, establishing a bistochastic kernel and its infinite stationary conditional chain. Recompute the exact rank-one reset plus signed bridge identity, including both row and column absolute norms, and the private conditional emissions. Check the claim that each fine plaquette marks at most one pair per contributing direction-line.
2. Derive the finite-insertion polymer identity independently. Seek counterexamples in which marked intervals of different plaquettes interleave, two selected bridges touch or span another polymer's marked node, two factors share a private variable, or an unselected gap becomes subdivided by a separate polymer. Check both directions of the component/compatibility correspondence and the weight factorization when other gaps are split. Try a direction whose inside column is empty (the reset kernel is then density one and the signed bridges vanish). The author's self-check found no counterexample in these cases, but this does not replace independent review.
3. Check that bounding each retained kernel as a probability kernel and each signed bridge by its absolute row integral is valid despite plaquette factors linking directions. Verify the support set of its weight in the coarse field and gauge covariance of individual polymer weights. Try a cluster with a cycle in its overlap graph; only line paths are used in the integration bound.
4. Recompute the 72 pair and 144 node counts, outward endpoint constraint for an unmarked bridge, optional-gap count $3n$ by overlap tree merging, and bridge-interior anchor count. Check the case of a bridge edge that belongs to a cycle: it can be forced into some spanning tree. Review the factorial divisions in the labeled tree sums. Recompute the explicit disk bounds at $|\beta|=4\cdot10^{-6}$ and the vanishing singleton weight after centering, rather than only its first-order Taylor term.
5. Re-derive the greedy-tree hard-core alternating sum and rooted-tree recursion in the logarithmic expansion, including incompatible repetitions of the same polymer type. Check that the anchored norm bound covers a coarse vertex in a cluster's bounding box even when it is not in the actual footprint. Verify the translation-class norm convergence, complex analyticity on the disk, and the finite-support exhaustion to the actual real Wilson coarse local relative action.

Suggested exact combinatorial control, to be registered by its assigned executor before running:

- Use finite open two-state inside chains on two independent directional lines, with small rational bistochastic transitions varying by pair. Add finite private emissions conditional on the neighboring inside states, with rational probabilities. Each test insertion is a rational bounded local factor on chosen marked pairs, possibly on both lines.
- Calculate the partition product directly by summing all chain and emission states. An independent reader derives a reset decomposition $K=mP+(1-m)Q$ and the signed-bridge polymer identity. Compare their exact rational results and logarithmic coefficients (for example through cubic order in formal insertion parameters).
- Include a set of 1–6 insertions on interleaved marked intervals, shared endpoints/private variables, a selected bridge interior anchor and a cycle involving both lines. Deliberately mutate the compatibility test to ignore a selected bridge interior, the kernel normalization or one endpoint's marked support, and require at least one exact failure on the mutation controls.
- This is a finite-state algebraic control of the claimed combinatorial identity, not an SU(2) measurement and not evidence for the physical theory. It complements the paper review. No control has been run for this packet yet.

## Priority 4. Quantitative complete small-coupling tower

Assigned reading: AM5l `a7faa12d6`, `notes/YM-AM5l-quantitative-tower-basin.md`.

- Independently track the constants of AM5b with the smaller Haar line comparator. Check all support-volume estimates and the three-/four-function derivative expressions (the latter as a derivative of a covariance with its perturbation argument), the radius decomposition of the single-edge insertion, the mixed log-ratio bounds, and the two-opposite-face finite difference. Recompute the coarse envelope $10^{500}$ rather than assuming it.
- Produce a second arithmetic reader for the constants, with finite rational or directed exponential estimates of the elementary series bounds and strict inequalities. Check the one-step norm and the 17-step nonlinear telescoping, including that every intermediate interaction stays within the radius needed by the generalized split and top-law comparison. Mutate at least one exponent and one intermediate-iterate charge in arithmetic controls.
- Independently compute the first Wilson output norm bound given AM5k, check the explicit $10^{-1700}$ radius and verify the composition of its first analytic interaction representation with the later canonical nonlinear map. Check that the finite-period reference comparison applies to this choice of first representative.
- Review the depth errors and the actual conditional mean transfer of AM4, including the volume charge in arbitrary fitting tori, and verify that all size thresholds can be fixed independently of depth. The displayed number is a conservative positive radius for fixed strong coupling conditional on the whole chain of proofs, not a claim of a physical continuum gap or optimal threshold.

## Separate source and novelty check

A separate literature researcher should compare the exact projected-Haar annihilation, the adjoint-separated quadratic response and the explicit Haar-to-Haar interaction construction against prior strong-coupling lattice gauge renormalization-group work and the registered Hexagon versions. Classical ingredients such as Kotecký–Preiss convergence, the Penrose tree bounds and quaternion sphere orthogonality are established methods and require appropriate citations in a manuscript. Verify primary references rather than treating the self-derived cluster proof as a novelty claim. Determine which distinctions, if any, are specific to the projected SU(2) map here and supported by the available literature. Report uncertainty about priority rather than inferring novelty from a failed search.

The computational and literature lanes can be split among independent families. The central analytic reviews remain prerequisites for relying on these candidate results. Any independent measurement must use the registered design/freeze and machine-claim protocol. All deliverables remain on review branches for Ernest's integration.
