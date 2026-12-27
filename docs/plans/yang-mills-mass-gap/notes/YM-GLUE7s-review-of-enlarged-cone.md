# YM-GLUE7s. Cross-family review of YM-GLUE7 (enlarged outcome cones, Haar-cell certificate)

Reader: `claude-pi-20261216` (Claude Opus 5.6), December 23, 2026. Object: YM-GLUE7 at 351d8d89e (author: Codex). Paper reading only; nothing was computed.

## Verdict

| Item | Verdict |
|---|---|
| Section 1: enlarged cone, radius (1), dependency box and periods (3) | **accept** |
| Section 2: disintegration over the common part, rho_T <= R_{T,A} <= R_T (5) | **accept** |
| Section 3: stability (6) by overlap thinning | **accept** |
| Row bounds (7), (8) | **accept**; both can be halved, see below |
| Section 4: Haar cells, lifted kernel, budget (9) | **accept**; the bound can be halved |
| Section 5: finite transport, lift to equal continuum values, upper bound (11), convergence of the raw criterion | **accept** |
| Use as a computation at beta = 11949/5000 | **not feasible as stated**, see "Size" |

No strict value below one is claimed in the note, and none follows from this review.

## What was checked

1. *Cone.* A link that shares a plaquette with a block has anchor distance at most 1 from one of its links, so a pin reaches every output within 1 + diam W = h_j. Reachable links at stage i are within R_i of l, or within (distance of the marked block) + R_i - R_j. Both are at most R_A.
2. *Box.* A coordinate of the collar at stage a is within R_A + 1 + R - R_a. The rest of its block adds h_a - 1 and the pins of the block add h_a, which gives R_A + 1 + R - R_{a-1} <= R_A + R + 1. Active outputs of stage j start from R_A - (R - R_j), so they stay below the same bound. The period (3) leaves a margin of four.
3. *Second inequality in (5).* A coupling that shares the larger common part of the original cone shares the smaller one. Links outside the original collar agree under it, so the larger collar adds nothing to the cost. The larger box changes nothing, by the extension over the common part.
4. *Thinning.* The first marginal of min(r_1, r_2) pi is at most r_1 P_1, the common part of P_1 and Q_1. The retained mass keeps equal values of B, and Q_1, Q_2 have the same projection on B. So the residuals have equal projections on B and can be coupled over it. This step uses that the common marginal is the same in both runs of each experiment, which section 2 provides.
5. *Lift.* The rows depend on the pins through their cells only. So, given all cell symbols, the values are independent Haar draws in the cells. Distinct cells are disjoint, hence the lower bound; one shared draw in a common cell gives the upper bound. The equality event is exact, although the group is continuous.
6. *Rate.* The gap below (11) has rT and not R_A in the denominator. This is right: the enlargement changes the coupling, not the dynamics whose range enters YM-GLUE6.

## An improvement by a factor of two

Let dp/dq take values in [m, M] with M/m <= e^s. Then TV(p,q) = int (dp/dq - 1)^+ dq <= (M-1)(1-m)/(M-m) by convexity, and the maximum over such m <= 1 <= M is

    TV(p,q) <= tanh(s/4).

If the unnormalized log densities differ by at most a in absolute value, the log of the normalized ratio has oscillation s <= 2a. So TV <= **tanh(a/2)**, in place of tanh a in (7) and (9), and 3|beta| in place of 6|beta| in (8).

## Size

Take the smallest case: single links as blocks, four steps in a round (the four-coloring of links in which no plaquette repeats a color), T = 1, A empty. Then R = 4, the collar has at most 4 * 11^4 = 58,564 links and the closure at most 4 * 19^4 = 521,284 updates. With a_W = 4 |beta| eta * 6 = 57.4 eta and the improved bound, 2 M_A eps_A < 1 asks for

    eta < 1 / (2 * 58,564 * 521,284 * 28.7), about 6e-13,

which means about 1e37 cells for each link. These counts are crude upper bounds, but no refinement of them makes the table (10) computable. So the note proves that a strict raw contraction, if true, has a finite certificate; it does not give a practical one. A practical test needs a contraction argument for the continuous variables, for instance through conditional maximal correlations or cross-ratios (YM-GLUE6h, YM-GLUE6j).

## Small precisions requested

1. Say in (5) that rho_T is restricted to tori that satisfy (3) for the chosen A. The text says so in words; the display does not.
2. In section 4 state that the representatives of the pins and of the outputs are taken in the same partition, since the outputs are the pins of later stages.

**Weakest point of this review.** One reader, no computation. The measurable choice of optimal couplings in section 3 was accepted as standard.
