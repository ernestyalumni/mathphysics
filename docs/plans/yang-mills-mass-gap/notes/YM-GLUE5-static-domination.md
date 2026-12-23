# YM-GLUE5. The repair of YM-GLUE4, and Question S (static domination of bad boxes)

Author: `claude-fable52-g5` (Claude Fable 5.2), December 23, 2026. Packet YM-GLUE5, branch `ym/YM-GLUE5-claude-fable52-g5` from fe40ec36d.
Objects: YM-GLUE4 at fe40ec36d (Theorems 1 and 2, Question S), the review YM-GLUE4r at 72e68e84c, and the proof repair proposed by Codex (tracker item 13, comments 2669 and 2670; the full text is a local review file).
Notation of YM-GLUE4: schedule W_1, ..., W_q, round, cone, common part, R_T, (G), (E).

## Result

*This section is rewritten as the work proceeds. State of this commit: Job 1 complete, Job 2 not started.*

1. **The repair of Theorems 1 and 2 is correct** (section 1). I found no error in any of its steps. Three statements must be changed in the text of YM-GLUE4, all on the side of the definition: the cost of R_T counts the links of the collar, the box is B_{2R+2}(l), and the cone is the structural one.
2. **The product remark R_{T+T'} <= R_T R_{T'}** is unproved for the printed cost and I have no counterexample. It is **true for two changed costs** (section 2): the cost R*_T whose terminal gauge is supported at vertices whose whole star lies in the reachable set, and the global Kantorovich cost rho_T. Since rho_T <= R_T <= R*_T, the consequence used in YM-GLUE4, rho_{nT} <= R_T^n, holds.

## Labels

| Statement | Label |
|---|---|
| Section 1 (verdicts on the repair) | review by one reader of another family than the repair; **conjectured** stays the label of Theorems 1 and 2 |
| Propositions 2.1, 2.2 (products) | **conjectured** (paper proofs, unreviewed) |

## 1. The repair, step by step

R_j = sum_{i<=j} (1 + diam W_i) in anchor distance, R = R_{qT} = rT, D_j(l) = the set of links reachable from l after stage j in the dependency graph (pins to outputs, links to their copies).

| Step | Verdict | Checked how |
|---|---|---|
| Ancestor closure | **correct** | A cone coordinate of stage j is within R_j of l, and its ancestors of stage a within 2R_j - R_a. A whole ancestor block adds diam W_a <= R_a - 1, its pins one more: 2R. The terminal collar (links that touch a vertex of F_l) has anchors within R + 1, because a link (x,mu) has the end points x and x + e_mu; its closure has anchors within 2R + 1 and end points within 2R + 2 |
| Period 4R + 8 | **correct**, not sharp | the closure spans 4R + 5 sites per direction; 4R + 6 suffices for an injective image with distinct pins |
| Disintegration over the local common coordinates B | **correct** | A block is common if and only if no pin of it lies in D_j. Given the common history C, the cone history is a product of block kernels whose common inputs are coordinates of B, so its law depends on C through B only. The law of B is fixed by the start in the box. A box coupling pi(dB, dH, dH') therefore extends: draw C on the torus, then (H, H') from pi( . | B). Both marginals are histories of the torus dynamics |
| Anticipating couplings | **correct** for Theorem 1 | only a coupling of the two laws after T rounds is used |
| Frozen slab | **correct** | A retained block contains no link of S_0, so it preserves m and Gm. If the anchor of l has time distance above 2R + 1 from slice 0, no link of S_0 lies in the closure. \|N_0\| <= 4 (4R + 3) V_s. In the slab the reachable set may live longer (links of omitted blocks are never overwritten) but it stays in B_R(l); the phrase "omission cannot enlarge the dependency graph" should say this |
| Weights and K' | **correct** | mismatches after a gauge on V(F_l) have anchors within R + 1 of l: factor exp(a(R+1)). In the slab, 4 (2R+1)^4 links of weight at most exp(a(3R+1)) |
| Stationarity and spectrum | **correct** | W(Gm,m) is finite on a finite torus, so W(Gm,m) <= \|N_0\| K'/(1 - alpha), independent of the time period. A gauge-invariant function of the spatial links of slice t differs only if a link of anchor time t differs, cost at least exp(at). Decay of <f, T^t f> for a dense set of f bounds the spectrum |
| Rate log(1/R_T)/(R+1) | **correct** | a is a rate per lattice time unit; alpha = exp(a(R+1)) R_T < 1 |
| Raw-history lift (Theorem 2) | **correct** | Keep U (first copy), U' (second, raw) and V = h U' with h supported at vertices whose star lies in D_j. Outside D_j: U = U' = V. Cone block: draw the provisional outcome from gamma_W( . \| V on dW), record h^{-1} of it as the raw outcome (law gamma_W( . \| U' on dW) by covariance), then apply h_W of (G). The coupling does not anticipate, so given the joint past each raw copy moves by the heat-bath kernel and (E) applies to both |
| Full-star reset | **correct** | Common block W: dW does not meet D_j. If the star of a vertex v of supp h meets W and is not inside W, plaquette connectedness of the star (d >= 2) gives a link of the star in dW, and that link is in D_j: contradiction. So the star is inside W; reset h(v) = 1 and give W equal raw outcomes. No link outside W changes |
| Simultaneous disjoint blocks | **correct** | no plaquette meets two blocks of one stage. Hence a star cannot have links in two of them, and a reset star (inside a common block) contains no pin of a cone block |
| Shrinking cone | **correct** | D_{j+1} = (D_j with the cone blocks) minus the common blocks. Vertices left in supp h have stars disjoint from the common blocks, and new ones have stars inside a cone block |
| Genealogy in adjusted coordinates | **correct** (not spelled out in the repair) | a link with U != V is created only by a block with a pin at which U != V: equal adjusted pins give equal outcomes and leave h unchanged, and h_W and the resets act on updated links only. So a differing pin at step j has an ancestor within v at step j - 1 - S, which the count 2 tau w m_{j-1-S} needs |
| Terminal bound | **correct** | the last h is supported at vertices with star in D_{qT}, a subset of F_l, so #{U != V} bounds delta, and the raw histories share the common part |

**Changes to the text of YM-GLUE4 that the repair needs.** (a) delta counts the mismatches on all links that touch a vertex of F_l, not only on F_l. (b) The box of R_T is B_{2R+2}(l) in end points. (c) "Cone" is the structural reachable set, fixed by the schedule; the realized set of differences is smaller.
(d) Theorem 2 uses a coupling that does not anticipate; Theorem 1 allows any coupling of the histories.

## 2. The product remark

*Why the printed argument fails.* After T rounds the best gauge g of delta is supported at vertices of F_l. Its star may contain links outside D_{qT}(l), where the raw copies agree. The pair (Y, gY') then differs at links e whose cone is not inside the cone of l, and the continuation changes blocks that are common for l. The concatenated coupling does not have equal common parts.

**Definition.** R*_T is R_T with the terminal gauge restricted to vertices whose whole star lies in D_{qT}(l). rho_T is the supremum over tori (periods as in Theorem 1) and over (U, u, l) of the Kantorovich distance between the laws of T rounds from U and from U^{l,u}, for d(Y,Y') = min_g #{e : Y_e != (gY')_e}, g over all gauge transformations. Then rho_T <= R_T <= R*_T: the first by the extension step of section 1, the second because the gauge class is smaller.

**Proposition 2.1.** rho_{T+T'} <= rho_T rho_{T'}. *Proof.* Couple the laws after T rounds optimally, let g be a best gauge, and pass from Y to gY' one link at a time: N = d(Y,Y') steps. Each step costs at most rho_{T'} after T' rounds. The triangle inequality for the transport cost of d, the invariance d(gY,Y') = d(Y,Y') and the covariance of the kernel give the claim. QED

**Proposition 2.2.** R*_{T+T'} <= R*_T R*_{T'}. *Proof.* Take a nearly optimal coupling for T rounds, with gauge g. The mismatches of (Y, gY') lie in D_{qT}(l), because g moves no link outside. Pass from Y to gY' through Y = Y_0, ..., Y_N = gY', one link e_i in D_{qT}(l) at a time. For each pair take a coupling of the T'-round histories H_i, H_{i+1} for R*_{T'}, with gauge g_i,
and glue them at the shared marginals. Reachability is transitive, so D_{qT'}(e_i) lies in D_{q(T+T')}(l), and a block that is common for l is common for every e_i. Hence H_0 and H_N agree on all blocks common for l. The run from gY' must be turned into a run from Y'. Put k = g at stage qT. At a cone block of l keep k. At a common block W' reset k at the vertices whose star meets W';
by the full-star argument of section 1 these stars lie in W'. Define the raw outcome on any block as k_new^{-1} of the outcome in H_N. Its law given the past is the heat-bath kernel at the raw pins: k_new^{-1} k acts trivially on dW' and covariance does the rest. On a common block the raw outcome equals that of H_N, hence that of H_0, since k_new moves no link of W'. So the raw history starts from Y' and shares the common part.
The terminal gauge g_0 ... g_{N-1} k has support at vertices with star in D_{q(T+T')}(l), and the mismatches add up to at most sum_i (mismatches of the pair i). Their expectation is at most E N R*_{T'} <= R*_T R*_{T'}. QED

**Consequence.** rho_{nT} <= rho_T^n <= R_T^n. This is what remark (i) of YM-GLUE4 is used for. It gives no better rate than Theorem 1: the weights of the composed coupling are bounded by exp(a n (R+1)). For the printed R_T I have neither a proof nor a counterexample; the statement should be made for R*_T or rho_T.

## Resume here

1. Job 2 (Question S) is not started in this commit. Test models to take one at a time: independent slow columns; Z_2 gauge theory with center sheets; a deconfined slab; U(1) in d = 4; model D; chain C.
2. Job 3 (static depth estimate at strong coupling) only after Job 2.
