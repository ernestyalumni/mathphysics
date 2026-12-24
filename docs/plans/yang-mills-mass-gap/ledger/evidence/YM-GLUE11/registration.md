# YM-GLUE11. Registration of three simulations for Part 2

Written before the simulation program exists. Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC), at commit `df898684` of `ym/YM-GLUE11-claude-mac-criteria-review`.
SU(2) Wilson weight exp(beta sum_p w_p), w_p the half trace. Benchmark coupling beta* = 11949/5000 = 2.3898. Double precision, heat bath and over-relaxation, Philox streams of the `lattice-gauge` crate.
Everything here is **measured** at best. A Monte Carlo estimate is not a proof, and none of the three simulations can show that a criterion holds; each can only show failure for the pins it uses.

## Why

Part 2 asks whether the uniform test of YM-GLUE6h (log cross ratio at most 1/16; the recursion needs Delta < .0738, YM-GLUE11 section 1.4) or the moment test (8) of YM-GLUE6j (cost q below 1/79 in the 81st moment) can hold at some cell size s at beta*.
Both tests contain a supremum over pins. The simulations evaluate the tested quantities for explicit pins at s = 2, 3, 4 (and 5 where cheap), to find the s below which the tests fail and the law by which the quantities decrease.

## Patterns

- **Trivial** (T): every pinned link is 1.
- **Frustrated** (F): pinned links are signs with flux -1 through every plaquette. In a three-dimensional layer with coordinates (a, b, c) and link directions 1, 2, 3: eta_1 = 1, eta_2 = (-1)^a, eta_3 = (-1)^(a+b). In four dimensions with coordinates (x_0, ..., x_3): zeta_mu = (-1)^(x_0 + ... + x_(mu-1)).

## Simulation 1. The log cross ratio of YM-GLUE6h on the slab mask, for one quadruple of pins

**Geometry (box form).** Regular cells of width s. A child reached by one step in direction 0 has the whole box of its parent pinned; its free neighbors are the 27 cells of one slab (row sum 27 of the count matrix). Sites (k, a, b, c) with 0 <= k <= s and 0 <= a, b, c <= 3s - 1.
The layer k = 0 is the top site layer of the pinned wall; its links in direction 0 are pinned to 1 in all runs. The source cell C contributes the wall links anchored at s <= a, b, c <= 2s - 1 (the footprint); the other wall links are the common pins z = 1.
The slab is 1 <= k <= s. The separator is the set of links anchored at slab sites with k = s or with a lateral coordinate equal to 0 or 3s - 1. The hidden links are all other links of the slab. The kernel contains every plaquette with at least one hidden link.

**Quadruple.** x = T and x' = F on the lateral links of the footprint. y = T on the whole separator; y' = F on the lateral links of the top layer k = s and T on the rest of the separator.

**Quantity.** Delta_TF(s) = log K(x,y) + log K(x',y') - log K(x',y) - log K(x,y').

**Method.** The plaquettes that contain a footprint link with eta = -1 have the weight exp(beta w) for x and exp(-beta w) for x', where w is the plaquette with the wall link replaced by 1. With the weight exp(beta (2 tau - 1) w) on these plaquettes and A their sum of w,

    Delta_TF = 2 beta * integral over tau in [0,1] of ( <A>_(tau, y) - <A>_(tau, y') ),

by six-point Gauss-Legendre quadrature in tau. The same number is computed a second time with the roles exchanged (weights (2 tau - 1) on the plaquettes under the top links with eta = -1, sources x and x' compared). The two must agree.

**Periodic form.** The same with lateral period L = 8, every wall site in the footprint, a pinned top layer at k = h, and no lateral separator, for h = 2, ..., 6. It gives the interaction per wall site phi(h) = Delta/L^3 without edge effects.

**Rule U.** At cell size s the uniform test is **refuted for this mask (measured)** if both estimates of |Delta_TF(s)| exceed .0738 by more than three standard errors. Otherwise nothing is concluded at that s.

**Predictions.** (U1) |Delta_TF| > .5 at s = 2 and > .2 at s = 3. (U2) |Delta_TF| > .0738 at s = 4 (I give this 70 percent). (U3) phi(h) decreases by a factor between 1.6 and 4.5 per layer for h from 3 to 6. (U4) The two estimates agree within three combined standard errors at every s.

## Simulation 2. A lower bound for the cost q of YM-GLUE6j on the empty mask

**Geometry.** Open box of (3s)^4 sites, no pinned cell (the mask of the first cell of the time band). The separator is every link anchored on the outermost site layer; all other links are free, including the source cell s <= x_mu <= 2s - 1.

**Inputs.** y = T and y' = F (four-dimensional pattern) on the separator.

**Quantity.** For a function phi of the links of the source cell with means m, m' and variances V, V' under the two inputs, the prior of weight 1/2 on each input gives r^2 >= (m - m')^2 / ((m - m')^2 + 2 (V + V')), so by (4) of YM-GLUE6j

    q >= q_lb = (m - m')^2 / (2 (V + V')).

phi_1 is the sum of the plaquettes whose four links belong to the source cell; phi_2 the same restricted to plaquettes with an anchor on the outermost site layer of the cell. q_lb is the larger of the two values.

**Rule M.** At cell size s the test (8) is **refuted on the empty mask (measured)** if q_lb exceeds 1/79 by more than three standard errors (errors from independent chains).

**Predictions.** (M1) q_lb > 1/79 at s = 2 and s = 3. (M2) q_lb > 1/79 at s = 4 (60 percent). (M3) q_lb at s = 5 is within a factor 4 of 1/79, on either side.

## Simulation 3. Does a frustrated wall order the adjacent layer?

**Geometry.** Sites (k, a, b, c), lateral period L, wall at k = 0 with lateral links T or F and links in direction 0 equal to 1, free layers k = 1, ..., h with h = 4, and nothing above the last layer.

**Symmetry.** For a wall of signs the conjugation of all free links by one element of SU(2) preserves the law. For a lateral link l of layer 1 let v_l be eta_l times its vector part (three real numbers). The 24 classes of links (lateral position modulo 2, direction) have means m_a per configuration. Order parameter

    Phi^2 = (1/24) sum_a |m_a|^2,   Phi^2(k) the same with the phase exp(2 pi i a/L) in the mean,
    xi = (1/sin(2 pi/L)) sqrt( Phi^2(0)/Phi^2(k) - 1 ),

averaged over the three lateral axes. Without order Phi^2 decreases like L^(-3) and xi stays bounded; with order Phi^2 tends to a constant and xi/L does not decrease.

**Runs.** F wall at beta = 2.3898, 3, 4, 6 for L = 8, 12, 16. T wall at beta = 2.3898 and 6 for L = 8 and 16. Thermalization with beta raised linearly from half its value. Four chains each.
Also recorded: the mean plaquette of every layer and of every gap between layers, for the difference between the two walls as a function of the distance from the wall.

**Rule O (at each beta, F wall).** **Order (measured, these sizes)** if xi/L at L = 16 is not below xi/L at L = 8 by more than two standard errors and Phi^2(16) >= Phi^2(8)/2. **No order** if xi(16) <= 4 and Phi^2(16) <= .3 Phi^2(8). Otherwise undecided.

**Predictions.** (O1) No order at beta = 2.3898 (70 percent). (O2) Order at beta = 6 (75 percent). (O3) The T wall shows no order at either coupling, with xi <= 2. (O4) At beta = 2.3898 the difference of the mean plaquettes of the two walls decreases by a factor of at least 2 per layer.

## Validation before any production run

- (V1) Periodic lattice 6^4 without pins at beta = 2.3898: the mean plaquette of the new program agrees within three standard errors with the `wilson` module of the crate, run on one thread.
- (V2) beta = 0: the mean of every half trace is 0 and of its square 1/4, within three standard errors.
- (V3) Prediction U4 at s = 2, which is also a test of the method.

If a validation fails, the program is corrected and the validation repeated; no production number is read before all three pass.

## Limits

At most four threads, `nice -n 19`, no single batch longer than about fifteen minutes. Sweep counts are fixed after a timing pilot that reads no observable of the production runs, and are recorded in the output. Seeds are fixed in the program. No parameter of a rule changes after the first production run.
If a production run is repeated with more sweeps, both results are kept.

## Addendum 1. Simulation 2b: the same bound for the cost of YM-GLUE6v

Written at 07:20 UTC on December 24 (the time of the commit of this addendum; the first version of this sentence said 07:22), after simulation 1, simulation 2 (s = 2 to 5) and the runs of simulation 3 at beta = 2.3898, 3 and one run at 4 had been read, and before any run of this addendum or any change of the program for it.

**Why.** YM-GLUE6v (`c020530c5`) keeps the Wilson law of the separator and takes the supremum over mixtures of two configurations e, e' of the one-site exterior layer of the box. Simulation 2 does not test that quantity: there the pinned layer is the separator itself, one site closer to the source cell.

**Quantity.** For a function phi of the links of the source cell let m_e, V_e be its mean and variance when the exterior layer is pinned to e and the separator is free. In the mixture of weight 1/2 on e and e' the explained variance of phi given the separator is at least (m_e - m_e')^2/4 and the residual variance is at most (V_e + V_e')/2, so by (2) of YM-GLUE6v its cost satisfies

    q-bar >= (m_e - m_e')^2 / (2 (V_e + V_e')).

**Geometry.** Open box of (3s + 2)^4 sites; the outermost site layer is pinned to e = T or e' = F (four-dimensional pattern); all other links are free; the source cell has side s and is at distance s + 1 from the pinned layer. phi is the sum of the plaquettes of the source cell, as in simulation 2. Runs: s = 2 (200000 iterations, 4 chains per input) and s = 3 (50000 iterations, 4 chains).

**Rule M'.** As rule M with q-bar in place of q and the empty mask: refuted at s (measured) if the bound exceeds 1/79 by more than three standard errors; otherwise nothing is concluded.

**Prediction.** From the shifts per plaquette seen in simulation 2 at distances 3 and 4 I expect the bound to be between .003 and .010 at both sizes, so below 1/79: no refutation of YM-GLUE6v by this bound (75 percent).
