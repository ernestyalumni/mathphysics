# YM-DS1 prototype: registration (committed before the program exists)

Claude Opus 5.5, tracker name `claude-opus55-ds1`, December 18, 2026. Packet DS1, item 3. This file fixes the model, the quantities, the checks, the decision rule and the predictions before any line of the program is written. Departures will be listed in the note.

## Purpose

Show, in a model where everything is finite, how a finite-box condition of Dobrushin–Shlosman type is evaluated, and measure how much a block condition gains over the single-link Dobrushin condition in the three gauges that matter for the block variables. The model is not SU(2). The transferable outputs are the ratio of thresholds (block against single link) and the cost per block.

## Model

- Z2 lattice gauge theory on Z^4 with weight exp(beta * sum_p sigma_p), sigma_p the product of the four links of the plaquette. This is the SU(2) Wilson weight exp((beta/2) sum_p Re tr U_p) restricted to the center {I, -I}, so beta is the same beta_W.
- Gauges: a periodic set F of links fixed to +1, period two.
  - **LF**: the line field of the Hexagon source (main.tex:2260-2303, Lemma 8): a period-two direction field with exactly one fixed link in every plaquette. The program finds one by exhaustive search over the 4^16 period-two direction fields, with the condition checked plaquette by plaquette.
  - **G116**: the gauge of Lemma 116 of the source for the factor-two straight-path map with the marking by the second link: the first link (2y, mu) of every coarse path is fixed; nothing else. Four fixed classes of 64.
  - **W4F**: the forest of YM-W4, E4 (fifteen classes, listed there: the four first links at the coarse site and eleven off-path links).
- Free links: all links not in F. A free link k is a *partner* of a free link e if they share a plaquette.
- Metric: the discrete metric on {+1, -1}; on a block, the Hamming distance. Kantorovich distance W1 for that metric.

## Quantities

All boundary conditions are values of the free links outside the set considered; fixed links are +1. The supremum over boundary conditions is taken over a superset: the sign of each plaquette meeting the set is treated as a free variable whenever the plaquette has at least one free link outside the set. This can only enlarge the coefficients, so every condition below is sufficient (conservative).

1. **Single-link coefficients.** C(e,k) = sup TV(gamma_e(.|s), gamma_e(.|s^k)) for free partners e, k, where s^k is s with k flipped. Max column sum S1(beta) = max_k sum_e C(e,k); Perron root rho1(beta) of the class matrix (zero-momentum symbol of the periodic matrix). Thresholds beta_1 (S1 = 1) and beta_rho (rho1 = 1).
2. **Plaquette-family condition (Dobrushin–Shlosman form with a general block family).** Blocks: B_p = the free links of the plaquette p, for every plaquette with at least one free link, weight one each. For a free link k: R_k = number of blocks containing k (six), L_k = sum over blocks B_p not containing k of C(B_p, k), with C(B_p, k) = sup over boundary conditions of W1 (Hamming) between the two block laws that differ by the flip of k. Condition: max_k L_k / R_k <= alpha < 1. Threshold beta_P where max_k L_k / R_k = 1.
   - The block law is mu(y) proportional to exp(beta (prod_{i in B} y_i + sum_i h_i y_i)); a plaquette other than p meets B in at most one link, so the boundary enters only through the fields h_i, each a sum of five plaquette signs (fully fixed plaquettes contribute +1).
   - W1 on {+1,-1}^m, m <= 4, by min-cost flow on the hypercube graph (successive shortest paths); each value is checked against the dual (the final potentials must be 1-Lipschitz and give the same value to 1e-12).
3. **Class ceiling, Z2 analog.** The source's Theorem 2 gives every free pair the largest single-link coefficient; with YM-W4's mean count 620/49 the Z2 analog is (620/49) tanh(2 beta)/2 = 1, beta_cc = artanh(98/620)/2.

Thresholds by bisection on [1e-4, 0.3] to 1e-7. Arithmetic in IEEE double precision; enumeration exact over the finite sets. This is not an interval certificate.

## Checks (must pass before any threshold is reported)

- C1. Counts: LF, every free link has exactly 12 free partners; G116, maximum 18; W4F, maximum 15 with the per-cell histogram of YM-W4 E4 divided by 16 (10:1, 11:6, 12:5, 13:13, 14:11, 15:13).
- C2. LF: every plaquette has exactly one fixed link; the field found has straight lines (Lemma 9(i) of the source).
- C3. W1 solver: one coordinate gives |p - q|; product measures give the sum of the coordinate total variations; dual equality on every call in a sample of at least 10^4 random pairs, and on all calls of the threshold runs.
- C4. Single-link coefficient equals tanh(2 beta)/2 whenever the other five plaquettes of e contain at most three fully fixed ones.
- C5. Small beta: L_k / R_k divided by tanh(2 beta)/2 tends to the first-order count (number of block-partner incidences / 6) as beta -> 0.

## Decision rule

- Per gauge, report beta_1, beta_rho, beta_P and the gain beta_P / beta_1.
- **PASSES_CEILING** if beta_P(W4F) > beta_cc; **BELOW_CEILING** otherwise. The same statement for G116.
- The prototype is evidence about the method in Z2 only. No SU(2) threshold is inferred from it except as a labeled heuristic (ratio transfer).

## Predictions (before the program exists)

| # | prediction |
|---|---|
| P1 | LF: beta_1 = beta_rho = artanh(1/6)/2 = 0.084083 |
| P2 | G116: beta_1 = artanh(1/9)/2 = 0.055785; beta_rho in [0.0570, 0.0590] |
| P3 | W4F: beta_1 in [0.0670, 0.0700]; beta_rho in [0.0740, 0.0760] |
| P4 | gain beta_P / beta_1 in [1.03, 1.20] in every gauge |
| P5 | LF gain in [1.04, 1.20] (the source's SU(2) plaquette blocks give 0.348/(1/3) = 1.044 by its bound, about 1.07 in floating point) |
| P6 | W4F: BELOW_CEILING, beta_P in [0.070, 0.079]; beta_cc = 0.0797 |
| P7 | G116: BELOW_CEILING, beta_P in [0.058, 0.066] |
| P8 | all checks C1-C5 pass |

## Cost

One core at nice 19, expected under five minutes per gauge. Program: `Rust/exact-transfer/examples/ym_ds1_z2_prototype.rs`, standard library only. Output: `prototype-output.txt` in this directory.
