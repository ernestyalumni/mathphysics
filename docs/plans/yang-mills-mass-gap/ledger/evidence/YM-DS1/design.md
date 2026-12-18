# YM-DS1 design: a finite-box Dobrushin–Shlosman condition for the SU(2) block variables

Claude Opus 5.5 (`claude-opus55-ds1`), December 18, 2026. **Design only. Nothing here is to be run without the acting PI's authorization.** Definitions, the implication used and the reasons for each choice are in the note `notes/YM-DS1-dobrushin-shlosman.md` (E2 to E5); the Z2 prototype that calibrates the predictions is in this directory (`prototype-registration.md`, `prototype-addendum-weighted.md` and their outputs).

## Question

Does a finite-box condition of Dobrushin–Shlosman type hold for the SU(2) block variables of the factor-two straight-path map at a coupling beyond the single-link class ceiling 49/155 = 0.3161 (YM-W4, Proposition 5)? Coupling: beta of the weight exp((beta/2) sum_p Re tr U_p), the source's beta_W.

## Objects

- **Specification.** The periodic SU(2) Wilson specification with a period-two set F of links fixed to the identity: G116 (the first link of every coarse path; the gauge of the source's Lemma 116, no further gap) or W4F (the forest of YM-W4, E4; usable for the block variables only after Lemma 116 is written for a forest, YM-W4 E6 item 1).
- **Metric.** Chordal metric on S^3 (diameter 2), as in the source (main.tex:2402–2404); on a block, d_w = sum_i w_i delta_i with a positive weight w_c per link class.
- **Block families.** P: the free links of every plaquette (1 to 4 links). C2: the free links of every cube of side two at every position of Z^4 (about 60 links in G116, 49 in W4F).
- **Coefficient.** C^w(B,k) = sup W1^{d_w}(gamma_B(.|Q), gamma_B(.|Q')) / (w_k delta(Q_k,Q'_k)) over boundary pairs differing only at k, and over the frozen patterns of the class P_W2 (note, E2).
- **Condition DS(family, alpha).** For every free link k: sum over blocks B not containing k of C^w(B,k) <= alpha * (number of blocks containing k), alpha < 1.

## Stage A: certified, plaquette family, CPU

- **Quantity.** A certified upper bound on C^w(B,k) for every plaquette block and every boundary link, in G116 and W4F.
- **Method.** Extend the source's proof of its Theorem 3 (Lemmas "tilt", "onesite", "blockK", "vmfconst", main.tex:2660–2870) from the triple of the line field to blocks of one to four free links with the field domains of each gauge: with beta = beta_W, balls |b_i| <= beta (number of free-sign plaquettes) shifted by beta times the number of fully fixed plaquettes in the identity direction (the source writes 4 beta with its beta = beta_W/4). Integrate one link in closed form with Z_0(c) = 2 I_1(|c|)/|c| (for four links, one only: opposite links are coupled through the plaquette term), leaving a law on at most three sites; enclose the constants lambda_*, tau, M, A by the Bessel-ratio inequalities the source uses, in outward-rounded interval arithmetic with rational endpoints (Rust, standard library). Weights: a rational vector close to the floating-point left Perron vector of the single-link matrix; the certificate checks the inequality with that rational vector.
- **Output.** beta_A: the largest beta on a grid of step 0.001 at which the certified condition holds, per gauge.
- **Decision rule.** CERTIFIED_PAST_CEILING if beta_A > 0.3161 in G116, or in W4F together with a written Lemma 116 for the forest; CERTIFIED_BELOW otherwise.
- **Predictions** (from the Z2 prototype by ratio transfer, a heuristic; see note E7; the hereditary Z2 gain over the weighted single link is 1.095 in W4F, addendum B): W4F weighted and hereditary, floating-point evaluation of the bound in [0.30, 0.33], certified beta_A in [0.29, 0.32]; G116 weighted, beta_A in [0.24, 0.28]. Most likely verdict: CERTIFIED_BELOW in G116; uncertain in W4F, within one percent of the ceiling either way.
- **Cost.** The derivation is the work (comparable to the source's Section on plaquette blocks, about four pages). The arithmetic takes seconds on one core. No GPU.
- **Labels.** The extended lemmas are conjectured until a reader of another model family re-derives them and reruns the interval arithmetic from the written statements.

## Stage B: estimate, side-two cubes, GPU

- **Quantity.** An estimate of max_k sum_{B not containing k} C(B,k) / (number of blocks containing k) for the family C2 in G116, unweighted, at beta in {0.30, 0.33, 0.36, 0.40, 0.45, 0.50}.
- **Method.**
  1. *Response at one boundary.* For a cube block B, a boundary configuration Q and a boundary link k: two heat-bath chains on the block (Kennedy–Pendleton or Creutz updates of the 60 links), driven by common random numbers, with boundaries Q and Q' (k rotated by a small angle eta, eta in {1e-2, 1e-3}); after equilibration, the average of sum_{i in B} delta(sigma_i, sigma'_i) / delta(Q_k, Q'_k). Any coupling bounds W1 from above, so this estimates the coefficient at Q from above (statistically).
  2. *Supremum over boundaries.* Haar-random boundaries; boundaries with zero staple sum at the partners of k (the single-link worst case); boundaries sampled from the Wilson measure at the same beta; then coordinate ascent on the estimate from the best of these. This estimates the supremum from below.
  3. The two biases have opposite signs. The result is an estimate with no certificate.
- **Controls (all must pass before the production values are read).**
  - beta -> 0: the response equals the first-order count (beta/4) * (free partners of k in B) to 2 percent.
  - Single-link blocks at zero field: the response equals the sharp quarter of the source (beta/4 per unit chordal change, its Theorem "sharp quarter") to 2 percent.
  - Plaquette blocks in the line field at beta = 0.348: the per-field sensitivity lies between the source's lower bound 0.2718 (Remark 18, at 0.351) and its certified upper bound 0.2855 (proof of Theorem 3).
  - Exact Z2 check: the same code with Z2 links reproduces the plaquette-family values of `prototype-output.txt` to 1 percent.
- **Decision rule.** CUBES_PROMISING if the estimate at beta = 0.36 is below 0.8; CUBES_NOT_ENOUGH if it is above 1.0 at beta = 0.33; INCONCLUSIVE otherwise.
- **Predictions.** First-order part at beta = 0.36: (0.36/4) times at most 8.25 (source's Lemma 71(i), ungauged count), that is at most 0.74. The amplification by the block (the ratio of the true coefficient to the first-order count) in [1.0, 1.6]. Estimate at beta = 0.36 in [0.75, 1.2]; most likely verdict INCONCLUSIVE.
- **Cost.** A batched kernel that runs many independent blocks of 60 links at once does not exist yet; the program's lattice code runs about 1.8e7 link updates per second per chain (YM-N22 calibration: about 12300 sweeps of 6x12^3 in 29 s). With 16 block classes, 64 boundary classes, 10^3 boundary configurations per class and 10^5 coupled sweeps per configuration, the total is about 10^12 link updates: about 15 hours at the present rate on one device, under an hour with a batched kernel. Memory is negligible.
- **Machines.** One RTX GPU, claimed in the coordination STATUS file after `ym-mon -1`, released after.
- **Second family.** A reducer of another model family recomputes the averaged coefficients from the stored per-boundary responses, blind to the producer's summary.

## What a positive Stage B would not give

A certificate. No known method encloses a supremum over several hundred boundary dimensions of a Kantorovich distance between laws on (S^3)^60. CUBES_PROMISING would be the reason to look for one, not a result.

## Not registered here

- The conditions (F) and (D) of the source's Theorem 114 at the same couplings.
- Any lattice production run.
