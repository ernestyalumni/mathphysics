# Measuring the inner F6 free energy without numerical quadrature

## Result

For finite Wilson volume at fixed coupling the ratio of the partition functions at two twists can be written as a product of expectations at an arbitrary set of intermediate twists. The example below applies this elementary reweighting identity to the inner interval of the F6 measurement. It gives a separate way to test the numerical quadrature with the same simulated configurations. The comparison is limited to the inner interval. The denominator of the full one-plane twist ratio involves the rest of the path.

## Finite-volume identity

Write the normalized ensemble at twist z as proportional to exp(βzX) dν, where X is the plain sum of the half-traces on the twisted stack. Let x₀ < … < x₈ be the nine simulation nodes, t₋₁=x₀, t₈=x₈, and tᵢ=(xᵢ+xᵢ₊₁)/2 for 0≤i<8. At node i write

    Aᵢ = Eᵢ exp[β(tᵢ − xᵢ)X],
    Bᵢ = Eᵢ exp[β(tᵢ₋₁ − xᵢ)X].

The elementary change of density gives Aᵢ=Z(tᵢ)/Z(xᵢ) and Bᵢ=Z(tᵢ₋₁)/Z(xᵢ). Adjacent factors cancel. Thus the inner contribution in the convention of YM-N09 is

    L = log[Z(x₀)/Z(x₈)] = Σᵢ (log Bᵢ − log Aᵢ).

Both expectations at a given node use exactly the same configurations. The endpoint factors B₀ and A₈ are identically one. These exponentials require the actual single-configuration X. Exponentiating a time-block mean or the per-link conditional estimator in twist_node changes the estimand. With one stack of 144 plaquettes, |X|≤144. Here β=2.3467 and max|t−x|<0.01575, so every exponential lies strictly between exp(−5.33) and exp(5.33). This deterministic bound ensures finite moments. Autocorrelation can still inflate the sampling error.

## Design fixed before new outcomes

This is a secondary numerical study of the independently registered YM-N09c pilot. Use its nine signed nodes −a, −3/32, −2/32, −1/32, 0, 1/32, 2/32, 3/32, a with a=0.125233408511, and its original 36 independent chain identities. Keep its 3,000 burn-in, 150,000 measured updates, start, seed, update stream, device assignment and overrelaxation unchanged. Only the recording interval changes from 100 updates to one. Secure the original outputs before replay. Compare all reaggregated 100-sweep means for both original columns against their archived counterparts at absolute tolerance 3×10⁻⁹. Their printed precision allows this tolerance. A measurement discrepancy disqualifies the paired analysis. If the full matched replay is infeasible in the allocated shift, record counts and the first mismatch. No extension or replacement by independent chains is part of this design.

Pool the four equal-length trajectories per node to estimate Aᵢ, Bᵢ and L. The primary contrast is L minus the signed-inner-trapezoid log contribution −β Σ wᵢ EᵢX from plain X on the same draws. End weights are half of their incident grid spacing. Each interior weight is half the sum of the two incident spacings. The secondary contrast replaces the trapezoid's plain integrand by the usual link-integrated estimator on those same draws. Also give L itself. In the contrasts, all three estimators must use the same delete groups. The much larger odd component of the integrand cancels in exact signed sums and may affect their separate Monte Carlo uncertainties.

Report two uncertainty diagnostics. First, recompute all quantities after removing each of the four replica indices simultaneously across the nine nodes. Give the delete-one jackknife standard error with factor 3/4 on the sum of squared deviations. Four groups give only a rough error estimate. Second, remove contiguous 6,000-update batches one at a time in one chain at one node, keeping each of the four chain means at that node equally weighted. Sum the independent per-chain jackknife variance estimates (factor 24/25 per chain). This assumes dependence beyond a batch is small. Report the smaller of the two empirical importance-weight effective-size fractions (Σw)²/(NΣw²) over both directions and all nodes, and identify that node and direction. This measures weight imbalance separately from time autocorrelation. Report finite-sample log bias or autocorrelation concerns if indicated by the diagnostics. The finite-volume identity is exact. A Monte Carlo estimate of its logarithms has sampling error and finite-sample bias.

This comparison tests a source of integration error over [−a,a] only. It cannot reclassify registered F6, estimate the contribution beyond the pilot endpoints, decide the continuum limit, or supply the periodic seed.

## Exact control

Take a three-state measure on X=−1,0,2 with unnormalized weights 3,2,1. In units where the tilt is k log 2, use simulation nodes k=−2,0,2 and joining points k=−2,−1,1,2. The exact endpoint partition functions are 225/16 and 75/4. At every node the ratio Aᵢ/Bᵢ is the ratio of the two neighboring joining-point partition functions. Multiplying Bᵢ/Aᵢ gives 3/4, including the endpoint factors. This tests both signs and unequal node means.


## Replay command and interpretation

The reduction source is `ledger/evidence/YM-N09d/inner_reweight.rs` relative to the plan. Build with `rustc --edition 2021 -O -Dwarnings inner_reweight.rs -o reduce`. Run `./reduce --check` for the exact three-state control. For a matched replay run `./reduce manifest.txt`, where each whitespace-separated row has node index, replica index, registered seed, single-update TSV path, and original 100-update TSV path. Paths may be relative to the manifest directory. Each node/replica pair must occur exactly once with seed 156020000 + 100 × node + replica, as registered for YM-N09c at 38db700. The reducer verifies the final printed plaquette and both block columns. Retain the device and executable identity in the private provenance record. Aggregated outputs do not uniquely determine a microscopic trajectory. The two numerical contrasts pair the reweighted and trapezoid observations *within* the fine stream. Agreement of its aggregates with the archived data checks that connection at the resolution the archive supports.

The synthetic full-length stream control exercises the real input path on 36 chains and 5,400,000 observations with an exactly enumerable distribution. It is separate from Wilson data. The three-state check supplies the nonzero sign test. Output from both is archived in `ledger/evidence/YM-N09d/controls.txt`.

A second implementation tested the joint estimators on 36 synthetic trajectories with nonzero between-chain and between-batch variance. Its three estimates, both sets of jackknife errors and minimum effective-size fraction agreed with the Rust calculation within 3×10⁻¹⁵. Passing both block comparisons bounds the difference between the original and replay linear log-trapezoid by 2aβ times the reaggregation tolerance, less than 1.764×10⁻⁹. It does not determine the exponential moment within any block.
