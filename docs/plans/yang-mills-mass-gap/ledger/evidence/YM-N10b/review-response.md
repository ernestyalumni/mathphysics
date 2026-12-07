# YM-N10b. Response to the blinded design review

This response and the implementation checks preceded all three-plane F6 trajectories. The primary observable, signed nodes, randomization, seeds, chain lengths, alternative, test statistic, absolute cutoff and acceptance thresholds retain their prospective definitions.

## Interpretation of the power gate

The reported 80% is a normal planning target conditional on the scalar-model effect, the estimated noise and the assumed randomized-position variance. Three pilot magnitudes per stratum cannot bound this variance for all shapes. At the frozen gate boundary of noncentrality 2.882, independent identically distributed normal panels with an estimated standard deviation have one-sided rejection probability 0.7970883 for a cutoff of 2.040 using 31 degrees of freedom.

A simple example quantifies the shape uncertainty. In one stratum of width 0.15 let an additional feature of height A occupy 5% of the stratum, and subtract its contribution to the overall mean so the true ell stays at the scalar alternative. Add independent normal Monte Carlo noise with standard error 0.00863913 for the full panel mean, the value obtained at the nominal boundary after the 1.1 planning factor and 0.003 shape floor. Three pilot positions miss the feature with probability 0.857375. Conditional on choosing the boundary budget after a miss, the following calculation includes the randomness of the sample variance as well as the sampled feature count.

| Height | Actual shape SE | Probability of rejecting the threshold | Coverage of the nominal 95% interval |
|---:|---:|---:|---:|
| 0.5 | 0.006781 | 0.751989 | 0.944982 |
| 1.0 | 0.013562 | 0.380251 | 0.895061 |

For each k among the 32 panels that lands on the feature, the Gaussian sample mean and sample variance are independent conditional on the k hit indicators. The mean shifts by C(k/32−0.05), where C=2.3467×0.15×A. The normalized variance has a noncentral chi-square distribution with 31 degrees of freedom and noncentrality C² k(1−k/32)/(32 sigma²), where sigma is the standard error of the Monte Carlo part of the mean. The calculation integrates this distribution and averages over k with its binomial weights. The chance of no confirmation hit is 0.1937115. The exact top-hat example is discontinuous. Smooth short transitions give nearby statistics as their widths shrink, and no physical Wilson expectation of this shape has been established. This example identifies why a large unobserved within-stratum variation can compromise both power and approximate coverage.

Confirmation panels use fresh independent random positions and Markov seeds. Pilot selection affects the chosen sample size and its power. Interpreting the t interval still requires approximate normality of the panel mean and sufficiently equilibrated chains. Start and device patterns can produce biases. An observed panel range and skewness describe the sampled panels only. For a stationary chain the block variance per update has expectation governed by gamma(0)+2 sum_{1≤k<b}(1−k/b)gamma(k) for block length b. A universal relative-bias formula based on the integrated autocorrelation time alone is unavailable.

## Execution changes preceding sampling

- Start parity 0 means hot and parity 1 means cold. Pilot and confirmation both use at most two desktop streams and one laptop stream. Thermal controls restrict only this study. Timing uses actual measured throughput with active cooling duty.
- The native rate checker matches the process arguments and unique seeds of every pilot chain to its manifest and takes the first native start to the last native completion, including burns. It checks the separate enclosing service start/end records and the total update count. The 10% speed allowance and 900-second reserve remain in force. Immediately before either confirmation start the chosen allocation must still fit that device's discounted projected duration plus the reserve. If the authorization expires in transit, skip that launch.
- The second calculation checks signed headers, seeds, starts, block counts, finite bounds and completion markers. Both gate implementations reject malformed numerical rate inputs and duplicated D6 statistic keys.
- Confirmation jobs are issued by complete panel within each device's frozen assignment. The cutoff readout retains every valid completed signed chain, identifies complete and incomplete panels and reports descriptive complete-panel means. It makes a threshold decision only for all 32 valid panels. The clock can select which devices and positions contribute to the partial record.
- Exact 2D torus controls check the sign and target integral. Their realized randomized errors describe one common set of positions and contain no Wilson Markov noise. Their agreement alone conveys no coverage guarantee for the 4D estimate.

## Reproducible checks

The evidence directory contains `shape_control.py`, `shape-control.txt`, `audit_fixture.py`, `audit-fixture.txt` and the synthetic boundary in `controls.txt`. The shape calculation needs compatible NumPy and SciPy. The process and incomplete-panel fixture uses the Python standard library and the compiled Rust `study` program. On the synthetic power boundary the first qualifying 14.8-million budget has 14,816,000 actual retained updates, projected SE 0.0099473516 and 1,635.20 seconds on each of two devices at 5,000 effective updates/s. A time allowance of 1,635.10 seconds fails and 1,635.30 passes. Separate artificial native logs recovered 10,000 and 5,000 updates/s, and a 17-chain partial fixture gave one complete panel out of 32 with no threshold call.
