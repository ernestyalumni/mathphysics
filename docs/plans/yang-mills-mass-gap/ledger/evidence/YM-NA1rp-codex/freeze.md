# Independent NA1rp reducer freeze

Based solely on the NA1rp registration at 5d9b7a0bf, with the Gaussian proposal width and uniform mixture inherited from the NA1 registration Section 4. No producer source, producer reducer, raw output, or reduction output was consulted in writing this reader. No execution has taken place. This is an independent same-family implementation, pending cross-family verification.

CLI from this directory:

    python3 -B independent_reduce.py RAW_FILE
    python3 -B independent_reduce.py --arithmetic-controls

Each invocation writes JSON to standard output. Invalid or incomplete input exits nonzero. The reader enforces the registered header order, six components per level, final END marker, row sequence/count, geometry, exact repeated fork q/weight and replica identifiers, and t=0 identity. The proposal is reconstructed as the 5% uniform plus 95% discrete product normal law, centered at (W-n)/2 with standard deviation W/5; the q relative tolerance of 2e-12 accommodates independently ordered binary64 arithmetic, and the weight tolerance is 5e-13. The raw schema contains only one observed measurement per configuration, so it cannot independently inspect the four producer-side observed comparisons.

Every signed cube contribution is retained in the corresponding configuration average, and no log, endpoint clipping or data-driven observable selection is performed. Floating reductions use binary64 with compensated summation through math.fsum. Exact analytical controls use Fraction and complete joint enumeration of the declared finite-state fixtures. Weighted mean changes carry the sign fork minus observed. The sample variance and ratios are recomputed in every delete-block replicate. Any undefined ratio or unavailable variance replicate yields null, rather than discarding replicates. The Haar decisions use both ratio comparisons for the first zero-flow center and broad components and the paired signed gaps, at 3.5 jackknife errors.

Predict that the four exact arithmetic controls pass and reproduce the values in the registration. The main raw file and arithmetic controls may be run only after the PI confirms independent source freeze and records the resource claim. No physical Wilson acquisition is authorized.
