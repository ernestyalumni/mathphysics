# YM-N31B — Desktop CUDA signed Gram result

The registered design b31b6e3a2, frozen source 32df97b95, and
CPU input/reader checks 53a32d84f preceded GPU execution.
After the preceding GPU jobs released, the desktop RTX 3060
(capability 8.6) was selected explicitly by its CUDA-visible
device UUID. Its four short CUDA cases all returned zero, with
the recorded allocation released immediately after the frozen
comparison completed.

The prepared packet manifest and all sixteen binary file
digests, the frozen CPU result, and the compiled executable
were checked before execution. The signed two-column control
and its outside-amplitude sign mutation ran first, and passed
a separate pre-primary comparison to the CPU records and the
prescribed sign-mutation identity. Only afterward were the
two open-cube primary cases run.

- One cube: 40 intermediate rows, seven input columns,
  72 stored amplitudes, 972 ordered matrix entries.
- Two cubes: 111 intermediate rows, twelve input columns,
  209 stored amplitudes, 3,267 ordered matrix entries.
- Two synthetic controls: 108 entries each.

All 4,239 primary and 216 synthetic entries pass the registered
checks, including the directed N31Ar formulas, all ordered
matrix values and zeros, relative electric weights, and the
two separate truncation modes.

| Desktop CUDA comparison | Maximum absolute error |
|---|---:|
| CUDA versus independent Decimal CPU matrices | 3.549e-14 |
| CUDA versus directed-oracle matrices | 4.076e-14 |
| Full lowest eigenvalue versus directed interval | 4.137e-14 |
| CUDA versus CPU temporal ratios | 5.259e-17 |
| Ratios versus directed intervals | 5.2e-17 |
| Magnetic minus electric identity | 3e-15 |
| Electric minus full return identity | 8.136e-15 |
| Signed synthetic outer products | 1.115e-14 |
| Prescribed sign-mutation difference | 3.023e-15 |
| Matrix asymmetry | 2.3e-16 |

All errors are within the frozen acceptance tolerances.
For illustration, the two-cube lowest full quadratic coefficient
at temporal coupling 11949/5000 is 0.00999617752657, and the
one-cube value is 0.0498537406466. The two-cube coefficient
changes sign between temporal coupling 2.5 (0.00557897167415)
and 3 (-0.0108650303752), whereas the one-cube values remain
positive at every registered temporal point. Both truncated
lowest coefficients are positive at all fixtures. This matches
the preregistered prediction and the independent directed
arithmetic.

The raw device logs, packet controls, TSV matrices, comparison
record and their digests remain preserved with the private run
data. This GPU result and the CPU outer-product comparison are
same-family controls; a separate model family's review of the
complete design and reduction is still necessary. The laptop
GPU was not allocated in this desktop run.

These are finite open-graph quadratic coefficients at zero
spatial coupling. No nonzero-spatial-coupling spectrum, periodic
physical seed, or continuum gap has been inferred.
