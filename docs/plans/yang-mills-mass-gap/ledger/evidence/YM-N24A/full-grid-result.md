# YM-N24A registered full grid completed

## Result

All 32 registered command cases at beta in {0.1, 0.3, 0.8, 1.2},
ell in {1,2}, and cap in {8,16,24,full} pass the frozen producer
and arithmetic comparison gates. The first two pilots reported in
544aff8ff were followed by all 30 remaining command cases.
There are 120 completed symmetry-resolved merges and eight
registered omitted full-rank ell=2 alternate-axis cycles (two
directions at each beta), as specified before data. Ell=1's
cap16, cap24 and full commands all saturate the 16-dimensional
paired leg; these aliases were nevertheless executed.
No new cap, temperature, gate, or numerical parameters were added.

The producer and independent CPU arithmetic comparison are from
Codex-named branches. This is same-model-family development
calibration with distinct arithmetic methods, pending an
independent-family review; the evidence does not establish
O(3) or four-dimensional Yang–Mills continuum convergence.

## Aggregate gates and resource bounds

The same explicit RTX3060 UUID and CUDA_DEVICE_ORDER=PCI_BUS_ID
were used for all successful commands. The earlier unsuccessful
numeric-device-index preflight is separately recorded in the
first-pilot report. No source or decision rule changed before
the successful runs.

| Quantity | Result |
|---|---:|
| Passing command cases | 32 |
| Completed symmetry-resolved merges | 120 |
| Arithmetic comparison checks | 9936 |
| Explicitly registered skipped cycles | 8 |
| Maximum error divided by its comparison tolerance | \(5.857\times10^{-4}\) |
| Maximum allocation plan (bytes) | 133594272 |
| Maximum producer host RSS (KiB) | 444328 |
| Sum of producer wall times (s) | 15.19 |
| Sum of comparator wall times (s) | 7.78 |

The maximum reported scaled comparison error is far below 1.
All frozen comparison gates passed with zero exact failures.

Producer maxima over all merges:

| Control | Maximum error |
|---|---:|
| Coupling orthogonality | \(4.429\times10^{-16}\) |
| Gram invariant reconstruction | \(6.727\times10^{-16}\) |
| Off-block reconstruction | \(5.373\times10^{-16}\) |
| Magnetic entries | \(4.136\times10^{-16}\) |
| Multiplicity spectrum | \(5.392\times10^{-16}\) |
| Selected isometry orthogonality | \(9.100\times10^{-16}\) |
| Projector residual | \(4.270\times10^{-16}\) |
| Rotated multiplicity reconstruction | \(6.727\times10^{-16}\) |
| Rotated spectrum | \(4.296\times10^{-16}\) |

There are 56 full-rank tensor reconstruction checks with maximum
error \(1.030\times10^{-15}\). The smallest deliberate wrong
right-transpose error exceeds 0.11159. The minimum deliberate
multiplet-splitting residual exceeds 0.81649 and the smallest
missing-magnetic-weight control exceeds 0.004418. Thus these
negative controls are resolved throughout the tested grid.

Full-rank partition ratios differ from one by at most
\(1.777\times10^{-15}\) at 2x2 and \(3.664\times10^{-15}\)
at 2x4. Compressed cases allow changes in the partition
values and were compared to their independent direct tensor
contractions. The smallest retained partition ratios on the
compressed grid are approximately 0.74302 (2x2) and 0.65978
(2x4). For example beta=1.2, ell=2, cap8 retains about 0.77581
of the first Gram weight and 0.91822 of the subsequent alternating
Gram weight, in both orientations. These finite-grid compression
diagnostics provide a comparison of retained weights with actual
partition values, without a claimed physical spectral edge.

## Receipts and scope

The companion grid-receipts.csv lists each command's producer and
comparison raw output digest, its merger/skip counts and its
comparison count. Its SHA-256 is
c326365b4146c9a5252781bc046fe424040af1070f51a68db9c4538697159730.
Raw arrays, stderr and measured timings remain in scratch.
The entire registered ladder passed and the desktop GPU claim
was released. No additional device job is held by this producer.

An independently reviewed finite tensor compression test on
the larger O(3) caps and eventual wider strips, or the actual
4D SU(2) character/intertwiner contraction, is a separate
research step. No physical Yang–Mills mass-gap proof follows
from the O(3) control results.
