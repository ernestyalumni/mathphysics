# YM-R496 finite Maxwell path checks

The registered core and held-out sizes all passed. Both CUDA
streams agree byte for byte in each batch. The separately
generated CPU reader agrees within the registered absolute
tolerance \(2\cdot10^{-8}\) on both sums. The largest core
difference is \(4.81\cdot10^{-11}\). The held-out difference
is \(2.751\cdot10^{-9}\) and occurs in the averaged variance.

| Loop size | Torus side | Single-loop normalized variance | Full-average normalized variance on GPU |
| --- | --- | --- | --- |
| 2 | 8 | 1.36711344466568 | 0.498046875 |
| 4 | 16 | 3.25927983163642 | 0.498046875 |
| 8 | 32 | 7.16565361953914 | 0.498046875 |
| 16 | 64 | 15.1131914221057 | 0.498046875 |
| 32 | 128 | 31.1476585350457 | 0.498046875 |
| 64 | 256 | 63.3568022441910 | 0.498046875 |

At \(L=64\) the CPU reader gives \(0.4980468722496904\)
for the full average and \(63.3568022443389\) for the single
loop. The held-out exact value \(255/512\) was obtained
analytically and registered at `5ba364ee`. The difference
from the CPU result is within its registration. These are
floating-point evaluations of finite momentum sums. The
analytic identity supplies the exact average.

A sparse random average of real thin-loop angles still
incurs a perimeter variance divided by the number of paths.
The deterministic transverse average behaves differently.
This test concerns the noncompact Gaussian Maxwell control
and supplies no non-Abelian Wilson spectral bound.
