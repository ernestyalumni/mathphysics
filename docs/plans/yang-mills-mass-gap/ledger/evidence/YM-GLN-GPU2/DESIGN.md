# YM-GLN-GPU2 noncollapsed electric Gauss control

Use the periodic 2^3 lattice of R428c C2: 24 distinct positive
links, zero magnetic coupling, beta=2.3898, spin cap K=6 and
periods h=4,6,8,12. Compare Haar and one squared arithmetic
walk per transfer, using the immutable GPU1 matrix archive.
At each site multiply the Haar quadrature weights by the
polynomial sum through l=6K of chi_l Tr(M_l^(2h)) for the
arithmetic branch. Use 6K+1 Chebyshev-U nodes, all eight
center twists and the same two-square-layer GPU FP64 contraction.

Predictions before execution:
- Haar plus factorial omitted-spin tail is compatible with the
  archived C2 full trace at each h.
- Each flux arithmetic excess >=-2e-10. The total excess is bounded
  by (5/9)^h times the raw electric trace plus 2e-10. Strictly
  positive total retained excess at h=4 must exceed 1e-8.
- Haar and arithmetic purity have opposite pass/fail decisions
  between h=4 and h=6 at K=1/45. Verify inversion of all eight
  twists. Intentionally deleting single-x flux must fail total
  conservation at h=4.

Serial RTX 3060, under 128 MiB private allocation, no random input
or threshold changes after running. Separate FP64 evidence from
analytic tail bounds. Require separate model-family reduction before
reliance. No spatial magnetic action or physical-scale claim.
