# YM-N24C3 exterior-relative synthetic result

Proof e8b3c23cc; source and control registration e3cd8de6f. One registered bounded CPU process returned status zero. The outputs consist of exact rational intervals and direct small matrix identities. No physical model tensor was contracted.

| Synthetic fixture | Direct exterior-relative gap interval (rounded outward) | Previous direct ordered certificate |
|---|---:|---|
| One vacuum-biased step, a=2^-40 | [27.72197715, 27.72784226] | unresolved |
| Two vacuum-biased steps, a=2^-400 | [277.25300711, 277.26180478] | unresolved |
| Erased second state | unresolved | unresolved |
| Two nonsymmetric 3-state factors | [0.66126176, 0.72489809] | not the test target |

Both weak-mode cases pass the registered interval width <0.01 and contain the exact -log(a). The vacuum and exterior relative residual upper bounds both equal 1/1023 in their exact diagonal examples. The relative-root enclosure preserves positive lower bounds even for a=2^-400. The erased state has zero factor exterior norm and is properly rejected. The nonsymmetric case checks exterior multiplicativity at every step and contains its exact original log(2).

The width-two double-copy marked MPO checks 256 direct physical matrix entries for swap commutation per mark, and all 36 elements of the restricted exterior residual against the direct exterior difference. All agree exactly. At moment orders 1, 2, and 4 the Minkowski enclosure ratios relative to the exact moments are approximately 1.32948, 2.31300 and 8.06769. This quantifies a possible accuracy cost of summing marked norms. It is useful for a bounded robust enclosure when direct cancellation makes subtraction unsuitable, but no general improvement in every parameter is claimed.

Reproduce with `python3 -B exterior_controls.py` in this evidence directory. The output seal is in exterior-controls.sha256. The helper `exterior_relative.py` reads already certified moment intervals. Source and all controls are same-family exact validation, pending independent review and the actual physical tensor tests.
