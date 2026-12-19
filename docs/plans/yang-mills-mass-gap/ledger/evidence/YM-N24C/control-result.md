# YM-N24C synthetic certificate controls

Source/predictions frozen at 90278d4fe and strengthened before execution at d79bef951. The small single-CPU rational computation returned status zero. No physical tensor entries were used. The exact output SHA-256 appears in controls.sha256.

The helper accepts rational intervals of full and sector moments, computes directed dyadic roots using integer powers, and bounds the logarithm by binary range reduction and an explicit positive power-series tail. The log bounds accumulate by exact rational arithmetic. It rejects negative/inverted moment intervals, floating-point endpoints, and incompatible moment bounds. Missing lower excitation bounds or inadequate relative accuracy are returned unresolved. The purity cost and normalized trace-distance estimates are independent of overall positive normalizations between levels. In contrast, an absolute partition log needs accumulated scale factors as in equation (7).

All four prespecified matrix fixtures and the root/log controls pass. The reported trace-distance quantity bounds the **trace norm**, without a factor of one half.

| Synthetic fixture | Original gap interval (rounded) | Purity cost enclosure (rounded) | Trace norm bound |
|---|---:|---:|---:|
| Exact factor, log(2), three squarings | 0.69314718 | 0.007782022 | 0 |
| Exact degenerate identity, two squarings | [0, 0.01083043] | log(2) | 0 |
| Odd level erased, size 2 | unresolved | [0, 0.000122071] | 0.000061036 |
| Noncommuting nonsymmetric perturbation, twice | [0.65054182, 0.73648924] | [0, 0.30789555] | 0.09776132 |

The erased odd fixture has a vacuum relative-error upper bound 1/65536 and a small thermal trace norm bound but zero factor norm in the excitation sector. Its unresolved spectral decision is essential. The noncommuting case changes the factor by unequal signed off-diagonal entries at each step. Direct exact 2x2 reference matrix powers verify the squared trace-distance upper bound and the reference log-gap/purity intervals. Its incorrect-adjoint mutation also distinguishes the ordinary square from the positive paired square.

The identity fixture gives a nontrivial upper interval width because the finite-order moment upper bound includes the twofold degeneracy. This is expected and should not be interpreted as spectral splitting. The bounds are conservative rather than sharp numerical diagonalizations.

Reproduce from this evidence directory using `python3 -B control.py`; the command prints the complete rational intervals. This is a same-family synthetic arithmetic test. The physical weekend producer still requires an independently frozen family reader and rigorous moment input intervals.
