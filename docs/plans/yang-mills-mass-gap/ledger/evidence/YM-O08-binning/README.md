# Finite-strip Wilson identities for the R65 review

The finite-volume calculation uses R37’s rectangular `stripEnergy` and product Haar measure. The transverse side stays fixed when the temporal period doubles. Write $h=k+1$ for the number of steps in one slab, `μ = trans n G a` for slice Haar measure, and $A_h(x,y)$ for the pinned `testB` with the constant observable 1. The Lean namespace below is `YM.BinningReview`. [R37 strip definition](../YM-R37/Rectangular.lean) · [R65 partition inequality](../YM-R65/MeasuredBins.lean)

| Truth label | Accepted declaration | Content |
|---|---|---|
| **kernel-checked** | `cut_preserving`, `weighted_slabs` | For $b$ blocks of $h$ steps and any bounded measurable complex function of the marked slices, the original strip integral equals the Haar integral of that function times the cyclic product of the $b$ slab kernels. |
| **kernel-checked** | `block_value`, `slab_nonneg`, `slab_cont`, `slab_symm` | The constant-observable kernel is real, nonnegative, continuous, and symmetric. |
| **kernel-checked** | `two_slab`, `two_partition`, `two_bin_mass`, `unweighted_partition` | At time period $2h$, the unnormalized joint mass of opposite slice bins $S,T$ is exactly $\int_{S\times T} A_h(x,y)^2\,d\mu(x)d\mu(y)$. Any measurable bins qualify, including bins with boundaries of positive Haar measure. Constant weight recovers the original R37 partition. |
| **kernel-checked** | `four_partition`, `wilson_bin_upper` | The $4h$-step strip partition is R65’s quartic Haar integral. R65 therefore gives an upper bound for that partition in terms of the original $2h$-step unnormalized bin masses for any two finite measurable partitions. |
| **kernel-checked** | `strip_pos`, `strip_purity_upper` | The original rectangular strip partition is strictly positive at every spatial side. Dividing by its square gives the normalized inequality below. |

Write $Z_{s,t}$ for the partition function at transverse side $s$, time period $t$, and fixed coupling. For the normalized joint bin probabilities $p_{ij}$ at time period $2h$, the last result reads

$$
\frac{Z_{s,4h}}{Z_{s,2h}^2}
\;\le\;
\sum_{i,l}\left(\sum_j \sqrt{p_{ij}}\sqrt{p_{lj}}\right)^2 .
$$

The normalized inequality holds for every transverse side $s$ allowed by the original gauge lattice. R49 measures a torus of time period $n$ and transverse side $2n$, so its application uses $2h=n$ and $s=2n=4h$. The doubled-time numerator keeps $s$ fixed. R65 permits arbitrary finite measurable partitions at the two marked slices.

The observable uses R37’s original transverse slice and temporal thread coordinates. The proof relates these strip integrals directly. Comparing a separate full-link configuration representation to these coordinates requires its measure-preserving dictionary. For the R49 winding-sign falsifier, the outstanding steps are to identify the implemented observable, verify its tie rule, and prove that the center action preserves the law and interchanges the intended bins. Inferring the true table from a sampled chain separately requires equilibration and uncertainty analysis. The inequality bounds purity from above. The physical seed needs a uniform lower bound along the regulator sequence. [R49 winding-sign test](../../../notes/YM-R49-winding-seed-falsifier.md)

## Reproduce

From the Yang–Mills plan directory, with the original project built at `3456e5e75cf8d4cd558955a5c7638fba2d68f464` and the local image `ym-lean:4.32.0`, run

```sh
python3 -B ledger/evidence/YM-O08-binning/verify.py /path/to/built-pinned-checkout
```

The verifier recompiles the cited evidence in dependency order using a single offline, read-only Docker container. It checks the names and axiom lists against the same rules as R30. The transcript is in [lean-audit.txt](lean-audit.txt).
