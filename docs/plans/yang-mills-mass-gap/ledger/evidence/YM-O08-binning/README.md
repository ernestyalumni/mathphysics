# Finite-strip Wilson identities for the R65 review

The finite-volume calculation uses R37’s rectangular `stripEnergy` and product Haar measure. The transverse side stays fixed when the temporal period doubles. Write $h=k+1$ for the number of steps in one slab, `μ = trans n G a` for slice Haar measure, and $A_h(x,y)$ for the pinned `testB` with the constant observable 1. The Lean namespace below is `YM.BinningReview`. [R37 strip definition](../YM-R37/Rectangular.lean) · [R65 partition inequality](../YM-R65/MeasuredBins.lean)

| Truth label | Accepted declaration | Content |
|---|---|---|
| **kernel-checked** | `cut_preserving`, `weighted_slabs` | For $b$ blocks of $h$ steps and any bounded measurable complex function of the marked slices, the original strip integral equals the Haar integral of that function times the cyclic product of the $b$ slab kernels. |
| **kernel-checked** | `block_value`, `slab_nonneg`, `slab_cont`, `slab_symm` | The constant-observable kernel is real, nonnegative, continuous, and symmetric. |
| **kernel-checked** | `two_slab`, `two_partition`, `two_bin_mass`, `unweighted_partition` | At time period $2h$, the unnormalized joint mass of opposite slice bins $S,T$ is exactly $\int_{S\times T} A_h(x,y)^2\,d\mu(x)d\mu(y)$. Any measurable bins qualify, including bins with boundaries of positive Haar measure. Constant weight recovers the original R37 partition. |
| **kernel-checked** | `four_partition`, `wilson_bin_upper` | The $4h$-step strip partition is R65’s quartic Haar integral. R65 therefore gives an upper bound for that partition in terms of the original $2h$-step unnormalized bin masses for any two finite measurable partitions. |
| **kernel-checked** | `strip_pos`, `strip_purity_upper` | The original rectangular strip partition is strictly positive at every spatial side. Dividing by its square gives the normalized inequality below. |
| **kernel-checked** | `full_chart_volume`, `full_chart_energy`, `full_weighted`, `full_partition` | R55’s full-link cut preserves product Haar measure and the Wilson action pointwise in R37 strip coordinates whenever the three transverse sides agree. Bounded measurable endpoint weights pull through this cut. |
| **kernel-checked** | `r49_marked_times`, `r49_full_two_slab`, `r49_full_bin_mass` | On the R49 rectangle, the marked full-link slices are at times $0$ and $h$. Their bounded Borel test integral and unnormalized bin masses equal the two-slab square-kernel expressions above. |

The displayed full-link inequality is a composition of checked declarations.
Use `strip_purity_upper` for the normalized strip inequality, `full_partition`
at each of the two periods for the partition factors, and `two_bin_mass`
and `r49_full_bin_mass` for the unnormalized joint masses on the R49 box.
For the nine winding labels the latter equality is `full_winding_bin_mass`.
Divide those masses by the positive $2h$ partition before taking square roots.

Write $Z_{s,t}$ for the partition function at transverse side $s$, time period $t$, and fixed coupling. For the normalized joint bin probabilities $p_{ij}$ at time period $2h$, the composition reads

$$
\frac{Z_{s,4h}}{Z_{s,2h}^2}
\;\le\;
\sum_{i,l}\left(\sum_j \sqrt{p_{ij}}\sqrt{p_{lj}}\right)^2 .
$$

The normalized inequality holds for every transverse side $s$ allowed by the original gauge lattice. R49 measures a torus of time period $n$ and transverse side $2n$, so its application uses $2h=n$ and $s=2n=4h$. The doubled-time numerator keeps $s$ fixed. R65 permits arbitrary finite measurable partitions at the two marked slices.

The full-link identities use R55’s original link and plaquette definitions. The coordinate change preserves the action for each configuration and transports product Haar measure. [Full-link cut and weighted identities](FullLinkSlices.lean) · [R55 axis cut](../YM-R55/AxisCut.lean) · [R55 action decomposition](../YM-R55/AxisEnergy.lean)

## The three R61 winding signs

**Kernel-checked.** In `YM.BinningReview.Winding`, `site_next` identifies successive sites with the positive periodic neighbor. `walk` starts at the identity and multiplies each next link on the right. For each direction, `total` sums one real half trace per base site on the coordinate-zero plane over the other two spatial coordinates. The matrix interface uses the original gauge’s defining representation.

**Source correspondence.** For time axis 3, the three directions in `Flat a` correspond to Rust spatial axes 0, 1, and 2. In the defining two-dimensional $SU(2)$ representation, the real half trace is the scalar quaternion component used by the observer. The Rust source specifies its multiplication convention and retrieves this component after each full winding loop. [Lean construction](WindingBins.lean) · [R61 observer, lines 10–35](../YM-R61/observer.rs#L10-L35) · [Quaternion convention and multiplication, lines 1–32](../../../../../../Rust/lattice-gauge/src/su2.rs#L1-L32) · [Positive periodic neighbor, lines 81–90](../../../../../../Rust/lattice-gauge/src/torus.rs#L81-L90)

**Kernel-checked.** `total_cont` gives continuity of each exact-real total. `bin_count`, `bin_measurable`, `bins_disjoint`, and `bins_cover` give a Borel partition with eight sign-pattern labels and one tie label. Any exactly zero directional total selects the tie label. `full_winding_bin_mass` identifies every pair of these bin masses with its square-kernel integral, including pairs involving ties. Under the explicit hypothesis $G.\mathrm{mat}(z)=-I$, multiplying direction-$d$ links by $z$ on the zero plane negates its total and preserves the other two. `outcome_flip` toggles that bit on every nontied slice and preserves the tie outcome. [Binning and flip proofs](WindingBins.lean) · [R61 plane flip, lines 39–45](../YM-R61/observer.rs#L39-L45)

R61 accumulates the XOR of the two labels when both are present, and counts tied pairs separately. Its eight reported counts therefore require a further identification with the unconditional equilibrium table. For defining $SU(2)$, the Gibbs-law argument on paper is as follows. Left multiplication by the center element on the plane preserves product Haar. A plaquette contains either zero or two flipped links with opposite orientations, so its action is preserved. The same flip acts on both marked slices. The exact equilibrium tie law is addressed in the [source and archive audit](../../../notes/YM-O08-winding-recovery.md). A proof relating the ordered matrix products to the Rust floating-point results, including signs near zero, also remains open. Inferring equilibrium masses from sampled chains requires equilibration and uncertainty analysis. The purity inequality provides an upper bound. The physical seed requires a uniform lower bound along the regulator sequence. [R61 counting rule, lines 83–96](../YM-R61/observer.rs#L83-L96) · [R49 winding-sign test](../../../notes/YM-R49-winding-seed-falsifier.md)

## Reproduce

From the Yang–Mills plan directory, with the original project built at `3456e5e75cf8d4cd558955a5c7638fba2d68f464` and the local image `ym-lean:4.32.0`, run

```sh
python3 -B ledger/evidence/YM-O08-binning/verify.py /path/to/built-pinned-checkout
```

The verifier recompiles the cited evidence in dependency order using a single offline, read-only Docker container. It checks the names and axiom lists against the same rules as R42. The transcript is in [lean-audit.txt](lean-audit.txt).
