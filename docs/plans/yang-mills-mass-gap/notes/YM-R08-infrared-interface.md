# The infrared interface of the construction

**Source-claims from direct inspection of OpenAI-YM-20261028, pin 3456e5e. Kernel-checked for the separate scalar limit lemma named below. Conjectured for the proposed Wilson input.** A spectral exclusion above the entire zero-energy subspace and exponential decay after subtracting the scalar vacuum expectation have different consequences. For phase uniqueness the program needs the latter for the mixed table. To remove the volume extraction it also needs a comparison between volumes.

## What the three units consume and export

Source paths below begin in the pinned submission. The unit names follow Armstrong's outline at daf1db4.

### IV.1. Infinite-volume extraction

| Consumed | Exported |
|---|---|
| The chosen Wilson family `Family.Makes` (`YM/Source/Construction.lean:44`), an input order and the fixed-volume and ordered-tail budgets in `CenterPort` (`YM/Extraction/Center.lean:30`) | `Extraction.crops` (`YM/Extraction/Held.lean:136`) returns a *refined* order, a mixed table S and fixed-volume tables P. `RawLimits` (`YM/Extraction/Lipschitz.lean:156`) records regularity, mesh convergence, volume convergence and ordered integrals. |
| Raw tables, comparison of null-label and projection spaces, and estimates for differences | Derivative-label maps and their descent use `Work.D04.answer` (`YM/Work/D04.lean:212`) and `lifts_model` (`YM/Dash/Inert.lean:71`). |
| Ordered convergence, microscopic reflection positivity, limit symmetries and smoothness; local cutoff budgets for separated points | `Order.realPositive` (`YM/Extraction/Harvest.lean:46`) gives smeared reflection positivity; `Work.D05.answer` (`YM/Work/D05.lean:160`) gives the separated-point short-distance bound. These establish structure and regularity independently of an infrared decay rate. |

### V.1. OS heat flow and phase decomposition

| Consumed | Exported |
|---|---|
| `Table.Hierarchy` (`YM/Euclid/Words.lean:141`), the OS form, positive-time word vectors | `OS.implement` (`YM/OS/Dynamics.lean:63`) builds a chamber; `OS.Semigroup.emerges` (`YM/OS/Core.lean:38`) gives the strong large-time limit onto its ground space. `Semigroup.heat` (`YM/Heat/Lift.lean:108`) gives the spectral heat description. |
| A time-axis chamber and the slab norm estimates; rotational and smooth hierarchy data | `Work.B01.answer` (`YM/Work/B01.lean:50`) constructs bounded slab insertion operators. Their ground-space compressions generate the algebra in `YM/Phase/Mixture.lean:45–55`; `Work.B03.answer` (`YM/Work/B03.lean:405`) supplies its word identities. |
| The oriented hierarchy, a dense sequence in that algebra, and the slab realization | `Ground.resolution` (`YM/Ground/Spectrum.lean:126`) supplies a compact character space. `Resolution.Out` and `Resolution.barycenter` (`YM/Phase/Mixture.lean:79,113`) give a full-support probability, bijective indexing of the characters and the mixed moments. |
| A horizon-dense word family in each chamber, the phase hierarchy and full-support resolution | `Cluster.lifts` (`YM/Phase/Unique.lean:91`) proves uniqueness of the phase vacuum almost everywhere. `Phase.Loom.cleanse` (`YM/Org/Phase.lean:60`) builds the selection. None of these statements says the mixed character space has one point. |

### V.3. Every phase

| Consumed | Exported |
|---|---|
| The constructed family `Final` (`YM/Spec/Closed.lean:64`) with the selection, and the reconstruction data `Almanac` (`YM/EveryPhase/Pack.lean:117,157`) | `reaches` (`YM/EveryPhase/Projection.lean:20`) identifies the OS and reconstructed spaces. `all_characters` (`YM/EveryPhase/Extension.lean:75`) packages every-phase realization, vacuum, bounds, commutant and stress data and tested barycenters. |
| Local word spectral measures, spacetime cone support, localization and finite support of the word tests | `light_bound` (`YM/EveryPhase/Light.lean:221`) bounds the positive-time shell by M u² uniformly in phase for each finite word. `inverse_square` (`YM/EveryPhase/Decay.lean:173`) gives the corresponding large-heat-time decay. |
| Continuity of tested phase data, full support, phase realization and projection identities | `all_plant`, `every` and `boundary_zero_energy` (`YM/EveryPhase/Vacuum.lean:115,146,158`) identify the vacuum projection and its range at every phase. `Barycenter.lean:75` in that directory gives the boundary barycenter for common joint Schwartz tests. |

The precise heat statement is

```lean
theorem inverse_square (h : finite w) : ∃ M : ℝ, 0≤M ∧ ∀ i, ∀ s ≥ (1:ℝ≥0),
    let A := stands (L.actors i).operators w
    let P := (L.actors i).momentum.region zeroE
    let r := inner ℂ A ((bHeat (L.J i) s - P) A)
    0 ≤ r ∧ r ≤ ↑(M*(s:ℝ)⁻¹^2)
```

The source of M is the word norm and positive shell bound in the rest of that proof. The exact Minkowski projection statement is

```lean
lemma all_plant (i) (x : (L.actors i).operators.H) :
    (L.actors i).momentum.region zeroE x =
      inner ℂ (L.actors i).operators.vacuum x • (L.actors i).operators.vacuum
```

Both are statements about phases of the reconstructed family. A uniform M for a given word can coexist with a nonempty positive spectrum accumulating at zero.

## Stronger input, by conclusion

Fix a common positive physical time τ. For a vacuum word vector v let C_v(k)=⟨v,exp(−kτH)v⟩ and b_v=⟨Ω,v⟩. Suppose for a dense family of finite word combinations there is a common q<1 with 0≤C_v(k)−|b_v|²≤K_v qᵏ for all k. The prefactor can depend on the word. The spectral theorem gives strong convergence of the heat to the full ground projection P. Letting k increase yields ‖Pv‖²=|b_v|². Thus P agrees with the rank-one vacuum projection on that dense family and hence everywhere. For any 0<e<−log(q)/τ the positive centered spectral mass at energies in (0,e] is bounded by K_v(q exp(τe))ᵏ. It vanishes. The mixed spectrum has a gap and its ground space is one-dimensional. The unital compressed algebra acting on this ground line consists of scalars; its character space is a singleton.

If the decay estimate instead subtracts ⟨v,Pv⟩, the spectral conclusion still holds, while P may have any rank. R14 describes the separate support transfer to the reconstructed phases, conditional on a vacuum matching. With either strong input the shell estimate and the integration producing inverse-square decay are unnecessary *for the gap conclusion*. The construction of reflection positivity, OS dynamics, tested continuum correlations, analytic continuation and the realization of the chosen fields still matter. The proof of uniqueness of the vacuum in every phase can be bypassed for the unique reconstructed phase only under the scalar-centered mixed estimate.

The rank-one conclusion can already be retained through the finite-box argument. If each finite box has unique vacuum, nonvacuum heat spectrum at most q in the physical time step, and the same vacuum one-point and two-point moments converge in the construction's order, then

    0 ≤ C_v(k)−|b_v|² ≤ qᵏ [C_v(0)−|b_v|²].

Here the zero moment must exist in the same normalization; alternatively use a vector damped by a fixed positive heat time throughout. `YMFormal.centered_vacuum_moment_limit` is **kernel-checked** for passage of the scalar inequality through an arbitrary nontrivial filter, even with varying convergent q and vacuum expectations. Apply the lemma first to the cutoff limit at a fixed volume and then to the volume limit. This requires these specific vacuum moments, while the submitted P1 first supplies periodic Wilson moments on separated tests. The order of limits and the finite-temperature comparison in R14 are essential.

## An interface for future work

The following is a proposed mathematical record. `Test` is a new common class of separated smeared Wilson words large enough to determine the normalized hierarchy; `Word` includes finite complex linear combinations whose reconstructed vectors are dense. All following names are new except the source structures listed above. `HierarchyDetermined` means equality on Test entails equality of all separated distributions in the fixed conventions. `OrderedMatch` denotes convergence along the prescribed cutoff-then-volume limits to the actual OS vacuum expectations, including one-point data, contact treatment and physical time centering.

```text
InfraredInput(Test, Word, finite, mixed):
  physical_time τ > 0
  uniform_rate 0 < q < 1
  common_vectors with dense span in the mixed chamber
  OrderedMatch(finite, mixed, Word, τ)
  finite_centered_heat:
    each finite vacuum and v in Word satisfy the displayed centered estimate
  full_volume_comparison:
    for every test and ε>0, a large-volume cutoff works for all larger pairs
    of physical volumes, with |tested values at the two volumes| < ε
    after the prescribed fixed-volume mesh limits
  HierarchyDetermined(Test)
```

For full-sequence convergence, use the pairwise Cauchy comparison and precompactness on a determining class with common normalization of fields and couplings. For uniqueness across boundary conditions or renormalization choices, the comparison must range over those choices as well. A finite gap on its own gives no such comparison. For an explicit example use the fixed observable algebra M₂⊕M₂ and h=diag(0,1). Alternate the finite Hamiltonian between h⊕(h+2I) and (h+2I)⊕h. The common observable dynamics is unchanged by the central shifts. The unique finite vacuum and its uniform gap coexist with alternating expectations 1 and 0 of the first central projection. Conversely, a constant half-and-half mixture converges along the entire sequence and has a two-point character space. These are logical controls, without identifying this example with a Wilson family.
