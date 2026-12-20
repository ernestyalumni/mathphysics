# YM-SUSY2r supplement — The November operator Ward identity

## Result

**REVIEW accept** the same-sector stress and translation step of SUSY2 §1 for compact smeared field polynomials **on the cyclic word domain** of each November Wightman phase. SUSY1r M1 can be narrowed. The comparator supplies an operator identity in addition to its Euclidean shell identity. The word domain consists of smooth energy vectors and is a graph core at every finite energy-regularity order by the paper argument below. The public statement gives no extension of the unbounded fields to *all* smooth energy vectors and no polynomial operator-norm estimates on energy compressions. Neither a gap nor the remaining bootstrap inputs follow.

## Labels

**Source-claims** for the pinned November Lean results. **Proved on paper conditional on those statements** for the translation specialization and smooth core below. This responds to YM-SUSY1r M1 at `a13627edb` and YM-SUSY2 at `e29f61d1e`. It is a source reading, with no new kernel run.

## Evidence

All source paths are relative to `LEAN2/lean` at `c1bb5a5566b2bad9d593980d470439f815895317` in the plan's SOURCES. The relevant top-level proof is the Solution file.

### 1. Issued hierarchy and producer

* `YangMills/Existence.lean:18–46`, `Wilson.ContinuumLimit` and `Construction.Realizes`, put `reconstruction`, `vacuumSectors`, `ward` and `ope` on one hierarchy for each selected refinement of a strictly increasing volume sequence. The smeared and pointwise native returns there use the unselected reading `none`. `YangMills/StressTensor.lean:28–49,59–91` gives the Euclidean shell flux identities for `none` and every character at separated configurations. That field of the record alone would not answer M1.
* `Comparators/Existence/Solution.lean:27–43,57–74`, `YangMills.jointExistence`, takes the gauge group and simplicity. It chooses a funded run at penalty one before refining each request. `YM/Independent/ConstructionRun.lean:14–31` provides the funding. `YM/R2I/Campaign/Accepted.lean:113–151` gives `Broad.refine` via `fromFunded`, obtaining the almanac and `EveryPhase.Completed` from `EveryPhase.all_characters F` at line 142. Thus `reconstructed` is a producer output at Solution line 42. A user of `phases` in isolation must supply that proof. A user of `jointExistence` need not.
* `Solution/PhaseReconstruction.lean:422–445,477–490`, `IssuedExistencePhase.VacuumReconstruction.phases`, uses that completion for the source, and `WilsonProof.PhaseAwards.continuedStress Q L` for the operator stress law. The latter is a proved field of the record. `YangMills/WilsonProof/PhaseAwards.lean:27–63` obtains the law from `YM.EveryPhase.Stress.force` and calls `award.commutator` at line 63. `YM/EveryPhase/Implement.lean:56–78,80–116` defines `Generates` and `Derives`, invokes `local_action` at line 112 and supplies both the commutator and its Leibniz extension to finite polynomial words.
* `YangMills/VacuumReconstruction.lean:35–64,92–119,129–149` ties the Wick-adjusted grade-four tensor to the local fields of every phase using `Phases.continuedStress` and `Phases.source`. Its smeared fields obey symmetry, Lorentz covariance, conservation and the adjoint relation. `selectedTheory` identifies the chosen character's theory with the published one. `PhaseSource.euclidean`, `boundary` and `tensor` tie the same character's ordered continuation to its vacuum functional. The unselected mixture does not acquire a unique vacuum by this argument.

### 2. Translation charge

In `YangMills/VacuumReconstruction.lean:65–87`, `ContinuedStress.implements`, take the constant identity Lorentz curve, matrix derivative zero and translation vector \(t\). The label path has constant image by the identity coordinates and W2. Since `Hierarchy.Reconstructed.injective` holds at each grade, the path itself is constant and its derivative is zero. `Reconstructed.covers` supplies a grade representative for every label, in every phase with those shared labels (`YangMills/CorrelationHierarchy.lean:117–123`).

Use compact real time smear \(f\) of integral one and compact spatial smear \(c\) equal to one on an open ball. At times in the closed support of \(f\), **every** point outside that ball must be spacelike to every point of the common compact insertion set \(X\). Take strict clearance. In the time-last convention, for a smear \(m\) supported in \(X\), this gives
\[
 Q=\sum_b T_{0b}(t_b\,c f),\qquad
 i[Q,\Phi_v(m)] = \Phi_v\!\left(-\sum_a t_a\partial_a m\right).
\]
Here \(0\) denotes the time axis and \(t_a\) the coordinate used in the source's affine velocity. The sign matches the pullback \(m(x-t)\). This is equality of linear endomorphisms on the invariant domain. One charge works for a finite list by taking the union of supports. Multiplication and addition give the sum of derivatives on each word. The commutator is local in this sense, without taking an infinite-volume charge limit or identifying an unbounded generator on its maximal domain.

`YangMills/Wightman.lean:62–114,177–204,213–277` supplies the common domain, adjoints, covariance, spectrum, unique invariant vacuum per phase and locality. Thus the charge manipulation uses the same stress and cyclic fields. The radial cutoff left after the SUSY2 integration by parts can be replaced in the commutator by the product cutoff of the source. Choose the spatial plateau radius \(3R/2\). On \(|x^0|\le R\), \(|\mathbf x|<3R/2\) the Euclidean radius is below \(2R\), and the rest of the difference support is spacelike to fixed \(X\) for large \(R\). W3 kills that difference against each field of the word. Real stress smears are symmetric there. Essential self-adjointness is a distinct issue.

### 3. Smooth core and its limitation

Write \(\mathcal D\) for the span of finite Schwartz-smeared words on the vacuum. W1 identifies it with the common dense domain. For fixed labels the vector-valued word map is jointly continuous multilinear in its test functions. Indeed its squared norm is the \(2n\)-point vacuum functional on the reversed conjugate adjoint word followed by the original word. The tensor product of the tests is continuous into joint Schwartz space by the product seminorm estimates. Apply the continuous `PhaseSource.surface` and `tensor` at `YangMills/VacuumReconstruction.lean:106–109,129–136` and `Hierarchy.tensorTest` at `YangMills/CorrelationHierarchy.lean:112–115`. This proves continuity at zero and hence joint continuity by multilinearity. Compact tests approximate Schwartz tests by smooth cutoffs, so compact words already span a dense subspace.

Translation covariance, trivial translation of labels and vacuum invariance make each word orbit the same map on translated tests. Those translations are smooth in Schwartz topology. Consequently \(\mathcal D\subset\bigcap_j\mathrm{Dom}(1+H)^j\), and time derivatives stay in the word domain. Even compact words span a core for each power. For a vector in its domain, convolution in time by a compact smooth approximate identity converges in graph norm by strong continuity. Each fixed convolution maps Hilbert norm to graph norm boundedly by integration by parts in time. Approximate its input in Hilbert norm by finite compact words, then the convolution on each word by finite sums of translated words in graph norm. This proves the core assertion.

None of this bounds field actions on vectors of bounded energy uniformly over word length, test complexity or unit inputs. The public `PhaseSource.sliceGrowth` at lines 119–124 controls a vacuum tube for fixed labels and order. It supplies no operator estimate here on \(P_E D P_E\), its derivatives or arbitrarily small energy transfers. Graph density alone does not extend a field continuously to Xu's \(\mathcal D_\infty\).

## Not done / not checked

No Lean execution, full dependency proof audit, smooth-domain field extension, polynomial compression bound, soft rate or vacuum-to-operator lift. No identification of a unique character or proof for the unselected cyclic mixture.

## Resume here

Use the finite charge on compact products in each phase. Identify the additional graph-norm or energy-compression control needed to pass from these word identities to the all-state bootstrap.
