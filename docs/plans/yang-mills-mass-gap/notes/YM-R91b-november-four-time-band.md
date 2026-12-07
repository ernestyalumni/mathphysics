# YM-R91b. Four local time translates control the November momentum band

## Result

In an actual November Osterwalder–Schrader chamber, there is a conditional route from four Euclidean correlation values to the joint energy–momentum projection of its attached Minkowski theory. Any fixed delay d≥0 and time increment t>0 are allowed. Write C_z(u) for the real correlation of a finite complex combination z of future words with its translate by u. If there is a common 0≤q<1 such that every z satisfies

    0 ≤ q C_z(d) − (2q+1) C_z(d+t) + (q+2) C_z(d+2t) − C_z(d+3t),

then the band 0<p₀≤b has zero projection for every b satisfying q<exp(−tb). For 0<q<1 this includes every positive b<−log(q)/t. The estimate holds above the entire fixed space, including when it has dimension greater than one. The word inequality on the tuned theory is the open premise.

## Labels

**Kernel-checked** for the two implications `YM.EveryPhase.four_time_chamber_band` and `YM.EveryPhase.four_time_attached_band`, the fourteen chamber declarations in the kernel log, and the reused ten R91 declarations. The hypotheses of the attached implication include the November `Attachment` and `FieldCore` for the same chamber and Minkowski theory. **Inconclusive** for the uniform input in a constructed four-dimensional Wilson law. No numerical ensemble supplies all the required future-word inequalities.

## Evidence

The source is OpenAI-YM-20261104 at c1bb5a5566b2bad9d593980d470439f815895317. `lean/YM/OS/Flow.lean:18` gives the linear combination of translated plants, and lines 94–106 specify the bounded, self-adjoint strongly continuous time semigroup. `lean/YM/OS/Dynamics.lean:57–61` identifies the actual chamber and its action on plants. `lean/YM/OS/Core.lean:14–38` supplies the joint fixed subspace, time symmetry and the native strong large-time limit onto this subspace. `lean/YM/EveryPhase/Projection.lean:44` gives the Laplace identity for the joint momentum measure, and line 77 identifies its zero-energy projection. The earlier local `ledger/evidence/YM-R26/BoundaryGap.lean` supplies the energy-band definition and the positive-energy integral comparison. The new comparison only needs contraction on the range of a strictly positive band.

1. `translated_stems` identifies the chamber correlation with the finite sum of source word translates. The R91 cubic applied to the one-step operator X has exactly the stated four coefficients. The GNS stems are dense. Positive time shifts of the stems are dense as well: if E(s)v=0, self-adjointness and the semigroup law give E(s/2)v=0. Iterating and using strong continuity at zero gives v=0. Self-adjointness then identifies the orthogonal complement of the range with the zero kernel. This handles any prescribed initial delay without an extra independence or invertibility assumption.
2. The common four-time bound therefore excludes all x>q in the real spectrum of E(t), except x=1. Positivity of E(t) follows from E(t)=E(t/2)*E(t/2), with the first factor adjointed. On the remaining spectrum |xⁿ−xⁿ⁺ᵏ|≤qⁿ. Passing to the native strong limit as k grows gives the quantitative operator estimate, for all v and all r≥0,

       ‖E(r+nt)v − P_ground v‖ ≤ qⁿ ‖v‖.

3. A vector projected onto 0<p₀≤b has zero ground projection. The Boltzmann integral on that vector is at least exp(−tb) times its squared norm and at most q times its squared norm, forcing the vector to vanish. The source attachment intertwines the two joint projections through an isometry. This last step concerns the actual Minkowski projection, so there is no identification of a continuum Hamiltonian from fitted lattice eigenvalues.

From `ledger/evidence/YM-R91b`, run `bash check.sh "$PACKAGES" "$NOVEMBER_REPLAY"`, using the compiled Lake packages for Lean 4.32.0 and the audited November YM-O10 replay with its lib and chain directories. The checker builds the R91 basis and both new modules from source in a one-core network-disabled container, with read-only input mounts. `kernel.txt` lists each printed declaration. Each new declaration depends only on propext, Classical.choice and Quot.sound.

## Not done / not checked

The result is conditional on the displayed inequality for all finite complex combinations of actual future words of the same chamber. Matching finite periodic Wilson correlations to that chamber on the tuned sequence remains an analytic input. A single test vector or a finite collection could omit spectral components. The exclusion includes the upper endpoint for b strictly below the derived threshold. Ground-space dimension, uniqueness between continuum limits, and a proof of the Wilson inequality at any physical t remain open here.
