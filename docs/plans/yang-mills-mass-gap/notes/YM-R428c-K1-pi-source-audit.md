# YM-R428c K1. Independent source audit of the fixed-mesh rotor gap

## Result

The independent Opus 5.5 source audit accepts both bounds in the logarithmic rotor derivation at commit 101f71bf. A separate Codex derivation reached the same verdict. The result concerns the continuous-time SU(2) Hamiltonian at fixed spatial mesh on even periodic cubes with side at least four. It estimates the complete gauge-invariant gap in that geometry.

## Labels

**Cross-family reviewed** for the source proof. The review used algebra and explicit hand controls. It did not rerun the arithmetic records or claim a kernel proof.

## Evidence

1. The cubic spatial symmetry subgroup acts transitively on unoriented bonds. Its action preserves or interchanges the bipartite colors globally. The latter uses a whole transpose and unitary changes of basis, which preserve the trace norm of each Fourier block. No invariance under a partial transpose is required.
2. Averaging the left and right vertex actions gives separate gauge-invariant singular vectors. On one link their marginals are maximally mixed by irreducibility. Summing all output blocks with one prescribed fused spin gives the required normalized dimension weight. The Casimir mean-square calculation gives the coefficient \(2/3\), with the fundamental pair evaluated separately.
3. At second order the repeated-face terms give \(1/8\) per link and shared-edge terms give at most one. These give \(9/8\) and the discriminant \(1-\frac83w+\frac5{18}w^2\). The resulting power series converges up to the first discriminant root.
4. Finite-volume regularity follows from the weighted Fourier trace norm and standard elliptic bootstrapping for the smooth eigenfunctions. The positive exponential is the simple ground state by its Dirichlet form. Removing the Haar mean after division preserves the projected excitation equation. The lowest nonconstant physical block costs six, including possible winding degeneracy at \(L=4\).
5. A control for the invariance hypothesis takes two fundamental link vectors with polarizations \(\uparrow\) and \(\downarrow\). Their product has singlet and triplet weights \(1/2,1/2\), so the averaged absolute Casimir is two, exceeding the physical bound \(3/2\) if the marginal assumption is dropped. Separately, a three-link Polyakov loop at \(L=3\) costs \(9/2\), below six. Both controls lie outside the stated hypotheses.
6. The external audit receipt has SHA-256 \(7636f28c175667456f3b8fabcfde6542590f073e279192d34108eaffeb19fad7\). It independently reconstructs the unrefined contraction, the refined majorant, the orientation control and the all-sector spectral comparison.

## Not done / not checked

This review does not establish the finite Wilson time-step estimate, any infinite-volume path uniqueness or a spatial continuum mass gap. The earlier numerical records were not rerun by the two source auditors.
