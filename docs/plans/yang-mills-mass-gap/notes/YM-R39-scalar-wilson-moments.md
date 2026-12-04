# Wilson vacuum amplitudes and shifted pairs on common finite matrices

**Kernel-checked in the pinned source project.** Fix two original smooth positive-time Wilson test words f and g and an integer physical shift s≥0. Choose a sufficiently large common physical width d and a positive tolerance. On eventually late volumes and then eventually fine meshes, there are original slab representatives D and E of width d times the mesh denominator. For each admitted pair, the pinned common quadrature sequence eventually approximates all four continuum values within that tolerance. At a fixed finite regulator, the inner quadrature limit is that regulator’s own Wilson moment. [Precise quantifiers](../ledger/evidence/YM-R39/Joined.lean) · [59-declaration source replay](../ledger/evidence/YM-R39/verify.py).

| Normalized finite trace | Original limiting value |
|---|---|
| One D insertion | Vacuum amplitude of f |
| One E insertion | Vacuum amplitude of g |
| D* and E at zero separation | Smeared Gram entry of f and g |
| D* and E at s physical units | Smeared Gram entry of f and the translated g |

To derive the amplitudes, integrate the very finite sum defining the original stem. Each summand contributes its calibrated complex coefficient times the original Wilson numeric moment. The resulting sum is the Riemann functional for the pinned table, whose ordered limit is the integral of the test against its heterogeneous word expectation. For a pair, the original reflection identity identifies the pinned finite product test with the normalized Wilson expectation. An integer translation acts on the original links with the same mesh weight. Applying the same-tag matrix trace theorem yields the table above. [Finite and outer identities](../ledger/evidence/YM-R39/ScalarMoments.lean) · [Vacuum and heat interpretation](YM-R30-smooth-source-gap.md).

Taking f=g and a fixed positive s also supplies a finite limiting reflected second moment for a single source insertion. For each requested accuracy, the proof first puts each original periodic integral within half that accuracy of its continuum value. Then it intersects the four eventual quadrature conditions. This establishes the four approximations on the same finite basis and permits further finite intersections. The two-source reflected control uses the longer four-insertion argument in R38. [Reflected pair control](YM-R38-nested-four-source.md).

**Scope.** Source convergence identifies the quantities in the conditional spectral argument. A proof of the uniform running-coupling seed, and integration of the finite spectral estimates with these normalized matrices and the same physical scale, are separate steps. [Conditional heat estimate](YM-R36-quadrature-source-gap.md).
