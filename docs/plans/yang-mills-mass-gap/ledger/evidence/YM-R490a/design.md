# R490a. Rational soft derivative on the side-two momentum mesh

Use the primary R490 geometry and coefficient inverse implementation
at ed978a52 and the previously verified three-prime n=2 rows.
Change only its coefficient field to exact rationals. Its internal
Fourier roots are 1 and -1, so no field extension is needed.
Use the same inverse residual, harmonic stationary equation,
opposite-momentum identity, trace cyclicity and degree-two
coefficients. Recompute d=2 and d=4 on n=2. Print reduced rational
scalars in the same JET schema using zero as the characteristic.

Project the exact output back to all three registered residue
fields and require equality of every component and coefficient
from the two previously matched modular implementations.
Require the exact classical and dimension-two limits. Any
dimension-four sign is an arithmetic result on this finite
quadrature only. No thermodynamic or physical interpretation
follows, and no reconstruction from insufficient residues is used.

Freeze the source adapter, executable and projected comparison
before the rational run. One low-priority desktop CPU for
up to ten minutes after a fresh sample and hardware claim.
