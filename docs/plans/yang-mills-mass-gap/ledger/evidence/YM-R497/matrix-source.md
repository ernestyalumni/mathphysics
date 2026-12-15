# R497a independent directional audit

The primary source was frozen at `667c6a3c`. The independent
reader folds plaquette derivatives in complex Pauli matrices.
It uses the spectral projectors of the principal logarithm,
rather than the scalar quaternion derivative in the primary.
The projector core came from an installed local Qwen model.
The generated algorithm had invalid Python scalar-tuple
products. Those operations were translated to entrywise
arithmetic and its matrix multiplication was moved to module
scope before the source freeze. The prompt supplied the projector
formula. The sparse directions and divergence come from primary
audit output. The audit independently recomputes both density
directions, cutoff and cutoff derivative. It does not independently
solve for the polynomial vector field.

The comparator checks every baseline against the sealed R491 replay,
the controlled estimator identity on every row, and the composition
using the independent density values on all selected frames.
Block variances are empirical variances of nonoverlapping block
means pooled across the four chains. No independence or
equilibrium estimate is inferred from those variances.

The two readers use the same raw input order without thinning or
refitting. The Mac receives the already acquired field streams
through the user's local connection for the directed audit.
