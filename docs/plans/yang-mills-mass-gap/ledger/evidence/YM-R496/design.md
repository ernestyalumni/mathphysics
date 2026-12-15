# R496a. Gaussian path-average discrete Fourier controls

Use R496, four dimensions, torus side N=4L, L=2,4,8,16,32,
beta normalized to one. Emit VAR L N line average with
both discrete Fourier variances, enough digits to compare
to absolute 2e-8. The zero momentum gives zero current.
Require 0 <= average <= 2 and line >= L/4 within 2e-8.
The optional stretch L=64 requires an appropriate second
model-family check. No fitted asymptotic slope is registered.

Use separate CUDA and CPU implementations and re-run the
same frozen CUDA build design on the two RTX devices.
At each nonzero momentum use the scalar lattice Laplacian
denominator, the exact discrete Dirichlet window and both
directions of the loop. Independent implementation may
use the symmetry of the two orientations or explicit
two-component mode sums. Record the momentum-zero
test and cross-family error. Exact inequality comes
from the analysis. No physical Wilson inference follows.

After the core calculation returned all five matching rows,
R496b (34) was derived. Add the exact prediction average
=255/512 within 2e-8 for optional L=64, N=256. Both RTX
devices and the independent local Qwen-derived CPU reader
will repeat the stretch only with a fresh device claim.
No core result was changed.
