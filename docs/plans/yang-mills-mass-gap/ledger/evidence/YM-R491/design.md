# YM-R491. Masked Wilson pilot for the stationary flat-fiber response

Use a fine periodic side-four lattice in dimensions 2 and 4,
with the first-parity forest of R483. Hold its forest links
and the prescribed second halves fixed at one. Use the native
SU(2) Wilson CUDA transition with its masked update class list
of **free links**, native heat bath followed by two native
overrelaxation sweeps. The conditional Gibbs law follows from
holding the other links fixed throughout. Use the stock native
CUDA source pinned before building and verify its digest.
One class updates a single direction and transverse parity.
Drop empty classes. Check no plaquette contains two links from
a class and that every free link occurs once. Do not alter the
core native crate.

Use these seven cells in the listed order, numbered from zero.

| d | beta |
|---:|---:|
| 2 | 0 |
| 2 | 8 |
| 2 | 32 |
| 4 | 0 |
| 4 | 8 |
| 4 | 32 |
| 4 | 128 |

Four fresh replicas per cell. Sequence seed
\(9491000000+10000\,\mathrm{CELL}+100\,\mathrm{REPLICA}\),
replicas 0,1 on desktop and 2,3 on laptop. Hot even replica
and cold odd replica, with an independently seeded hot start.
Burn 4096 composite updates. Record 1024 frames at stride 16.
Each chain emits an ASCII first line
`R491 CELL D BETA REPLICA SEED BURN FRAMES STRIDE`.
For each frame, emit raw IEEE754 little-endian float64
quaternions, scalar first, direction fastest and direction 0
spatial coordinate fastest. Include all fine links, fixed and
free. Exact size and header checks are required. Keep complete
fields private. For every frame force-check fixed links and
finite unit quaternions.

The coarse source is \(w_{a,1}=(-1)^{a_0/2}\), all others
zero, along \(X=i\sigma_3\). At unit data compute its harmonic
fine-angle response \(h\) in the compatible forest. In both
independent readers check the harmonic residual and exact
classical target per coarse cell, 1 in dimension 2 and 15/7
in dimension 4. For any sampled fine field \(U\), take
\(U_e(s)=U_e\exp(sh_eX)\). Since the Abelian minimizing
angles are odd, this linear tangent suffices for the actual
second derivative at zero. Let \(H'(U),H''(U)\) be the
derivatives of the Wilson cost \(\sum_p[1-\tau(U_p(s))]\).
At unit coarse data a global color rotation sends \(X\) to
\(-X\) and preserves the law, so the exact mean \(H'\) is zero.
Thus at \(V_c=2^d\) the mean of
\[
 B(U)=\beta[H''(U)/V_c-A_{\rm cl}]
                 -[\beta H'(U)/\sqrt{V_c}]^2
\]
estimates \(F_\beta''/V_c-\beta A_{\rm cl}\). Report score,
tangent, \(B\), and scalar squared and fourth powers of
the first free link in the fixed ordering on each frame.
The independent model should compute derivatives with
complex SU(2) rather than using native quaternions.
Their per-frame agreement gate is absolute \(2\cdot10^{-8}\)
in each numeric field. Store replica, half, quarter and
nonoverlapping block mean-sensitive diagnostics only.

Predict beta-zero first-link scalar second moment within
.03 of \(1/4\) and fourth moment within .025 of \(1/8\),
separately in d=2 and d=4. For d=2 at beta 8 and 32 the
finite reference for \(B\) is
\(4\,{\mathbb E}(m^2-1)/3-\beta\), with weights proportional
to \(m^2 I_m(\beta)^4\). Predict both means within .25 of
their finite references. For d=4 at beta 128 predict
the mean is within .30 of the independently computed
one-loop finite-volume reference -1.82654204592
(R485 ffd5ebc8). Report half differences for all interacting
cells, design prediction at most .30 at beta 128.
Retain failed predictions and independently verified raw
reductions. These pilot diagnostics have no calibrated
equilibrium uncertainty and cannot certify the exact
finite-beta Hessian. Their scope is the local Wilson fiber.

The first free link in a frame is the smallest raw link
index among its free links. In the first-parity forest,
the parent removes the lowest set parity bit. Equivalently
a direction-mu forest link starts at a parity with bit
mu zero and all lower bits zero. The prescribed positive
second half starts at parity exactly (1 shifted by mu).
