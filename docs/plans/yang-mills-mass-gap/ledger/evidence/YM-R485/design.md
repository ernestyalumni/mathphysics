# YM-R485. Momentum diagnostic for the full Wilson fiber determinant

Use R483 11c2f78f and R483b c360d45d. Estimate the single
coarse Maxwell-type coefficient of R483b (7) after one
factor-two block. The number is a scheme-specific
effective-action response. The primary target is a
CUDA C++ Brillouin-zone sum with a separately written CPU
reader and controls. No calibrated thermodynamic error is
registered.

Choose the transverse color-fixed coarse source \(w_\mu\)
of unit complex amplitude at momentum \(q\hat e_0\),
\(\mu=1\). Use Fourier blocks normalized per coarse cell.
For an edge in plaquette position \(j\) denote its
coarse-cell offset by \(r_j\) and its sign by \(\epsilon_j\).
Build \(C_f(k),C_r(k)\) with entry weights
\(\epsilon_j e^{ik\cdot r_j}\), and \(G(k)=[C_f(k)^*C_f(k)]^{-1}\).
The fine response at external momentum \(q\) is
\(h_f(q)=-G(q)C_f(q)^*C_r(q)w\). Within a plaquette use
\(e^{iq\cdot r_j}h_j(q)\) before forming its \(\theta\),
\(\alpha_j\), and \(\ell_{jk}=2(\alpha_k-\alpha_j)-\theta\).

Pair \(+q\) and \(-q\) in the symbol of the quadratic
coefficient. The polarized longitudinal Z per plaquette
is \(-|\theta|^2\) times the free curl outer product.
For transverse Z its diagonal is \(-|\theta|^2\),
and for distinct free positions the off-diagonal weight
is \(-\epsilon_j\epsilon_k|\ell_{jk}|^2\), multiplied in
the block by \(e^{ip\cdot(r_k-r_j)}\).
Write \(M(q,p)\) for the polarized first derivative
without its factor of \(i\). Its row \(j\), column \(k\)
with \(j<k\) has plaquette weight
\(\epsilon_j\epsilon_k\ell_{jk}(q)
 e^{ip\cdot r_k-i(p+q)\cdot r_j}\).
The opposite row and column carry the negative weight
with their exchanged offsets. Then
\(M(-q,p+q)=-M(q,p)^*\). The phase contribution is minus
the trace of \(G(p+q)M(q,p)G(p)M(q,p)^*\), averaged
over the internal mesh. Retain the longitudinal,
transverse, and phase pieces separately.

Use periodic meshes \(n^d\), \(p=2\pi j/n\).
For \(d=2\), \(n=2,4,8\), transverse commensurate
\(q=\pi,2\pi/n\), discard duplicate keys. The exact
classical and one-loop responses are
\(4\sin^2(q/2)/4\) and
\(-13\sin^2(q/2)/8\), respectively. Check the longitudinal
source \(\mu=0,q=\pi\) as a pure gradient in every
run dimension. In \(d=4\), core meshes \(n=2,4,6,8\),
stretch meshes \(n=10,12,16\). Core external momenta
are \(q=0,\pi,1/8,1/16,1/32,1/64\); for the stretch
meshes only \(q=0,1/8,1/16\) are needed. Report the
response at q=0 explicitly. For nonzero soft q also
report \([B_n(q)-B_n(0)]/[4\sin^2(q/2)]\).
Report residual signs outside tolerance. No extrapolation
may be labeled rigorous without an independent tail bound.

Each implementation emits the dimension, mesh, external
momentum identifier, source direction, classical,
longitudinal, transverse, phase and total fields. Compare
all core matrix terms with absolute tolerance \(3\cdot10^{-8}\).
For the RTX runs, target agreement of both devices on the
same core mesh before any stretch run. ARM CPU checks
the two-dimensional controls and d=4 through at least
n=4 and may extend to n=6 or 8. Record failures separately.

Freeze the designs, implementation pins and binary hashes
before the first run. Use positive definiteness of each
\(G(p)^{-1}\) and an inverse residual as checks. Set BLAS
threads explicitly and use at most one ARM CPU. Budget each
RTX for up to 15 minutes core and 30 minutes optional
stretch, with fresh samples, machine claims and releases.

## Stretch extension before acquisition

All core comparisons passed. Extend the frozen ARM reader
to the three registered stretch meshes before opening
stretch data. Use one niced ARM CPU for up to 30 minutes
with a fresh resource sample. Both RTX builds also run
all three meshes. Implementations and tolerances stay fixed.
