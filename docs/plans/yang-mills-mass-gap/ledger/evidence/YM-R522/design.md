# YM-R522. Finite nonflat Wilson saddle and relative energy controls

## Geometry and coarse fixtures

Use the fine periodic \(4^4\) SU(2) hard-path fiber with direction
zero varying fastest and the first-parity rooted forest. A positive
link direction varies fastest within each site. Each coarse
root has even fine coordinates. Use the 16 coarse indices \(a\)
in binary coordinate order, with the least significant bit in
direction zero. Forest links are identity and prescribed second
halves hold the full coarse links. There are 720 free fine links.

For a rational vector \(v\in\mathbb Q^3\) define
\(q(v)=((1-|v|^2)/(1+|v|^2),2v/(1+|v|^2))\), using the
native scalar-first plus-Pauli convention. Use base coarse links
constant in each direction at \(H_\mu=q(0,0,h_\mu)\) with
\(h=(1/3,-2/3,1/2,-1/4)\). This supplies nontrivial flat
commuting winding holonomies. Apply only the following sparse
left multipliers to create the first gauge's coarse data.

| Coarse root | Direction | Left multiplier |
| ---: | ---: | --- |
| 0 | 0 | \(q(\delta(1,0,0))\) |
| 3 | 1 | \(q(\delta(0,1,0))\) |
| 5 | 2 | \(q(\delta(1,-1,1)/2)\) |

Register four cases \(\delta=0,1/64,1/32,1/16\), in order.
The second gauge is obtained by transforming every coarse link
by \(W^G_{a,\mu}=G_a W_{a,\mu}G_{a+\hat\mu}^{-1}\), where
\[
 G_a=q\big(( (2a\bmod5)-2,\ (3a+1\bmod7)-3,\
                         (5a+2\bmod9)-4 )/2\big).
\]
At a fine site use \(G_{a(x)}\), constant in its coarse cell.
Measure the maximum prescribed-link angle and coarse plaquette
angle in both gauges. Do not impose a near-identity bound on the
gauge-transformed coarse links. Begin all eight solves at the
copied reference lift of R507, namely identity on within-cell
fine links and \(W_{a(x),\mu}\) on links crossing their matching
coarse boundary.

## Deterministic stationary iteration

For every link evaluate the exact left tangent derivative of
\(H(U)=\sum_p[1-\tau(U_p)]\) in the three native quaternion
directions. Use zero derivatives on fixed links in its export.
Update all free links simultaneously by
\(U_e\leftarrow\exp(-g_e/32)U_e\), with positive scalar
renormalization to unit norm after each update. Leave fixed links
bitwise unchanged. At the start of each iteration stop if
\(\max_{e\ \mathrm{free}}|g_e|\le2\cdot10^{-10}\). Stop and
record failure if that bound is still missed after 50000 updates.
The step size uses the bound of 24 for the directional second
derivative per squared direction norm: a face contributes at
most the square of the sum of its four tangent magnitudes, and
each link meets six faces. This is a deterministic finite
optimization and its stopping rule concerns the computed
gradient. The output is a candidate stationary field.

## Relative energy controls

For native link index \(k\) set
\[
 v_k=\big((3k+1\bmod9)-4,\ (5k+2\bmod11)-5,\
                     (7k+3\bmod13)-6\big)/8,
\]
where each remainder applies to the entire affine expression.
Apply the following ordered left multipliers to the candidate.
Fixed links remain unchanged.

| Control | Multiplier on each free link |
| ---: | --- |
| 0 | \(q(2^{-8}v_k)\) |
| 1 | \(q(2^{-6}v_k)\) |
| 2 | \(q(2^{-4}v_k)\) |
| 3 | \(q(3 v_k/2)\) |
| 4 | \(-q(v_k)\) |
| 5 | \(-1\) on the crossing link at fine site \((1,1,0,0)\), direction zero, and identity on all others |
| 6 | \(-q(v_k)\) for \(k\bmod7=0\), and \(q(v_k/2)\) otherwise |

Conjugate each multiplier by \(G_{a(x)}\) before applying it
in the second gauge. Record the energy, the sum of squared
principal relative logarithm magnitudes \(A(U)=\sum_{\mathrm{free}}
 {\rm dist}(U_e,U_e^{\rm stat})^2\), and
\((H(U)-H(U^{\rm stat}))/A(U)\). Preserve all signs and use
\({\rm atan2}(\lVert\vec q\rVert,q_0)\) for the principal
angle of a relative quaternion, including \(-1\).
Estimate the small-ray power from controls 0 and 1 by the ratio
of their energy excesses and the known fourfold scale change.
The finite controls are not an optimization over possible
displacements.

## Stream and independent checks

Each case emits an ASCII header followed by a little-endian
binary64 payload.

```text
R522 CELL DENOM GAUGES LINKS CONTROLS
```

The denominator is zero for \(\delta=0\), otherwise as in the
case list. The fixed remaining fields are `2 1024 7`. Gauge
zero precedes gauge one. For each gauge emit in this order.

1. Eight numbers in order. Update count, reference energy,
   candidate energy, reference maximum link gradient,
   candidate maximum link gradient, maximum candidate distance
   from the reference, maximum coarse plaquette angle, maximum
   candidate fine plaquette angle.
2. Nine full fields in order. Copied reference, stationary
   candidate, and controls 0 to 6. Each field has 1024 scalar-first
   quaternions in the native fine link order.
3. Reference and candidate left gradients, in that order.
   Each has 1024 triples in the same link order, with zero
   triples on fixed links.
4. Three numbers for each control in order. Energy, \(A(U)\),
   and energy excess divided by \(A(U)\).

The expected payload is 688592 bytes per case and 2754368
bytes across the four cases, plus ASCII headers. The two
readers must check payload size, norm and fixed links. Rebuild
the reference and displacements in the independent reader
from the four rational fixtures. Recompute each reported
energy and principal-log norm with independent complex
matrix multiplication, and compare both gauges.

For each reference and candidate, audit the three gradient
components at free-link ranks
\(0,1,4,17,43,101,256,390,511,642,701,719\) in native order.
Use centered left variations at \(h=2^{-14}\) and \(h/2\)
and take the Richardson combination. Evaluate the six faces
incident to each varied link to avoid subtracting energies
of disjoint faces. Check the gauge conjugation of all exported
gradient triples independently. This is especially useful at
the reference, where there is a nonzero gradient at nonflat
data.

## Registered decisions

- Require every field and gradient value to be finite,
  squared unit norm errors at most \(10^{-10}\), and all
  fixed links bitwise unchanged after the reference within
  each gauge. Compare all reconstructed reference and
  displacement link components to \(2\cdot10^{-9}\).
- Require agreement of the reconstructed energies and
  squared norms within \(2\cdot10^{-9}(1+|x|)\), and of
  the derived ratios within \(2\cdot10^{-8}\).
- Require independently reconstructed finite differences
  to agree with the sampled analytic gradients within
  \(2\cdot10^{-8}\). Require their two unextrapolated
  values to differ by at most \(2\cdot10^{-7}\).
- Predict all eight iterations meet the stopping bound
  and that candidate energies do not exceed reference
  energies by more than \(2\cdot10^{-10}\). For \(\delta=0\),
  predict both reference and candidate energies and
  maximum gradients are within \(2\cdot10^{-10}\) of zero.
- For the flat cases, control 5 has exact excess 12 and
  squared relative angle \(\pi^2\). Its single center flip
  changes six identity plaquettes to minus identity.
  Predict agreement within absolute \(2\cdot10^{-9}\) in both.
- Predict the large-gauge coarse links attain maximum
  angle at least one, while in both gauges the maximum
  candidate displacement from the copied lift is at
  most .30. Predict the two gauge-related candidate
  fields and full exported gradients agree after
  transport within \(2\cdot10^{-7}\) componentwise.
- Predict every control has positive energy excess and
  ratio in \([.01,12.01]\). Predict the fitted small-ray
  power in \([1.95,2.05]\). These finite numerical gates
  are separate from the uniform theory.

Freeze the deterministic solver, two readers, comparator
and relevant executable hashes before any case execution.
Use one low-priority CPU in the desktop with a fresh
resource sample and claim. An independent CPU audit may
follow under a separate fresh claim. Preserve every
failure. No random lattice field, equilibrium estimate,
or continuum or global uniqueness inference is made from
these controls.
