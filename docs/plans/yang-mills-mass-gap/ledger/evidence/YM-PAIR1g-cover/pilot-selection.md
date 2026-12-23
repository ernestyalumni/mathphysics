# YM-PAIR1g fixed eight-key directed pilot selection

**Selection only.** The arithmetic team's fixed eight-key proposal
was accepted by the PI after the exact geometry agreement and
before any directed node value. It is recorded here in the prescribed
order. No additional geometry keys or numerical cases are selected.
This file and the companion CSV do not authorize an arithmetic run.

## Source and schema

Use the exact verified pruned geometry inventory in the packet
at 4f9efee0e07c4c9a1cc517dc5a8a4a21a02c6699, specifically
pruned_nodes.csv SHA-256
fad650c61a87e7ad7f5020d46ed7ca0826ebbc5958a33736321d0a1098a1b20a.
The independent geometry file matched it byte-for-byte.
Each of the eight exact Gram keys and its specified rational
representative was located in that sealed inventory. All six
coordinate/Gram integer fields match exactly.

The companion pilot-selection.csv is canonical ASCII with LF
newlines and header ordinal,m,n,t,p,q,w.
The first field fixes the pilot execution order. The key is
the ordered integer triple \((m,n,t)\), where
\[
 m=\max(p^2,q^2+w^2),\quad
 n=\min(p^2,q^2+w^2),\quad
 t=pq .
\]
The supplied raw rational fields are
\(b=(31/100)(p,0,0,0)\) and
\(d=(31/100)(q,w,0,0)\).
The Gram key's common scale is \(961/10000\).
The target coupling is \(11949/5000\).
No sign, exchange, rounding, or coordinate choice is left
open for this selection; arithmetic readers should verify
the representative by the displayed integer identity
and handle its actual rational fields.

The full pruned inventory has 77 distinct squared field radii
in units of \(961/10000\), counting the union of both Gram
diagonal entries. The eight selected pairs have six such
diagonal entries \(0,1,2,4,244,400\).
That geometry fact can support radius-based caching subject
to the arithmetic source design and its independent checks.

## Predetermined cases

| Ordinal | Purpose |
|---:|---|
| 1 | Zero-field symmetry and null-axis control |
| 2 | One field identically zero, with one nonzero rational field |
| 3 | Equal nonzero parallel fields, rank-one Gram matrix |
| 4 | Equal-length antiparallel fields with negative inner product |
| 5 | Equal-length orthogonal fields at the same coordinate scale |
| 6 | Noncollinear half-grid fields with positive inner product and the shorter field in the first slot |
| 7 | The corresponding noncollinear half-grid fields with negative inner product |
| 8 | Noncollinear large-field case approaching both analytic radius screens, with positive inner product |

Cases 1–4 exercise zero or collinear field handling. Case 5
exercises the orthogonal equal-norm boundary. Cases 6–7 have
the same pair of distinct norms with opposite inner-product sign,
and nonzero transverse coordinate; the raw first field is shorter,
so an implementation assuming canonical sorted magnitudes must
explicitly exchange or use the supplied raw fields. Case 8 uses
Gram squared norms \(400,244\), just inside the two integer
screen thresholds \(427,250\). It probes the arithmetic regime
of large but unscreened fields. All labels concern geometry only.

No correlation, singular value, directed residual, or other
spectral quantity appears in this selection. This packet identifies the accepted keys using the sealed
geometry only, without reading or ranking exploratory
spectral values. The pilot is a fixed arithmetic and certification
check, not a certificate for the remaining directed nodes.
Any arithmetic theorem, proof tolerance, runner, independent
reader and resource/stop rules require their own registration
before evaluation. Retain the eight exact positions above.
