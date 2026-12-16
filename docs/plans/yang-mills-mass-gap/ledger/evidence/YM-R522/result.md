# R522 finite nonflat saddle and gauge calibration

## Result

**Reproduced.** All eight candidate stationary solves and 56
relative energy controls passed the registered checks on the
fine \(4^4\) hard-path Wilson fiber. Each coarse fixture was
solved from the copied reference in its original gauge and
again after the prescribed large noncommuting root rotations.
For \(\delta=1/16\), the rotated coarse links reached angle
\(2.86975629\), its coarse plaquette angles reached \(0.21442623\),
and the largest fitted displacement from the reference was
\(0.10835048\). Its final maximum fine plaquette angle was
\(0.07636188\).

The candidate energies and update counts are given below for
the original gauge. The update counts matched exactly in
the two gauges.

| \(\delta\) | Reference energy | Candidate energy | Maximum final gradient | Updates |
| ---: | ---: | ---: | ---: | ---: |
| 0 | \(8.53\cdot10^{-14}\) | \(8.53\cdot10^{-14}\) | \(1.11\cdot10^{-16}\) | 0 |
| \(1/64\) | .03214609313145 | .00283664593405 | \(1.99906\cdot10^{-10}\) | 3413 |
| \(1/32\) | .12846695292137 | .01134050819547 | \(1.99303\cdot10^{-10}\) | 3592 |
| \(1/16\) | .51199721540899 | .04526461310514 | \(1.99441\cdot10^{-10}\) | 3771 |

The smallest and largest observed excess per squared relative
logarithm norm were .5469117338391 and 3.8375799661216.
The fitted powers on the first two small-ray controls were
between 1.99962286 and 1.99962387. At the flat center flip,
the observed excess equaled 12 to within
\(2.6\cdot10^{-13}\) and the squared norm was \(\pi^2\) to
binary64 precision.

## Evidence

The design is `9ceb67d2` with exact center-flip supplement
`bd4655ca`. The executable seal is `ee6fbafc`.
The independent complex-matrix audit compared 576 sampled
directional derivatives with the primary quaternion gradients.
The largest absolute error was \(2.2575976751\cdot10^{-11}\).
The largest full cross-gauge field and gradient component
errors were \(1.7763568394\cdot10^{-15}\) and
\(3.2400804175\cdot10^{-15}\).

The local Qwen model supplied the complex arithmetic and
left Pauli step. Its original face word lacked one adjoint
and was rejected before data. The separate constrained
completion supplied the included face word. The independent
geometry, finite differences and comparison wrapper were
supplied separately. See `source-seal.md` for exact model
receipt hashes and the scope of the contribution.

One niced desktop CPU ran the preregistered four cases and
the independent reductions. The run released its claim.
All four raw headers and payload sizes matched the frozen
schema and all four solver and four matrix stderr logs were
empty. Both relative-name manifests were then verified
without regenerating data.

The byte-identical unrounded result is in `report.json`.
Its SHA-256 is
`1bbca066d6803e589351be3a2637354101018a10cfa549c0994b7bed4b128a54`.
The read-only receipt checks used `raw.sha256` and
`matrix.sha256`. The run commands and executable digest
are in `source-seal.md` and `binary-seal.md`.

## Not done / not checked

The optimization and displacements use fixed finite
geometries and prescribed fixtures. They test numerical
stationarity, gauge transport, and energy excess on those
controls. Global uniqueness, a uniform lower bound on the
full fiber, and a physical or continuum mass gap require
separate proofs.
