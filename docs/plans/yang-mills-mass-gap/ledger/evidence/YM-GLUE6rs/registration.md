# Independent GLUE6r held-out snapshot reference registration

Input registration 998220fe3, especially snapshot-registration.md and
the primary geometry schema in registration.md. No primary geometry
or snapshot implementation opened. Expected sealed counts supplied
before the reference: 66,409 DAG links, terminal F=1,549, collar=7,159,
vertices=2,504 including 1,414 gauge-free. Inventory digest prefix
725d8f63. Independent reference derives F recursively by registering
only active neighbors of previously reachable coordinates and keeping
inactive ones. Starts backward from the complete terminal collar,
adds each earlier monitored F, and reads all 18 oriented partners of
every needed update. Sorts link and vertex tuples lexicographically.
Checks every geometry row, event ID, forward ID, collar endpoint and
gauge mask against those derived sets, and reports endpoint period
extents and sealed metadata. Pinned GLUE3 header qmul independently
read for quaternion convention: scalar preserved and vector part
negated converts negative-cross multiplication to Hamilton. The
reference checks all 16 basis products exactly.

Geometry-only run first, source frozen before terminal snapshot
acquisition. One nice19 CPU, 60 s / 256 MiB memory target, fresh
ym-mon and claim/release. No GPU. The source also registers a raw
reader for separate later PI authorization after geometry and
consumer gate. It requires exact schema and IDs, single held-out
seed 7326060600, beta=2.3898, mixture Haar, initial link and exact
central negative, trial0 round1, finite values, squared norms
within 1e-12, initial chord2 within 1e-12, exact Hamming equality,
all links outside F exact serialized-double numeric equality, and chord sums compared
within 5e-12 scaled relative to max(1,result). The latter allows
ordinary double accumulation over up to 7,159 links. It reports
raw and start hashes before any chord gauge interpretation.
No gauge optimizer is included. The chord ratio is a fixed-trial
raw diagnostic, not a supremum or optimum.

CLI:
`python3 -B snapshot_reference.py GEOMETRY_DIR --manifest MANIFEST`
For later authorized sealed raw input append `--raw-csv RAW --start-csv START`.
