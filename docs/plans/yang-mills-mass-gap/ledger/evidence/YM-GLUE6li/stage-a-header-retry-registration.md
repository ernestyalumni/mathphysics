# GLUE6li Stage A pin-header repair and prospective retry

The first Stage A zero-coupling attempt using producer
2cfb93c0c and binary5201c71d exited nonzero from its
manifesting wrapper. The GPU kernel completed all 64
pairs with max_attempts=1; its pin CSV failed the required
header check before publication. The raw output and
failure logs are preserved without a complete manifest.
No endpoint values have been opened. The benchmark
synthetic and outer timing probes were not launched.
The GPU claim was released.

Static diagnosis: the synthetic command creates pins.csv
and calls write_pin_rows but omitted the header, unlike
the already correct outer-pins branch. This metadata
repair adds precisely the required header before the
existing synthetic row writer, matching registration
4adbe7d3a and producer-freeze.md. The endpoint and
trajectory header strings, the ordinary outer-pins
header and the wrapper schema checks were also inspected
against the frozen reader registration.

No change to geometry, sampler arithmetic, masked
update classes, coupling, stream seed, site frame,
pin values, binary residue values, sample count, output
body order or timing gate. No change to either frozen
reader. Rebuild after this source-only correction and
record the new source/binary seals. Geometry stays
identical to its separately matched files. All three
Stage A successful controls must share the corrected
producer/source/binary provenance.

After PI review and fresh CPU compile claim, rebuild
the corrected executable with the identical compiler
and dependency pins. After fresh RTX3060 claim and
the independent reader's confirmation of the metadata
repair, propose one fresh identical beta0 Stage A
attempt at a new output directory, seed7326061000,
64 pairs, checkpoint100/200, cap60s. Predicted complete
manifest and exact beta0 identity. Retain the failed
first directory and make no edits to its raw or logs.
If the retry passes, the separately registered benchmark
and outer timing probes may proceed only under the
PI's dispatch. No Stage B until all original gates
and independent-reader freezes pass.
