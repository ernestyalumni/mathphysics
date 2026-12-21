# Cap-two center-pair one-prime comparison adapter

Prospective metadata reader between independent sparse CPU pilot e6da284cc and primary F8 raw format specified at 29d0dc99a. No physical arrays or pilot outputs were read by this source freeze.

Primary emits fixed-endian binary of 480,439 little-endian unsigned 32-bit real/imaginary pairs, length 3,843,512 bytes. Independently generate the 630 center labels and same-color groups in exact lexicographic order. Thus each binary slot has the explicit independent CSV key of the registered CPU reader: M 99 invariant rows first, increasing center index and right=-1, then moment Z,U,V,U0,V0, even R from 0 through 12, left and right center index increasing. Validate the actual primary binary SHA-256 from its sealed first-prime receipt, exact file length, every independent CSV key and canonical residue, and compare both components of every corresponding binary slot. Require every residue in [0,p). No sample-only substitution.

Read the separately sealed 99 exact R0 means and 155 exact selected upper pair values from the independent sample source 4b18bb63d. Reduce each rational component by its denominator inverse at the actual first common prime. Include both directions by symmetry for the selected offdiagonal samples: 65 diagonal and 90 offdiagonal selected entries over five moments, giving 245 logical pair residue checks and 99 means, total344. Verify all these against both complete pilot outputs at their exact keys. Check complete sample count, no extra pilot rows or trailing bytes. Record both raw output hashes and both exact sample file hashes.

One independent CPU, nice19, 180 s wall, 512 MiB virtual cap, fresh sample/claim/release after both pilot files and the independent exact sample seal, and PI dispatch:

    python3 -B compare_center_pair_pilot.py CPU_CSV PRIMARY_BIN PRIMARY_SHA PRIME SAMPLE_DIR NEW_JSON

Predict exact match of all 480,439 logical raw residue slots and all 344 sample slots. Preserve any discrepancy and partial output. This is a metadata comparison of one complete first-prime pilot, not full-inventory CRT or physical signed proof.
