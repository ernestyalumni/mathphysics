# GLUE6li independent Stage A geometry and synthetic-control reader freeze

Independent reference from 4adbe7d3 and acf691e61, with the producer metadata contract in the prose registration of 2cfb93c0c. No GLUE6li primary producer or primary reducer implementation or output opened. The earlier public GLUE3 pin 5ef182ef8's quaternion header establishes the negative-cross convention. No execution or acquisition has occurred.

## Geometry

Enumerate all outgoing links of the three-cell anchor box and classify from the definitions of C and Y. Derive the 80 free, 48 full separator and 5056 common pin keys. Scan elementary oriented squares on integer anchors in [-3,4]^4, retaining those touching a free link. Insist on the registered 248 active squares (192 source, 60 hidden, four shared); each free link belongs to six active squares with 18 distinct other partner links. Derive the three-link tail-to-head staple by removing the target from the oriented square, reversing and inverting the remaining word when necessary. Check its endpoints and the independent direct forward/back formulas. Check all stage classes, same-class independence, exact compact link IDs, exact target and plaquette rows, the four unique benchmark center-sign incidences and the sole V incidence.

The independent geometry input requires geometry.txt, geometry.json, and pin_keys.csv. Check the sealed geometry.txt hash and every exact text field against the lexicographic geometry, geometry metadata and all 5104 full pin keys. Compact state coverage is determined by the union of active square edges, independently of the producer count. Preserve the hashes of all three files.

## Stage A

Read only the two registered synthetic cases and the one outer timing trajectory, after seal. Check exact manifest keys, kind, beta string, counts, starts, checkpoints, seeds, four producer status flags, beta0 all-free-pair status flag, 60s wall cap, raw and geometry file hashes, and the pinned producer, binary, wrapper, geometry-source and dependency provenance. The expected geometry/manifest/source/library hashes are provided by the PI from source and output seals. Dependence on the all-free beta0 equality flag is explicit, since the raw schema emits only the marked D links. Independently check the raw D and reconstructed F_z pair equality at both saved beta0 checkpoints, with numeric exact equality of round-tripped doubles. Signed zero represents the same numeric value. Check quaternion squared norms within 1e-12 and finite components. Check all 5104 pins and every 128 checkpoint row in each case, including identity shell0 and the exact four prescribed negative benchmark common pins. Derive shell1 by flipping only V.

Use the Hamilton multiplication representation conjugated by vector sign reversal for native products, checked against the direct negative-cross formula on all 16 ordered basis pairs. Check the noncommuting frame fixture D=i, P_z=j, F_z=k in the native convention. Reconstruct the prescribed common negative-u path and D P_z^(-1). Both synthetic frames are the identity.

At each checkpoint and each start group of 32 independent pairs, report four means and SEs, full second-moment entries and SEs, and sample covariance for each row. Report the same statistics for the paired differences; the ratio of covariance trace of the paired mean to the sum of the two row-mean covariance traces is descriptive. Also report pooled 64-pair statistics within each checkpoint as a separate descriptive aggregate (a stratified finite-time benchmark need not be IID). The two copies of an identical pair and two checkpoints of the same pair are never counted as independent replicates in these reductions. The Haar references are vector mean zero and second-moment matrix I/4. No additional numerical acceptance threshold for the empirical Haar estimates is imposed. The geometry, schema, manifest, pin, norm and exact beta0 equality checks are required. No inference of equilibrium or shell-odds sign from the timing case. The outer one-row trajectory must be at round ten and save_case=-1; report its timing and bounded plaquette, with no field selection.

## Prospective controls

Run manufactured controls after both source freezes and PI dispatch. Check the balanced signed-coordinate-basis quaternion fixtures (exact Haar mean and second moments and zero paired difference) in both start groups at both endpoints, and all registered synthetic pin signs. Reject ten malformed fixtures covering pin keys/signs, missing or duplicate checkpoint, unequal beta0 pair, nonfinite or nonunit quaternion, wrong start, geometry ID and ordered staple mutation. No source or output from the primary implementation is required for these internal fixtures. One nice19 desktop CPU, 60s / 256 MiB target, fresh ym-mon and STATUS claim/release before a controlled run, CPU only. Geometry validation then takes the producer's sealed geometry, with a separate resource sample as applicable. No sampling, no GPU execution, and no physical raw reads before geometry/control and producer gates.

Source SHA256 f7f44fae4b13220f9dbc02a2564e14de9b68330c114ace9e961f1a0e28ba4942.

CLI, with file paths and hashes supplied after seal:

    python3 -B stagea_reference.py controls
    python3 -B stagea_reference.py geometry GEOMETRY_DIR GEOMETRY_TXT_SHA256
    python3 -B stagea_reference.py synthetic zero ZERO_DIR --geometry-dir GEOMETRY_DIR --geometry-sha256 GEOMETRY_TXT_SHA256 --manifest-sha256 CASE_MANIFEST_SHA --source-sha256 PRODUCER_SHA --library-sha256 BINARY_SHA --host-source-sha256 WRAPPER_SHA --geometry-source-sha256 GEOMETRY_PROGRAM_SHA

Replace zero by benchmark and use the corresponding sealed directory/hash for the benchmark. The outer entry is outer OUTER_DIR with the same hash options. All reports are JSON to stdout, binding the geometry and manifest/raw seals. No Stage B or other acquisition is authorized by this reader.
