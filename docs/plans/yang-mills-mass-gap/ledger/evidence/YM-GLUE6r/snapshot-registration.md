# GLUE6r held-out terminal chord gauge diagnostic (source-only)

Separate optional held-out control from the primary GLUE6r
diagnostic frozen at 4b56583dc and T1-only dispatch 2f83928eb.
This source does not alter either primary source or output.
One trial, T1, beta=2.3898, mixture coupling, Haar initial base,
root class (3,1) (anchor (1,0,0,0), direction3),
fresh seed 7326060600. This choice is fixed before any lattice
physical primary output and is never selected by observed cost.
The initial replacement is the central negative of the base link.

For the primary structural forward terminal set F_T let V be
all endpoints of its links, and C all positively oriented links
incident to at least one vertex in V (including those crossing
its boundary). All actual differences are in F_T. Compute the
full terminal C state by adding C to the primary backward
dependency closure, with the exact same schedule, coupling,
conditional samplers and Philox stream convention. This changes
the required geometry and local link IDs, so this is a distinct
held-out independent trial, not a selectively extracted primary
configuration. No omitted boundary links are needed for a gauge
supported on V; gauge variables outside V are fixed at identity.

Source snapshot_geometry.py emits geometry.txt in the same
GLUE6R1 format as the primary; its measured F_s sets are identical,
but its needed event set includes the terminal C ancestry.
Also emits collar.txt containing GLUE6R_COLLAR1 n_edges n_vertices,
followed by lex link-ID rows link tail head and END. Vertex ids
are contiguous zero-based in lex order of endpoint coordinates.
vertices.csv header vertex,x0,x1,x2,x3,gauge_free records every
vertex and identifies the V sites (1) where gauges may vary.
Each collar link appears once. The independent geometry reader
verifies the complete incident-edge rule, vertex ids, orientation,
forward sets and backward closure before execution. geometry.json
contains counts and exact non-wrapping period extent.

    timeout 60s nice -n 19 python3 -B snapshot_geometry.py NEW_GEOMETRY

The separate snapshot.cu translation unit reuses the unchanged
primary CUDA implementation via include, with its own command
entry point. No new physical algorithm. Build against the same
immutable GLUE3 header and same compiler flags as primary:

    nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false \
        -I PINNED_GLUE3_CUDA_DIR snapshot.cu -o BUILD/glue6r_snapshot

Only after the main independent gate and independent collar
geometry/schema checks, separate PI dispatch and fresh ym-mon
claim/release, run once on desktop RTX3060, nice19, 120s cap:

    BUILD/glue6r_snapshot GEOMETRY.txt COLLAR.txt NEW_RAW_CSV NEW_START_CSV

The fixed seed, beta, mode, start, root class and trial count
are in source. B1, same 500000-link and 512MiB device cap.
Output snapshot CSV includes all collar rows in id order:

    trial,round,link,tail,head,u0,u1,u2,u3,v0,v1,v2,v3

Start CSV has exactly one row, fields:

    trial,round,seed,beta,mode,start,initial_link,
    initial_x0,initial_x1,initial_x2,initial_x3,
    initial_y0,initial_y1,initial_y2,initial_y3,initial_chord,
    terminal_raw_hamming,terminal_raw_chord

The initial-link id references geometry.txt even if it falls
outside collar. The raw chord is the sum of Euclidean
S3 chord lengths on all collar links. Require all norms within
1e-12, cap checks and successful stage counts. The collar's
exact raw mismatch count must equal the primary-style F_T
terminal count in this held-out trial. Record initial
chord (negative replacement, value 2 up to floating-point).
All raw hashes and logs preserved; no retries or adaptive
gauge collar enlargement on failure. No acquisition was
executed for this source freeze.

The independent GLUE6c reader may minimize the chord objective
over V with outside identity gauge. Any explicitly constructed
gauge provides a feasible upper cost, independently verified on
the sealed snapshot. This is a one-trial heuristic diagnostic,
not an optimal gauge certificate or a global contraction result.
The primary Hamming diagnostics remain separate and unchanged.
