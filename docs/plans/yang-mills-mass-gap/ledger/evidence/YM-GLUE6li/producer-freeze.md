# GLUE6li. Producer source freeze for the bounded paired-shell pilot

Source-only implementation of prospective registration
4adbe7d3a59873581d9b7836c93a3164b381ee3b. The physical
Stage B table, seeds, beta, shell patterns, primary
reader and decision rules remain exactly that packet.

The new evidence directory contains
paired_pilot_geometry.py, paired_pilot.cu and
run_paired_pilot.py. Producer and exact inputs must
be independently checked before dispatch. No compile,
geometry execution, synthetic test, timing probe or
stationary-target acquisition has occurred under
this freeze.

## Build and public geometry

The CUDA translation unit includes the unchanged
GLUE6r coupling implementation with its separate
entry point renamed. The required source dependencies:

    GLUE6r commit 4b56583dc87aa09eed7edb56a6f97a54ee3cf731
    ledger/evidence/YM-GLUE6r/coupling.cu
    SHA ddfd0492994836dbbce1676e81ea96e3662904581db131564bca6f33728db29c

    GLUE3 commit 5ef182ef8f1d698c0c97d3d4e8203e9f9b183dd2
    Rust/lattice-gauge/cuda/su2_device.cuh
    SHA fc7156d45ae59b13b176b74103b41563ed0d63fbce58b58cc69e02d1b85e8862

Use mounted Expansion build path, nice19, one CPU compile
with a registered 120 s cap:

    nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false \
        -I PINNED_GLUE6R_EVIDENCE -I PINNED_GLUE3_CUDA \
        paired_pilot.cu -o BUILD/glue6li_paired_pilot

The geometry generator is public pure geometry, no field:

    timeout 60s nice -n 19 python3 -B paired_pilot_geometry.py NEW_GEOMETRY_DIR

Three exact files:

- geometry.txt: header GLUE6LI1 n_links n_free n_plaquettes
  D_id V_id. The state is the compact union of the 80
  free links with all their staple references, equivalently
  all edges of the 248 active plaquettes. Link records
  id t x u v dir kind, globally lexicographic on coordinates
  and direction; kind 0 free,1 common z,2 fixed shell.
  Directions 0=t,1=x,2=u,3=v. STAGE stage mu par n_events
  with stage=2mu+par, even then odd; rows target followed
  by eighteen link IDs, lex target. For transverse nu
  increasing, forward path U_nu(a),U_mu(a+nu),U_nu(a+mu)
  (third inverse); backward path U_nu(a-nu)
  (first inverse),U_mu(a-nu),U_nu(a-nu+mu).
  PLAQUETTES n then ordered rows base_t base_x base_u
  base_v i j id_i(base) id_j(base+i) id_i(base+j)
  id_j(base), i<j, lex base and plane. END.
- pin_keys.csv: kind,t,x,u,v,dir, all 5056 z links
  then all 48 shell0 links, each group lex. Unlike
  compact state this includes every common pinned
  cell link regardless of whether an active term
  reads it.
- geometry.json: schema GLUE6LI1, state_links,
  free_links, compact_pins, compact_shell, full_pins,
  full_shell, plaquettes, class_counts, D_id, V_id,
  D_key and V_key.

The producer re-enumerates the free mask, all staple
paths, same-class independence, all plaquette keys
and edge IDs, mandatory D/V keys and compact state
coverage on input. A separate independent geometry
reader must verify these files before any GPU use.
This proof and exact audit ca7d0e9aa require 80 free
links, 48 complete shell keys, 5056 complete common
keys, and 248 active squares.

## Stage A entry points and schema

The driver is a separate entry point for each control
and timing probe. Run with CUDA_DEVICE_ORDER=PCI_BUS_ID,
CUDA_VISIBLE_DEVICES=1 (desktop RTX3060), a fresh
ym-mon sample, recorded claim and release, nice19,
external wall cap60s per invocation. Wrapper enforces
its own same wall deadline. No GPU claim during build.

    python3 -B run_paired_pilot.py zero GEOMETRY_DIR GEOMETRY_TXT_SHA256 BINARY BINARY_SHA256 NEW_OUTPUT
    python3 -B run_paired_pilot.py benchmark GEOMETRY_DIR GEOMETRY_TXT_SHA256 BINARY BINARY_SHA256 NEW_OUTPUT
    python3 -B run_paired_pilot.py outer-probe GEOMETRY_DIR GEOMETRY_TXT_SHA256 BINARY BINARY_SHA256 NEW_OUTPUT

The synthetic case manifest is
schema GLUE6LI-paired-synthetic-v1,
case zero or benchmark,
beta "0" or "2.3898", cases1, pairs64,
checkpoints [100,200], mode "scaled-maximal",
seed7326061000 or 7326061001,
producer_checks={fixed_pins_unchanged:true,
norms_passed:true,rejection_cap_hits:0,envelope_failures:0},
beta0_free_pairs_equal true (zero) or null (benchmark),
wall_seconds (subprocess plus wrapper validation), status complete.
Both use the exact Stage B pins.csv and endpoints.csv
schemas with case0, pairs0..63, cold for pair0..31 and
haar for32..63, two sweep endpoints. The producer
checks the free-pair bitwise numeric identity at beta0
for every free link at each checkpoint; it also checks
same fields/common coupling for every beta0 event.
For the benchmark only synthetic four-negative common
pins from GLUE6l are used; all other pins/shell identity.
Outer timing stores only trajectory.csv header
chain,round,seed,plaquette,save_case, one row
chain0,round10,seed7326061002,computed plaquette,
save_case=-1. This manifest is
schema GLUE6LI-outer-timing-v1,
beta "2.3898", side16, rounds10, seed7326061002,
wall_seconds, status complete. These timing fields are
not a stationary configuration acquisition.

Every manifest also includes geometry_sha256 (full
geometry.txt hash), source_sha256 (paired_pilot.cu),
library_sha256 (executable binary), host_source_sha256
(wrapper), geometry_source_sha256, geometry_files_sha256,
dependency_sha256 and sha256 map of raw files. Both
synthetics write pins.csv, endpoints.csv, producer.log.
The outer probe writes trajectory.csv and producer.log.
A failed/capped run retains raw partial/log and a
failure.json rather than a complete manifest.

## Stage B gated entry point

After all Stage A and independent geometry/control
receipts are complete, wrapper verifies the three
manifest and raw seals, identical source/binary/
geometry provenance, registered synthetic metadata,
and the timing projection

    2*(108*outer_probe.wall_seconds
       + 8*benchmark.wall_seconds) <= 240.

The independent control gate receipt SHA must be
externally frozen by the PI, as must the primary and
cross-family independent reader source hashes. The
wrapper checks the primary source file hash and binds
the independent-reader and independent-control receipt
hashes to the run; their content and verification are
the PI's separately recorded gate. No binary or
source substitutions after Stage A.

After separate dispatch (fresh hardware claim and
300s hard group cap, nice19):

    python3 -B run_paired_pilot.py stage-b GEOMETRY_DIR GEOMETRY_TXT_SHA256 BINARY BINARY_SHA256 NEW_OUTPUT \
      --zero-dir ZERO_OUTPUT --zero-sha256 ZERO_MANIFEST_SHA \
      --benchmark-dir BENCHMARK_OUTPUT --benchmark-sha256 BENCHMARK_MANIFEST_SHA \
      --probe-dir PROBE_OUTPUT --probe-sha256 PROBE_MANIFEST_SHA \
      --gate-receipt-sha256 INDEPENDENT_STAGE_A_GATE_SHA \
      --primary-reducer-sha256 PRIMARY_SOURCE_SHA \
      --independent-reducer-sha256 INDEPENDENT_SOURCE_SHA

The wrapper runs the two ordinary full-torus chains,
writes the four saved common-pin cases and shell0
values at rounds500,540, then runs the 128 paired
masked conditional chains per case (64 cold,64
shared Haar), checkpoints100,200. All streams,
beta, source/init geometry and V flip are frozen as
in 4adbe7d3. The full torus uses the same bounded
exact-target vMF sampler as the masked coupling, with
ordinary over-relaxation between heatbath sweeps.
The masked stage keeps all 80 owned free links active;
the two copies differ only at V in their fixed pins.
It uses one maximal scaled-residual coupling per
free link and exact native path sum. Any capped
sample/envelope/norm failure or pinned-state change
fails the whole cell and stops the group.

The outer trajectory CSV includes chain0,1 at
rounds100,200,300,400,500,540 with corresponding
seed and plaquette, save_case=-1 except at rounds500
and540 (case0,1 and case2,3 respectively). All four
pin and endpoint files use the frozen Stage B
schema; the complete manifest has the exact
GLUE6LI-paired-pilot-v1 fields plus build/geometry
provenance, Stage A gate, outer_seconds/inner_seconds,
outer_trajectory_sha256 and total wall_seconds.
The binary may not be used to launch extra cases
or to extend the predefined group after any result.

The primary Stage B reader and its independent
cross-family counterpart reduce only sealed raw.
Their numerical agreement and the already stated
sampling limitations are required for interpretation.
No continuation past this four-pin pilot belongs
to this source freeze.
