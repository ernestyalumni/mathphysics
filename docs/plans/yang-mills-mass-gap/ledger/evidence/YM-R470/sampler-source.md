# R470 native complete-seam sampler

The build helper checks the SHA-256 of the R461 geometry and local
link writer at `79746054` and of the R465 positive-series
normalizer at `1a2cdac8`. It verifies the clean lattice-gauge crate
tree `8090d9a921c3697420cc8a3e924ccf0a1916b8f3`. The fragment
implements the registered 17 stages, the categorical draw, and
the alternating transverse checkerboard.

For each color, the geometry checks that the eight marked links
share no plaquette and that each star touches just its own changing
stack face. The exported union has 152 coordinate-sorted links for
either color. The 64 stack-boundary links are joined by 24 links
from the reverse 01 faces and 32 links each in directions 2 and 3.
The native plus-Pauli quaternion convention and frame norm checks
follow R461. Frames contain the geometry before the Gibbs refresh.

At a barrier, the native updates use the previous label's fixed
coupling. The host drops all 16 stack weights for its conditional
staples. Mode 1 refreshes the marked links using the new label's
endpoint staples, including when the label stays the same.
CUDA retains 17 fixed-sign handles and uploads the new field after
each stage switch or marked refresh. It carries forward the native
sweep counter to the destination handle.

The registered seeds yield 24 distinct chains between 9470000000
and 9470021300. That range is disjoint from the R453, R461, R465,
and N22 seed families. Cell 0 checks uniform categorical weights
during the zero-coupling control. The selector runs only the
specified cell. The frozen strides for Cells 1 and 2 record
color zero, and both colors alternate at every barrier. Switch
totals include all barriers after burn. The raw and conditioned
endpoint means on printed frames appear on stderr.

All 17 handles allocate 974,848 explicit device bytes for fields,
neighbors, update classes, and weights. CUDA context and allocator
overhead are additional. A longest chain has 12,288 full updates
and 3,072 barriers. Field downloads total 96 MiB. Joint refreshes
upload the same volume, and mode 0 uploads on stage switches.

## Offline build and replay

From the frozen worktree, choose a dedicated `R470_BUILD` directory
on the mounted data drive for each device.

```sh
python3 docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R470/prepare_sampler.py "$R470_BUILD"
CARGO_TARGET_DIR="$R470_BUILD/target" cargo build --offline --release \
    --manifest-path "$R470_BUILD/Cargo.toml" --features cuda
sha256sum "$R470_BUILD/src/main.rs" "$R470_BUILD/target/release/r470-wilson-sheet"
```

Use `CUDA_HOME` for a custom toolkit and `LG_CUDA_ARCH` if the device
architecture differs from `sm_86`. The CPU selector works in the CUDA
build. For an explicitly CPU-only build omit `--features cuda` and
use a separate build directory.

With the registered binary and reader pins, gate, and hardware claim
in place, invoke one chain.

```sh
"$R470_BUILD/target/release/r470-wilson-sheet" CELL MODE REPLICA gpu \
    > "$R470_OUTPUT" 2> "$R470_LOG"
```

Cell IDs are 0–2 and replica IDs are 0–3. Mode 0 refreshes the label
given the full field. Mode 1 jointly refreshes the label and marked
links. Replace `gpu` with `cpu` for the single-thread CPU backend.
