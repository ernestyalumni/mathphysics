# Native Wilson mask acquisition

The driver is outside the lattice-gauge crate and uses its existing CUDA or CPU update APIs. Its pinned sampler crate tree at `216df679` is `8090d9a921c3697420cc8a3e924ccf0a1916b8f3`. The CUDA update call follows the existing `Rust/lattice-gauge/examples/twist_node.rs` driver. Preserve the tree pin and each device's binary digest with the acquisition manifest.

## Offline standalone build

Run from the frozen worktree after both exact reducers and the acquisition manifest are frozen. Choose a dedicated `BUILD` directory on the mounted data drive. Use a separate build directory per device.

```sh
r453_repo=$(git rev-parse --show-toplevel)
mkdir -p "$BUILD/src"
cp "$r453_repo/docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R453/wilson_masks.rs" \
    "$BUILD/src/main.rs"
cat > "$BUILD/Cargo.toml" <<EOF
[package]
name = "r453-wilson-masks"
version = "0.1.0"
edition = "2021"

[features]
cuda = ["lattice-gauge/cuda"]

[dependencies]
lattice-gauge = { path = "$r453_repo/Rust/lattice-gauge" }

[profile.release]
overflow-checks = true

[workspace]
EOF
CARGO_TARGET_DIR="$BUILD/target" cargo build --offline --release \
    --manifest-path "$BUILD/Cargo.toml" --features cuda
sha256sum "$BUILD/target/release/r453-wilson-masks"
```

Set `CUDA_HOME` to the chosen local CUDA toolkit if it is outside the crate's default location. `LG_CUDA_ARCH` selects the device architecture and defaults to `sm_86`. The build has no registry dependencies. The same binary also supports the CPU backend. A standalone build without `--features cuda` supports CPU execution only.

## Acquisition

Under the registered cell gate and a fresh device claim, use:

```sh
"$BUILD/target/release/r453-wilson-masks" CELL C REPLICA gpu > "$OUT" 2> "$LOG"
```

`CELL` is 0 through 3, `C` is 0 or 1, and `REPLICA` is 0 through 3. Use the registered device assignment. Replacing the last argument with `cpu` explicitly selects the one-thread CPU backend. The driver derives every seed and schedule from the design. The R453 seed family is disjoint from the tracked N22 registration draft's `6240000000` family. Keep raw streams and diagnostics outside the repository.

An update calls the library's one heat-bath and two overrelaxation sweeps. The driver runs the burn-in, advances by the full stride before each frame, and copies a GPU field to the host only at measured frames. It checks the native sweep counter against three times the update count. The high-coordinate 01 stack is assigned explicitly. Mask rows use external last-axis-fastest coordinates and the native `Torus::plaquette_links` after coordinate conversion. Activation uses \(-\operatorname{expm1}(-2\beta t_p)\) for positive signed traces, with the registered domain-separated Philox stream keyed by external face id. Invalid probabilities fail the acquisition. A fully active 01 plane is checked directly in the packed mask. Only the registered header, mask rows, and completion marker go to standard output.
