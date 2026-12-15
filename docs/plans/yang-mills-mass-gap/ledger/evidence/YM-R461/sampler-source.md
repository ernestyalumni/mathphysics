# R461 native Wilson bridge acquisition

The standalone driver reuses the R453 update and download adapter
(`ba1d72b7`). Registration pins the native `Rust/lattice-gauge` tree at
`8090d9a921c3697420cc8a3e924ccf0a1916b8f3`. The CPU and CUDA paths
multiply each upper and lower staple by its indexed plaquette weight
before adding it, so zero removes that term. The driver installs the
weights before the GPU uploads the lattice.

A marked link points in direction zero from its target face start.
The sampler verifies its six incident plaquettes and checks disjoint
incidence sets for a pair. The coordinate-sorted boundary-link union
has 19 records per frame for a singleton. The paired stage has
36 for direction-three period four and 37 for period twelve.
The sampler checks finite quaternion components and unit norm within
`1e-8` before writing a frame. It downloads the full GPU field into
host memory, then writes the specified local records with 18
significant digit positions.

The emitted coordinates represent `q0 I + i (q1 sigma1 + q2 sigma2 + q3 sigma3)`.
The complex matrix rows are `(q0 + i q3, q2 + i q1)` and
`(-q2 + i q1, q0 - i q3)`. Multiplication in these coordinates uses
the negative vector cross product. The sampler preserves the native
coordinates without rescaling.

The 24 registered seeds are distinct and lie between 9461000000 and
9461050300. This band is disjoint from the R453 seed family and the
tracked N22 registration family based at 6240000000.

## Offline build and invocation

Freeze both readers and the toolchain before acquisition. From the frozen
worktree, choose a dedicated `R461_BUILD` directory on the mounted data
drive. Use a separate build directory per device.

```sh
r461_repo=$(git rev-parse --show-toplevel)
mkdir -p "$R461_BUILD/src"
cp "$r461_repo/docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R461/wilson_bridge.rs" \
    "$R461_BUILD/src/main.rs"
```

Place the following in the build directory's `Cargo.toml`. Replace
`REPOSITORY` with the value of `r461_repo`.

```toml
[package]
name = "r461-wilson-bridge"
version = "0.1.0"
edition = "2021"

[features]
cuda = ["lattice-gauge/cuda"]

[dependencies]
lattice-gauge = { path = "REPOSITORY/Rust/lattice-gauge" }

[profile.release]
overflow-checks = true

[workspace]
```

```sh
CARGO_TARGET_DIR="$R461_BUILD/target" cargo build --offline --release \
    --manifest-path "$R461_BUILD/Cargo.toml" --features cuda
sha256sum "$R461_BUILD/target/release/r461-wilson-bridge"
```

Use `CUDA_HOME` for a custom toolkit location and `LG_CUDA_ARCH` to select
the build architecture, which defaults to `sm_86`. Record the pinned crate
tree and each binary digest. For an explicitly CPU-only build omit
`--features cuda` and use a separate target directory.

After the registered cell gate and hardware claim, invoke one chain.

```sh
"$R461_BUILD/target/release/r461-wilson-bridge" CELL REPLICA gpu \
    > "$R461_OUTPUT" 2> "$R461_LOG"
```

Cell IDs are 0–5 and replica IDs are 0–3. The `cpu` backend uses one
thread. Each update is one heat-bath and two overrelaxation sweeps.
Frame zero follows the full burn-in and one stride. The stream ends
with the registered `DONE` marker, and diagnostics go to stderr.
