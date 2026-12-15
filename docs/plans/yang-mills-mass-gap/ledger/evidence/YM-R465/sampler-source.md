# R465 native expanded Wilson sampler

The build helper verifies the source digest of the R461 sampler at
`797460545bc7183e032864e1271af6cd49e88baf`. It extracts the registered
cells, geometry, and local link writer. The R465 fragment supplies the
mixture transition and frame header. The helper verifies the working
`Rust/lattice-gauge` tree against
`8090d9a921c3697420cc8a3e924ccf0a1916b8f3`.

The CPU applies each endpoint's target weights during the full field
updates. CUDA holds two fixed-sign handles. At a barrier the host draws
the new label from its registered Philox stream. In mode 1 it evaluates
the positive series for `Q` with a geometric tail bound and uses
the new endpoint staple for each independently keyed marked heat
bath. This also refreshes the marked links when the label stays
unchanged. Once the host decides the next state, the CUDA backend
uploads the field and carries the global sweep counter to the
destination handle on a switch or a marked link refresh.

The 32 distinct chain seeds range from 9465000000 to 9465051300
and are disjoint from the registered R453, R461, and N22 bands.
At printed barriers the frame records the link configuration before
the Gibbs refresh. Link coordinates and the native plus-Pauli
quaternion convention follow R461. The completion marker counts
every postburn barrier and switch, including barriers between
printed frames. Diagnostics include wall time and postburn seconds
per frame on standard error.

The large geometry transfers 1,327,104 bytes when copying the links
once. It has 1,536 total barriers, so the downloads total about
2.04 GB per chain. Mode 1 uploads the same amount. Mode 0 uploads
after switches. Each chain still runs the registered 6,144 composite
field updates on that geometry.

## Offline build

Run from the frozen R465 worktree. Choose a dedicated
`R465_BUILD` directory on the mounted data drive for each device.

```sh
python3 docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R465/prepare_sampler.py "$R465_BUILD"
CARGO_TARGET_DIR="$R465_BUILD/target" cargo build --offline --release \
    --manifest-path "$R465_BUILD/Cargo.toml" --features cuda
sha256sum "$R465_BUILD/src/main.rs" "$R465_BUILD/target/release/r465-wilson-mixture"
```

Use `CUDA_HOME` for a custom toolkit, and `LG_CUDA_ARCH` for the device
architecture if it differs from `sm_86`. The `cpu` selector works in the
CUDA build as a one-thread comparison. For an explicitly CPU-only build,
omit `--features cuda` and use a separate build directory.

After the registered cell gate and hardware claim, run one chain.

```sh
"$R465_BUILD/target/release/r465-wilson-mixture" CELL MODE REPLICA gpu \
    > "$R465_OUTPUT" 2> "$R465_LOG"
```

The registered cell IDs are 0, 2, 4, and 5. Mode 0 conditions on the
full field and mode 1 jointly refreshes the label and marked links.
Replica IDs are 0–3.
