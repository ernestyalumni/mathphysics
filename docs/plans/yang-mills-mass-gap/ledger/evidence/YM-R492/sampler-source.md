# R492 tempered Wilson seam sampler

The adapter verifies the R482 preparation source and its generated
Rust source at `8c1ee373`. It reuses the verified R482 geometry,
fixed-stage handles, bias, positive normalizer, label probabilities,
Philox decision, and joint marked-link refresh. It factors the two
posterior vectors out of the inherited decision path so they can
also be read at the high rung without drawing a label. The native
crate remains pinned at `8090d9a921c3697420cc8a3e924ccf0a1916b8f3`.

Each rung runs the inherited joint Gibbs refresh every four composite
updates. Every sixteen updates the new runtime proposes the registered
adjacent exchanges. It uses the compensated sum of signed plaquette
half-traces. A successful exchange swaps the field, seam stage, and
origin tag, then uploads the new field to the recipient slot's stage
handle. The slot retains its temperature, Philox keys, native sweep
count, and fixed-sign handle pool. The initial tag is its rung index.

The ASCII ledger starts with all the burn-in proposals. Its global
barrier ID starts at zero with update 16 and alternating lower-rung
parity starts even. The first postburn barrier is 64 at update 1040.
Each `SWAP` gives the two states before the proposed exchange. The
`HIGH` rows follow the exchange at postburn ordinals 3, 7, ..., 1023,
when the high rung participates in the adjacent pairing. They give
the raw and joint endpoint probabilities at color zero. The 64
ordinals congruent to 15 modulo 16 also contain both pre-swap fields,
so the high rung's post-swap field can be selected for an independent
posterior check. The endpoint bias correction remains `-0.9`.

Under the pre-data audit amendment `b97c3a42`, postburn ordinals
15 and 16 in each consecutive set of 16 are audited. Each
`AUDIT chain barrier rung slot` line indexes the next field in the
companion file. Slot 0 identifies the lower rung and slot 1 the upper
rung of that pair. The byte offset is 32,768 times the zero-based
audit record ordinal. Each field is in R491 order with scalar-first
native plus-Pauli quaternions stored as little-endian IEEE binary64.
Direction is fastest within a site, and coordinate zero is fastest
among sites. The two fields are captured before any successful swap
mutates them.

A complete chain has 3,808 `SWAP` rows, 896 `AUDIT` rows, and 256
`HIGH` rows. The audit companion is 29,360,128 bytes. The sampler
checks the audit norm and payload counts, the native sweep, and the
origin-tag permutation. The explicit handle allocations total about
7.8 MB per chain, plus CUDA allocator and context overhead.

## Build and replay

Use an isolated build directory on the mounted data drive and the
pinned Git objects. Generate the standalone crate, then build offline.

```sh
python3 -I -B docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R492/prepare_r492.py "$R492_BUILD"
CARGO_TARGET_DIR="$R492_BUILD/target" cargo build --offline --release \
    --manifest-path "$R492_BUILD/Cargo.toml" --features cuda
sha256sum "$R492_BUILD/src/main.rs" "$R492_BUILD/target/release/r492"
```

Use `CUDA_HOME` and `LG_CUDA_ARCH` to select the installed toolkit
and device architecture. The default architecture is `sm_86`.
A build staged on another device should keep the generated Rust
source byte-identical and point the manifest to its verified
native dependency. For a CPU-only build omit `--features cuda`
and use a separate target directory.

Once the registered reader and executable digests are frozen and
the device claim is in place, use one new private audit path per
chain.

```sh
"$R492_BUILD/target/release/r492" CHAIN gpu "$R492_AUDIT" \
    > "$R492_LEDGER" 2> "$R492_LOG"
```

The chain ID is 0–3. The `cpu` backend uses one host thread. If the
audit path is omitted, the sampler creates `r492-audit-CHAIN.bin`
in the working directory. Use a private working directory for that
form. Both forms require a new companion file.
