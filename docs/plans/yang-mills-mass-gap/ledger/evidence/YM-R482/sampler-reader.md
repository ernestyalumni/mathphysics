# R482 frozen-bias sampler and quaternion reader

The adapter assembles the native sampler and quaternion reader from
SHA-256-verified R470 sources at `2469a98b`. It checks the prior R470
assembler, Rust acquisition fragment, and Python quaternion reader
individually. The upstream R470 assembler verifies its R461 and R465
inputs. The R482 adapter checks the clean native Rust tree
`8090d9a921c3697420cc8a3e924ccf0a1916b8f3` and bundles the pinned
R461 quaternion dependency beside the generated reader.

The sampler and reader insert the same registered stage bias vector
from a single integer-cent table. Their two posterior laws, full
checkerboard geometry, and Philox counters follow R470. R482 changes
the header, sequence seed family, and cell 2 schedule. The sampler
retains the exact integer-cent endpoint correction alongside both
sets of raw endpoint probability means on stderr. Bias-corrected log
odds use $b_0-b_{16}$, which is $-0.9$ for cell 2.

The quaternion reader recomputes the raw and marked-link conditional
posterior vectors on every printed frame. It checks the active
endpoints and exact Philox decision, including the threshold-tie
gate. It checks the interacting footer against the exact set of
switch counts feasible with the recorded stages and intervening
barriers. At beta zero it replays the complete stage path and footer.
Its output schema is the prior `sheet` rows followed by one
`switches` row per chain.

Cell 2 has 196,608 composite updates and 49,152 barriers per chain.
Of these, 32,768 are postburn refreshes. The printed links are the
color-zero view at every cell 2 frame, while both colors continue
alternating at all barriers. The GPU field downloads total 1.5 GiB
per full chain. The joint mode uploads the same volume, and the
full-field mode uploads after stage switches.

## Build

Run from the frozen R482 worktree on a machine with the pinned Git
objects available. Set `R482_BUILD` to a dedicated build directory
on the mounted data drive.

```sh
python3 -I -B docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R482/prepare_r482.py "$R482_BUILD"
CARGO_TARGET_DIR="$R482_BUILD/target" cargo build --offline --release \
    --manifest-path "$R482_BUILD/Cargo.toml" --features cuda
sha256sum "$R482_BUILD/src/main.rs" "$R482_BUILD/sheet_quaternion.py" \
    "$R482_BUILD/bridge_quaternion.py" "$R482_BUILD/target/release/r482-wilson-sheet"
```

Use `CUDA_HOME` for a custom toolkit and `LG_CUDA_ARCH` if the device
architecture differs from `sm_86`. Omit `--features cuda` and use a
separate target directory for a CPU-only build. If copying the
assembled source to another device, preserve its digest and verify
the clean native crate tree there. The path dependency in the
generated manifest must point to that machine's local crate.

## Acquire and reduce

After the registered reader and binary freezes, cell gate, and device
claim, run one chain with the registered device assignment.

```sh
"$R482_BUILD/target/release/r482-wilson-sheet" CELL MODE REPLICA gpu \
    > "$R482_CHAIN" 2> "$R482_LOG"
python3 -I -B "$R482_BUILD/sheet_quaternion.py" "$R482_CHAIN" > "$R482_QUATERNION_ROWS"
```

Cell IDs are 0–2, mode IDs are 0–1, and replica IDs are 0–3.
The quaternion reader can use `-` for stdin. Keep its bundled
`bridge_quaternion.py` in the same build directory. The sampler's
`cpu` selector uses one thread.
