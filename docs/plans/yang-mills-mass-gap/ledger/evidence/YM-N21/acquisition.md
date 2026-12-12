# YM-N21 | Fresh acquisition receipt

The design and the new seed ranges were registered at `e32855da`. The reduction patch was frozen at `51c43a85`. The previously built N20 release sampler, registered at `0cc7145a`, was reused unchanged. The reducer is specific to N21. The sampler and reducer passed the checks in `fixtures.txt` before the first new stream. The 24 controls and their eligibility decision were sealed at `e8a7840e`, before the first production launch. The verdict-free manifest of all streams was committed at `639f8780` before production scoring.

## Run log

All times are UTC on December 12, 2026. The worker total sums the sampler's timed update and observation loops. Elapsed time sums whole-chain acquisition, compression and validation times, including setup and teardown. Each stream was acquired serially on the same non-display compute device with one low-priority CPU feeder.

| Phase | Start | End | Streams | Draws per stream | Worker seconds | Elapsed seconds | Compressed bytes |
|---|---|---|---:|---:|---:|---:|---:|
| Native pilot | 03:08:20 | 03:12:21 | 8 | 1,024 | 237.734 | 240.94 | 12,171,085 |
| Haar null | 03:12:21 | 03:13:48 | 16 | 256 | 81.160 | 86.40 | 6,468,757 |
| Production | 03:14:16 | 05:26:47 | 256 | 1,024 | 7,853.510 | 7,950.88 | 389,471,674 |

There were 280 distinct scheduled seeds, 280 distinct compressed SHA-256 digests, no technical failures and no incomplete files. The total compressed observation size was 408,111,516 bytes. All record counts, update counters, finite fields, zstd end markers and header fields were checked before each stream was accepted. Every compressed digest was recomputed at the seal, completed at 05:27:06. The 24 control entries occur first in the 280-row manifest in exactly the order of `controls-n6.sha256`. The three phases use numeric chain order, including indices 100 through 255.

## Command and input provenance

The sampler source is `Rust/lattice-gauge/examples/joint_boundary_swap.rs` with record format `../YM-N20/format.md`. The build recipe is `cargo build --offline --release --features cuda --example joint_boundary_swap` in the `Rust/lattice-gauge` crate. The following command templates identify the exact audit and per-chain arguments. The environment selected the one compute GPU, the CUDA 13.0 runtime and nice level 19. The controller checked all commands for nonzero exits and enforced a per-chain timeout at the remaining acquisition budget less 12 seconds. Each new file used exclusive creation and a temporary suffix through validation. Compression used zstd 1.4.8.

```sh
"$SAMPLER" audit
"$REDUCER" audit
"$SAMPLER" run 6 2.3898 "$SEED" "$START" 4096 1024 8 | zstd -q -1 -T1 -c
"$SAMPLER" run 6 0 "$SEED" "$START" 2 256 1 | zstd -q -1 -T1 -c
```

The interacting template applies to the pilot and production, and the zero-coupling template to the Haar phase. For each phase start the index $j$ at zero. Choose `hot` when $j\bmod4$ is 0 or 1, otherwise `cold`. The pilot seed is $7214103000+j$, the Haar seed $7214004000+j$, and the production seed $7214105000+j$. All chains use replica index zero. The two scores share the same held-out observations. See `freeze-n6.md` for the exact reduction commands.

| Input | SHA-256 |
|---|---|
| Reused sampler binary | `ac89ecfbeb7f27c55fc8afe3914c19b99d3e276f16e5385ec8f753232a611e05` |
| Frozen production reducer binary | `1f92a121f2a061b6b448315943c33c56bb6586adb8704797ce1e6458002f3d35` |
| `../YM-N20/fit-n6.txt` | `44c3e3db4963c0b5757b97750522360652b5bec6624df574334cee259e65e5aa` |
| `../YM-N20/marginal-n6-c0.txt` | `695fe98bbc36e92edfb7b16ec11586c3a28fb74d8fc44a0b2e35ffde5c659394` |
| `../YM-N20/marginal-n6-c1.txt` | `554ffa59b183c56889cd1528c5f653b02aef81708f64de0fddc004a7187deb00` |
| `controls-n6.sha256` | `825a2a1a997b64031d817be888d6b9772269fdfd365781067b8f4733f4b7fd1f` |
| `raw-n6.sha256` | `d83ad02dac158ffc7af133896d5b1e172f69d02971923d4db79ccd84daf6a87d` |

The binary hashes identify the executables used. Source builds on another toolchain can produce different binary hashes. The raw digests identify the compressed observations used for both reductions.
