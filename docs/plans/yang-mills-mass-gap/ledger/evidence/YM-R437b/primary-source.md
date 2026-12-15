# Original-coordinate R437b producer

Build the reader and emit a fresh input using paths on the mounted data drive. Run each stage only after the two sources are frozen and the stage has a logged machine claim.

```sh
nvcc -std=c++17 -O2 -arch=sm_86 patch_fourth.cu -o "$BUILD/patch_fourth"
python3 -I -B emit_primary.py "$OUT/primary-input.bin"
timeout 180s "$BUILD/patch_fourth" --pilot "$OUT/primary-input.bin" \
    > "$OUT/primary-pilot.txt" 2> "$OUT/primary-pilot.log"
```

After the first-prime gate passes, use `--production` with the same input and a distinct output file under the registered 35-minute claim. Choose the visible GPU before launching. Both commands emit only the `patch4` rows specified in `design.md` and put timing diagnostics on standard error.

The binary input has the eight bytes `YR437BP1`, then the two little-endian 32-bit words `8192, 8`. Two length-8192 little-endian 64-bit rows contain `m0, m1`. Each sector in ascending order supplies three length-8192 little-endian 32-bit rows containing the two integral electric roots and their pivot-zero patch patterns. The emitter uses the existing R437 geometry and a fixed interacting coupling. The CUDA program constructs the three vectors from the registered tilts and retains the full prescribed charge-sector order.

## Channel count and allocation

Write `h_ab(u) = m_a(u) m_b(u XOR v)` at a fixed difference. For the two diagonal convolution channels the sum is `(h00+h11)*(G00+G11) + (h01+h10)*(2G01)` and the difference is `(h00-h11)*(G00-G11)`. The two off-diagonal channels have sum `(h01+h10)*(G00+G11) + (h00+h11)*(2G01)` and difference `(h01-h10)*(G00-G11)`. Convolution is XOR. Consequently two paired forward/inverse passes use eight transforms for a nonempty difference. The third shared row accumulates \(B_v\) while the pairs reuse their first two rows. The unnormalized transform and the sum/difference expansion leave a common divisor \(2N\) in \(B_v\), which the host removes squared after modular summation. Empty uses two transforms with a common divisor \(N\).

The global arrays request 1,642,496 bytes. A nonempty block uses 96 KiB of opt-in dynamic shared memory and 1 KiB of static reduction storage. Empty uses 32 KiB of dynamic shared memory. A batch covers 128 differences in each sector. No dense transfer or inter-batch matrix is stored.

Ignoring the small spectrum preparation, the pilot uses \(8\cdot8192\cdot(2+8+8)=1{,}179{,}648\) length-8192 transforms. This is about 62.8 billion Walsh butterflies, compared with about 60.1 billion in the earlier R435 original-basis one-prime full pilot. The operation counts do not account for differences in occupancy, modular products, or kernel time. Use the measured gate and row agreement in the design.
