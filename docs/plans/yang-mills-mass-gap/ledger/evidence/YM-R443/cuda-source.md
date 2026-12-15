# CUDA exterior trace reader

The fusion, square, vertical, and reduction kernels are adapted from YM-R428c C2, revision `4ac059ee`, file `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R428c/cube/fusion.cu`, blob `88512606e43b7defd391a4ae6820a7f4d8c244ce`. The R443 source keeps the full upper and vertical pair matrices. It computes the upper tensor's vertical contraction once, then pairs it with the full lower tensor and a separately built exterior lower tensor. Each exterior horizontal pair retains its single physical seam link. The deleted partner contributes one at label zero.

Build and run only after the independent source and inputs are frozen and the hardware claim is recorded.

```sh
nvcc -std=c++17 -O2 -arch=sm_86 exterior_fusion.cu -o "$BUILD/exterior_fusion"
timeout 180s "$BUILD/exterior_fusion" < "$INPUT" > "$OUTPUT"
```

The input is one line `ID K PRIME W0 ... WK` per case and modulus. Weights may be given as nonnegative decimal integers or canonical modular residues. Output is two rows per input line, `full` followed by `ext`. Each row has the case ID, modulus, and all eight twisted residues in mask order, with bits 1, 2, and 4 for x, y, and z. The default calculation computes every mask separately in both geometries.

Use `--drop-lower-pairs` to delete both members of all four lower horizontal pairs. Use `--lose-lower-seams` to ignore the twist signs on only the four surviving lower links. Both flags retain the same output schema and the full rows. The second flag should preserve mask zero. Diagnostics go to standard error.

A batch has at most 32 jobs, each containing a case and one twist. At \(K=8\), \(d=17\) and each dense buffer has \(d^4=83{,}521\) words per job. The transformed upper tensor stays in one buffer and the path and square buffers are reused for the lower tensor after the full reduction. The maximum program-owned device allocation is below 34 million bytes. Per square kernel block the shared arrays use 2,176 bytes. The square reduces at most \(d^2=289\) nonzero products in a 64-bit sum, the final thread loop reduces at most \(\lceil d^4/256\rceil=327\), and each factor is below \(2^{26}\). All these intermediate sums are below \(2^{61}\). The largest pilot cap is \(K=2\), where each of the two horizontal squares has only \(25^3\) product terms per twist. The registered pilot still requires the measured time and independent equality gates.
