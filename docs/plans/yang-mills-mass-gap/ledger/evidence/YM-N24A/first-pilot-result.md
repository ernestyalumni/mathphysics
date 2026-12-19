# YM-N24A first two CUDA pilot cases

## Status

Both required initial pilots pass all registered producer gates and
the independent arithmetic comparison, with both merge orders and
both alternate-axis cycles. This is a bounded finite O(3) tensor
calibration at beta 0.1, ell=1; no cutoff or thermodynamic
convergence claim. The CPU oracle is on a Codex-named branch and
the present producer is Codex: treat the current comparison as
same-model-family development calibration with independent
arithmetic constructions until independent-family review.

## Build and preflight

Producer frozen at 048f0ac6f, comparator at 98e0cbe72.
The initial CPU oracle source and detailed stream were inspected
after the producer freeze. Sealed CPU source d5b76a337;
direct CPU stream SHA-256
223ad784701b56b3ed36c015945e619f19b62076e0a1464bc4dca7dd28d0bc0d
matches its public record.

Built with NVCC 13.0, sm_86:
  nvcc -O3 -std=c++17 -arch=sm_86 symmetric_a.cu -lcublas -lcusolver -o symmetric_a
Build wall time 10.25 s, peak RSS 328704 KiB, zero compiler stderr.
Binary SHA-256 8b6157377f858de3452785b07121d02b7d0d720f9db8bb20f037f03d5ff3ab35.
The first invocation selected a numeric CUDA device index
without setting the ordering and exited at cuBLAS initialization
with status 8, before any JSON header or tensor record
was emitted. The likely cause is the default CUDA order
differing from the monitor's device numbering and selecting
an unsupported device. Preserve that failed preflight receipt
privately. The retry selected the actual RTX3060 by its device
UUID with CUDA_DEVICE_ORDER=PCI_BUS_ID. No source or gate
changed. Both subsequent runs report free device memory
12303335424 bytes and remain below the array budget.

## Registered data

For beta=0.1, ell=1:

| cap | merge | rank | retained Gram fraction | Z22 ratio | Z24 ratio |
|---:|---|---:|---:|---:|---:|
| 8 | v | 8 | 0.9999613562016071 | 0.9999902220542193 | 0.9999802570066344 |
| 8 | vh | 8 | 0.9999902295470099 | 0.9999739644209228 | 0.9999802569731510 |
| 8 | h | 8 | 0.9999613562016071 | 0.9999902220542188 | 0.9999999999878865 |
| 8 | hv | 8 | 0.9999902295470099 | 0.9999739644209232 | 0.9999738208821565 |
| full | v | 16 | 1 | 0.9999999999999993 | 0.9999999999999983 |
| full | vh | 16 | 1 | 1.0000000000000002 | 1.0000000000000002 |
| full | h | 16 | 1 | 0.9999999999999991 | 0.9999999999999981 |
| full | hv | 16 | 1 | 0.9999999999999993 | 0.9999999999999986 |

The maximum producer block reconstruction residual over the eight
merges is below \(4.6\times10^{-17}\); the largest dense versus
multiplet spectral error divided by the Gram norm is below
\(2.2\times10^{-16}\). In the full cases the maximum reconstruction
error is below \(4.4\times10^{-16}\), and the deliberately
incorrect right-face transpose errors range from 0.1115 to
0.168. Thus the reconstruction controls discriminate the wrong
orientation. All full-rank trace controls pass. The capped trace
ratios vary with merge order and geometry as expected for
compression; exact preservation under compression was not a gate.

The independent CPU comparator reports 237 checks at cap 8,
293 checks at full rank, with no failures and maximum errors
scaled to the respective tolerances \(6.873\times10^{-5}\)
and \(3.867\times10^{-5}\). Both PASS. The two producer runs
took 0.52 and 0.42 s, peak RSS below 433 MB, with respective
array planning peaks 663552 and 3186688 bytes. The CPU comparisons
took 0.31 and 0.14 s, each below 34 MB RSS.

Private output SHA-256 receipts in the registered order:

- cap 8 producer
  981feaa93ac5c1640b60692fcd9afd8c3ddc45e7524c77043ca491a6c32bdad6
- full producer
  971e9be21a052db486acc330cbc158dcb5584264090d5fb70de8f14cbdbd3bf6
- cap 8 comparison
  cd33a75ff9180164bee65e89373153fbbaee9b390f2841746169f9d678f3b5ac
- full comparison
  a36d5864c3f6233c9bc5c9d862072ede0739840f86392a8d3ec045b896948164

The remaining registered grid cases were not included in this
first short slot, which was released for other tensor controls.
They may be run with the unchanged frozen gates after another
allocation. No case beyond these two is asserted to have passed.
