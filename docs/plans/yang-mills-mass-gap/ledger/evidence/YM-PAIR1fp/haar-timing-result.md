# PAIR1fp Haar calibration and timing-only capacity result

Frozen primary source 9134e1de6 with header-only compatibility
amendment 58c05771e and independent reader a7b487c6c.
The independent synthetic comparison 881787ce passed before
the Haar cell (all 51 numeric fields agreed to maximum
scaled difference 2.78e-17 and flags/keys/nulls matched).

Both registered GPU cells below ran once on the selected
desktop RTX3060, with separate fresh monitor samples and
claims/releases. Complete raw and per-column H sidecar
END markers and successful process exit were required.
Both were followed by separate bounded primary CPU
reductions with the sidecar required.

| Cell | Raw data rows | H sidecar rows | Wall s | Host max RSS KiB | Explicit device bytes |
|---|---:|---:|---:|---:|---:|
| Haar | 64 | 2,048 | 0.32 | 107,928 | 47,049,096 |
| Timing | 8 | 128 | 0.47 | 107,696 | 3,513,096 |

No cell failed or retried. No benchmark was acquired.

## Haar

The beta-zero cell used 64 independent Haar roots and
10 conditional paths of one sweep per root. Every
H middle and endpoint accepted on the first proposal,
maximum tilt attempt one, failure flags zero. The primary
reducer verified all repeated metadata and exact sidecar
aggregates, returned HAAR_PASS, exit zero, 0.06 seconds,
18,768 KiB peak RSS. The five signed component means
(L_C,U_C,L_S,U_S,V_a) were approximately

    0.304996, 0.237059, 0.228765, 0.331413, 0.030938

within the fixed ideal expectation calibration radii
for (1/4,1/4,1/4,1/4,0). The auxiliary exposure ratio
was undefined as expected. The independent Haar gate
2e85d372 passed all metadata, sidecar, 68 numeric
fields, keys and null/decision flags, maximum scaled
difference 2.78e-17.

Haar seals:

- Raw: 80c90ab65bb0ecd478013eea979699195fd5f711748259a231b67ce13c72b927
- H sidecar: f0d0a4324deba75b5d933fa37d934f46eda5e826f05e75bd833e1b56f3b6ea9a
- Stderr: 6874b9197b1268bb7ae2f5ff0635720d80850a75b8d9235079a8a8232f6e152f
- Primary reduction: 5ad4f0ae8c71d431529d62f30991810c03f0c1437517be785fc0cfbdf3fae0d5

## Timing-only capacity

After the independent Haar gate, the PI dispatched the
separate four-root benchmark-beta timing cell. It retained
exactly one root per stream, two checkpoints on identical
inner paths, and the mandatory H column sidecar. The cell
is not pooled with any later 64-root acquisition. It
supplies no exposure estimate.

The exact recorded timing fields were:

    outer_seconds=0.107121216
    H_seconds=0.012931066
    inner_seconds=0.047567561

The predeclared capacity projection 3 outer + 16 (H+inner)
+30 was 31.28934168 seconds, below the registered 600-second
bound. All 128 H columns together needed 233 middle
proposals (maximum seven), and 256 corrected endpoint
proposals (maximum one). The maximum certified represented
field error was below 3.80e-13, maximum logZ interval
width below 1.51e-13; no ambiguity or cap failure.
The maximum tilt attempt count was six. These are
observed capacity counters, not expected acceptance or
a certificate of the numerical continuous sampling law.

The primary timing reducer required the sealed raw,
sidecar and separately checked stderr, passed all keys and
aggregates and returned TIMING_PASS, exit zero, 0.06 seconds
wall and 17,484 KiB maximum RSS.

Timing seals:

- Raw: 8aa3f3439b4be4825a7778ff2752fc14b7f84a702295c59f64188edd1699fe7e
- H sidecar: d7ff3e64eda3f9eb832f70dd07bd80a81c0679c36216fe9f6c24fee2fe816de2
- Stderr: 95394a7abdb9b73b9f1792f1f2acae562c2fbbc9c21a2b084c5654147c0ba922
- Primary reduction: f1b3e17107ed5b0675ddd2c659329e796cb881a43a4849194767ca865baa43f0

All CPU and GPU claims released. The independent timing
comparison and cross-family source review remain gates
for any separately dispatched benchmark. The outer
equilibrium and actual CL density-ratio exposure questions
remain open.
