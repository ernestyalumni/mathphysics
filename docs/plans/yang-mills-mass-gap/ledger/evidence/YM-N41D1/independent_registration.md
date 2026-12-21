# YM-N41D1 independent primitive reference registration

Target design 85f0db9d, notes/YM-N41D1-modular-common-frame.md, Section 5.1. Independent reviewer: Codex. Read the design note only for this implementation. The CUDA source and primary harness were not opened. Input conventions and CSV layout are shared prospectively through the PI so that the independent reduction and primary output can be compared exactly. No earlier D0 data were used.

Use standard-library Python arbitrary-precision signed integers in pairs (real, imaginary). Perform full row-column Gaussian-integer products before any modular reduction. Build the sparse axis maps as dense signed Gaussian-integer matrices and directly contract each batch; the reference does not use tiled kernels, CSR offsets, modular accumulation, or any primary code. Prove each registered prime by exhaustive trial division through its integer square root. Use exact two-prime CRT (with modular inverse and signed lift) and verify reconstruction for every output component plus signed boundary controls. Product of the two distinct primes must exceed twice the declared bound of 100000000000 for the additional CRT controls. The prescribed dense-hand signed CRT output uses bound 64. A single prime 101 is insufficient for bound 64 and must be rejected by the ABI preflight.

## Frozen fixture and schema

Primes in order 101 and 2147483647. For each prime, run the two GEMM fixtures in order dense_hand, dense_tile, followed by csr_hand3, csr_zero, csr_tile. For GEMM use numeric flags 0 through 15 with ta bit value 1, tb bit value 2, ca bit value 4 and cb bit value 8. For dense_hand, apply transpose and conjugation to the original explicitly stored matrices in the design note. For dense_tile, mathematical dimensions are m=19, n=23, k=17. Generate logical matrices of shapes 19 by 17 and 17 by 23 from the exact formulas of the note, transpose their physical storage for each corresponding transpose flag, then interpret the flags. Conjugation is applied by the logical operation, never pre-conjugated in storage. This tests partial tiles without changing logical matrix dimensions in the transpose cases. CSR uses flags zero and the following three independent dense-map controls.

- csr_hand3 uses the declared outer=2,source=3,inner=2 batches and a third all-zero target row appended after the two registered rows.
- csr_zero uses outer=1,source=3,target=2,inner=2 and a completely zero map. Its output must be zero for every input.
- csr_tile uses outer=3,source=9,target=7,inner=19. Row r=3 is empty. Every other row has sorted distinct columns {r mod 9,(r+2) mod 9,(2r+5) mod 9} with value (3r-2c+1,r+c-4). For batch b, source s and inner l, X(b,s,l)=(2b+3s-5l+1,bs+2l-7).

CSV columns: kind,fixture,p,ta,ca,tb,cb,batch,row,col,re,im,status. Iterate numerical flags in increasing order and output entries in lexicographic batch,row,col order. The canonical modular pair output status is 0. Use batch=0 on GEMM.

Expected count per prime: dense_hand 64, dense_tile 6992, csr_hand3 12, csr_zero 4, csr_tile 399, total 7471, both primes 14942. After the prime blocks emit 4 signed CRT rows with kind crt, fixture crt_hand, modulus 101*2147483647, flags=0, batch=0, statuses 0 and exact reconstructed real/imaginary components for AB.

Finally 13 expected rejection rows, kind invalid, batch=row=col=-1, flags and real/imaginary components all zero, status=2, in the agreed order:

| Fixture | p | Expected invalid condition |
|---|---:|---|
| gemm_bad_prime | 15 | composite modulus |
| gemm_bad_flags | 101 | flag outside the four defined bits |
| gemm_bad_residue | 101 | noncanonical residue |
| gemm_small_cap | 101 | insufficient device bytes |
| gemm_size_overflow | 101 | shape/byte product overflow |
| gemm_null_output | 101 | nonempty null output |
| csr_bad_row_end | 101 | incorrect final offset |
| csr_bad_row_order | 101 | decreasing row offsets |
| csr_bad_column | 101 | column outside source extent |
| csr_bad_residue | 101 | noncanonical residue |
| csr_small_cap | 101 | insufficient device bytes |
| csr_zero_axis | 101 | zero extent rather than empty stored row |
| crt_insufficient | 101 | modulus product <= twice the signed bound |

The independent script writes the expected rejection records from these agreed validation semantics. It cannot itself validate the actual device ABI rejection behavior, which must be checked against the primary harness. Literal end marker # END on a separate line.

## Decision and resources

Exact equality of the entire CSV is required, including order, status rows and end marker. Direct handwritten AB and LX controls in the design note must equal the exact loops. Prime tests must pass and each signed CRT check must reconstruct the exact original integer. Additional signed Gaussian CRT controls include values at +/-100000000000, individual-prime boundaries, zero and small signs. Any discrepancy is reported, not silently repaired. A primary harness status mismatch, compile failure or a missing row remains unresolved unless addressed separately with a frozen correction.

No numerical execution before the independent source and the primary harness/fixture schema are both frozen. CPU only, one nice-19 CPU, 60 seconds, 128 MiB virtual address cap and a fresh ym-mon sample and local hardware claim/release. Raw results remain on the mounted data drive. No GPU, no hosted model, no primary source access to form the reference. This is an exact primitive conformance test and establishes no physical common-frame moment, N41 sign or mass-gap statement.
