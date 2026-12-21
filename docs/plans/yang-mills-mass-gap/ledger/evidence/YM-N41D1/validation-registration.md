# YM-N41D1 V0. Registered modular primitive validation

**Pre-data design.** This packet validates only the bounded CUDA C++ matrix and sparse-axis primitives of N41D1 Section 5.1. Neither cap-two nor cap-five physical recoupling is run here. No N41 moments are evaluated, no Bessel data are used, and no prior cap-one raw data or reader is reused. The primary kernel is `modular_contract.cu`; the primary fixture harness is `validate_primitive.py`. An independently written exact Gaussian-integer reader must freeze before either compilation or any output is generated.

## Fixed fixture definitions

Primes, in order: 101 and 2147483647 (the latter is \(2^{31}-1\)). The C ABI independently trial-tests their primality and canonical residue range. Use Gaussian pairs \(a+ib\mapsto(a\bmod p,b\bmod p)\), never a chosen square root of -1. Flags are the masks ta=1, tb=2, ca=4, cb=8 (transpose A/B, conjugate A/B). Iterate the encoded flags 0 through 15; the output columns present them as ta, ca, tb, cb.

At each prime, run in the following order.

1. `dense_hand` (kind gemm). The stored input matrices for every flag are

       A = [[1+2i, 3-i], [i, -2+4i]]
       B = [[2-i, -1], [5+3i, 2+2i]]

   with mathematical dimensions m=n=k=2. The no-flag exact product is [[22+7i, 7+2i], [-21+16i, -12+3i]]. All other flag combinations apply the corresponding transpose/conjugation to the stored square matrices.
2. `dense_tile` (kind gemm). Mathematical dimensions m=19,n=23,k=17. Zero-based coordinates i,j give base matrices A (m by k) with entry (3i-5j-7)+i_imag(ij-2), and B (k by n) with entry (2i+5j+1)+i_imag(i-3j). For ta or tb=1 transpose the respective base matrix in raw storage (k×m or n×k); do not pre-conjugate. The device flags must recover the base shape and apply the indicated conjugations. Iterate the same sixteen flags, and require every entry exact. This exercises all partial shared-memory edge tiles and rectangular adjoint indexing.
3. `csr_hand3` (kind csr). Outer=2, source_axis=3, target_axis=3, inner=2. The input batches are

       X0 = [[1+i,2-i],[3,-1+2i],[4-i,-2]]
       X1 = [[-3+i,0],[2+i,5],[1-i,-4+2i]].

   The map is [[1,-2i,0],[0,3+i,4],[0,0,0]], with row offsets [0,2,4,4]. Each output has a third all-zero row. The first two target rows are [[1-5i,6+i],[25-i,-13+5i]] and [[-1-3i,-10i],[9+i,-1+13i]], respectively.
4. `csr_zero`: outer=1, source_axis=3, target_axis=2, inner=2, the same first input batch above, two entirely empty CSR rows with offsets [0,0,0]. All four outputs zero.
5. `csr_tile`: outer=3, source_axis=9, target_axis=7, inner=19. Target row r=3 is empty; for every other zero-based row r choose sorted distinct columns c in {r mod 9, (r+2) mod 9, (2r+5) mod 9}. The map value at (r,c) is (3r-2c+1)+i_imag(r+c-4). The input at batch b, source s, inner lane l is (2b+3s-5l+1)+i_imag(bs+2l-7). The outputs span multiple CUDA thread blocks.

After both prime sequences, `crt_hand` (kind crt, p=101*2147483647) reconstruct the real and imaginary signed integer of each of the four no-flag square product entries. The registered absolute integer bound is 64, which follows by the displayed two-term signed complex products. Product of primes strictly exceeds twice this bound. Check the exact signed entries above, including negative real components. No rational denominator is needed for this primitive-only fixture.

Then emit the following invalid cases in order. All except the first use p=101. Both statuses 0 and 1 are failures for these cases; the expected argument rejection status is exactly 2.

| Fixture | Deliberate invalid input |
|---|---|
| gemm_bad_prime | composite 15; 1×1 otherwise valid |
| gemm_bad_flags | encoded flags=16, 1×1 |
| gemm_bad_residue | canonical real residue replaced by p |
| gemm_small_cap | 1-byte supplied device cap |
| gemm_size_overflow | m=size_t max, n=k=2, tiny dummy input |
| gemm_null_output | null output pointer, 1×1 |
| csr_bad_row_end | hand3 offsets [0,2,4,3], declared nnz=4 |
| csr_bad_row_order | hand3 offsets [0,3,2,4] |
| csr_bad_column | first hand3 column 3 for source_axis=3 |
| csr_bad_residue | first hand3 map residue replaced by p |
| csr_small_cap | hand3, 1-byte supplied cap |
| csr_zero_axis | hand3 with source_axis=0 |
| crt_insufficient | only p=101, declared bound64, product ≤2*64 (host rejection) |

The primary harness checks the displayed hand products, all zero rows of the zero case, signed CRT entries, the actual success/reject statuses, and canonical output residues. All other values are emitted and must be compared by the independent reader. No rounding tolerance is permitted.

## Output contract

CSV header, exact order:

    kind,fixture,p,ta,ca,tb,cb,batch,row,col,re,im,status

Valid modular rows report canonical nonnegative residues; CRT rows report signed integers with p the product. All coordinates are zero-based and lexicographic batch,row,col within a fixture/flag. Dense matrices use batch=0; CSR uses flags all zero. CRT flags all zero, batch=0. The invalid cases have kind=invalid, flags all zero, batch=row=col=-1, re=im=0, and status the rejection value. Each valid C ABI result requires status=0. A device failure produces a sentinel coordinates row with the actual status, thus cannot be mistaken for a complete expected result. A failed hand guard or invalid control gives primary exit one; preserve its outputs for review. Exact final line is `# END`.

Expected complete counts: per prime, 64 dense_hand, 6,992 dense_tile, 12 csr_hand3, 4 csr_zero, 399 csr_tile, total 7,471. Both primes total 14,942 modular rows, then four signed CRT rows and thirteen invalid rows. Prediction: every expected row, all exact values, all statuses and CRT guards pass. A failure blocks the next stage. The independent reader is to regenerate both rectangular matrices, all map rows, exact products under all flags, hand/zero/CRT cases and expected status/keys from this registration alone, with no primary harness or output until its source is frozen. It must reject missing, duplicated, unordered, or extraneous rows.

## Resource limits and commands

Execution is not authorized before both source freezes and PI dispatch. Claim the desktop GPU only (no laptop GPU). Obtain fresh ym-mon before claiming, and record release. GPU explicit tensor allocation cap 512 MiB, 180s wall limit for the harness, one process; the largest fixture and associated buffers are much smaller. CUDA context overhead is separate from the explicit ABI cap and should be observed on the claimed device. No full recoupling, training, or Wilson measurement.

Compile with one available CPU affinity, nice 19, initial 1 GiB address limit and 120s timeout. The build is a separate registered CPU claim. If the compiler needs more memory or time, preserve the failure and obtain a new coordinated cap before retrying. Use an external scratch directory on the data drive, with a mount check, for the shared library and raw CSV. Commands from this directory, with scratch set by the PI and a currently available logical CPU number:

    taskset -c CPU_NUMBER nice -n 19 timeout 120s nvcc -O3 -std=c++17 -arch=sm_86 -shared -Xcompiler -fPIC modular_contract.cu -o "$SCRATCH/libn41d1.so"
    timeout 180s nice -n 19 python3 -B validate_primitive.py "$SCRATCH/libn41d1.so" --device-byte-cap 536870912 > "$SCRATCH/primitive-primary.csv"

Apply the compile address cap within a subshell using ulimit -v 1048576; The harness host resident memory target is under 512 MiB and is monitored. CUDA can reserve large virtual address ranges independent of its resident memory, so no virtual-address-space cap is imposed on the harness. The explicit device allocation cap remains 512 MiB. The primitive output should be small. Freeze commands with actual scratch only in private coordination, never copy local absolute paths into public files. Record actual compilation/run status, source hashes, output SHA-256, peak monitored memory and elapsed time. Independent reader must verify after raw file sealing. A pass licenses the next *design* of cap-two local frame tables; it does not establish any physical row moment, linked common-frame contraction, or N35 sign.
