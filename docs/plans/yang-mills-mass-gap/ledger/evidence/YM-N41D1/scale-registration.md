# YM-N41D1 V1. Prospective exact scaled-GEMM validation

**Pre-data design.** V0 checked the bounded modular dense and CSR operations at small shapes, including all flags, partial tiles, signed CRT, and invalid controls. This V1 packet tests only the unchanged dense zero-flag kernel at shapes representative of the cap-two and worst cap-five shared-frame \(W\) generation. It is not a tensor recoupling, magnetic law integration, Wilson measurement, or speed prediction for a full N41 moment.

Dependencies: V0 primary primitive and independent fixture receipts at bfa4fb629. The `modular_contract.cu` source is unchanged. This packet's primary source `validate_scale.py` and an independently written direct rank-two reference must be separately frozen before any acquisition. The existing V0 compiled library may be reused only after matching its sealed source and binary hashes; a rebuild is separately recorded with the same V0 compile flags.

## Fixed shapes and exact inputs

| Shape | m | n | k | Prime p | Output residue pairs | Binary output bytes |
|---|---:|---:|---:|---:|---:|---:|
| cap2 | 81 | 81 | 9 | 2147483629 | 6,561 | 52,488 |
| cap5 | 1,296 | 1,296 | 36 | 2147483647 | 1,679,616 | 13,436,928 |

Each shape is one invocation with flags zero. All indices below are zero based; \(i_{\rm im}\) denotes the imaginary unit. Generate two separable exact Gaussian-integer rank-two inputs,

\[
 A_{i\ell}=\sum_{a=0}^1 u_a(i)v_a(\ell),\qquad
 B_{\ell j}=\sum_{b=0}^1 w_b(\ell)z_b(j),
\]
\[
\begin{array}{ll}
 u_0(i)=-(i+1)+i_{\rm im}(2i+3),&
 u_1(i)=-(2i+5)+i_{\rm im}(i+7),\\
 v_0(\ell)=3\ell+2+i_{\rm im}(\ell+1),&
 v_1(\ell)=\ell+4+i_{\rm im}(2\ell+1),\\
 w_0(\ell)=-(4\ell+3)+i_{\rm im}(3\ell+5),&
 w_1(\ell)=-(\ell+8)+i_{\rm im}(2\ell+7),\\
 z_0(j)=j+6+i_{\rm im}(2j+1),&
 z_1(j)=3j+1+i_{\rm im}(j+2).
\end{array}
\]

Map each signed real and imaginary integer separately to its canonical residue modulo the indicated prime. All the contributing real parts of \(u_a v_a,w_bz_b\) are strictly negative: the first factor has negative real and positive imaginary part, while the second factor has both parts positive. At the maximum registered indices \(i,j\le1295,\ell\le35\), the absolute real part of \(A\) is at most \(425667\), and that of \(B\) at most \(738020\), by summing the two real product bounds. Thus every real-input residue lies between \(p-10^6\) and \(p-1\). This specifically stresses large-residue products near the 31-bit limit. The harness checks that bound and canonicality. No floating arithmetic is used in input or output computation: Python exact integers create the input, and the unchanged CUDA kernel multiplies uint64 products and reduces modulo \(p\) before adding canonical uint32 residues.

## Independent exact result

The independent reader uses the four scalar inner products
\[
 S_{ab}=\sum_{\ell=0}^{k-1}v_a(\ell)w_b(\ell),\quad a,b=0,1,
 \qquad (AB)_{ij}=\sum_{a,b=0}^1 u_a(i)S_{ab}z_b(j).
\]
It evaluates the signed Gaussian integers or their exact modular equivalents, then constructs every expected row-major entry. This is independent of the tiled CUDA reduction over \(k\). It must regenerate and hash both input matrices as well as the entire expected output binary. It may perform any exact algebraic simplification of the four inner products, but must use the declared factors, not a product fitted to primary output. No full dense reference multiplication is needed.

## Output and decisions

For each shape the raw file is exactly row-major adjacent pairs of little-endian uint32 real and imaginary residues, canonical in \([0,p)\), with no header, line terminator or padding. Input hashes use the identical row-major pair representation. On success the primary harness emits a fresh binary file and JSON metadata on standard output, including m,n,k,p, flags, actual status, input A/B SHA-256, output SHA-256 and bytes, explicit device allocation count and canonicality. No existing file may be overwritten. A failed run is preserved separately with its status/metadata; it cannot contribute accepted observations.

Decision: exit zero, canonical output, exact declared byte length, byte-for-byte equality or equal SHA-256 against the whole independently generated output, and exact input hash agreement. Require both registered shapes to pass. Prediction: both exact comparisons pass, including all output entries; no runtime prediction apart from the bounded completion requirement. Any failure blocks claims at the larger shape. No speed inference for the end-to-end N41 contraction follows.

## Resources and one-run discipline

The three actual explicit device arrays of the zero-flag GEMM have total sizes
- cap2: \(8(81\cdot9+9\cdot81+81^2)=64152\) bytes.
- cap5: \(8(1296\cdot36+36\cdot1296+1296^2)=14183424\) bytes.

Each shape is capped at 180s wall time and 512 MiB explicit device allocation, with one low-priority host process, host resident memory target under 512 MiB and monitored. CUDA context/driver memory is distinct from those exact explicit byte counts. It may reserve larger host virtual address ranges; no CUDA-host address-space cap is imposed. There is no laptop GPU allocation. The desktop RTX 3060 is eligible only with a fresh ym-mon sample and an available device claim. Record and release each claim. One primary invocation per shape, separate sealed binaries and logs. No parameter, shape, kernel, fixture or resource changes after data. A failed attempt is preserved before any prospectively registered recovery.

Use the same external compiled library from V0 after matching the sealed source and library SHA-256. If a rebuild is required, the registered V0 single-CPU compilation applies. Representative commands in an approved isolated scratch/data area:

    timeout 180s nice -n 19 python3 -B validate_scale.py "$BUILD/libn41d1.so" cap2 "$SCRATCH/cap2-primary.bin" > "$SCRATCH/cap2-primary.json"
    timeout 180s nice -n 19 python3 -B validate_scale.py "$BUILD/libn41d1.so" cap5 "$SCRATCH/cap5-primary.bin" > "$SCRATCH/cap5-primary.json"

Run only after independent source freeze, recorded PI dispatch and fresh resource sample. Archive elapsed time, resident memory, library/source identities, hashes and the independent comparison. This packet is strictly a representative **matrix primitive** test; the exact recoupling input generation, color Gram, linked common-frame six-moment harness, and uniform physical-row bounds remain unexecuted.
