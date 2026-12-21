# YM-N41D1 V1. Representative scaled modular GEMM result

**PASS for the two registered representative matrix shapes.** No N41 common-frame coefficient tensor or physical moment was evaluated.

Registration and primary harness: f8a1d0111. Independently generated exact rank-two reference source froze at 7810fe537 before any run. Both source and output freezes preceded comparison. The primitive library used the unchanged V0 source and matched its sealed binary SHA-256

    6cdf24670973caa74dbe30d6ea266c605d1e10301dc11ebe3a66c822359fa129

The two registered single GPU runs occurred on the desktop RTX 3060 at nice 19, each under the 180-second limit and explicit 512 MiB device-allocation cap. One invocation per shape succeeded with status zero, no retries or compilation, and separate resource claims were released. No laptop GPU was used.

| Shape (m,n,k) | Prime | Full output bytes | Exact explicit device bytes | Measured process wall time | Peak host resident memory |
|---|---:|---:|---:|---:|---:|
| (81,81,9) | 2147483629 | 52,488 | 64,152 | 0.34s | 112440 KiB |
| (1296,1296,36) | 2147483647 | 13,436,928 | 14,183,424 | 1.32s | 160804 KiB |

Wall times include input construction, CUDA initialization, host/device copies, modular arithmetic, output verification, and writing the full binary. CUDA context/driver memory is distinct from the exact explicit allocation count; its peak was not sampled in these short runs. These are measured end-to-end **primitive fixture** times, not a projected recoupling cost.

## Sealed checks

The primary JSON metadata (copied with no private paths or environment details) give status, canonicality and complete input/output hashes.

| Shape | Output SHA-256 |
|---|---|
| cap2 | c1236045dfbf33cc0482bb13da3bca27e5bacc381e2a90647676d63c7ce956c8 |
| cap5 | 4cf14da9c4902b8b2bf75af82eae14b257e700c3c9665bb7660d52bfa850a687 |

The independent exact reader used the four scalar inner products of the fixed separable Gaussian-integer factors and exact outer products, not the GPU's tiled reduction over the inner dimension. The PI checked the sealed GPU and independent binaries byte for byte: both comparisons were identical. All A/B/C hashes, declared shapes and primes, canonical statuses, and sizes agree. This accounts for all 6,561 and 1,679,616 Gaussian residue pairs. The binary payloads remain archived with their hashes; the deterministic input generator and receipt suffice to replay without storing an extra 13.49 MB in the public repository.

These checks establish exact modular multiplication at the two **representative shapes**. They do not establish shared-frame coefficient generation, fusion channels, color projection, scalar moment reconstruction, or a physical N35 angle. The next consumer is a separately registered, cap-two streamed axis-contraction harness.
