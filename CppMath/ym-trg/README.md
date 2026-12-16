# YM-R410: CUDA tensor-block calibration

This experiment makes one exact spatial block of a two-site anisotropic 2D Ising ring, then compresses its transfer matrix using a parity-preserving HOTRG-style isometry. It is an instrument calibration, not an iterative HOTRG solver, O(3) result, or Yang–Mills gap estimate.

## Build and run

From the repository root on either NVIDIA machine (CMake 3.20+, a CUDA C++17 toolchain, and Python 3 for tests):

```sh
build=/path/to/ym-trg-build   # any directory outside the source tree
cmake -S CppMath/ym-trg -B "$build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc
cmake --build "$build" --parallel 2
ctest --test-dir "$build" --output-on-failure
"$build/ym_trg" 0.31 0.47 2
```

The default target is SM 86 (desktop RTX 3060 and laptop RTX 3070); override with `-DCMAKE_CUDA_ARCHITECTURES=...`. On a multi-GPU machine set `CUDA_VISIBLE_DEVICES` to the intended CUDA device (prefer its UUID if ordering is ambiguous). There is no CPU fallback. On the laptop, keep the build on its mounted data drive. The experiment requires no datasets or external numerical libraries.

Inputs are spatial coupling `Kx`, temporal coupling `Kt` (both in `[0,2]`), and retained rank 1–4. The width-two ring includes both oriented spatial bonds. The CUDA kernel contracts the two local tensors in FP64; the host computes the Gram isometry and the full and compressed parity spectra. JSON reports spectra grouped even then odd, the two leading retained parities when present, the retained lattice gap, `Tr(T^3)` before and after compression, discarded Gram trace fraction, normalized Frobenius residual, and normalized maximum ordered spectral error (zero-padding the compressed spectrum). `gap: null` means no positive second eigenvalue is available in the retained spectrum; it is not evidence of a zero gap.

## Prompt and verification

`prompts/ising_block_cpp.prompt` owns `src/ising_block.cu` via `architecture.json` and `.pddrc`. `tests/acceptance.py` is an independent, hand-maintained oracle: it builds the spin transfer matrix directly and enumerates all `4^3` configurations for the trace check. It shares no tensor contraction code with the CUDA program. The test/prompt were written before the implementation, and design and test predictions were committed before the device runs. See the [research note](../../docs/plans/yang-mills-mass-gap/notes/YM-R410-trg-roadmap.md) for results and limitations.
