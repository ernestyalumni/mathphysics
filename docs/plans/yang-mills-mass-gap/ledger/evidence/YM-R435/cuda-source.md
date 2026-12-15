# CUDA source for R435

Build from this directory with a scratch output path on the mounted data drive.

```sh
nvcc -std=c++17 -O2 -arch=sm_86 gauge_fwht.cu -o "$BUILD/gauge_fwht"
```

The default command emits Stage I residues in the frozen schema. Use CUDA device visibility to select the claimed GPU. Both Stage II modes require the separate resource and release gate from the design. `--stage-ii-sample` emits the three prescribed differences. `--stage-ii-full` streams all neutral differences at the first prime and should only run after the sample meets the time and allocation limits. `--drop-plaquette` drops an indexed face and must fail before GPU work. The other transcript mutants belong in the comparison procedure.

The device stores transformed electric rows and one block-local Walsh row per active convolution. The largest row is 64 KiB of dynamic shared memory. The reduction adds 512 bytes of static shared memory per block. The producer opts in to the larger shared-memory allocation on the registered Ampere GPUs. The Stage II full pilot streams batches of 128 differences and never allocates a dense transfer. Its standard error records elapsed time and allocation sizes. Standard output contains only data rows.

The separately gated R435b command, `--full-fourth`, emits 88 `fourth` rows in sector-major, prime-minor order as specified in `design-p4.md`. It uses the same original-basis calculation as the first-prime pilot, runs one modulus at a time, and retains only the two final residues per sector and modulus for output. It reports per-prime timings on standard error. The Stage I and first-prime commands retain their original schemas.
