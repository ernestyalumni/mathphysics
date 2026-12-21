# YM-N41D1 V0. Exact modular primitive validation result

**PASS for the bounded primitive fixtures.** No recoupling, N41 row moment, physical coupling, or tensor cutoff was evaluated in this run.

The CUDA primitive source and design were committed at 85f0db9d0, with complex pairing clarification at 631b6ba82. Registration and primary harness were frozen at f005dad2c; the pre-data host resource clarification was 429bd188e. The distinct independent exact Gaussian-integer reader was frozen at 6fc3e151 and the local-model-assisted dot adapter at 1f65d0bd before acquisition. The first larger local model draft was rejected and was not used for the accepted comparison. The later adapter is a separate exact check of the valid residue and CRT rows, not a producer of the invalid ABI statuses.

## Acquisition

One registered bounded compilation on a single logical desktop CPU at nice 19 used nvcc 13.0, `-O3 -std=c++17 -arch=sm_86 -shared -Xcompiler -fPIC`. It succeeded on the first attempt, with wall time 2.55s, peak resident memory 257920 KiB, and library SHA-256

    6cdf24670973caa74dbe30d6ea266c605d1e10301dc11ebe3a66c822359fa129

One registered bounded harness run on the desktop RTX 3060 succeeded with exit zero, wall time 0.44s, peak host resident memory 109696 KiB, and explicit device allocation cap 512 MiB. The largest dense fixture has only 1,151 complex residue slots across the three device arrays (9,208 bytes); the CUDA context memory peak was not sampled during this short run. The compiler and GPU claims were separately recorded and released. No laptop GPU was used. There were no source changes, retries, or expanded fixtures.

The sealed primary file `primitive-primary.csv` has SHA-256

    48d309a70e7066d50dac224854859d25e7b1810985fd4d2a9853de76e3b97387

and 14,961 lines, including the CSV header and final END marker. These are synthetic modular primitive outputs, not raw Wilson configurations.

## Independent comparison

After all readers were sealed, the PI compared the GPU primary and the independently generated exact reference byte for byte. All 14,959 data rows match:

| Row type | Count | Result |
|---|---:|---|
| Canonical modular dense and CSR residue pairs | 14,942 | exact |
| Signed CRT Gaussian-integer pairs | 4 | exact |
| Required rejection/status rows | 13 | exact |

The local-model-assisted dot adapter subsequently matched all 14,946 valid residue/CRT rows key by key, including the rectangular transpose/conjugation flags, signed coordinates and sparse-axis fixtures. It does not supply the ABI rejection controls. The larger local draft was discarded before the accepted adapter freeze, independently of the sealed result. The accepted independent complete reader output has the same SHA-256 as the primary above.

This validates the exact bounded matrix-product and sparse-axis operations and the specified ABI negative controls, including both primes and the nontrivial common storage shapes. It does not validate the proposed coefficient generation, binary fusion-map norms, shared-frame W tensor, central multiplicity Gram, or six N41 moment contraction. Those remain separate cap-two E0/D1 integration tasks with their own registration and independent reference.
