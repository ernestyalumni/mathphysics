# Independent C++ full same-R one-prime CPU pilot, prospective core

This is a separate prospective pilot source of cap-two reduced modular pair verification following F6 independent 2c4c1b723 and the exact sparse sample/preflight source 4b18bb63d. The primary pair implementation is being prepared independently with E2 modular axis/GEMM. No physical input is read for this source freeze. No compilation or execution is included in the freeze. Once the paired primary pilot and common prime inventory freeze, use a separately registered adapter if necessary to compare the two key conventions.

## Fixed data and exact logic

Use only the F6 complete center bundle (manifest SHA c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29), E2c local bilinear Grams and means (manifest SHA eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4), and the first prime of the verified common pair-only preflight inventory. Verify all center H/PH and map hashes again before the pilot, via cpu_pilot_guard.py with the exact sealed common preflight receipt SHA. Any additional primary metadata adapter is frozen before either pilot output.

Generate the exact 630 global total-center labels by independent nested spin-coupling enumeration and lexicographic sort. All seven same-R counts must equal 99,204,183,99,36,8,1. Directly parse decimal numerators and positive denominators modulo the supplied prime; cache the modular inverse of the denominator residue. Check primality in the 31-bit prime interval independently by trial divisors. Require all stored center and map values have their previously verified real, nonzero exact component form before reduction. Verify their shape, labels, charge, full source support count, and canonical row key order. Residue-zero entries may be omitted in memory only.

First calculate each of the 630 means and the three reduced sparse vectors Z (Y-mean), U (g-mean of H), U0 (g-mean of PH). Emit the 99 R=0 means, require the others vanish modulo the selected prime. Form all five raw pair moments by the indicated independent sparse column-adjacency transforms for the physically required axes: Z uses G, U uses Wy three times, V uses Wy three times and G, U0 uses W0, and V0 uses W0 and G. In each R group apply the full right-row transform once, then use an inverted support index of all left rows in that group to accumulate the complete bilinear column. No Hermitian conjugation, scalar norm substitution or same-original-label restriction.

Prune only after an axis is transformed: the already finalized coordinate prefix must occur in the union of the left support prefixes for the current R group. Future transformations do not alter that prefix. Thus this is exact support pruning. A dense modular scratch with touched keys realizes each sparse axis stage without retaining a dense complete row collection. Accumulate every product with 64-bit modular reduction, and check exact symmetry of all resulting pair matrices and of the supplied local Gram maps after modular reduction. The largest full coordinate space is 782,040 entries; scratch consists of one u32 accumulator, one byte-mark vector, touched indices and support masks. The inverted index and individual same-R matrix have bounded finite dimensions. Actual current input parse/compute RSS and time are measured only in the pilot.

## Prospective canonical raw residue schema

All residues are unscaled in [0,p), imaginary component zero. Canonical CSV header:

    moment,R,left_center_flat,right_center_flat,re,im

Here total R denotes twice-spin and center_flat is the exact globally lexicographic 630 label index. Emit M first in increasing R=0 center index with right=-1, then Z,U,V,U0,V0, increasing R and left/right center index within each group. Emit every logical ordered same-R pair entry including zero and both symmetric orders. The exact row count is 99+5*96068=480439. The first common prime and exact array/source/preflight/output SHA-256, actual elapsed and RSS and status are recorded separately. Any order/key translation for the primary output must be independently frozen and verified before comparing sealed pilot outputs. Every logical raw residue must match, not a selected subset.

## Resource staging

Compile the frozen source in a separate build directory on the data drive with a standard C++20 compiler, O3 and warnings, preserving the exact compiler command and binary hash. Compilation is not a physical result. No compile or input check until the paired pilot registration/dispatch. One first-prime physical arithmetic verification invocation after fresh monitor/claim/release, nice 19, 300 s wall and 512 MiB virtual-memory cap. No GPU. Commands from the evidence directory, with coordinator-supplied paths and agreed prime:

    g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic cap2_center_pair_cpu_pilot.cpp -o NEW_BINARY
    python3 -B cpu_pilot_guard.py F6_DIR E2C_DIR COMMON_BUDGET_JSON BUDGET_SHA256 PRIME
    NEW_BINARY F6_DIR E2C_DIR PRIME NEW_OUTPUT_CSV

Preserve all partial files and logs on failure. No new prime or resource extension after a failure without prospective registration. The guard requires that the prime is the first of the verified common inventory, that its product bound and prime admissibility against the lcm/clearing are valid, and that all input hashes remain sealed. The C++ independently verifies the prime itself and input shapes/charges. A pass would establish equality of the complete one-prime raw pair matrix with the primary modular calculation. It is a pilot, not exact CRT reconstruction. After its wall/RSS result, register disjoint batches of the **already frozen** entire prime inventory if feasible, with no data-dependent prime additions. Full independent comparison requires every prime and every residue; the exact prior sample cannot substitute for it.
