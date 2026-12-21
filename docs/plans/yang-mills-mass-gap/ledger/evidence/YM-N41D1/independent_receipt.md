# YM-N41D1 independently reduced modular primitive controls

Target CUDA primitive design: 85f0db9d, notes/YM-N41D1-modular-common-frame.md, Section 5.1. Independent source and registration: 6fc3e151b. The primary acquisition harness and its pre-data resource clarification were frozen before the independent run (pins recorded in the PI's tracker). No primary CUDA source or harness was inspected while developing the reference.

## Result

The sealed GPU primitive CSV and independent exact Gaussian-integer reference CSV are byte-identical (cmp exit status 0). The comparison includes the full 14,959 data rows, comprising 14,942 residues, four signed CRT outputs and 13 expected ABI rejections, as well as the header and end marker. The PI also reports exact agreement with a third local-assisted reader on every one of the 14,946 valid residue/CRT rows. This is exact finite primitive conformance; no physical common-frame moments or N41 physical sign have been evaluated.

## Evidence

Source: independent_reference.py. Registration: independent_registration.md. The reference uses direct signed Gaussian-integer products and dense axis maps, then reduces completed entries modulo each tested prime.

Both primes passed exhaustive trial division through their respective integer square roots (10 and 46,340). Four nonprimes 1, 15, 91 and 2147483646 were rejected. Signed CRT reconstructs all exact real and imaginary components, with maximum magnitude 330208 among the contraction entries. The product 216895848347 exceeds twice the independent signed control bound 100000000000, and the six additional paired signed controls, including the endpoints of that bound, passed. The designated dense-hand CRT fixture uses bound 64; its four signed outputs exactly match the design.

| Fixture | Rows per prime | Total modular rows |
|---|---:|---:|
| dense_hand, all flags | 64 | 128 |
| dense_tile, all flags | 6992 | 13984 |
| csr_hand3 | 12 | 24 |
| csr_zero | 4 | 8 |
| csr_tile | 399 | 798 |
| Total | 7471 | 14942 |

The independent reference wrote expected status 2 on the 13 prescribed invalid records. It did not call the CUDA ABI. Equality with the primary GPU acquisition establishes that the primary recorded the expected rejections. All other records had status 0.

Independent CSV and primary GPU CSV SHA-256:

```
48d309a70e7066d50dac224854859d25e7b1810985fd4d2a9853de76e3b97387
```

Independent run log SHA-256:

```
2fbb7e1c0fb61440f2b5a1a5624d04ac22bb1c833a26bd3247a657b8ad6edb72
```

Independent process exit 0, elapsed 0.22 seconds, peak RSS 13,136 KiB, one low-priority CPU under the registered 128 MiB virtual-address and 60-second wall cap. The desktop resource claim was recorded and released. The primary run log records exit status 0. All raw outputs and checksums are retained on the local data drive.

Replay from the repository root using the frozen reference after both sources have been frozen:

```sh
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N41D1
(ulimit -v 131072; timeout 60s nice -n 19 python3 -u "$E/independent_reference.py" "$REFERENCE_CSV")
cmp "$REFERENCE_CSV" "$PRIMARY_CSV"
```

## Scope

Same-model-family independently authored reference and third local-assisted implementation, with a bit-for-bit device comparison. Gaussian-integer modular GEMM, transformed storage shape and CSR axis fixtures pass for both prime values. These controls do not establish arbitrary-input correctness of the CUDA implementation beyond the tested fixture and validation classes, fusion-map correctness, higher-cap contraction, uniform input-domain enclosure or the N41 physical sign. No master edit or push.
