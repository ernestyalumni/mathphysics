# N41E2 independent exact synthetic resident consumer receipt

Primary design 8f1757c98, synthetic registration and primary harness freeze 9a42b9c88. Independent source and registration frozen before execution at 4179ad12a. Read the interface and synthetic registration only; no primary CUDA source/harness or output was inspected to generate the reference.

## Result

The sealed primary GPU CSV and independent reference CSV compared byte-identically (cmp exit 0) on all 82 prescribed data records, plus the header. Both have the same SHA-256 below and 83 lines, and the primary status receipt is 0. The independent reader completed all 82 prescribed CSV data records (54 modular residues, 18 signed CRT records, 10 expected malformed-call rejections) without failure. The two toys used direct all-index sums and the cap2-size fixture used only its rank-two factors and local scalar bilinear forms. No dense cap2 H or PH tensor was materialized by the independent reader. Every scalar was a signed Gaussian rational, not a Hermitian contraction.

## Exact preflight

All three primes were verified by exhaustive trial division through 46340. Their product is 9903519940736477367306812281, the common clearing is 512578125 and registered signed bound 10000000000000000000000000. All input denominator factors are invertible modulo the selected primes. The independent direct or rank-factor bounds verify every raw scalar denominator divides the clearing and the independently computed scaled-norm ceilings lie below the CRT bound.

| Fixture | D(H) bound | D(PH) bound | Independent scaled norm ceiling | map nnz Wy/G/W0 |
|---|---:|---:|---:|---|
| toy | 3 | 3 | 401940984375 | 4/6/4 |
| toy-zero-G | 3 | 3 | 183744450000 | 4/0/4 |
| cap2 | 81 | 9 | 1678302797069373696000 | 40/791/646 |

Every real and imaginary component was recovered from the three canonical modular residues multiplied by the designated clearing, using incremental signed CRT, then checked against its independently integrated exact rational component. The CRT output includes the nontrivial imaginary values of the manufactured arrays.

For the zero-G fixture, M, U and U0 exactly reproduce the toy values (-1/25,2/25), (-3028/9375,7699/28125), and (-236/1125,-602/1125), respectively. Z, V and V0 are zero. The cap2 scaled/reference calculation retains the entire zero middle row and column of G and uses the separate PH factors.

## Sealed outputs

Independent CSV SHA-256:
```
24d78919c658da9a1078c0f47170956a8e3948c9fe0424a47290434b8462e112
```

Independent run log SHA-256:
```
f4fd15dee8b4c14cf16f5bd5103c79b3e1e32c5b344de01a7c09e45340a5be70
```

Independent process exit 0, elapsed 0.69 seconds, peak RSS 13,804 KiB. One nice-19 CPU, registered 60-second wall and 128 MiB address-space caps. The resource claim was released. Raw receipts and hash manifest reside locally on the data drive.

Replay with the frozen source:
```sh
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N41E2
(ulimit -v 131072; timeout 60s nice -n 19 python3 -B "$E/independent_synthetic.py" "$REFERENCE_CSV")
cmp "$REFERENCE_CSV" "$PRIMARY_CSV"
```

## Scope

The independent reference writes the expected malformed-call statuses from the fixed registration; it does not itself invoke the GPU ABI or inspect sentinel values. Any match to the primary confirms the primary recorded the expected statuses, subject to its own sentinel validation. The toy PH and cap2 PH inputs are independently manufactured, not the projection of the corresponding H. Neither physical coefficient generation nor E1 common-color projection has been validated by this synthetic calculation. No physical N41 row budget, full-corner sign or continuum result follows.
