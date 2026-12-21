# N41 E0 independent Cartesian pair-moment receipt

Primary registration: 56280ab03, E0-rational-recoupling-registration.md. Independent source and registration were frozen at ae83f1840 before acquisition. The reference uses the registered unnormalized symmetric monomial basis (the symmetric average of binary words), direct Cartesian Gaussian-integer polynomial expansion, scalar Chebyshev-character moment inversion and uniform sphere-direction moments. The primary recoupling source and helpers were not opened.

## Independent result

The sealed primary CSV archived at 64cd30bd8 and the independent CSV are byte-identical: cmp exit status 0 and matching SHA-256. Exact agreement on all 1,800 forward pair entries (900 per regime), including order and reduced numerators/denominators. The primary author reports all 5,569 of its own registered internal controls passed; the independent reader verifies only the fixed external 1,800-entry comparison and its own listed controls.

The exact reference completed all 1,800 real fractions in the registered key order. Both regimes passed scalar normalization, monomial normalization, magnetic support, single-spin controls and all 32 trace identities. The Haar two-fundamental singlet is reproduced as an additional exact check.

| Regime | Entries | Zero | Nonzero |
|---|---:|---:|---:|
| haar | 900 | 870 | 30 |
| formal-haar | 900 | 708 | 192 |
| Total | 1800 | 1578 | 222 |

Independent output SHA-256:
```
b757dc2baed0ebafdaddcc1ea50cb80f194737db80cf8b3c39594d32e39f57fa
```

Independent run log SHA-256:
```
7535a18402a24589d08f263121df13c76b09f995c0baa165bb8a34d7a8530340
```

Desktop one nice-19 CPU, registered 300-second wall cap and 512 MiB address cap, elapsed 0.35 seconds, peak RSS 12,800 KiB, exit 0. CPU claim released and raw output and hashes retained locally. No GPU or hosted calls.

Reproduce the independent reader:
```sh
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N41
(ulimit -v 524288; timeout 300s nice -n 19 python3 -B "$E/E0-cartesian-independent.py" "$REFERENCE_CSV")
```

## Scope

The independent reader covers forward-by-forward central pair products only, in the two specified central coefficient functionals with n,m<=3. The primary's additional inverse, higher-label fusion, norms and cap-one Casimir controls are outside this independent reader. The formal coefficient functional need not be a probability law. This result is an algebraic fixture and establishes no higher-cap common-frame moment, physical row budget or connected Wilson sign. No master edit or push.
