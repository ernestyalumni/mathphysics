# Physical grid arithmetic result

The deterministic check f224e218e completed exit 0. All 324
(n=0,...,80, four decimal precision choices) direct factorial
and prior local-model-assisted factored interval/rounding
comparisons passed. Both independent interval expressions
overlap and their lower grid rationals agree. Each actual
coefficient error is at most twice the grid spacing.

The conservative D1 one-corner clearing estimate, using a
rational input with three coordinate denominators 5, is:

| Cap | Grid digits | Q bits | Sufficient count of primes > 2^30 |
|---:|---:|---:|---:|
| 2 | 12 | 1226 | 42 |
| 2 | 14 | 1392 | 47 |
| 2 | 16 | 1551 | 52 |
| 2 | 20 | 1870 | 63 |
| 5 | 12 | 1881 | 63 |
| 5 | 14 | 2040 | 69 |
| 5 | 16 | 2200 | 74 |
| 5 | 20 | 2519 | 85 |

The count is ceil(bit_length(2*Q*245)/30). It is a
conservative capacity estimate for a set of admissible primes,
not a specific prime inventory, actual numerator size or runtime.
The additional per-map denominator exclusions must be checked.

The uniform cap-five raw moment charges from (3),(4) of
6bd6d5b32 for the same precision choices are bounded by:

| Grid digits | Single corner | Direct joined corners |
|---:|---:|---:|
| 12 | 1.044e-6 | .001167 |
| 14 | 1.044e-8 | 1.167e-5 |
| 16 | 1.044e-10 | 1.167e-7 |
| 20 | 1.044e-14 | 1.167e-11 |

A new physical run must select its precision and charge
before acquisition. The omitted-rim tail, signed interval
ratios, actual all-ancestor sign and continuum estimate are
independent obligations. This receipt does not assert a
fully independent cross-family proof review.
