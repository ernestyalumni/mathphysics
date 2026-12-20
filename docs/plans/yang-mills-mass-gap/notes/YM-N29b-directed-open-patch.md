# YM-N29b — Directed all-spin anisotropic trace on two adjacent open cubes

**Primary exact-arithmetic candidate, pending independent model-family review.** Registration 2b7a8611d, frozen reader f2fbe8f11; N29 local intertwiner controls 980ffe990. The directed integer control and primary completed as registered. All retained contractions use positive integer endpoints with denominator 2^80 per factor. The all-spin extension pays the electric label tail at zero coupling, the omitted quadratic magnetic response, and the parity-constrained higher-order tail.

The spatial graph is 3x2x2 vertices with 20 links, 11 elementary faces, two open cubes sharing a face and four degree-four vertices. The purity compares p=6 versus 2p=12. Temporal coupling t=2.3898, electric contraction cap J=2 with directed spin-tail allowance; spatial coupling s is independent. The comparison concerns W=Z_12/Z_6² of the full physical transfer on this graph.

| s | Directed lower W (rounded downward) | Both thresholds? |
|---:|---:|---|
| 0 | 0.999972672578 | pass |
| 1/400 | 0.999927620040 | pass |
| 1/200 | 0.999636076365 | pass |
| 1/100 | 0.996075423924 | pass |
| 1/50 | 0.940453570560 | unresolved |

The thresholds are kappa<=1/45 and <=1/80, using W>=exp(-d) for the specified d. The smaller t=1 J=1 control also passes at the first four grid points and is unresolved at s=1/50. The narrower-threshold stretch at s=1/100 passed. Unresolved labels concern the tail enclosure.

Primary truncated R_6 lies in [18.555529690556854618,18.555529690556854619], with full-spin response-tail upper 5.134525207347313280. The corresponding R_12 is [37.111043709712725844,37.111043709712725845], with spin-tail upper 0.000240190781342100. Zero-field trace-tail uppers are 0.000013216614294528 and 0.000000000067247. The full lag and face terms are preserved in the evidence.

## A continuous coupling consequence

This is algebraic post-results sensitivity, not a new acquisition or a preregistered endpoint prediction. Let z_p^lo,z_p^hi be the full zero-field trace interval and r_p^hi the full-response upper. Nonnegativity of the series coefficients of the registered majorant Delta gives, for every |s|<=h,

```
Z_p(s) <= z_p^hi + h² r_p^hi/2 + z_p^hi Delta(p h),
Z_2p(s) >= z_2p^lo - z_2p^hi Delta(2p h).
```

The latter discards the positive quadratic contribution. Divide to obtain a lower W throughout the interval. Use the archived outward decimals exactly:

```
z_6^hi = 1.000000447376621191 + 0.000013216614294528,
z_12^lo = 1.000000000000018171,
z_12^hi = 1.000000000000018172 + 0.000000000067247,
r_6^hi = 18.555529690556854619 + 5.134525207347313280.
```

Rational hyperbolic series with geometric tail yield these uniform lower bounds, rounded downward:

| h | Uniform lower W |
|---:|---:|
| 1/100 | 0.994224995335349545 |
| 3/250 | 0.989492634594680250 |
| 1/80 | 0.987928086945768535 |
| 1/70 | 0.980768391981736423 |

The last two comparisons require only exp(d)>=1+d: 0.987928086945768535 >80/81 >=exp(-1/80), and 0.980768391981736423 >45/46 >=exp(-1/45). The candidate passes the narrower open-patch bound throughout |s|<=1/80 and wider throughout |s|<=1/70.

These all-spin finite-open-patch bounds concern small anisotropic spatial coupling. Independent review is required for the local marked SU(2) factor, exact trace differentiation, parity kernel, positive convolution tail and integer rounding. Independent GPU/CPU contraction controls of N29A remain separate. There is no conclusion at the program's periodic physical seed or continuum limit.
