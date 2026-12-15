# K5c4a source review before measurements

The first independent draft used the source column instead of
the summed intermediate column in the coupled recurrence and
kept face components in the correction to the scalar source.
This was caught in the source read before building or measuring.
A fresh generation uses separate recurrences. In B it projects all
orders after the seed onto K>6. In V it projects only onto K>0.
The checked version removes an unreachable term in a dot product,
uses an explicit invalid-edge guard, and keeps the two constructors
distinct. No prior output or GPU code went into these modules.

The independent log code sums commutators on unordered adjacent
pairs, with common denominator 44928. The device code uses ordered
paths with coefficient (1+4(2K_mid-K_in-K_out))/11232 on each
distinct neighboring pair. The two paths being interchanged carry
the same sign in the reversed columns. The sign on the repeated
term always multiplies the whole adjoint expression, including
its identity term.

Use the K5c1 header and the identical hashed K5c1 graph on each
host. Validate the first-prime prefix against the integer table
before the full sweep. On the CPU ordinary addition retains
integer numerators until contraction. The CUDA reduction takes
only unsigned inputs below the modulus in each product. Its
reciprocal high word estimates the quotient to within one.
The largest signed path accumulation has fewer than 96² extra
terms of absolute size at most 769 times the modulus, within
a signed 64-bit integer. For the metric mutation use the
doubled single-face transition. Its coefficient has magnitude
16 and the metric on that target is 1/256.
