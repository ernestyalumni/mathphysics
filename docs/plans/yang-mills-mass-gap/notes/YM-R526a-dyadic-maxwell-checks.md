# YM-R526a. Finite dyadic digit smoothing in Maxwell theory

## Result

All 25 values from \(L=4,8,16,32,64\) pass the registered
numerical checks. Desktop and laptop CUDA rows are byte-identical
at each stage. The alternate direct-probability-DFT heat integral
agrees with them to \(2.271\times10^{-13}\) in absolute value.
Both endpoint controls pass, including the exact uniform value
\(255/512\). A separately frozen Mac direct Fourier sum derived
from an offline Qwen model agrees on the ten pilot rows to
\(1.155\times10^{-12}\).

All finite-size forecasts pass. Relative to the preceding
doubling, the late variance increments multiply by
\(2.00874, 1.22493, 1.00198, 0.77807\) for the line, biased,
critical, and mildly biased laws. The corresponding collision
factors \(2\rho\) are \(2,625/512,1,25/32\). The two critical
increments are about 0.322. The constant-increment behavior
is the finite-size signature of the logarithmic case in R526.

## Labels

- **Reproduced.** Both GPU reductions and the independently formulated
  positive heat integral match the specified finite momentum sums.
  The different-family model-derived comparison covers \(L=4,8\).
- **Reproduced.** The end cases reproduce R496. The average endpoint
  \(255/512\) also follows exactly from axis permutation in the
  normalized momentum sum.
- **Reproduced.** All registered finite-size forecasts pass at the
  tested sizes. The asymptotic scaling follows separately from R526.

## Evidence

All entries shown are \(\beta\operatorname{Var}\), rounded for
display, on \(N=4L\).

| \(L\) | \(p=0\) | \(p=1/8\) | Critical \(p\) | \(p=1/4\) | \(p=1/2\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 3.25927983 | 1.49204106 | 1.12242250 | 0.81298980 | 0.498046875 |
| 8 | 7.16565362 | 2.18814498 | 1.44298591 | 0.92001580 | 0.498046875 |
| 16 | 15.11319142 | 3.04643817 | 1.76397076 | 1.00178082 | 0.498046875 |
| 32 | 31.14765854 | 4.10084025 | 2.08581966 | 1.06502219 | 0.498046875 |
| 64 | 63.35680224 | 5.39240440 | 2.40830519 | 1.11422825 | 0.498046875 |

At the last doubling, the variance ratios are
\(2.03407913,1.31495110,1.15460854,1.04620191,1\)
in the same order. For all five laws the ratio to the collision
sum \(\sum_{j=0}^{\log_2L}(2\rho)^j\) remains within the
registered factor of two across the five sizes. The critical law
has \((2\rho)=1\) exactly in the algebra, and its binary probability
is rounded separately in each floating-point implementation.

The design is
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R526a/design.md`
and the CUDA, heat, and comparison sources were sealed at `3ebd4741`.
The Mac direct reader used an offline Qwen-derived arithmetic draft.
The endpoint assertion, digit bit length, and overall divisor were
corrected by Codex before the source freeze and before either
pilot was run. That source's digest is
`b05ae1f9fe528a04de8a08c81b46e0455be3cc0c086e13d80d23f306a68f4034`.

The first desktop pilot selected the device by numerical index and
terminated with a no-kernel-image error. It produced no accepted rows.
The retry selected the RTX by UUID and used the same sealed source
and executable. The successful original laptop and heat rows were
retained for comparison. The held-out wall times were 0.37 seconds
on desktop GPU, 0.35 seconds on laptop GPU, and 0.22 seconds on the
niced desktop CPU. The largest exact-arithmetic heat tail plus
quadrature bound was \(3.177\times10^{-12}\), and the largest
observed 16/24-rule difference was \(1.15\times10^{-16}\).

Build and compare using
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R526a/source.md`.
The registered stage commands were

```sh
"$R526A_BUILD/r526a-dyadic-gpu" "$R526A_STAGE" > "$R526A_GPU_ROWS"
nice -n 10 "$R526A_BUILD/r526a-dyadic-heat" "$R526A_STAGE" > "$R526A_HEAT_ROWS"
python3 "$R526A_PACKET/compare_dyadic.py" stage "$R526A_STAGE" \
    "$R526A_DESKTOP_ROWS" "$R526A_LAPTOP_ROWS" "$R526A_HEAT_ROWS"
python3 "$R526A_PACKET/compare_dyadic.py" growth \
    "$R526A_DESKTOP_PILOT" "$R526A_DESKTOP_CORE" "$R526A_DESKTOP_HELD"
```

The raw result receipts use SHA-256. The displayed CUDA digest
in each stage applies to both accepted device files.

```text
ddad42c66aa03059ab63b4501308a94c2a3fd04e96d02e6c78daeab284da50aa  pilot CUDA
1357529aa7126f8c6a6ec2d09784690e0c9f58e385c9fc95f19d026f11891fe2  core CUDA
e4ca1366da808c4fa617f63d9273ff8b1ca0a156a7da443a2a000af6dcd9c3a0  held CUDA
abd0e2d41682eb70e9c87839944f3c70fa5b9deea413659213d9e4a0e6b74665  pilot heat
79cb64f8f7f88616b0dafb8dad034148c73df65a937104e96ce6633a4ed1f12c  core heat
53957023d466bd923bf4279c791771dd21a9784970a8b458964e2c6d30291473  held heat
e7f8d8102363f57b8eb65ffffdf17ce66dc52309224984aaa61f2b6ca9c689b7  Mac direct pilot
a0d947e23f2a3e8377f4951326f787f8557b6ddb1c0158ee15949d1c0c8284da  forecast reduction
```

## Not done / not checked

The numerical agreement is in bounded floating-point arithmetic,
with analytic heat-tail and exact-arithmetic truncation estimates.
Directed rounding of the finite calculation and different-family
direct sums at \(L\ge16\) remain outside this packet. The model is
noncompact Gaussian Maxwell theory.
