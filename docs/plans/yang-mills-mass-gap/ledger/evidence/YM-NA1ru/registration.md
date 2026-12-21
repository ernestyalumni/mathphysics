# YM-NA1ru. Final 80-composite, 32-draw fixed-observable screen

**Status:** preregistered for PI audit. This is the second and final
longer-inner screen specified in the frozen NA1rs allocation design.
One acquisition only after PI acceptance. The run does not authorize
a confirming acquisition.

## Eligibility from frozen t40 result

The t40 energy and decomposition receipts are committed at
944a3901754eb141856d9c32984cd4d79b6a99c0. The frozen registered
allocation design is 9343e62879a8534732464da0f395a6bde72f4a36,
and the t40 registration is b850e624f0168bd1712afcf78acb34d2cb96a579.
The t40 screen returned broad UNRESOLVED with L=9.6686336426,
G=0.8141674915, s_L=0.2990932075, s_G=0.6061997186.
The three energy readers agreed over 132 fields within scaled
9.992007221626409e-16 and the two full decomposition readers
agreed over 140 fields within 1.0062855042389613e-14.
The 12/25 SE ratios (0.50300886 for L and 0.90426968 for G)
pass the frozen diagnostic threshold. As preregistered,

    M_plan = 0.10 L - G - (s_G+0.10 s_L) = -0.48341317,
    L_plan = L-s_L = 9.36954044.

The confirmation gate fails, so the second screen is eligible.
Following the allocation design, the new screen is t=80 with
the same N600 and C32. There is no additional screening time.

## Acquisition table

Use the original calibrated source at
f0cbebf1c80c9b012b07071e699d0123f3e4b8d4 and GPU binary SHA-256
ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04.

| Parameter | Value |
|---|---|
| Law | SU(2) Wilson |
| beta | 2.3235 |
| n, W, L, J | 2, 8, 24, 4 |
| Outer configurations, cubes per configuration | 600, 32 |
| Thermalization, separation (composites) | 500, 5 |
| Outer over-relaxation sweeps per composite | 4 |
| Inner composites, over-relaxation sweeps per composite | 80, 2 |
| Precision | 4 bytes per real |
| Flow epsilon, steps | 0.25, 5 |
| Outer seed, inner seed | 7311001200, 7311001201 |
| Machine | Desktop RTX 3060 |

The fresh pair is disjoint from NA1rp 7311000900/1, NA1rs
7311001000/1 and NA1rt 7311001100/1. No prefix 731100120
appeared in the NA1/NA1r branch refs, master, or live coordination
status before registering this screen.

Exact command, with BIN the calibrated GPU binary and the desktop
RTX 3060 UUID selected via CUDA_VISIBLE_DEVICES:

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 600 --cubes 32 --therm 500 --separation 5 --outer-or 4 --inner 80 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001200 --real 4 --device 0 --out screen-t80.txt
```

The primary raw broad window energy after five flow steps is fixed.
The center and four half-wave components at that same step are
diagnostics. There is no pooling across screens or adaptive
observable selection.

## Cost and stop rule

The t40 C32 screen completed in 67.7 s after about 7 s burn-in.
The t40 and t80 link-work proxies at C32 are 44,974,080 and
45,957,120 per configuration, ratio 1.0218579235. The predicted
time from t40 is

    7 + (67.7-7)*1.0218579235 = 69.03 s,

and the 20% reserve gives 82.83 s, below the 600 s cap.
This count proxy treats unlike GPU operations alike and does not
measure t80 throughput. No N or C reduction is needed.
Fresh ym-mon sample and desktop resource claim before the run;
nice 19, monitor progress and temperature, release at exit. Stop
if the cap or actual resource failure occurs. Preserve any partial
and stderr and do not retry. Complete # END mandatory. No
laptop GPU.

## Fixed reduction and predictions

Use all three frozen energy readers and the exact same schema and
agreement gate (1e-9 scaled numerical tolerance, exact metadata
and defined/undefined fields). No change in registered empirical
25-block jackknife. Report L,U,G=U-L,D,V and ratios/weighted
equilibrium mean changes for the six components.

Primary REVIEW if G_hat<-3 s_G. Primary EMPIRICALLY NARROW if
L_hat-3 s_L>0 and G_hat+3 s_G<=0.10*(L_hat-3 s_L).
Otherwise UNRESOLVED.

Predictions made before acquisition: at t80 expect positive L,
broad point gap fraction G/L in [-0.05,0.10], and D/V in
[0.25,0.55]. The longer chain may reduce retained initial-state
variance, but exterior-only predictor bias need not be monotone.
The t40 gap fraction was 0.0842071, with substantial sampling
error. With t40 coefficients at fixed C32/N600, the margin
three-error threshold is 3*(0.60619972+0.10*0.29909321)
=1.90832712, above the approximate maximum positive margin
0.96686336 at zero true gap and L near 9.67. Predict the t80
primary outcome remains UNRESOLVED unless the sampling error
falls materially or the signed gap fluctuates downward. Also
predict no eligible confirmation under the one-error conservative
margin and 600 s budget, acknowledging that the t80 variance
coefficients are unknown.

## Final post-screen gate

If primary EMPIRICALLY NARROW, report that registered outcome
and stop. If primary REVIEW or any schema/reader failure, stop
for review. Otherwise adapt only the sealed hash and run metadata
of both previously frozen decomposition readers; freeze both
adapters before executing them and independently compare all
fields at the same tolerance. Report the raw A estimates and
planning floor, not an assumption of zero outer variance.

If either primary 12-block standard error exceeds 1.5 times its
25-block error, stop for outer-chain diagnostic review.
Otherwise compute

    S = s_G+0.10 s_L,
    M_plan = 0.10 L_hat-G_hat-S,
    L_plan = L_hat-s_L.

A prospective confirmation is eligible only if M_plan>0 and
L_plan>0 and an allocation fits the fixed rule from 9343e6287.
Use t80's independently replayed A_H,B_H to compute

    K(C) = sqrt(A_G+B_G/C)+0.10 sqrt(A_L+B_L/C),
    N >= (3.842 K(C)/M_plan)^2,
    N > (3 sqrt(A_L+B_L/C)/L_plan)^2

for C in {8,16,32,64}; round up to a multiple of 25, N>=300.
Project total wall time from measured t80 rate, workload count
ratios for other C, burn-in and 20% reserve. Reject above 600 s
and choose least projected cost among eligible allocations
(ties smaller C). The 3.842 factor is the prior hypothetical
normal 80% planning approximation, with no proven coverage.
Even if eligible, freeze and submit a separate confirmation
registration with fresh seeds before acquisition.

If no confirmation allocation is eligible, report UNRESOLVED
and stop. This is the final screen: no t160, no third screen,
no pooled estimates, and no sample-size top-up.

## Scope

The finite Wilson proxy uses finite outer thermalization and
floating-point inner updates. The conditional energy identity's
equilibrium and invariance assumptions are not quantified by
this study. The decision and all errors are empirical at one
fixed observable and geometry. No statement (N) or continuum
mass-gap conclusion is assigned.
