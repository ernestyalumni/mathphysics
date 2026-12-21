# YM-NA1rt. Forty-composite, 32-draw fixed-observable screen

**Status:** design preregistered for PI review. This is the first
longer-inner screen of the frozen NA1rs sample-allocation design.
One acquisition may follow only after the PI accepts this registration
and its independent cube-noise decomposition. No t80 or confirming
run is authorized by this document.

## Frozen inputs and allocation choice

The calibrated NA1rp producer has source pin
f0cbebf1c80c9b012b07071e699d0123f3e4b8d4 and GPU binary SHA-256
ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04.
The t20 pilot and allocation note are frozen at
7c4ab7cb05f643807eca8e45ee73fbe0538c5a66 and
9343e62879a8534732464da0f395a6bde72f4a36. Decomposition formulas,
negative-estimate handling and primary reader were frozen at
c6874cb7de9a2d5a4d9fc02178e8c8d1279b09fe.

The sealed pilot's raw B/C exceeds the finite-block estimate of
N s_H^2 for both broad quantities L and G. In particular for G,
B=6368.2573203, B/C=796.0321650, N s_G^2=516.1733756,
A_raw=-279.8587895. Retain the negative A_raw, and apply the
planning floor A_planning=0 solely to select the prospective
allocation. It gives planning cube share 1.0, with an uncertain
variance decomposition. The registered choice selects C=32
since the fitted G cube share is above one half and the t40
workload ratio C32/C8=1.2364864865 is at most 1.6. Both primary
12/25-block SE ratios pass the preregistered 1.5 diagnostic threshold
(L 1.1554291, G 0.9531841).

The offline decomposition receipt is frozen at
6d06502a8918b3ec7e04607a4ab70aace21af168. The PI compared both
full raw-schema decomposition JSONs: identical keys, metadata and
decisions, 140 numeric fields with maximum scaled difference
1.509903313490213e-14 at the fixed 1e-9 gate. Both selected C32.

## Acquisition table (one run)

| Parameter | Value |
|---|---|
| Law | SU(2) Wilson |
| beta | 2.3235 |
| n, W, L, J | 2, 8, 24, 4 |
| Outer configurations, cubes per configuration | 600, 32 |
| Thermalization, separation (composites) | 500, 5 |
| Outer over-relaxation sweeps per composite | 4 |
| Inner composites, over-relaxations per composite | 40, 2 |
| Precision | 4 bytes per real |
| Flow epsilon, steps | 0.25, 5 |
| Outer seed, inner seed | 7311001100, 7311001101 |
| Machine | Desktop RTX 3060 |

Seed pair is disjoint from NA1rp 7311000900/1 and NA1rs
7311001000/1. Before this registration, searching all NA1/NA1r
branch refs and master in the program ledger/notes and lattice
source for the prefix 731100110 gave no hits; the live coordination
file held no matches. A prospective t80 screen would have a fresh
seed pair chosen and checked in its separate registration.

Exact command with BIN pointing to the calibrated binary and
CUDA_VISIBLE_DEVICES selecting the desktop 3060 UUID:

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 600 --cubes 32 --therm 500 --separation 5 --outer-or 4 --inner 40 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001100 --real 4 --device 0 --out screen-t40.txt
```

The fixed primary is raw broad energy at 5 smoothing steps.
Center and four coordinate half-wave components at this same
time are diagnostics. The geometry, outer chain, proposal, flow,
fixed test, replica assignment, and label batching are those
already calibrated. No additional tests, no adaptive choice of
component, and no combining results with the t20 pilot.

## Cost and uncertainty

The observed t20 C8 acquisition used roughly 0.085 s per
configuration after 7 s for burn-in. The count-based work proxy
for t20 C8 was 36,249,600 operations per configuration and
for t40 C32 is 44,974,080, ratio 1.24067797.
With N=600, the time projection is

    7 + 600*0.085*1.24067797 = 70.27 s.

Allowing the registered 20% planning reserve gives 84.33 s,
within the 600 s cap. This approximation treats unlike link
operations alike and does not establish GPU throughput.
No reduction of N or C is needed by this projection.
Use a fresh ym-mon sample, claim the desktop 3060 and one
CPU, run at nice 19, monitor temperatures and progress,
release at exit. Stop on timeout or actual resource failure,
keep a partial file and stderr, and do not retry.
Only complete output with # END is eligible for reduction.
No laptop GPU.

## Fixed reduction, decision and predictions

Run the same three frozen readers of the full raw schema.
Require the original 1e-9 scaled tolerance across all common
fields, with exact agreement on defined/undefined fields.
The primary broad raw-energy rule remains REVIEW if
G_hat < -3 s_G; EMPIRICALLY NARROW if L_hat-3 s_L>0 and
G_hat+3 s_G<=0.10*(L_hat-3 s_L); otherwise UNRESOLVED.
The 25-block jackknife remains the registered decision error.
Record L,U,G,D,V and their ratios as in NA1rs, and weighted
equilibrium-start mean changes.

Predictions before acquisition: increasing the conditional length
may decrease the retained equilibrium-start variance and bring
the exterior-only conditional mean closer to equilibrium. The
combined true gap may decrease, but there is no monotonicity
theorem for the exterior-start predictor bias. Predict the
measured broad gap fraction G_hat/L_hat in [-0.05,0.15],
D_hat/V_hat in [0.25,0.55], and a positive lower endpoint.
The screen may still be UNRESOLVED. At unchanged t20 B values
and planning A=0, the approximate C32/N600 errors are
s_L=0.323 and s_G=0.576, so the three-error threshold on
the margin is about 1.825. In the no-cube-improvement
sensitivity case it is about 2.949. Even at zero true gap
with L near 10.13, the maximum positive margin would be about
1.013. Thus predict UNRESOLVED for the screen under either
sensitivity case, with the caveat that variance coefficients
may change at t40. This screen is primarily informative about
the margin and cost, rather than a powered final decision.

## Post-screen decision for future acquisition

If the registered primary outcome is EMPIRICALLY NARROW,
record that screen and stop. If REVIEW or schema/reader failure,
stop for investigation. Otherwise use the sample-allocation
design at 9343e62879a8534732464da0f395a6bde72f4a36:

    S = s_G + 0.10 s_L,
    M_plan = 0.10 L_hat - G_hat - S,
    L_plan = L_hat - s_L.

Calculate the same separately frozen, independently replayed
within-cube decomposition for this run (adapt the offline
reader's sealed hash and registered N,C,t parameters without
changing formulas; freeze both readers before any t40
decomposition). Retain raw A even if negative. If either
primary 12-block SE exceeds 1.5 times its 25-block SE,
stop for outer-chain diagnostic review. Do not change the
registered 25-block decision error.

Only if both M_plan>0 and L_plan>0, project confirmation
for C in {8,16,32,64}, using the fitted per-configuration
variance coefficients A_H, B_H with

    K(C) = sqrt(A_G+B_G/C) + 0.10 sqrt(A_L+B_L/C),
    N >= (3.842 K(C)/M_plan)^2,
    N > (3 sqrt(A_L+B_L/C)/L_plan)^2.

Round N up to a multiple of 25, with N>=300. The 3.842 factor
is the preregistered hypothetical normal 80% planning target,
not a confidence guarantee. Estimate wall time from the t40
screen rate and the count-based cost projection for alternative
C, add burn-in and 20% reserve, reject projected cost above
600 s, then choose the eligible lowest projected cost
(ties choose smaller C). Confirmation has a separate registration
and independent seed pair, with screen samples excluded.

If t40 is UNRESOLVED and no confirmation is eligible, the only
next proposed screen is t80, N=600, C=32, same geometry and
fixed observable, with fresh seed pair and 600 s cap, separately
registered and reviewed. Do not extend t40 or pool samples.
No third screen. If t80 remains unresolved with no eligible
confirmation, report UNRESOLVED and stop.

## Scope

This is a finite Wilson pilot with empirical errors and finite
outer thermalization. The expectations underlying the NA1r
bracket identities assume exact outer equilibrium and appropriate
conditional invariance; this design does not quantify either
approximation. The screen probes the finite inner residual at
one fixed test. No new acquisition has started from this
registration, and no mathematical confidence, statement (N),
or continuum conclusion is assigned.
