# YM-NA1rs. Fixed broad-observable physical pilot registration

**Status:** preregistered, awaiting PI audit before acquisition. One
finite Wilson proxy pilot, conditional bracket width and redraw bias
diagnostics. No adaptive choice of observable, run extension, or
additional physical parameter point.

## Inputs and run table

Producer fork source f0cbebf1c80c9b012b07071e699d0123f3e4b8d4,
instrument/Haar receipt 1239368409f9747be232a6d4215c0bbfd32b72ea.
Use the exact calibrated CUDA binary (SHA-256
ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04)
and the frozen NA1rp producer reduction and independent readers.
Keep the three-reader agreement gate fixed at 1e-9 scaled difference,
with exact agreement on defined/undefined fields. The PI holds
the independent source pins and handles the Qwen-assisted reader.

| Parameter | Value |
|---|---|
| Law | SU(2) Wilson |
| beta | 2.3235 |
| n, W, L, J | 2, 8, 24, 4 |
| Outer configurations, cubes per configuration | 300, 8 |
| Thermalization, separation (composites) | 500, 5 |
| Outer over-relaxation sweeps per composite | 4 |
| Inner composites, over-relaxations per composite | 20, 2 |
| Precision | 4 bytes per real (single precision) |
| Flow epsilon, steps | 0.25, 5 |
| Outer seed, inner seed | 7311001000, 7311001001 |
| Machine | desktop RTX 3060 |

The seed pair is distinct from NA1's registered seeds and their +1
inner streams, and from the prototype Haar/t=0 pair 7311000900/1.
Before committing this registration, searched for the literal
731100100 prefix in the main branch and the six existing NA1/NA1r
branches, under the program ledger/notes and lattice-gauge
source; no hits. The live coordination status also contained no
match. This documents the intended allocation of both seeds.

Exact command, with CUDA_VISIBLE_DEVICES set to the desktop RTX
3060 UUID (logical device zero) and BIN set to the calibrated GPU
binary:

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 300 --cubes 8 --therm 500 --separation 5 --outer-or 4 --inner 20 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001000 --real 4 --device 0 --out pilot.txt
```

One label batch at a time, as NA1rp. Primary observable is raw
**broad** window energy after exactly 5 smoothing steps (component 1
of the sole flow level). Raw center and the four half-wave components
at that same step are diagnostics. No ramps, minimization over
components, or post-data test selection. This step corresponds to the
W/4 radius in NA1. No other time point or coupling is registered.

## Decision rule

The registered NA1rp formulas and per-configuration averaging are
used unchanged. Let L, U, G=U-L and D denote the means of the
importance-weighted lower, signed upper, paired gap and symmetrized
old redraw energy; let V be the sample variance of observed X
(divisor N-1). Report these means and their 25 contiguous
delete-block jackknife errors, including L/V, U/V, G/V, D/V when
defined. Report each weighted equilibrium-start mean change.
All signed values are retained.

The primary broad decision uses the registered raw-energy criterion,
where s denotes the corresponding delete-block standard error:

- REVIEW if G < -3 s_G.
- EMPIRICALLY NARROW if L - 3 s_L > 0 and
  G + 3 s_G <= 0.10 (L - 3 s_L).
- Otherwise UNRESOLVED.

All three readers must pass schema and numerical agreement checks.
A defined/undefined discrepancy, schema failure, or numerical
disagreement blocks interpretation. For the diagnostics report the same
statistics without changing the primary decision. Report D relative to
L and U and its signed residuals as empirical information, without
asserting a confidence bound. A one-sided gap crossing is a trigger
for sampling/instrument review, not a negative conditional variance.

## Predictions, made before acquisition

The NA1 production value at this geometry and flow step (old
single-fork linear broad ratio) was 0.38651 with log error 0.0448,
including a half/full relative growth of +0.0443 +/- 0.0231.
This is a historical observation, not a fork measurement or a
guarantee of equilibration.

Predict the new symmetrized old ratio D/V lies in [0.25,0.55].
Predict positive L and a paired gap compatible with zero within
3 empirical errors, reflecting the expectation that 20 inner
composites reduce most of the conditional predictor error for
this broad observable. With 300 rather than 2,000 outer samples
and 8 rather than 16 cube draws, expect the primary 10% narrowness
criterion to be UNRESOLVED, mainly because the upper endpoint
contains signed product noise. This is a prediction, not a
condition for continuing or a statistical coverage statement.
A REVIEW or EMPIRICALLY NARROW result will be reported as observed.

## Resource cap and stop rule

One 600-second wall-clock acquisition, no retry if capped.
Two thousand outer composites times five sweeps times four
directions times 24^4 is about 1.33e10 torus link updates.
The flow involves 300*4*9*4*8^4*5 = about 8.85e8 link steps.
This and four sets of small-cube updates should fit the time
cap on the desktop card, but the throughput estimate is uncertain.
Same allocation pattern as the calibrated prototype; fewer copies
than Haar, with increased torus size. Use ym-mon -1 and log a
fresh claim, keep the job at nice 19, monitor temperatures and
progress during acquisition, and release at exit. Stop on the cap
or an actual resource failure. Keep partial raw output and logs;
only a complete file ending # END may be reduced by the registered
procedure. Do not restart or change the cap after a partial run.
Use frozen reducers after completion. No laptop GPU.

## Scope

The bracket identities are expectation statements under an equilibrium
outer law and, for the lower bound, conditionally invariant inner
updates. Burn-in, finite precision and autocorrelation are separate
issues. This pilot uses a finite outer burn-in and empirical jackknife
errors, without a quantified outer equilibrium or arithmetic error.
The result concerns the bracket width of one observable on one
finite Wilson geometry. It does not assign a confidence guarantee to
the empirical bracket and has no implication of a continuum mass gap
or statement (N). No new physical acquisition until PI audit of this
registration and authorization.
