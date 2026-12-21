# YM-NA1, addendum 1: GPU fixture, production script, outcome of V6

Written on December 21, 2026, after the registration (b9121cb9d) and before any production run. The laws, windows, observables, estimators, reduction, decision rule, seeds of the production runs and predictions are unchanged.

## 1. Outcome of V6

**Pass.** Output `v6-output.txt`. Ratios without flow, with their log errors, and the deviation from the exact value in standard errors:

| Run | Exact | center | broad | momentum |
|---|---|---|---|---|
| n = 2, seed 7310000900 | 2 | 2.034 (0.020), +0.8 | 2.081 (0.025), +1.6 | 2.069 (0.015), +2.2 |
| n = 4, seed 7310000910 | 1.5 | 1.545 (0.029), +1.0 | 1.527 (0.029), +0.6 | 1.506 (0.018), +0.2 |

With two flow steps every ratio is at least 1.99, far above one.

*A follow-up that was not registered.* The momentum family was about 3 percent high at n = 2 in the pilot and in V6, about 2.8 standard errors together. A run with 25,000 configurations (n = 2, W = 4, L = 8, seed 7310000930, `v6-long-output.txt`) gives 2.0004 (0.0090), 2.0010 (0.0082) and 1.9952 (0.0043). The excess was a fluctuation.

## 2. GPU fixture (a gap in the registration)

The registered check V1 asks for agreement with the CPU within 1e-12. On a GPU the device functions log and cos may differ from the host in the last bit, which can flip a rare accept decision, so V1 and V2 would fail there without any error in the code. The checks now depend on the build (the CPU criteria are unchanged):

- V1 and V2 on a GPU: fewer than 1 percent of the links differ by more than 1e-6, and in V1 the average plaquette differs by less than 1e-3;
- V3 to V5 are the same on both builds.

Before production, on **each** card, `production.sh fixture` runs:

1. `ym_na1_window validate`. Pass: no failure.
2. `fixture-haar`: the Haar run of V6 at n = 2 with seed 7310000920. Pass: as V6.
3. `fixture-b2.2`: SU(2) at beta = 2.2, n = 2, W = 8, L = 12, 400 configurations, seed 7310000960. The CPU reference is the same run with seed 7310000950. Pass: `reduce --compare` reports the largest |z| below 4 over the average plaquette and the twelve values of ln R.

On the second card use another output directory and the same seeds; the two outputs need not be equal byte for byte.

A failure on a card blocks production on that card.

**CPU reference** (beta = 2.2 is not a production coupling): the data file is with the coordinating session, its reduction is `fixture-cpu-output.txt`. It also shows no growth of E_J from half to the full inner chain in any of the twelve families (at most 0.9 standard errors in size), with paired errors of 2.5 to 11 percent. Its SHA-256 begins with 71d3e16460f2dc12.

## 3. Production script

`production.sh` holds the twelve registered runs with their registered parameters. Queue 1 is groups U, A and S (runs 1 to 6 and 10 to 12), queue 2 is group B (runs 7 to 9). The two queues have nearly equal estimated cost (about 2.2 x 10^12 and 2.0 x 10^12 link updates), so they can run on two cards at the same time. Within a queue the registered order holds.

`production.sh bench` prints an estimate in seconds for every run. The budget rule of the registration applies to the sum.

## 4. Additions to the reducer

`reduce.rs` gained the mode `--compare` for the fixture. The registered reduction gives byte-identical output on the six pilot files before and after this change.
