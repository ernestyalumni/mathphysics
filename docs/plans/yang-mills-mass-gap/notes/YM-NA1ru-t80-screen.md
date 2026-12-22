# YM-NA1ru. Final longer-inner screen and confirmation allocation

## Result

The registered 80-composite, 32-cube, 600-configuration screen
completed once. The fixed broad lower and upper energy ratios
are 0.41975 +/- 0.03728 and 0.40962 +/- 0.03384, and the signed
paired gap ratio is -0.01013 +/- 0.01913. The registered
empirical decision is **UNRESOLVED**, with the signed gap
compatible with zero. Its conservative confirmation planning
margin is positive. The offline decomposition and frozen cost
rule yield an eligible least-projected-cost allocation, C=64
and N=1775, under the stated planning assumptions. Any
confirmation requires its own reviewed registration.

## Labels

- **Verified computation:** one completed t80 acquisition and
  independent energy and decomposition replays.
- **Empirical:** bracket endpoint and signed paired gap estimates
  with 25 delete-block jackknife errors, and variance components.
- **Design only:** positive planning margin and feasible fitted
  cost for a possible confirmation allocation.

## Evidence

### Acquisition and reader agreement

The PI approved registration
7125b6ac86a4dff33645b09f1462994503b3d418 before the run.
Used the calibrated CUDA binary from source
5be6e39d1d6e5be336423fc841b4e6e858ab457b, its SHA-256
ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04
verified before launch. Logical device zero was the desktop
RTX 3060 selected by UUID. Exact one-shot command:

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 600 --cubes 32 --therm 500 --separation 5 --outer-or 4 --inner 80 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001200 --real 4 --device 0 --out screen-t80.txt
python3 reduce.py screen-t80.txt
python3 independent_reduce.py screen-t80.txt
```

The sampler completed in 77.4 s (77.51 s measured wall time),
within the 82.83 s cost projection with reserve. There are
77,408 raw lines (600 O and 76,800 Z rows plus seven header
lines and end marker), 16,671,428 bytes. Peak host RSS was
112,868 KiB. GPU samples showed 229 MiB memory, 60 and 66 C
during acquisition, and 15 MiB, zero processes after release.
All claims and releases were recorded, with fresh ym-mon samples.
No retry or partial file. Energy reducer times 1.57 and 1.87 s.

The PI compared all 132 common mean/SE fields of three frozen
energy reads; maximum scaled discrepancy
8.153673133221958e-16 at the frozen 1e-9 gate.
The Qwen-assisted read retains the original six model-generated
signed per-cube formulas and the pre-data Codex corrections of
aggregation and errors, with separately authored parsing.
The three data sets t20, t40, and t80 have separate seed
pairs and were never pooled.

### Fixed broad result

| Statistic | Estimate | Error |
|---|---:|---:|
| V | 23.9362808 | 2.1785971 |
| L | 10.0471436 | 0.2675660 |
| U | 9.8047003 | 0.4167057 |
| G=U-L | -0.2424434 | 0.4497716 |
| D | 9.7521170 | 0.2831953 |
| L/V | 0.4197454 | 0.0372842 |
| U/V | 0.4096167 | 0.0338384 |
| G/V | -0.0101287 | 0.0191318 |
| D/V | 0.4074199 | 0.0337748 |

The empirical gap is noise-compatible with zero; the point
fraction G/L=-0.02413058 is retained signed. The lower and upper
point values cross, so the old point estimate also lies below
both. This does not identify a negative expectation gap or a
direction of true old-redraw bias. In particular D-L=-0.2950266
and U-D=0.0525832. The registered absolute raw-energy comparison is

    L - 3 s_L = 9.24444564,
    G + 3 s_G = 1.10687155,
    0.10(L-3 s_L) = 0.92444456.

The upper bound on the empirical gap exceeds the threshold,
and the REVIEW crossing test does not fire. Primary decision
UNRESOLVED. The predicted point gap fraction range, old ratio
range, positive lower estimate, and unresolved primary
classification are observed. The predicted absence of a
confirmation allocation under the planning rule is contradicted
by the realized planning margin and fitted costs.

### Diagnostics

Same five flow steps and fixed diagnostic components, with
25-block standard errors.

| Component | L/V | U/V | G/V | D/V | Diagnostic decision |
|---|---:|---:|---:|---:|---|
| Center | 0.851567 +/- 0.079411 | 0.815564 +/- 0.119415 | -0.036003 +/- 0.113291 | 0.803879 +/- 0.076933 | UNRESOLVED |
| Half wave 0 | 0.533980 +/- 0.036662 | 0.521842 +/- 0.040687 | -0.012137 +/- 0.021286 | 0.522493 +/- 0.036267 | UNRESOLVED |
| Half wave 1 | 0.552289 +/- 0.033251 | 0.595014 +/- 0.050293 | 0.042726 +/- 0.034986 | 0.562251 +/- 0.035838 | UNRESOLVED |
| Half wave 2 | 0.518882 +/- 0.037321 | 0.539919 +/- 0.040037 | 0.021037 +/- 0.021189 | 0.530895 +/- 0.037269 | UNRESOLVED |
| Half wave 3 | 0.573482 +/- 0.035046 | 0.536091 +/- 0.035604 | -0.037390 +/- 0.022722 | 0.536682 +/- 0.027904 | EMPIRICALLY NARROW |

The last diagnostic does not affect the predeclared fixed
broad primary, which remains UNRESOLVED.

Weighted mean changes E[w(F_i-O)]:

| Component | Equilibrium 1 | Equilibrium 2 |
|---|---:|---:|
| Center | 0.024443 +/- 0.070973 | 0.060520 +/- 0.068948 |
| Broad | -0.026094 +/- 0.476065 | -0.056451 +/- 0.427257 |
| Half wave 0 | -0.039182 +/- 0.217212 | -0.305823 +/- 0.236214 |
| Half wave 1 | -0.274157 +/- 0.222114 | -0.268124 +/- 0.198030 |
| Half wave 2 | 0.335785 +/- 0.200647 | 0.086758 +/- 0.274767 |
| Half wave 3 | -0.048838 +/- 0.177612 | 0.100240 +/- 0.178129 |

### Offline variance decomposition

The primary adapter freeze
d772f7033ba3afa6ef680a3c29211cc36eea0d87 changed only the t40
metadata/docstring for the newly sealed input. The independent
adapter was frozen before execution. The primary replay ran
in 4.35 s, peak RSS 34,840 KiB. Its 24 historical means/SE
fields agreed with the energy summary with maximum scaled
difference 3.885780586188048e-16. A timed-out automatic
permission review delayed the adapter commit; its explicitly
permitted retry succeeded before execution.
The PI compared both raw-schema decomposition JSONs: exact metadata and all 140 numeric fields agreed, maximum scaled discrepancy 3.962900223946257e-14. Both diagnostic flags are false.

| Broad quantity | L | G |
|---|---:|---:|
| B | 1454.8837833 | 4046.7117991 |
| s_12 | 0.32651743 | 0.41254664 |
| s_25 | 0.26756599 | 0.44977164 |
| N s_25^2 | 42.95493686 | 121.37671799 |
| B/C | 45.46511823 | 126.45974372 |
| A_raw | -2.51018137 | -5.08302573 |
| A_planning | 0 | 0 |
| Raw share | 1.05843755 | 1.04187810 |
| Planning share | 1 | 1 |
| s_12/s_25 | 1.22032485 | 0.91723578 |

The diagnostic flag is false. Both raw outer coefficients are
negative and are retained. Applying the registered planning
floor to A only makes the fitted cube share 1 for both
quantities, with substantial uncertainty about the actual
outer contribution.

### Confirming acquisition eligibility

The registered conservative planning margin has

    M = 1.2471577354,
    S = 0.4765282415,
    M_plan = 0.7706294939 > 0,
    L_plan = 9.7795776323 > 0.

For candidate C, apply the frozen 3.842 root-N planning formula
with the fitted A_planning and B values and round up to a
multiple of 25, at least 300. The lower positivity sample
requirement is smaller than 300 for all candidates. Use the
registered 7 s burn-in estimate and measured
(77.4-7)/600 = 0.11733333 s/configuration at C32, scaling by
the t80 workload ratio for each candidate, including the
registered 20% time reserve.

| C | K(C) | Rounded N | Projected time (s) | With reserve (s) | Eligible |
|---:|---:|---:|---:|---:|---|
| 8 | 23.839421 | 14,150 | 1329.89 | 1595.86 | No |
| 16 | 16.857016 | 7,075 | 724.67 | 869.61 | No |
| 32 | 11.919710 | 3,550 | 423.53 | 508.24 | Yes |
| 64 | 8.428508 | 1,775 | 271.70 | 326.03 | Yes |

The frozen least-time fitted rule selects C64, N1775.
The independent allocation replay independently selected C64/N1775 with 326.0345 s reserved cost.
A no-cube-improvement sensitivity model at the t80 empirical
error coefficient would suggest N3400 and 616.83 s with reserve
for C64, beyond the cost cap. The fitted allocation is eligible
under the predeclared planning model; actual variance and
runtime remain uncertain. There is no extrapolated coverage
claim, and no confirming run authorized by this receipt.
No further screen is proposed.

### Seals

| Artifact | SHA-256 |
|---|---|
| screen-t80.txt | dd21dd3bf342e990f7804bfc8218029026dca1db5eef7b01959797ff682947b0 |
| screen-t80-primary.json | 5a514324b960afaf5895d021688b9c4ca19ffc12d39190e0205b6696e8c9bb5c |
| screen-t80-independent.json | fb7fb43fb9d67a3e33d18dab9b30ad80555c2bd9535c4a5920d170a93ee92211 |
| decomposition/primary.json | 9e975d06f8ffebc3e9e8bbdbfa5ba4dd7ac9ed4e7a1167203daa266aaa9d522c |

The external run directory retains raw data, reductions, timing,
monitor samples, provenance and checked SHA-256 manifests.
All GPU/CPU claims are released.

## Not done / not checked

The run concerns one finite Wilson geometry and fixed test.
Exact outer equilibrium error, conditional invariance error
from arithmetic, and confidence coverage are unquantified.
The empirical narrowness remains UNRESOLVED. There is no
new statement (N) or continuum conclusion.

## Resume here

If the PI approves the independently verified eligible confirmation
allocation, register it separately with the fixed t80 geometry
and observable, independent seed pair and hard time cap. The three
screens' samples are excluded from the confirming estimate.
No t160 or extra screening run. Report confirmation by the
unchanged empirical decision, without sample-size top-up.
