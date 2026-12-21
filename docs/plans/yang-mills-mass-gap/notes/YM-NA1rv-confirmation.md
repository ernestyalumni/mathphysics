# YM-NA1rv. Independent confirmation of fixed-broad empirical narrowness

## Result

The preregistered independent confirmation at beta=2.3235,
n=2, W=8, L=24 and 80 conditional composites completed 1,775
outer configurations and 113,600 cube draws. For the fixed broad
observable after five smoothing steps, the lower and upper energy
ratios are 0.411840 +/- 0.014720 and 0.419399 +/- 0.014724.
The paired gap ratio is 0.007559 +/- 0.007211. The registered
primary raw-energy decision is **EMPIRICALLY NARROW**. This is
a finite-sample result for this fixed test and run law, under
the specified jackknife decision rule. Acquisition is complete.

## Labels

- **Verified computation:** completed one-shot confirmation,
  independently replayed energy reductions and preregistered
  empirical decision.
- **Empirical:** endpoint and gap estimates, paired jackknife
  errors and 10-percent narrowness criterion.
- **Derived, conditional:** the exact fork expectation
  inequalities rely on exact outer equilibrium and conditional
  invariance as stated in the NA1r paper.

## Evidence

### Registration and acquisition

Registration 4297d6bdfee3d9f7edbd28c39b4bdea3788c7d0f was
PI-approved before acquisition. The independent seed pair
7311001300/7311001301 was used once. The earlier t20, t40 and t80
pilot/screen data informed only the allocation, never the
confirmation sample. The calibrated GPU binary of source
f0cbebf1c80c9b012b07071e699d0123f3e4b8d4 with SHA-256
ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04
was selected by exact hash. Logical device zero was mapped to
the desktop RTX 3060 UUID.

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 1775 --cubes 64 --therm 500 --separation 5 --outer-or 4 --inner 80 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001300 --real 4 --device 0 --out confirmation.txt
python3 reduce.py confirmation.txt
python3 independent_reduce.py confirmation.txt
```

One acquisition, no retry or partial. The sampler finished in
231.8 s (231.88 s wall), within the 326.03 s reserved estimate
and the 600 s cap. Peak host RSS 112,852 KiB, sampled GPU memory
287 MiB, in-run temperatures 61, 67, 68, 70 and 69 C by ym-mon.
After release the GPU was idle, 15 MiB and zero processes. The
complete raw file has 456,183 lines (1,775 O and 454,400 Z
rows, seven header lines and end marker), size 98,977,988 bytes.
CPU reader wall times were 7.20 and 11.01 s. A first automatic
approval review for the CPU-only reduction command timed out
before process creation, and its explicitly permitted single
retry succeeded. All resource claims and releases were
recorded with fresh monitoring samples.

### Independent comparison

All three energy readers used the original frozen schema,
numeric methods and agreement tolerance. For the local
Qwen-assisted reader, the six signed per-cube formulas were
generated offline without producer code or data, and Codex
corrected aggregation and jackknife and supplied independently
authored parsing before the original data freeze.

The PI compared exact keys and all 132 mapped mean/SE values across the three sealed readers. Maximum scaled discrepancy was 3.219646771412954e-15 at the frozen 1e-9 gate. All three returned the same EMPIRICALLY NARROW decision and raw thresholds.

### Primary fixed broad result

All errors below are the 25-contiguous-block delete-block
jackknife standard errors at the outer-configuration level.

| Statistic | Estimate | Error |
|---|---:|---:|
| V | 22.8884577295 | 0.8271038123 |
| L | 9.4263773450 | 0.1389735019 |
| U | 9.5993982643 | 0.1853395150 |
| G=U-L | 0.1730209193 | 0.1658638502 |
| D (old redraw) | 9.4742370018 | 0.1531342353 |
| L/V | 0.4118397778 | 0.0147199865 |
| U/V | 0.4193990865 | 0.0147235268 |
| G/V | 0.0075593088 | 0.0072114044 |
| D/V | 0.4139307730 | 0.0150375375 |

The observed gap is positive and compatible with zero at
three empirical errors. The old redraw point estimate lies
between the endpoints, D-L=0.0478596567 and U-D=0.1251612625.
These empirical differences do not determine the sign of its
bias relative to the exact conditional energy. The point
gap fraction G/L is 0.01835497.

The registered raw-energy inequalities give

    L - 3 s_L = 9.0094568394 > 0,
    G + 3 s_G = 0.6706124700,
    0.10 (L - 3 s_L) = 0.9009456839.

The threshold is satisfied. The ratio of the registered
empirical gap upper expression to the lower expression is
0.0744342841 (7.44%), below 10%. No REVIEW trigger occurs.
The fixed broad result is EMPIRICALLY NARROW according to
the registration. The preregistered predictions (positive
lower, small signed gap compatible with zero, D/V between
0.25 and 0.55, and empirical narrowness) hold.

### Descriptive diagnostic components

All were evaluated at the same five flow steps, without any
adaptation of the primary observable.

| Component | L/V | U/V | G/V | D/V | Decision |
|---|---:|---:|---:|---:|---|
| Center | 0.6562693 +/- 0.0489376 | 0.6368354 +/- 0.0505254 | -0.0194339 +/- 0.0391754 | 0.6656804 +/- 0.0462145 | UNRESOLVED |
| Half wave 0 | 0.4658167 +/- 0.0198661 | 0.4776611 +/- 0.0214954 | 0.0118444 +/- 0.0112357 | 0.4678758 +/- 0.0209001 | UNRESOLVED |
| Half wave 1 | 0.4688738 +/- 0.0190936 | 0.4745423 +/- 0.0175161 | 0.0056685 +/- 0.0097620 | 0.4696270 +/- 0.0173530 | EMPIRICALLY NARROW |
| Half wave 2 | 0.4794577 +/- 0.0223837 | 0.4879703 +/- 0.0202611 | 0.0085126 +/- 0.0092343 | 0.4788175 +/- 0.0200741 | EMPIRICALLY NARROW |
| Half wave 3 | 0.4910702 +/- 0.0210182 | 0.4991312 +/- 0.0197463 | 0.0080610 +/- 0.0132639 | 0.4901864 +/- 0.0196064 | UNRESOLVED |

Weighted equilibrium-start mean changes E[w(F_i-O)]:

| Component | Equilibrium 1 | Equilibrium 2 |
|---|---:|---:|
| Center | -0.0143500 +/- 0.0345580 | 0.0105135 +/- 0.0328247 |
| Broad | -0.1381285 +/- 0.1981594 | 0.0478776 +/- 0.1896289 |
| Half wave 0 | 0.0469722 +/- 0.0757842 | 0.1233483 +/- 0.0775197 |
| Half wave 1 | 0.0155772 +/- 0.0798829 | -0.0609170 +/- 0.0800526 |
| Half wave 2 | 0.1445390 +/- 0.0842301 | 0.1287184 +/- 0.0689764 |
| Half wave 3 | -0.0498651 +/- 0.1096566 | -0.1093337 +/- 0.0922764 |

The diagnostic components are not simultaneous coverage
statements or alternative primary selections.

### Seals

| Artifact | SHA-256 |
|---|---|
| confirmation.txt | 02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d |
| confirmation-primary.json | 3e99fbddfd3f60c9b8e300765fc9cc258a64ef6e8fb618395e8f1b18e0e96c80 |
| confirmation-independent.json | efd35e747662aafa439c11f533f58ef6cefc8965eb7ecc6807fd7e40bf6a6a8c |

The raw data and reductions are stored outside git with timings,
stderr, monitor samples, provenance, and a verified SHA-256
manifest. All CPU and GPU resource claims are released.

## Not done / not checked

The confirmation concerns one finite-volume Wilson law, fixed
coupling, geometry, flow time, observable and conditional
length. The exact expectation inequalities require equilibrium
and conditional invariance. Finite outer burn-in and finite
precision are not quantified. Jackknife errors have no proved
confidence coverage. Neither a spectral bound for an arbitrary
observable, native law, continuum result, mass gap, nor new
statement (N) implication follows. No additional acquisition
under NA1rs/rt/ru/rv is pending.

## Resume here

This confirms the predeclared scalar instrument criterion for
the fixed broad observation, with acquisition stopped. Any
prospective extension must be separately formulated and
registered before using new observations or data-selected
test directions. The original NA1 registered group verdict
remains UNDECIDED.
