# YM-NA1rt. First longer-inner broad-observable screen

## Result

The 40-composite, 32-cube, 600-configuration screen at the same
beta=2.3235 finite Wilson geometry completed once. The primary
broad lower and upper energy ratios are 0.35799 +/- 0.02005
and 0.38813 +/- 0.02720; the paired gap ratio is
0.03014 +/- 0.02256. The registered decision is **UNRESOLVED**.
The broad point gap fraction is 8.42% of the lower endpoint
and the conservative planning margin remains negative. The
registered conditions for a confirmation acquisition therefore
fail. The independently checked 12/25-block diagnostic does
not trigger a separate outer-chain review, making the
separately registered t80 screen the prospective next step.

## Labels

- **Verified computation:** completed acquisition, three frozen
  energy-reader replays, and independently replayed offline
  variance decomposition.
- **Empirical:** energy ratio estimates, paired gap and
  jackknife uncertainties, fitted variance coefficients.
- **Design only:** a t80 screen under the previously registered
  criteria, which requires its own acquisition registration.

## Evidence

### Acquisition, source and agreement

Registration 95d26f26bb90dc73df8659e70901686cff1d860b was PI-reviewed
before acquisition. Used the calibrated GPU binary of source
5be6e39d1d6e5be336423fc841b4e6e858ab457b, by exact hash,
with the desktop RTX 3060 as logical device zero. The one-shot run was

```sh
nice -n 19 timeout 600s BIN forks --group su2 --beta 2.3235 --n 2 --window 8 --side 24 --configs 600 --cubes 32 --therm 500 --separation 5 --outer-or 4 --inner 40 --inner-or 2 --half-check 0 --eps 0.25 --steps 5 --seed 7311001100 --real 4 --device 0 --out screen-t40.txt
python3 reduce.py screen-t40.txt
python3 independent_reduce.py screen-t40.txt
```

It completed in 67.7 s (67.77 s /usr/bin/time wall time), within
the 84.33 s planning projection with reserve. The raw file has
77,408 lines including 600 O and 76,800 Z rows, seven header lines
and the end marker, size 16,659,344 bytes. Peak host RSS was
112,832 KiB. A fresh ym-mon sample preceded acquisition;
in-run GPU sample was 62 C and 229 MiB. After release the card was
idle at 15 MiB. No cap, retry, or partial file occurred.
The CPU producer and independent energy readers each completed
in less than two seconds, 1.63 and 1.95 s.

The PI compared the three energy readers, all 132 common
mean/SE fields agreeing with maximum scaled discrepancy
9.992007221626409e-16. As in NA1rp, the local Qwen-assisted
reader uses its six offline-model-generated signed per-cube
formulas; Codex corrected its aggregation and jackknife and
wrote its parser before the original data freeze. Independent
source pins and replay files are held by the PI.

### Primary broad result

All standard errors are the registered 25 contiguous delete-
block jackknife errors across the outer configurations.

| Statistic | Estimate | Error |
|---|---:|---:|
| V | 27.0083879 | 1.2599028 |
| L | 9.6686336 | 0.2990932 |
| U | 10.4828011 | 0.4851705 |
| G=U-L | 0.8141675 | 0.6061997 |
| D | 9.9511360 | 0.2880513 |
| L/V | 0.3579863 | 0.0200464 |
| U/V | 0.3881313 | 0.0271953 |
| G/V | 0.0301450 | 0.0225643 |
| D/V | 0.3684461 | 0.0188200 |

The old point estimate remains between the two bracket endpoints.
The signed point differences D-L=0.2825024 and U-D=0.5316651
do not quantify a bias direction for the exact conditional energy.
The broad gap fraction G/L=0.0842071 is below 0.10 at the point
estimate. The registered criterion still fails:

    L - 3 s_L = 8.77135402,
    G + 3 s_G = 2.63276665,
    0.10 (L - 3 s_L) = 0.87713540.

No REVIEW trigger occurs; the result is UNRESOLVED. The four
registered predictions (gap point fraction in [-0.05,0.15],
D/V in [0.25,0.55], positive lower endpoint, and unresolved)
hold. The t20 pilot point gap fraction was 0.1842060.
The estimates at t20 and t40 come from different seed pairs
and different sampling allocations; the lower point fraction
in the new screen does not settle how much the true gap changed.

### Diagnostics

The center and four half-wave ratios at the same five flow steps
are descriptive. All five diagnostics were also UNRESOLVED.

| Component | L/V | U/V | G/V | D/V |
|---|---:|---:|---:|---:|
| Center | 0.723674 +/- 0.082452 | 0.762027 +/- 0.115464 | 0.038353 +/- 0.122123 | 0.747816 +/- 0.058157 |
| Half wave 0 | 0.466066 +/- 0.030671 | 0.527325 +/- 0.042490 | 0.061259 +/- 0.032384 | 0.490073 +/- 0.031102 |
| Half wave 1 | 0.431173 +/- 0.036122 | 0.452002 +/- 0.045667 | 0.020829 +/- 0.031522 | 0.444046 +/- 0.035716 |
| Half wave 2 | 0.467978 +/- 0.028547 | 0.487927 +/- 0.035914 | 0.019949 +/- 0.026110 | 0.467883 +/- 0.027300 |
| Half wave 3 | 0.519780 +/- 0.032695 | 0.568996 +/- 0.038819 | 0.049216 +/- 0.030448 | 0.535056 +/- 0.032621 |

Weighted equilibrium-start mean changes E[w(F_i-O)]:

| Component | Equilibrium 1 | Equilibrium 2 |
|---|---:|---:|
| Center | -0.075863 +/- 0.080912 | -0.042611 +/- 0.086099 |
| Broad | -0.031380 +/- 0.536701 | 0.060198 +/- 0.332330 |
| Half wave 0 | 0.068553 +/- 0.181182 | 0.082345 +/- 0.195784 |
| Half wave 1 | -0.231009 +/- 0.206412 | -0.136788 +/- 0.190987 |
| Half wave 2 | -0.174612 +/- 0.223141 | -0.344956 +/- 0.182001 |
| Half wave 3 | 0.015666 +/- 0.174119 | -0.055355 +/- 0.189982 |

### Offline decomposition and post-screen gate

The primary adapter at 8e67cc61c76c061cb0e96b68b94fd06153fd9c2a
changes the sealed hash, run metadata, and docstring only from
the previously frozen t20 reader. The independent adapter was
separately frozen before execution. The primary decomposition
ran in 4.10 s with 34,968 KiB peak RSS. Its 24 historical L,G
mean and s_25 fields matched the energy readout with maximum
scaled difference 7.771561172376096e-16. The PI recursively compared both decomposition JSONs: exact key and metadata agreement, all 140 numeric fields matched at the 1e-9 gate with maximum scaled difference 1.0062855042389613e-14. Both primary diagnostic flags are false.

Primary broad coefficients:

| Quantity | L | G |
|---|---:|---:|
| B | 1260.17979024 | 4140.47965386 |
| s_12 | 0.15044653 | 0.54816803 |
| s_25 | 0.29909321 | 0.60619972 |
| N s_25^2 | 53.67404808 | 220.48685933 |
| B/C | 39.38061845 | 129.38998918 |
| A_raw | 14.29342963 | 91.09687014 |
| A_planning | 14.29342963 | 91.09687014 |
| Raw/planning cube share | 0.73369943 | 0.58683764 |
| s_12/s_25 | 0.50300886 | 0.90426968 |

All component coefficients and errors are saved in the sealed
JSON. The primary historical decomposition and the new one
remain distinct. The broad raw outer coefficient is positive
for both quantities at t40 and the primary 12/25-block flag
is false. The registered planning calculation is

    M = 0.10 L-G = 0.15269587,
    S = s_G+0.10 s_L = 0.63610904,
    M_plan = M-S = -0.48341317,
    L_plan = L-s_L = 9.36954044.

Confirmation is ineligible because M_plan is not positive.
The allocation design therefore allows consideration of the
single separately registered t80 screen. No t80 acquisition was
run by this packet.

### Seals

| File | SHA-256 |
|---|---|
| screen-t40.txt | b33d490a602e9b41b10eac154d268987f31f52a32f3688494c6581bfec013b42 |
| screen-t40-primary.json | 648ba75b069df2e8fc341b73d6f68f1e671fbb68642bdc88955373f4344ec085 |
| screen-t40-independent.json | 4649e54a077f5ec01cff86089a89fab60a6b7d4e485deffeb1eb59f50adaeff0 |
| decomposition/primary.json | 71ea0c40d1e8f37ce01392bff32cdeb4d7897aa2c89c7b276cf3522bc8965d89 |

The external run directory holds raw output, readouts, timings,
stderr, fresh monitoring samples, source provenance, and SHA-256
manifests. Every CPU and GPU claim has been released.

## Not done / not checked

The finite-volume empirical fork estimates use finite outer
thermalization and floating-point dynamics without a quantified
error relative to the exact outer equilibrium law. This screen
has no proved coverage or continuum implication. The original
NA1 registered statement (N) verdict remains UNDECIDED.

## Resume here

The next prospective packet is a fixed t80 screen under the
pre-data allocation design, with C32 and N600, fresh seed pair,
same test geometry and budget, for PI registration and review.
If it does not yield an eligible confirmation under the fixed
rule, report UNRESOLVED and stop.
