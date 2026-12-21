# D0c independent physical cap-one coefficient and moment result

## Result

At beta_t=beta_s=11949/5000, all nine directed coefficient rows, all 60 exact rounded raw moment rows and all 80 directed physical cap-one ratio/mean intervals match the sealed spin-tensor reader byte-for-byte. The independent Cartesian positive-series recurrence and exact moment contraction passed the registered coefficient width, rounding, signed density error, M floor, two-rim and full rational symmetry assertions. Every reported physical cap-one interval has width less than 10^-6. This is a finite-fixture cap-one certificate for the true Bessel coefficients; there is no omitted-rim-spin charge or uniform input-row enclosure.

## Evidence and labels

Same-family independent implementation agreement and reproduced exact finite arithmetic. A third local model-assisted coefficient-only recurrence also independently matched all nine rounded central coefficients with intersecting enclosures, reported by the PI at receipt `351e64968`. That third reader's scope is coefficients only.

- Source freeze `5f9df76beb70ad212b983532642efdc30b48e927`, physical reader SHA256 `fa12a4c8a2f084934879421f10f73bb99b77ebdb9191412c103297c39280105e`. The previously frozen independent contraction code was reused, with only immutable tuple-law support added to its Cartesian central-coefficient helper. Both source freezes were confirmed by the PI before execution. No primary implementation or result was opened before the independent run sealed.
- One niced CPU, `timeout 300s nice -n 15 python3 -B d0_cartesian_physical_cap1.py --coefficients COEFF --moments RAW --ratios RATIOS` with `ulimit -v 524288`; exit 0, wall 30.10 s, maximum resident 20468 KiB. Resource claim promptly released. The local PI archive preserves all CSVs and the complete timed run log.
- Sealed `D0c-coefficients-primary.csv` and independent coefficient table compare exactly with `cmp`. SHA256 `004bf076ca7a9ee851ae30eae41a0337df189a04eaf5626270df25c9e987220a`. Nine central coefficients 0 through 8, all exact normalized bounds and rounded rational fields identical.
- Sealed `D0c-primary.csv` and independent physical raw moment table compare exactly with `cmp`. SHA256 `4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7`. Exactly 60 unique raw moment keys.
- Sealed `D0c-ratios-primary.csv` and independent directed interval table compare exactly with `cmp`. SHA256 `aad085958d3255be2d73c249522b0235a3f2c90762a8c6179ba480c8104f22ef`. Exactly 80 interval rows; all widths <10^-6. Every coefficient enclosure width <10^-20, each rounded coefficient error at most 2e-20, and the exact rational uniform signed density allowance ε<10^-12. The analytic magnetic mean floor is >1/8 and remains positive for division. All 18 two-rim factorized control fields, 12 full-rim conjugation/swap control fields pass.

## Scope

This certifies finite fixture intervals on the physical cap-one three-rim regulator. The cap-two through all-spin remainder, row-domain cover, actual six-face comparison, and continuum problem remain outside this receipt. No GPU, hosted call, master edit or push.
