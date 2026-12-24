# YM-R110xs. The sizes that the definitions of the November source force

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-R110xs, branch `ym/YM-R110xs-claude-mac-a-scales`. Own initiative; arithmetic on definitions that were opened in this session at the pin `c1bb5a5`. It concerns the size statements of YM-R110x (the small-torus theorem) and row 3 of YM-SYN2 (an ultraviolet construction down to a coupling of order one).

## Result

Every selected history of the source, for every gauge group, has sizes that follow from the definitions alone, before any constant of a proof enters:

1. **The bar is at least 8.97 × 10^5**, in the normalization of the group. The reason is the condition `smallField`: the threshold b^(-1/2) exp((log log b)²) must be at most 1 at every level, and it exceeds 1 exactly for 83.8 < b < 8.97 × 10^5 (its largest value there is 1.39). The couplings of the levels increase without bound, so they all lie above this window, unless one single block step jumps over it, which needs a block factor of at least exp(8.97 × 10^5/slope).
2. **Every block factor is at least 65,537**, and the factors grow without bound. The reason is `logCost` with `columns >= 1` and J >= 4: log L_m >= J(m+1)² log 2, and J tends to infinity (`deep`).
3. **The period is at least 18,900** lattice units of the last lattice (`sizeT` at the smallest bar).
4. **Each step raises the coupling by at least 3.4 for SU(2)**, 65 for 16 copies, 148 for 36 copies ((slope - 1/16) · 16 log 2).

The histories that the source constructs have more: the support exponent of stage i is 100 + i and the first stage is 4 (`WithStage`, `himalayas`), so **the first block factor is at least 106^16 = 2.5 × 10^32**, and the first step raises the coupling by at least 23 (SU(2)), 439 (16 copies), 993 (36 copies). The clip has linear = direct/32 and direct <= 1 (`housing`).

Two consequences.

- *For the small-torus theorem.* The sentence "d_N >= 3^N" of the text is true and far from the truth: d_N >= 65537^N for every selected history and d_N >= 2.5 × 10^32 · 65537^(N-1) for the constructed ones. The bar needed by Proposition 10 (log b above about 570 if the linear constant of the clip is 1, above 700 for the value direct/32 of the constructed histories) is far above the floor 8.97 × 10^5, so this floor does not bind there.
- *For row 3.* With these definitions the last lattice cannot have a coupling of order one. The smallest coupling per copy is 8.97 × 10^5/K for K copies: 9 × 10^5 for SU(2), 5.6 × 10^4 for 16 copies, 2.5 × 10^4 for 36. One block step then moves the coupling per copy by at least 3.4 (the same for every K). Reaching a coupling near 10 needs other definitions of the threshold and of the cost of a step, not sharper constants in the present ones. More copies lower the floor per copy; whether the proofs of the source hold uniformly in the number of copies is not known to me, and I would not expect it (the typical collective field grows like the square root of the number of copies).

## Labels

- The definitions: **source-claims**, `YM/RG/History.lean:36–52, 64, 70–77, 88–109`, `YM/PhysicalNext/UNMASKED_THROUGH_LAUNCH/Dome.lean:64–96`, `YM/MergeProof/North/Bardo.lean:24`, opened at the pin. Nothing compiled.
- The numbers: **reproduced**, `ledger/evidence/YM-R110xs/scales.py` and `scales.txt` (a few lines of arithmetic).
- "The constructed histories have support exponent 100 + i": read from the statement of `himalayas` (hypothesis `100 <= v.supportExp i`, conclusion `WithStage s v`) and from the choice of `v` in `ShortHistory.lean:47`. I did not read the proof of `himalayas`.

## 1. The definitions

`Calendar` (`History.lean:70–77`): hatBeta m = bar + slopeConstant · scale m; hatCoupling = hatBeta^(-1/2); monitor = exp((log log hatBeta)²); coverSize = ceil((log hatBeta)²); threshold = hatCoupling · monitor; allowance = hatCoupling^(11/5); forcedAllowance = exp(-monitor^(1/5)).

`Fits` (`:88–109`), for all levels m (not only those below a cutoff):

- `delayed`: hatBeta m > 1;
- `smallField`: threshold m <= 1;
- `sizeT`: 100 (coverSize m + 1) <= side of level m;
- `deep`: J tends to infinity; `adm` (`:64`): J >= 4;
- `driftSmall`: drift of the stage of level m + 1, divided by log(block m), is at most 1/J(m+1)²;
- `logCost`: log(1 + paths + 1/width + columns + relaxation + supportExponent) of that stage, divided by log(block m), is at most 1/J(m+1)².

`Stage` (`:36–52`): columns >= 1, supportExponent > 0, paths > 0, width > 0, relaxation · width >= 12.

## 2. The arithmetic

- *Bar.* The function b^(-1/2) exp((log log b)²) is at most 1 for b <= 83.8 and for b >= 8.967 × 10^5. hatBeta increases with the level and is unbounded (`Schedule.divergent`, `Lattice/Scale.lean:110`).
- *Blocks.* The argument of the logarithm in `logCost` is at least 1 + columns >= 2. So log(block m) >= J(m+1)² log 2 >= 16 log 2, block m >= 2^16, and blocks are odd. The products paths, 1/width and relaxation have no positive lower bound from `Stage` alone (width may be large and relaxation = 12/width small), so 2 is what the definitions give.
- *Period.* (log 8.967 × 10^5)² = 187.8, so the cover size is at least 188 and the side of level 0, which is the period, at least 18,900.
- *Steps.* `Transfer` and `driftSmall`: beta_(m+1) - beta_m >= (slope - 1/J²) log(block m) >= (slope - 1/16) · 16 log 2.

For orientation, the sizes at some bars (period at its smallest value, V = period^4):

| bar | cover size | smallest period | monitor | allowance per site | forced allowance per site | V times forced |
|---|---|---|---|---|---|---|
| 8.97 × 10^5 | 188 | 18,900 | 947 | 2.8 × 10^-7 | 1.9 × 10^-2 | 2.5 × 10^15 |
| 10^8 | 340 | 34,100 | 4,858 | 1.6 × 10^-9 | 4.2 × 10^-3 | 5.7 × 10^15 |
| 10^12 | 764 | 76,500 | 6.1 × 10^4 | 6.3 × 10^-14 | 1.2 × 10^-4 | 4.0 × 10^15 |
| 10^24 | 3,054 | 305,500 | 9.8 × 10^6 | 4.0 × 10^-27 | 1.4 × 10^-11 | 1.2 × 10^11 |
| 10^32 | 5,430 | 543,100 | 1.1 × 10^8 | 6.3 × 10^-36 | 3.0 × 10^-18 | 2.6 × 10^5 |
| 10^40 | 8,484 | 848,500 | 7.7 × 10^8 | 1.0 × 10^-44 | 1.0 × 10^-26 | 5.4 × 10^-3 |

The last column is the bound for the forced part on one cube; the PI's numbers for the cover (36 V) agree with it: 10^12.6 at 10^24 and 10^-0.7 at 10^40. It falls below one only near b = 7 × 10^37. So the bound on the forced part of a whole cube says nothing at the smallest admissible bars, although the bound per site is small.

## 3. What this does not say

- These are lower bounds from definitions. The bars for which the source proves that a history exists are "above every bound" and not stated; they may be much larger.
- Nothing here is about what a different construction could reach.
- I did not check `himalayas` or `housing` beyond their statements.
