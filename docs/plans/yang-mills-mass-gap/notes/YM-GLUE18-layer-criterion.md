# YM-GLUE18. The first one-direction step: the influence of the boundary dies out, but the criterion needs a cube of side 12 to 45

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Statement (L1) of YM-GLUE16, section 3.2, as a measurement at beta = 11949/5000. Nothing here is a proof.

## Result

1. **The stop rule of YM-SYN2, row 1, is reached.** At side n <= 6 none of six types of boundary values has influence S_n below one. The values at n = 6 run from 1.78(3) to 7.7(2). By the rule registered before the runs, the first step is out of reach as a finite check of this form.
2. **The reason is counting and not growth.** The product n S_n is constant from n = 8 on, because the whole cube responds to one boundary link with a finite total rho, and a cube has 6 n (3n-2) boundary links on 3 n^2 (n-1) links, so S_n = rho * 2(3n-2)/(n(n-1)), about 6 rho/n. So the side at which a type passes is n* = n S_n:

   | Boundary values | n S_n at the largest n | rho | Passes at |
   |---|---|---|---|
   | thermal | 12.5 (n = 14) | 2.0 | 14, measured: .894(20) |
   | along the field of the held staples | 12.0 (14) | 2.0 | 14, measured: .860(20) |
   | random | 19.1 (10) | 3.1 | about 20, extrapolated |
   | along, with random signs | 22.0 (10) | 3.5 | about 22, extrapolated |
   | along, with signs of flux -1 | 28.8 (10) | 4.6 | about 29, extrapolated |
   | against the field | 44.5 (14) | 7.2 | about 45, extrapolated |

   The extrapolation was tested: from n = 10 it predicted .83, .85 and 3.14 at n = 14 for along, thermal and against. Measured: .860(20), .894(20), 3.178(85).
3. **Inside the cube the influence falls by a factor 2.5 to 2.9 per lattice spacing for every type tested** (n = 14, depth 1 to 5). A hostile boundary raises the size of the response near the boundary and leaves the rate of decay alone.
4. **At lower couplings it is worse.** At beta = 1.8 and 2.0 the product n S_n still grows between n = 6 and 10, and is 25 to 56 at n = 10. At 3.0 the thermal type has S_10 = .936(23).
5. **Consequence.** For typical coarse fields the first step looks healthy as mathematics. As a certificate it needs the supremum over boundary values of a cube with 3 * 45^2 * 44 = 267,000 links. An analytic estimate would have to replace the check, and at this coupling none has a small parameter.

`claude-mac-a` gave the counting argument of item 2 before seeing any number of this note.

## Labels

- Items 1 to 4: **measured** (one author, one program; the program agrees with an exact linear solution at weak coupling).
- "about 20 to 45": **extrapolated**, from the tested law n S_n = const.
- That S_n < 1 is a sufficient criterion for a homogeneous field: the argument of Dobrushin and Shlosman in the form for gradients, **from memory, unverified**. For a random coarse field it is not sufficient (rare regions, YM-GLUE16r).
- Item 5: **assessment**.

## Evidence

Folder `ledger/evidence/YM-GLUE18/`: `registration.md` (setting, definition of S_n, rules, predictions, one addendum), `layer.rs`, `linear.py` and `check-linear.txt`, `run*.txt`, `table.py` and `table.txt` (every number above).

    rustc -O -C target-cpu=native layer.rs
    ./layer layer <beta|bench> <L> <side> <boundary> <histories> <vectors> <seed> <burn-in> <measured sweeps>

**Setting.** Direction 0 is coarsened by two. Given the held links the lateral links of the layer x_0 = 1 form a three-dimensional gauge theory in the field W_l (the sum of the two held staples). A cube has the 3 n^2 (n-1) lateral links with both ends in n^3 sites. One boundary link gets a unit difference that stays fixed; S_n is the stationary mean of |d_l|, summed over boundary links and links of the cube, per link of the cube. Coarse fields come from thermal configurations of the whole lattice.

**Check.** At beta = 30 with all links 1: 1.991(25), 1.446(33), 1.012(21) against the exact 2.000, 1.409, 1.026 at n = 2, 4, 6.

**Predictions.**

| Prediction | Outcome |
|---|---|
| Within reach: no (85 percent) | holds |
| Passes at some n <= 10 for all types: no (65 percent) | holds; no type passes there |
| Thermal S_6 near 1.6, S_10 near 1.0 | both low: 1.80(3) and 1.19(2) |
| Influence larger at 1.8 than at 2.3898 (75 percent) | holds for thermal; for against at n = 10 only |
| Addendum: n = 14 follows from n S_n (80 percent) | holds, deviations 1.7, 1.2 and .3 standard errors |

## Not done / not checked

- Six types are not a supremum over boundary values, and no search for worse ones was made.
- S_n uses the coupling by common noise of single-link updates. Another coupling gives other numbers. Exact agreement, as (L1) asks, was not tested.
- Rare coarse fields: not treated. Here all coarse fields are typical.

## Questions

1. The count of boundary links is what costs a factor of ten in the side. A criterion in L^2 does not count them (YM-GLUE8, YM-R552opt). What side does it need for the same layer?
