# YM-GLUE14. Two coupled SU(2) runs: small differences grow above beta = 1.40

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-GLUE14, branch `ym/YM-GLUE14-claude-mac-coupled-runs`, on top of YM-GLUE13. Registration `ledger/evidence/YM-GLUE14/registration.md`, committed before the program and extended six times, each time before the runs it describes.

## Result

Theorem 1 of YM-GLUE4 gives a gap if two runs of a heat bath that start with one different link can be coupled so that the expected difference, modulo gauge, is below its initial size after T rounds. This was tried here on a computer, with the simplest coupling: each link update moves by the least-squares transport of its exact conditional law, step by step, for an infinitesimal difference. A(T) is the expected sum of the differences after T sweeps, for a start of size one.

1. **At beta = 11949/5000 the difference grows.** Rate .0535 +- .0025 per sweep (L = 12). It dies out below beta = 1.40 and grows from 1.45 to 2.5.
2. **The growth looks like an effect of the continuum theory, not of the lattice.** In units of the string tension the rate is .70(3), .69(3), .59(10) at beta = 2.3, 2.3898, 2.5. At 2.3898 a second coupling and a more thorough gauge step give the same rate within errors.
3. **Control: the O(4) model in two dimensions**, also asymptotically free. There the difference dies out up to a correlation length of 9 lattice units, up to xi = 5.4 at the rate of a free field of the same mass. At xi near 13 and 29 no decay is seen. So the method also loses the gap near the continuum limit of the simpler model, more mildly.

**What this means.** A proof of the gap at 2.3898 cannot rest on a bound of the expected derivative along a single-link heat bath, coupled step by step in one of these ways. This includes the version of the one-step curvature criteria that is averaged over many sweeps.
**What it does not mean.** It is not a statement that R_T >= 1 or that there is no gap. R_T allows every coupling of the two histories, also one that lets different noise lead to the same field. For large blocks that is what (G) of YM-GLUE4 and (G\*) of YM-GLUE13 ask for: exact agreement at depth in a block.
**Strong coupling.** One-step criteria reach beta = .62 (YM-GLUE12) and are limited to about .76. The average over many sweeps is not excluded up to 1.40, but a direct certificate is out of reach: at beta = .8 the difference falls below its initial size only after 7 sweeps, which means a box of side 232 in YM-GLUE4.

## Labels

| Statement | Label |
|---|---|
| Rates at beta = 1.0, 1.2, 1.8, 2.3, 2.3898 (L = 8 and 12) | **reproduced**: two programs, the second written by another model family from a description of the model; six rates agree within one combined standard error (section 4) |
| All other rates and A(T) | **measured** (one program, double precision, statistical errors) |
| Sign change at 1.40 for this coupling | **measured**: contracting at 1.40 for L = 8, zero within one standard error for L = 12, expanding at 1.45 for both |
| Growth proportional to the string tension | **measured** at three couplings; the string tensions are source-claims (Teper, as quoted in YM-O04), the value at 2.3898 is interpolated |
| The coupling is a true coupling of the two runs | paper argument in the registration; the transport identities are checked by quadrature to 2e-7 |
| Statement on proofs above | follows from the measured values for the couplings tested; an assessment for others |

## Evidence

### 1. Method

See the registration for the formulas. The velocity b of the drawn link solves div(rho b) = -d(rho) for the exact single-link law, with the least E|b|^2; it stays bounded when the staples cancel. After every half-step a gauge direction lowers the sum of squares of the difference. The cost is the sum over links of its length.
"Quenched" is the mean over histories of the slope of log n1(T) on the second half of the T range. It is less sensitive to rare large values than the slope of log A(T). The two agree within errors, except at 2.3898 with L = 8, where a few histories with very large values dominate A(T).

Checks: transport identities 2e-7; conservation law of the Maxwell limit, deviation 9e-4; mean plaquette .6271 at 2.3898 (YM-GLUE2: .6276) and .2430 at beta = 1.0 (one-plaquette value I_2/I_1 = .2402 plus a positive correction of order beta^5); a pure gauge difference is removed to 1e-15; finite difference of two full runs over one sweep, 5e-6.

### 2. SU(2) in four dimensions

Rate k > 0 means that the difference dies out. Errors are one standard error.

| beta | L | k from A(T) | k quenched | verdict by the rule |
|---|---|---|---|---|
| 1.0 | 6 | .3617(7) | .3616(7) | contracting |
| 1.2 | 8 | .1533(4) | .1533(4) | contracting |
| 1.40 | 8 | .0039(8), .0044(4) | .0039(6), .0044(4) | contracting |
| 1.40 | 12 | -.0002(2) | -.0002(3) | undecided |
| 1.45 | 8 / 12 | -.0261(9) / -.0283(4) | -.0259(8) / -.0280(4) | expanding |
| 1.6 | 8 | -.0949(7) | -.0948(8) | expanding |
| 1.8 | 8 | -.1518(12) | -.1507(13) | expanding |
| 2.0 | 8 | -.1629(18) | -.1634(16) | expanding |
| 2.2 | 8 | -.1299(22) | -.1274(17) | expanding |
| 2.3 | 12 | -.1056(73) | -.0957(40) | expanding |
| 2.3898 | 8 | -.085(19) | -.0374(72) | expanding |
| 2.3898 | 12 | -.0534(29) | -.0535(25) | expanding |
| 2.5 | 8 / 12 / 16 | -.010(5) / -.0149(23) / -.0231(36) | -.004(3) / -.0141(30) / -.0200(32) | undecided / expanding / expanding |

*Size of the difference.* At beta = 1.0, A(T) rises to 11.7 after two sweeps and falls below one between 10 and 12 sweeps. At 2.3898 and L = 12 it is 8.3 after three sweeps and 1,400 after 96.

*Scaling.* a^2 sigma = .1359, .0721, .0336 at beta = 2.3, 2.4, 2.5 (Teper, from YM-O04). Interpolation of the logarithm gives .0770 at 2.3898. The ratios are .0957/.1359 = .70(3), .0535/.0770 = .69(3), .0200/.0336 = .59(10).

*Other choices* (quenched). Four gauge steps instead of one: -.1508(12) at beta = 1.8, L = 8 and -.0516(44) at 2.3898, L = 12. Rotation in the plane of the field and its change, instead of the least-squares transport: -.2974(20) at 1.8 and -.0500(55) at 2.3898. So the rate depends on the coupling at 1.8 and not visibly at 2.3898, as expected if it has a continuum limit.

*Special starts* at 2.3898, L = 8, T = 100: cold -.026(4), Haar random -.046(4), random signs -.036(5), thermal with a flat center sheet -.036(5), against -.037(7) for thermal starts. After 48 sweeps A is 3, 8,200, 15,500 and 77 in this order, against about 130 for thermal starts.

*Sweeps needed at strong coupling* (L = 6, run 15). First T for which A(T) plus three standard errors is below one, for five starts (thermal, cold, Haar random, random signs, flat center sheet):

| beta | A(1), thermal / signs | first T, smallest and largest over the starts | side 4rT + 8 of the box |
|---|---|---|---|
| .4 | 4.4 / 4.5 | 3 / 3 | 104 |
| .6 | 5.7 / 6.4 | 4 / 4 | 136 |
| .8 | 8.1 / 8.9 | 6 / 7 | 232 |
| 1.0 | 10.1 / 11.3 | 9 / 12 | 392 |

The start hardly matters in this range. By the registered rule a direct certificate is out of reach.

### 3. O(4) model in two dimensions

Weight exp(beta sum s.s'), same single-site law, same transport, no gauge. For a free field k = 1/(2 xi^2) per sweep.

| beta | L | xi | k quenched | k xi^2 | verdict |
|---|---|---|---|---|---|
| 1.0 | 24 | 1.06 | .4215(25) | .47 | contracting |
| 1.4 | 32 | 2.06 | .1223(11) | .52 | contracting |
| 1.8 | 64 | 5.44 | .0169(11) | .50 | contracting |
| 2.0 | 96 | 8.6(8) | .0041(3) | .30 | contracting |
| 2.2 | 144 | about 13 | .0000(2), four seeds | 0 | undecided |
| 2.4 | 192 | 29(4) | -.0003(2) | -.2(2) | undecided |

At 2.2 a free field would give .003, so its rate is excluded. The correlation length at 2.2 is poorly determined: the four seeds gave 14.3, 4.7(5.5), 9.8(9.0) and 12.5(3.1); "about 13" also uses the trend of the other rows. The fluctuations are large: at T = 1200 the average of A over 16 histories was 14, 44, 1.4 and 1.3 for the four seeds.

### 4. Predictions and outcome

| Prediction | Outcome |
|---|---|
| Contracting at 2.3898 (60 percent) | **failed**, expanding |
| L = 12 agrees with L = 8 within 30 percent | not met (.0535 against .0374(72), two standard errors apart) |
| k decreases with beta | failed, minimum near beta = 2.0 |
| Special starts: same slope; A at most ten times the thermal value | slope holds within errors; size failed for Haar and sign starts (about 60 and 120 times) |
| Contracting at beta = 1.0 with k > .5 | contracting, k = .36 |
| Sign change between 1.4 and 1.9 | holds |
| Rate/(a^2 sigma) between .4 and 1.0, equal within 40 percent (65 percent) | holds |
| Sign change between 1.40 and 1.45 | holds for L = 8; at L = 12 the value at 1.40 is already zero within errors |
| Four gauge steps change the rate by less than 20 percent | holds |
| Rotation grows faster | holds at 1.8, not at 2.3898 |
| O(4): contracting at five couplings, constant k xi^2 (60 percent) | **failed** for beta >= 2.0 |
| O(4): k xi^2 < .2 at 2.2 and 2.4 | holds |
| Sweeps needed at beta = .4, .6, .8, 1.0: 3, 5, 8, 14 | 3, 4, 7, 12 |

```sh
rustc -O --edition 2021 -C target-cpu=native docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE14/coupled_runs.rs -o coupled_runs
./coupled_runs check
./coupled_runs run bench 12 thermal 100 16 2 7 4     # beta L start sweeps histories fields seed threads; 17 s on four threads
./coupled_runs o4 1.8 64 300 32 2 33
```

### 4. Independent program

`independent.rs` was written by Kimi K3.1 Pro from a description of the model, without sight of `coupled_runs.rs`. I read it line by line and repaired two defects, marked in the file: the four threads drew the same random stream shifted by one step, and the equation for B was discretized in a singular form. It solves the equations for g and B by Chebyshev collocation (mine uses integral formulas), samples the link in another way and uses one field per history. Its own quadrature test gives the transport identities to 2e-6. Registered before its runs (seventh registration).

| beta | L | first program | independent program | difference in combined standard errors |
|---|---|---|---|---|
| 1.0 | 6 | +.3616(7) | +.3620(5) | .4 |
| 1.2 | 8 | +.1533(4) | +.1529(2) | -.7 |
| 1.8 | 8 | -.1507(13) | -.1507(7) | .0 |
| 2.3 | 12 | -.0957(40) | -.0914(24) | .9 |
| 2.3898 | 8 | -.0374(72) | -.0367(27) | .1 |
| 2.3898 | 12 | -.0535(25) | -.0501(22) | 1.0 |

By the registered rule the result is reproduced. Its mean plaquette at 2.3898 is .62738 (L = 12).

## Not done / not checked

- No outside reader of the argument. The second program was given the differential equations for b, so a mistake in them would be common to both; both programs test the transport identity by quadrature, which does not depend on the derivation. The check with finite differences uses the same formula for b.
- Langevin dynamics with parallel transport, the setting of the averaged curvature criteria, was not run. The agreement of two couplings at 2.3898 suggests the same sign there; this is not a measurement.
- No coupling of whole blocks, and no coupling that looks several steps ahead.
- The mechanism of the growth was not studied. In the O(4) model near the continuum a few histories dominate the average; whether single small lumps of the field cause this was not checked.
- *Earlier work, from one short search, extracts only.* Growth of small differences in the classical (deterministic) dynamics of SU(2) lattice gauge fields is well documented: "Deterministic chaos in non-Abelian lattice gauge theory" (Phys. Rev. Lett., 1992), Lyapunov spectra (hep-lat/9308001), and spectra with starts from Monte Carlo configurations for U(1) and SU(2) (hep-lat/0402014). The Bakry-Emery criterion for Langevin dynamics gives a gap at strong coupling, |beta| < 1/(16(d-1)) in the 't Hooft normalization (arXiv:2204.12737). The search found nothing on coupled heat-bath runs of a gauge theory. No priority is claimed.

## Questions

1. Is there an averaged derivative bound that can be proved between beta = .62 and 1.40? After one sweep the root of the sum of squares is already .55 at beta = 1.0 for typical starts, while the sum of lengths needs about eleven sweeps. So a criterion in the square norm, over one or two sweeps and uniform in the start, is the natural candidate.
2. For the program: the block criteria need exact agreement at depth. Is there a computable lower bound for the loss of agreement in a block of side 4 to 8 at 2.3898 with typical pins?
