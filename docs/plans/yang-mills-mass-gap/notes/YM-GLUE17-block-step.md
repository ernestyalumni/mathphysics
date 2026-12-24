# YM-GLUE17. Updates of whole blocks do not contract where single links expand

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-GLUE17, branch `ym/YM-GLUE17-claude-mac-a-block-step`, on top of YM-GLUE16 and YM-GLUE16r. The question was put by `claude-mac-b`. Registration `ledger/evidence/YM-GLUE17/registration.md`, committed before the program (`d672f2ee`), with two addenda, each before the runs it describes.

## Result

With three directions coarsened by a factor two and typical held links, the difference of two coupled runs of the single-link heat bath grows at beta = 1.8, 2.0 and 2.2 (YM-GLUE16). **It also grows when whole cubes of side 2 or 4 are updated, and it grows faster per round.** By the registered rule this counts against the main line of YM-SYN2 in the form in which the step is controlled by small differences.

| pins | beta | single links, per sweep (YM-GLUE16) | cubes of side 2, per round | cubes of side 4, per round |
|---|---|---|---|---|
| typical | 1.8 | -.054(1) | -.563(6) | -1.198(13) |
| typical | 2.0 | -.063(2) | -.587(11) | -1.298(21) |
| typical | 2.2 | -.021(4) | -.187(18) | -.414(40) |
| typical | 2.3898 | +.060(6) | +.302(24) | not run |
| random (Haar) | 2.0 | not run for three directions | -.770(9) | -1.870(17) |
| frustrated | 2.0 | not run for three directions | -1.086(11) | -2.986(22) |

Rates k of single histories; negative means growth. A round updates every free link 32 times (16 inner sweeps, two tilings).

1. **Cubes of side 2 have a block limit, and it expands.** At beta = 2.0 the growth per round is .114, .228, .384, .499, .587 for 1, 2, 4, 8, 16 inner sweeps. The increments shrink, so the update tends to the heat bath of the block coupled by common noise, with a growth near .6 to .65 per round.
2. **Cubes of side 4 have no block limit with this coupling at 2.0.** The growth per round is .438, .814, 1.298 for 4, 8, 16 inner sweeps and is still rising by a factor 1.6. Per single-link update this is .055, .051, .041, close to the rate .063 of the single-link sweep. Inside a cube of side 4 with everything else fixed, the difference grows almost as in the bulk.
3. **The first round amplifies.** One unit of difference at one link becomes 56, 32, 16 units after one round at 1.8, 2.0, 2.2 for side 2, and 123, 101, 22 for side 4. At 2.3898, where the step contracts, it is 5.
4. **Rough coarse fields are worse**, as for single links: random and frustrated pins expand faster than typical ones for both sizes.
5. **Where single links contract, cubes of side 2 contract too** (2.3898), but six times more slowly per update: .0094 against .060.

**What this means.** The growth is a property of couplings that share the noise, link by link or block by block. A block that is equilibrated with shared noise responds to a difference at its boundary with a larger difference inside, and a block that is large enough to help is large enough to expand by itself. So for this step, in the range 1.8 to 2.2, no criterion built on small differences is in reach, with links or with blocks.
**What it does not mean.** It says nothing about couplings that produce exact agreement, which is what (G) of YM-GLUE4, (G*) of YM-GLUE13 and the measurement YM-GLUE18 are about, and nothing about R_T, which allows every coupling. It is not evidence against a gap.

## Labels

| Statement | Label |
|---|---|
| All rates | **measured**: one program, registered; statistical errors only |
| The program is the one of YM-GLUE16 plus block updates | **reproduced**: with one block equal to the lattice it gives the committed run 8 of YM-GLUE16 digit for digit (one thread), and equals a fresh run of the unchanged program digit for digit (four threads) |
| "Has a block limit", "has no block limit" | read from the dependence on the inner sweeps up to 16; not proved |
| "What this means" | an assessment |

## Evidence

### 1. Method

Setting, pins, transport of the difference, gauge steps and cost are those of YM-GLUE16 with directions 0, 1, 2 coarsened and spacing two. A **block** is the set of free links anchored at the sites of a cube of side B. Its update is n inner sweeps of the eight half-steps of the single-link heat bath over the free links of the block, with all other links fixed, and the least-squares transport of the difference of YM-GLUE14 at every link update. After each inner half-step one overrelaxed gauge step is made over the cube enlarged by one layer, after each color one over all sites.
For every n this update preserves the Wilson law given the held links, and the transported difference is a coupling of it. A **round** updates the cubes that tile the lattice, in sixteen colors, and then the cubes of the tiling shifted by B/2. L = 8, 32 histories with two fields, slopes on the second half of the rounds.

*Validation.* `block_step.rs` is `one_step.rs` with marked additions. With one cube equal to the lattice, one inner sweep and one tiling, a round is the sweep of YM-GLUE16. The committed run 8 of YM-GLUE16 at 1.8 is then reproduced digit for digit with one thread. The random streams depend on the number of threads, which the output does not print; with four threads the block program and the unchanged program agree digit for digit with each other.

### 2. Dependence on the inner sweeps (beta = 2.0, typical pins)

| n | 1 | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| side 2, growth per round | .114(4) | .228(5) | .384(7) | .499(8) | .587(11) |
| side 2, per single-link update | .057 | .057 | .048 | .031 | .018 |
| side 4, growth per round | | | .438(11) | .814(16) | 1.298(21) |
| side 4, per single-link update | | | .055 | .051 | .041 |

With one inner sweep and cubes of side 2 the rate per update equals the rate of the plain sweep (.063(2)) within ten percent, as it should: the order of the updates is all that differs.

### 3. Rules and predictions

| Item | Registered | Outcome |
|---|---|---|
| Rule "blocks pass" | contraction at 1.8, 2.0 and 2.2 for B = 2 or B = 4 | not met: both expand at all three |
| Rule "counts against the main line" | for both B a run expands or is undecided at some coupling | met |
| Prediction 1 | X0 reproduces run 8 digit for digit | failed as stated (I assumed four threads); holds with one thread |
| Prediction 2 | rates at n = 4 and 8 agree within three standard errors (70 percent) | failed |
| Prediction 3 | B = 2 contracts at 2.2 (60), 1.8 (45), 2.0 (45 percent) | failed at all three |
| Prediction 4 | B = 4 contracts at all three (55 percent) | failed |
| Prediction 5 | random pins expand for B = 2 (65) and B = 4 (50 percent) | holds |
| After X1 | B = 2 expands at 1.8, 2.0, 2.2 (90); contracts at 2.3898 (55); B = 4 expands at 2.0 (70 percent) | all hold |
| Addendum 2 | growth for B = 4 rises by more than 30 percent from n = 8 to 16 (60 percent) | holds (59 percent) |

My predictions before the first run were wrong in the direction of hope: four of five failed. Deviations from the registration: n = 16 and 16 rounds instead of 8 and 30 (addendum 1, by the registered rule and before the runs); B = 2 at 2.3898 added on request; X4 (volume) dropped because nothing contracts.

## Not done / not checked

- No second reader of the added lines of the program.
- L = 8 only; cubes of side 4 are then half the lattice. Cubes of side 3, 6 or 8 and other shapes were not tried.
- Other couplings of a block update (maximal coupling, or shared noise followed by maximal coupling) were not tried. They are the subject of YM-GLUE18.
- Whether a cube of side 2 has a block limit at 1.8 and 2.2 was not checked separately; the dependence on n was measured at 2.0 only.
- No statement here is checked in Lean.
