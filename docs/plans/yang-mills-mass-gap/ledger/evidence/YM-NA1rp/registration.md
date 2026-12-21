# YM-NA1r prototype registration

## Result sought

Measure both expectation brackets of the conditional variance of a fixed
flowed NA1 observable, keeping the original field and four conditionally
independent forks. This is an instrument prototype for the finite Wilson
proxy. The theory is in YM-NA1r-forked-energy-bounds.md at
a7d2b946419f39d0274003f02f9ed3e309d693d8. The NA1 producer is pinned at
4e15167ed95d6d0f6e189055d779cf676cdebf86.

## Implementation and sampling contract

Use the unmapped research example and CUDA/C++ source of NA1 (outside the
lattice-gauge prompt graph). Add opt-in `forks` and `validate-forks`
subcommands to `ym_na1_window`. The old subcommands and their schema retain
their previous implementations. Compile from Rust/lattice-gauge with
`cargo build --release --features na1 --example ym_na1_window` for the CPU
or `--features na1,cuda` for the GPU. Use an external CARGO_TARGET_DIR.

The outer Wilson chain, periodic translated padded box, six measurement
weights, proposal, conditional update order, smoothing flow and precision
are those of NA1. For configuration i draw the box origin and C cube
corners z using the existing geometry stream. A cube consists of all four
positive-direction links based at each of its n^4 sites. Copy zero is the
observed box. For each cube, the two equilibrium-start forks copy the
observed box; the two exterior-start forks reset *all* 4 n^4 links to the
identity, including any cube sites outside the open flow window. Each
fork uses the same number of composites (one heat bath, then inner_or
over-relaxation sweeps) and same flow levels. The frozen exterior, including
the one-site staple collar, is inherited from that same original box.

Process one label at a time, with C cube copies and one observed copy on
the device. Re-extract the box from the unchanged torus before each of the
four label batches. Apply identity initialization to cube copies only via
a kernel over the full two-parity rel table and all four directions.
Measurement writes to the separate NA1 flow buffers. Record and compare the
observed measurement for all four batches before emitting that configuration.
The geometry, copy indices and update order are identical between labels.
Peak allocation is the existing C+1-copy NA1 allocation, plus small host
measurement vectors. For C=16, n=4, W=24, L=32, single precision, the three
large copy arrays total 64*(C+1)*(32^4+2*24^4) bytes (about 1.86 GB);
the torus and index tables add to this. Four measurements and four
extractions are needed instead of one. There is no 4C-copy allocation.

Philox stream key is (seed, sweep, link, replica). Use outer seed s, outer
sweep indices starting at zero, replica zero, and the existing geometry
stream (seed s, sweep UINT32_MAX, link i, replica 1). For inner forks use
seed s+1, sweep indices starting at zero for each label, and

    replica = 1 + (4*i + label_index)*C + cube_id

where label_index is 0,1,2,3 in the order below. This gives a distinct
replica for each (configuration, label, cube draw), including duplicate
corners. Link indices are based in the padded box. Reject arithmetic
overflow of seeds, sweep counts, index sizes and replica identifiers.
Different seeds for different experiments must have disjoint {s,s+1}.
Philox is a deterministic pseudorandom implementation of the independence
required by the expectation identities.

## CLI and file schema (frozen for the reducer)

    ym_na1_window forks --group su2 --beta 0 --n 2 --window 6 --side 10 --configs 3000 --cubes 16 --therm 1 --separation 1 --outer-or 0 --inner 1 --inner-or 0 --half-check 0 --eps 0.25 --steps 0,2 --seed 7311000900 --real 8 --device 0 --out FILE

All options use the previous NA1 run meanings/defaults, except half_check
defaults to zero and nonzero values are rejected. `--inner 0` is allowed.
Flow steps must be nonnegative and nondecreasing, and all measurements
finite. Geometry is positive even n,W,L with L>=W+2n. Output uses a .part
file and a final # END line and is published only when complete.
`ym_na1_window validate-forks` exercises the new instrument in small boxes.

Whitespace-delimited text, no CSV quoting. The exact first line is
`# YM-NA1r forks v1`. The following header lines are space-separated
key/value pairs (one space between tokens):

    # group su2 beta 0 n 2 window 6 side 10
    # configs 3000 cubes 16 therm 1 separation 1 outer_or 0
    # inner 1 inner_or 0 eps 0.25 steps 0,2 tests 6
    # seed 7311000900 inner_seed 7311000901 real_bytes 8 gpu 0
    # device 0
    # columns: O config observed plaquette shift0 shift1 shift2 shift3 X... | Z config cube_id z0 z1 z2 z3 q weight label replica X...

Per configuration, in ascending order starting at zero:

    O config observed plaquette shift0 shift1 shift2 shift3 X...
    Z config cube_id z0 z1 z2 z3 q weight equilibrium_1 replica X...
    Z config cube_id z0 z1 z2 z3 q weight equilibrium_2 replica X...
    Z config cube_id z0 z1 z2 z3 q weight exterior_1 replica X...
    Z config cube_id z0 z1 z2 z3 q weight exterior_2 replica X...

The Z quartet is repeated for each cube_id = 0,...,C-1 in ascending order,
even when two corners coincide. z is relative to the window origin
(each coordinate in [1-n,W-1]); shift is the torus origin of the padded
box (each coordinate in [0,L-1]). q is the NA1 5% uniform + 95%
product-Gaussian mixture, computed at z. Weight is 1/(n^4 q).
Both are repeated identically on all four rows. X are level-major with
six values per level in center, broad, and four coordinate half-wave
order. Write floating values in round-trip scientific notation (17 digits
after decimal for measurements, q, weight and plaquette). Header scalars
use Rust Display formatting. Finish with exactly `# END\n`. An incomplete
file is rejected by reducers.

## Reduction and decisions (fixed observables, empirical errors)

For each component at each level, use the same fixed linear observable
u=X on all five records. The primary control is level 0 center for the
Haar run, where level 0 means zero flow steps. No training on these
samples. If using a ramp later, freeze its center and width using
independent training data before evaluation and apply it to all five
values. Keep each signed product, including negative values.

For each configuration i, cube draw j, and scalar observable, let
O, F1, F2, G1, G2 denote the five values and w=1/(n^4 q). The
per-configuration quantities are the C-draw averages of

    lower = w*(F1-F2)^2/2
    upper = w*(O-G1)*(O-G2)
    gap = upper-lower
    old = w*((O-F1)^2+(O-F2)^2)/4

(Old retains both observed-to-fork diagnostics symmetrically.)
Estimate E_J^-, E_J^+, paired gap and old by averaging over configurations.
Use the sample variance of O with divisor N-1. Compute the ratios of the
means to this variance if positive. Also report weighted equilibrium-fork
mean changes, separately for both labels. The unit for empirical errors is
the outer configuration, not cube draws or forks. For N>=25 use 25
contiguous blocks indexed by floor(25*i/N), delete each block and
recompute the entire statistic including variance for ratios; report
sqrt(24/25 * sum((replicate-mean_replicates)^2)). For N<25 use N
singleton blocks and disclose this. N>=2 required for variance and errors.
Never take logs of signed values or clip a sample or endpoint.

For Haar only, check the zero-flow center and broad linear ratios against
the exact value 1+2/n for both endpoints. Pass the empirical calibration
if both are within 3.5 jackknife errors of the exact value for both
components and each paired gap is within 3.5 errors of zero. Show all
other components and levels as diagnostics. No coverage assertion.
For an eventual Wilson run the predeclared empirical narrowness criterion
for a fixed observable is positive lower estimate and

    gap_hat + 3 SE(gap_hat) <= 0.10*(lower_hat - 3 SE(lower_hat))
    lower_hat - 3 SE(lower_hat) > 0.

A crossing with gap_hat < -3 SE(gap_hat) triggers instrument/sampling
review. Otherwise failure of the narrowness criterion is UNRESOLVED.
The criterion is an empirical precision check and does not certify
confidence coverage or outer equilibration. A new physical Wilson
experiment requires its own precommitted run table (couplings, sizes,
seeds, burn-in, budgets, selected tests). No physical conclusion or
exclusion from the prototype.

## Fixtures and predictions, before any execution

1. **Slow two-bit model** in the source note: f=(A+C)/2, Bernoulli fair
   bits, transition resamples A, preserves C with probability lambda
   and otherwise resamples it. For lambda=999/1000 and t=20,
   V=1/8, old=(2-lambda^20)/16,
   lower=(2-lambda^40)/16, upper=(2+lambda^40)/16 for exterior start
   (0,0). Predict lower<V<upper, U-L=lambda^40/8; old half-to-full
   relative growth <=1/100. Enumerate the four-state kernel, all five
   values and exact rational probabilities.
2. **Cycle/reset model:** three uniform states, f=(1,0,0), one transition
   cyclic with probability 1-eps, otherwise uniform reset; eps=1/4.
   With exterior start state 0, predict V=2/9, old=11/36,
   lower=7/72, upper=41/144. Enumerate as above using exact rationals.
3. **Gaussian quadratic:** conditional scalar Z=b+eta with b=2, eta
   standard Gaussian, f=Z^2. E f=5, Var f=18.
   For deterministic predictors G1=G2=4, U=19. For independent Gaussian
   conditional redraws F1,F2, L=18. For exact posterior-mean
   predictions G1=G2=5, U=18. Verify by normal moments through degree
   four, retaining the linear term 4 b^2 Var(eta).
4. **Signed reduction arithmetic:** O=2, F1=1, F2=3, G1=1, G2=4,
   w=2 gives lower=4, upper=-4, gap=-8, old=2. Second cube
   O=2, F1=1, F2=2, G1=0, G2=1, w=1 gives lower=1/2,
   upper=2, gap=3/2, old=1/4. Per-config averages are 9/4, -1,
   -13/4, 9/8 respectively. This fixture is arithmetic, with arbitrary
   weights, and need not obey the NA1 geometric proposal.
5. **Instrument fixture:** deterministic random torus, n=2 W=6 L=10,
   both SU(2) and U(1), both precisions, corners [-1,-1,-1,-1],
   [5,5,5,5], [1,2,-1,4]. Predict exact equality of all exterior links
   and original/torus before and after reset and update. All cube links
   in reset copies must be identity. After resetting the entire cube,
   perturbing any of the original cube links while keeping exterior and
   noise fixed cannot change the updated predictor field or its
   measurement (compare full state); include a boundary cube. Distinct
   fork replica identifiers must yield differing updated interiors in
   this fixture; identical runs reproduce exactly. At t=0 the
   equilibrium copies equal O and the two identity starts equal each
   other. Check flow at steps 0,2,5. These are exact same-backend
   equality checks, with no stochastic tolerance.
6. **Haar calibration:** the CLI above has therm=1, separation=1,
   outer_or=inner_or=0, beta=0. SU(2) heat bath at beta=0 replaces all
   links by independent Haar after one sweep, so both bracket means
   equal the conditional energy at t=1. The zero-flow exact
   center/broad ratio is 2. Prediction: calibration passes the fixed
   empirical rule above. For t=0, with same geometry and seed,
   equilibrium copies must equal O, lower=0, and signed upper reduces to
   a square. Use only 4 configurations and 3 cubes for t=0 smoke
   checking, and only 3000 configurations for the calibration. This
   run table is limited to the instrument and Haar control.

## Execution gate

This registration is committed ahead of implementation, compilation and
all test execution. No compute acquisition or test execution until the PI
has been notified and the independent reducer is frozen. Then record
ym-mon -1, claim the machine/device in the coordination file, and release
after. No laptop GPU. Instrument fixture and independent analytical
controls before the Haar calibration. Record resource/time and both
reducer outputs. No new physical Wilson measurement is authorized by this
registration.
