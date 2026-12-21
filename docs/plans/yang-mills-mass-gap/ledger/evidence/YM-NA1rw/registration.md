# YM-NA1rw exploratory matrix replay registration

**Status:** source contract and synthetic fixtures, pre-cross-moment
replay. The paper design is frozen at
936afdeda33307a9e17d8d281b3ed2fe43d885f2, and the scalar
confirmation receipt at 248f1046601c1cfed0add0d27007c8731ba4a2ed.
This replay is local-only and exploratory on already acquired
data. It does not change the preregistered scalar confirmation
or authorize additional fields.

## Input and computation

Candidate input is the complete NA1rv confirmation raw file,
SHA-256 02048a9ead49ee0228db8e9f9a28c654bc9de45c17084c77157ede39b869ac8d.
The declared N=1775, C=64, W=8, sole flow level is step 5,
and component order is center, broad, half_wave_0 through
half_wave_3. Require the original NA1r v1 schema and frozen
raw seal, record order and labels/replicas, full header and
end marker. Use the formulas of the paper design for
per-draw signed matrices L,U,G=U-L,D; average within outer
configuration, then equally across configurations. Use
the centered observed covariance Gamma (unbiased sample
divisor); one observation per outer configuration.
Delete each of 25 contiguous blocks, with assignment
floor(25*i/N), and recompute all means, centered covariance,
directional ratios and spectra. All entries, signed products,
negative eigenvalues and null/undefined fields are retained.

Use the 36 fixed unit directions in order: e0,...,e5 followed
by i<j in lexicographic order, (e_i+e_j)/sqrt(2) then
(e_i-e_j)/sqrt(2). Name them e0,...,e5, e0+e1, e0-e1, etc.
Compute both the matrix quadratic form and direct scalar
products of projected observations per draw, and check
their point estimates and block-derived errors with the
same numerical agreement tolerance. Report the scalar
directional readout. Range bounds are ell_v,r_v of the paper
design with exactly 2P(x), where P(x) counts pairs of
positive directions within the open window. Momentum
spatial weights keep their signs. No data-driven eigendirection
is used for the primary scalar observation.

## Exact JSON contract

A single JSON object has these top-level keys:

- `raw_sha256` (full input digest), `header` (exact header
  key/value strings as in the producer reader), `level` (0),
  `steps` (5), `components` (six names), `blocks` (25).
- `outer_mean`: object `estimate` and `se`, each a length-six
  vector.
- `matrices`: objects `L`, `U`, `G`, `D`, `Gamma`,
  each `estimate` and `se`, a symmetric full 6x6 matrix in
  component order. Matrix-entry errors are the outer
  delete-block errors. Full sample means and SEs in raw
  units, including signed cross terms.
- `directions`: 36 objects with `name`, `coefficients`
  (length six), `range_lower`, `range_upper`, and
  `statistics`. Statistics keys are `variance`, `L`, `U`,
  `G`, `D`, `L_ratio`, `U_ratio`, `G_ratio`, `D_ratio`.
  Each statistic object has `estimate` and `se` (number
  or null). Ratio undefined iff its observed directional
  variance is nonpositive. If any delete-block statistic
  is undefined, its SE is null.
- `rank`: `eigenvalues` ascending, `relative_threshold`
  (1e-10), `threshold` (relative threshold times largest
  positive eigenvalue, else zero), `retained_rank`,
  `condition_number` (largest/smallest retained eigenvalue,
  or null), `mode` ("FULL_SPAN", "RANGE_RESTRICTED",
  "ZERO_METRIC"), `whitening_error` (max absolute entry
  of whitened metric minus identity, or null), and
  `defined_replicates` (number of delete-block replicates
  with valid common covariance whitening). A substantial
  negative eigenvalue of Gamma is a failure. Retain eigenvalues
  strictly above threshold. A rank-restricted computation
  holds the full-sample retained basis fixed across replicates.
  A failed whitening at max entry >1e-6 or nonpositive
  retained metric yields undefined spectral results,
  retaining the original Gram and diagnostics.
- `pencils`: objects `L`, `U`, `G`, `D`, `M_delta`
  (M_delta=0.10 L-G) each `estimate` (ascending
  generalized eigenvalues with the common Gamma metric,
  or null for undefined spectrum) and `se` (length-rank
  vector or null if full spectrum or any block spectrum
  undefined).
- `relative_gap_max`: `estimate` and `se` for largest
  generalized eigenvalue (G,L) on the same retained basis,
  or null if the retained L metric is nonpositive under
  the same relative threshold. Undefined replicate gives
  null SE.
- `spectral_diagnostics`: numeric or null
  `lower_min_minus_3se`, `margin_min_minus_3se`,
  `gap_min_plus_3se`; respectively the minimum eigenvalue
  of each relevant pencil and its ordered jackknife SE.
  `positive_lower` is true iff lower_min_minus_3se>0,
  `nonnegative_margin` iff margin_min_minus_3se>=0,
  `negative_gap_review` iff gap_min_plus_3se<0, or null
  if the source diagnostic is undefined. These are
  descriptive, not simultaneous inference.

Compare exact header, component/level/block metadata, names,
nulls and flags. For numeric fields use absolute difference
<=1e-9 max(1,|a|,|b|). Compare axes against the frozen scalar
reader's variance, lower, upper, gap, old and four ratios
(including their errors). Whitened eigenvectors are
deliberately not serialized. The scalar confirmation's
broad result remains the existing scalar decision.

## Synthetic controls

Implement the exact fixtures A through D in the paper note:
enumeration of the rational four-state vector law (including
rotated cross terms), signed indefinite sample, centered rank
and zero-Gram fixtures, and two-cube weighted fixture with
both projected +/- directions. Verify all expected matrices
and spectra. A further exact 25-block arithmetic control uses
N=50 scalar values 0,...,49, blocks of two by floor(25*i/50).
The mean is 24.5, and the registered delete-block SE is
sqrt(26/3). Require covariance symmetry and direct directional
agreement. The controls CLI is `python3 matrix_reduce.py --controls`;
print PASS for each named fixture and fail a nonzero exit on
any mismatch. The physical replay CLI is
`python3 matrix_reduce.py --raw SEALED_CONFIRMATION`.
The controls and both full independent implementations must
be frozen before execution. A second, independently written
reader should use an independent eigensolver and raw parser
where feasible. Compare its common schema and synthetic
predictions before accepting any physical replay.

## Execution boundary

No physical vector cross moments have been read. This recording
of the exact input hash and already published scalar results
is not matrix reduction. The registered component span and
direction list are fixed for exploratory replay; prior scalar
data access prevents treating matrix data-selected directions
as prospective confirmatory results. No new fields or model
calls. Coordinate resource claims with the PI before any
offline computation.
