# YM-N34C — registered deterministic full-span postprocessing

Use only the already acquired, public, pinned N34B scalar
CSV results at b2d60d5d3aa8750ce4074614c32a7850806c95aa.
The underlying results are known before this postprocessing;
this is not a blind numerical measurement. There will be
no new GPU or integral evaluation.

Pinned input SHA-256:

- CPU independent Opus scalar CSV:
  2909cd38806ea1dd7ff762fb2c2e08e5144b56c45fadfcb6037d08d8bcab49b8
- Desktop (and byte-identical laptop) scalar grid CSV:
  8a6630ae8dac2d5cd9d0d56c69e8bfdb27471f43c4a01fed5caf4d5d236efc8c

Use the exact scalar-only formulas of YM-N34u (4)--(5).
Parse data as Decimal with 60 significant digits. Match the
nine specified beta fixtures within 1e-12, and demand the
nine CPU records and all 81 distinct desktop fixture/cap/order
records. Construct c,r,q from actual D2,D3,var. Compare the
constant-sector roots by two exact-real algebraic formulas
evaluated in Decimal: stable generalized quadratic from
(5), and symmetric whitening in the constant-sector symmetric
and antisymmetric basis. Require agreement within 1e-50
for all records. Keep the raw tiny zero-coupling rounding
deviations; no sign clamp.

Checks:

- c>0, q>=-5e-11 and q<1/2, r>=-5e-11. At nonzero fixtures
  require q>0 (as a numerical sign check), with no claim
  about directed integral error.
- Direct and whitened roots positive; the global trial
  minimum agrees with smaller constant-sector root and is
  at most the scalar sum quotient, within 5e-10 relative
  or absolute scale allowance.
- Reconstructed sum quotient agrees with supplied R within
  5e-10*(1+abs(R)).
- Per beta compare both reconstructed sector roots and the
  minimum, all high-resolution desktop and lower controls,
  to the independent CPU-derived roots with tolerance
  5e-10*(1+abs(reference)).
- At beta 0 all eigenvalues agree with three within 1e-12.
- Print the nine high-resolution min estimates, uniform sum
  values, q,r and constant-sector lower/upper feature
  weight ratio (omit that ratio at Haar degeneracy).
  Report the small-beta leading coefficient as a derived
  numerical observation, not an extra fitted acceptance gate.

Use ordinary Python standard library only on one niced CPU
under fresh resource-monitor sample and claim. Inputs may
be extracted from the exact pinned Git tree into the private
run directory for convenience; the fixed public CSV contents
are the only data used. Preserve the deterministic public
postprocess result and source. The two input readers are
independent families for the original scalar contraction;
the new formulas and postprocessor themselves require
separate review. No directed quadrature/rounding certificate
is added by algebraic postprocessing.
