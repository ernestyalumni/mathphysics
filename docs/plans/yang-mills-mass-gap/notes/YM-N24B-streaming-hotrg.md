# YM-N24B — Repeated alternating HOTRG with O(3) multiplets

Status: completed development calibration, independent-family review pending. Source and registration 7e6286640; deterministic reducer 09079d145. This packet extends N24A's two-step symmetry and raw reconstruction controls to eight alternating merges. It also tests a failure of using local Gram diagnostics to certify a positive transfer. Earlier R428 uses different fixed-space and truncation controls; the new result here is the repeated explicit symmetry blocks on the factored, streamed implementation.

## Execution

All nine registered cases (beta 0.1 at ell 1; beta 1.2 and 2 at ell 2; caps 8, 16, 24) finished eight merges on a released RTX3060. All 72 structural decisions pass. The producer computes the Gram from two single-tensor double layers and a GEMM, without materializing the full merged tensor except for controls where it fits the registered 16 MiB limit. 34 such explicit raw comparisons pass; 20 stages use more than one projected slab. The maximum planned buffer bound is 170,214,912 bytes (162.33 MiB, not actual CUDA RSS). The largest avoided raw allocation is 1,528,823,808 bytes. Both axes of all 36 square systems, side 2 through 16, were evaluated.

- Max coupling/isometry/invariant spectral and projector relative residual: 4.243e-14.
- Most negative signed Gram eigenvalue relative to norm: -3.898e-16.
- Raw/factored Gram discrepancy: at most 1.133e-15.
- Raw/streamed two-face projection discrepancy: at most 6.709e-16.
- Both initial retained fractions on all shared N24A cases agree within 1.111e-16 absolute.

These are floating-point tests and same-family alternate contraction comparisons. They pass the registered structural predictions without providing a directed interval on the uncompressed transfer. The measured output ranks equal their cap except for the first two merges at beta 0.1 cap 24, which have rank 16.

## Positivity and odd-sector resolution

Of 72 transfer diagnostics, 24 pass the numerical positivity and trace tests. Only 20 pass the additional positive odd gap test. The remaining 48 fail signed positivity; the four further unresolved odd cases are beta 0.1, side 16, caps 16 and 24 in both directions. The low-beta first-square positivity prediction fails for cap 8 in both directions (signed minimum relative to norm -5.2313e-6 and -2.0131e-6). No numerical gap is reported from these failures. The cap 24 signed positivity count across all eight directions/levels is 8 at beta 0.1, zero at beta 1.2, and one at beta 2. In particular larger cap does not order positivity.

The most negative transfer eigenvalue relative to norm is approximately -0.075909 (beta 2, cap 8). For beta 0.1, cap 24, side 4, the two resolved odd gaps per original time step agree at 3.3352248367 and 3.3352256122. At side 8 they are 3.3463036438 and 3.3467973366; cap 16 gives 3.3653938736 and 3.3658101297. At side 16, the odd-sector top relative to norm is below 1e-19 at cap 24, so the preregistered threshold rejects the gap. A nearly vacuum-only trace does not resolve that excitation.

At beta 0.1 cap 8 the largest discarded Gram fraction across its chain is 3.865e-5, yet each of its eight signed transfer diagnostics is unresolved. This is a concrete numerical obstruction to treating every local Gram certificate as a reflection-positivity certificate. At beta 1.2 side 2, one shared resolved direction changes its gap by 0.04836 between cap 8 and 16. At beta 2 size 2 cap 8, the directional gap difference is 0.01536. These are finite-system truncation effects and no conclusion on a fixed-coupling infinite lattice or a continuum limit follows.

For further work require a separately justified positive transfer construction, e.g. approximating a factor of the transfer and multiplying it by its adjoint, plus a physical-sector error estimate that resolves the excited scale. Simply clipping the negative eigenvalues of the reported transfer changes the approximation and supplies neither of these estimates.

## Reproduction

The JSONL output names and SHA-256 hashes are in `ledger/evidence/YM-N24B/output-sha256.txt`. The deterministic summary and compact transfer CSV are committed there too. Larger raw JSONL streams are retained in the program's private archive. Run the executable using the registered parameters and pass the N24B output directory, N24A output directory, and desired summary directory to `reduce.py`. No device identities or private machine-specific paths are needed in the repository.
