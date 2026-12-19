# YM-N31B — preregistration of FP64 weighted signed-band Gram

## Purpose and frozen dependencies

This is the next tensor arithmetic control between the signed physical
sparse image basis of YM-N30A and the finite-time Wilson second-order
formulas of YM-N31. It reconstructs entire matrices for the full,
fundamental-only magnetic, and fundamental-only electric transfers from
the actual signed intermediate images. It does not evaluate the transfer
at nonzero spatial coupling.

Inputs and references are pinned before running:

- YM-N30A signed CSR export, branch pin `97178a032` and note
  `notes/YM-N30A-CSR-signed-export.md`. Its two manifest digests are
  `a1fc1e8bb56fd2268b58d06de55963cb371adb5d110603c627996f2cf7ade8a6`
  and
  `464ed145f444ff1d4ca079c65f55d78414e3de43777842b0c299fc53f4a2631b`
  for the one-cube and two-cube graphs respectively. The manifested
  arrays and basis metadata are required unmodified. Verify every listed
  file's byte length and SHA-256, including both primary magnetic and
  rectangular band-image arrays.
- YM-N31 operator formulas and primary arithmetic, pin `c837d41df`.
- Independent directed continued-fraction oracle YM-N31Ar,
  result pin `4eacbe1f3`, frozen result JSON SHA-256
  `d88b2d44b4363e0ee08779bd5f87f040a602fe427cc0ffbe8bf129911cad8e9a`.
  The oracle is an independent arithmetic algorithm in the same model
  family, not a new independent-family proof review.

The private input files are supplied to the commands at execution.
No machine-specific paths will be published.

## Formula and dimensions

Each exported image row is an orthonormal physical intermediate
basis label, with amplitudes in CSR columns 0 (vacuum) and 1 through
\(F\) (ordered phase-aligned plaquette characters), where \(F=6\)
or 11 for one or two open cubes. Use physical spin labels from
`basis.json`, not merely the total electric rotor energy.
Validate labels, vacuum and band column order, the signed values,
the electric diagonal \(\sum n(n+2)/2\), and the exact CSR structure.
Rows can contain only \(n=0,1,2\) at this single magnetic insertion.
A row is fundamental-retained if and only if every \(n\le1\).

At each specified temporal \(t\), put \(x=I_2(t)/I_1(t)\),
\(w=I_3(t)/I_2(t)\), \(z=x^4\). For a row with \(N_1,N_2\)
labels of 1 and 2 respectively use \(d=x^{N_1}(xw)^{N_2}\).
No eigenvalue is inferred from the total rotor energy alone.
The signed row vectors are \(m_0,m_1,\ldots,m_F\) in each row.

Vacuum coefficient \(C_0=\sum m_0^2(1/2+d/(1-d))\)
uses the nonzero vacuum image rows. The first-band coefficient
is the weighted signed Gram \(\sum m_i m_j v(d)\) for
\(i,j\ge1\):

- full \(v=1/2+d/(z-d)\) for every nonzero row product;
- magnetic compression, use the full weight for retained rows
  and zero for outside rows;
- electric compression, use the full weight for retained rows
  and \(1/2\) for outside rows.

For each matrix subtract its band coefficient from \(C_0 I\).
Do not evaluate a resolvent at zero denominator on a row whose
relevant amplitudes vanish. Any forbidden nonzero vacuum
self-coefficient or first-band self-coefficient is a hard input
error. The input mode ordering and masks are fixed as above.

Temporal fixtures: \(t=1/4,1,2,11949/5000,5/2,3,4,8,64\).
There are 4,239 primary matrix entries (nine times, three
modes, 36 plus 121 entries). Preserve all signed amplitudes
and numerical zeros. The FP64 CUDA reduction will use one
thread per ordered matrix entry/mode/time, performing its
own row scans and relative-electric weights without a
post-hoc symmetry projection.

An independent CPU reader will decode the original authenticated
CSR and labels itself and accumulate sparse row outer products
with high-precision decimal arithmetic, without calling the CUDA
implementation or consuming its prepared weights. Use a Bessel
continued fraction in this reader and a positive Bessel series
in the CUDA host. The directed oracle is a third comparison
of formulas and signs. Construct the face-edge adjacency and
\(Q_g=D_g+A\) from the physical face vertex lists.

## Frozen decision rules and predictions

Every checked scalar must be finite. At all entries require
the GPU and CPU signed Gram values and the directed-oracle
matrix \(a I+b Q_g\) (using the oracle's two intervals)
to agree within \(5\cdot10^{-11}(1+|\text{reference}|)\).
For the high-precision CPU-vs-oracle test use the tighter
\(5\cdot10^{-13}(1+|\text{reference}|)\), allowing the stored
FP64 image amplitudes. Check x,w against their directed
enclosures with absolute tolerance \(5\cdot10^{-15}\).
For the two different truncations require the time-independent
matrix identity
\[
  G_{\mathrm{mag}}-G_{\mathrm{elec}}
                  =I/8+3Q_g/32
\]
at absolute entry error at most \(5\cdot10^{-11}\).
For the full-versus-electric return difference use
\(G_{\mathrm{elec}}-G_{\mathrm{full}}
=Y I/4+3WQ_g/16\) with the same primary relative tolerance
and \(Y,W\) as in YM-N31.
No oracle entries will be used to alter any input signs or
row masks. All matrix entries, including off-diagonal zeros,
must pass. Verify symmetry directly and use a symmetric
small-matrix CPU eigensolver to check that the lowest full
eigenvalue is in the respective directed graph interval,
expanded only by \(10^{-9}\) numerical allowance, and the
truncated lowest eigenvalues are positive. The one-cube full
gap coefficients are positive on every fixture; the two-cube
full coefficient is positive through \(t=5/2\) and negative
at \(3,4,8,64\). Both truncated coefficients remain positive.
The lowest full eigenvalue at \(t=11949/5000\) is positive on
both graphs.

Malformed-input and mutation controls, run before primary
FP64 reductions:

- Prepared packet host parser and independent CPU packet reader
  reject wrong magic, truncated file, nonzero initial row
  pointer, decreasing row pointers, incorrect final pointer,
  duplicate or unsorted column within a row, out-of-range
  column, nonfinite coefficient, inconsistent electric label
  count, unexpected trailing bytes and a forbidden nonzero
  self-sector coefficient.
- Original manifest verifier rejects a missing or corrupted
  array byte and leaves the source data read-only. Tests use
  disposable copies and the unchanged pinned hashes.
- A small hand-specified signed CSR matrix includes a vacuum
  row, band-energy row, inside-J1 higher row and outside-J1
  row. Its ordered signed Gram is compared to explicit
  hand outer products. Changing the sign of one outside
  amplitude changes its off-diagonal (but not its diagonal)
  squared response in the predicted direction and amount,
  with the magnetic mode unchanged. This control prevents
  an incorrect nonnegative/squared-value encoding from being
  mistaken for the signed Gram.
- Primary controls and decisions must all pass before interpreting
  the calibration; on any failure preserve inputs and record
  the discrepancy.

## Hardware and data handling

The matrices are tiny. The planned GPU operations are
calibration, not a throughput benchmark. Build and validate
the host-side code on one niced CPU under a fresh ym-mon
sample and STATUS claim. Do not request a GPU until the
existing N27S, N24A and N29A priority work has released the
requested device. If available, run the same binary/source
on the desktop and laptop RTX devices sequentially, with
separate claims and releases. CUDA compilation and launches
must not conflict with ongoing allocations. The independent
CPU run is limited to a single niced core and small memory.
Preserve output files, compiler and device metadata, input
and output digests in the run-data directory.

Scope: a finite open-graph quadratic calibration, no
interacting finite-spatial-coupling spectrum, isotropic
seed value, periodic-volume result, or continuum mass gap.
A different-model-family review is needed before reliance.
