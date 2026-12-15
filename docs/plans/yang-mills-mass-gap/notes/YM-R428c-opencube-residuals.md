# K5c7a. Keeping the part of the residual outside the trial cutoff

**Result.** The two integer reductions agree on all 6,561
entries. Each of the 48 complementary directions has nonzero
output above degree 20 at every tested cap applicable to it.
The output reaches degree 24. These terms affect a squared
residual even though they vanish from all the Ritz matrices
in [K5c6a](YM-R428c-opencube-snapshots.md).

## Inputs and reduction

The finite spatial graph and untruncated Hamiltonian are those
of [K5c1](YM-R428c-opencube-tensor.md). Use the committed
[design](../ledger/evidence/YM-R428c/residuals/design.md)
at `8c030d16` and the readers at `2d420192`. The
probes come from [K5c3](YM-R428c-opencube-levels.md), with
the E projector of K5c6a. The free mark norms are 6, 4 and 2.
All arithmetic below is for this open cube only.

In each symmetry block and for each cap let \(H_0=DQSw\),
\(H_i=u_i,\ H_{m+i}=Ku_i,\ H_{2m+i}=DQSu_i\)
for \(1\le i\le m\). For a vector \(q=\sum y_i u_i/U\),
the coordinates of \(cx-(Q(K-cS/2)Q-z)q\) against
these columns are
\[
    \left({c\over 2D},\ {zy\over U},\
                 -{y\over U},\ {cy\over 2DU}\right).
\]
Here \(x=QSw/2,\ U=10^{18},\ D=420^4\). Squaring these
coordinates using the measured Gram matrices and dividing by
\(R_0=(10!(6!)^3)^8\) gives the exact residual square in
each orthogonal bucket. Only u was projected. Multiplication
by one plaquette changes total degree by at most four.
Consequently the full K5c1 graph through 24 suffices for this
calculation, even if a new spin outside the cap is reached.

The desktop program rebuilds the columns for each cap.
A separate Kimi K3.1 Pro implementation through Pi on the
ARM64 Mac adds successive spin classes to the existing
columns. Both start from the same graph and expanded probes.
This comparison does not independently establish the input
graph or physical conventions. Both CPU claims and the
desktop comparison were released.

## Controls

- The 30 upper-shell kinetic values are 44 through 69,
  then 72, 76, 81 and 96. Changing the input cap from
  four to five changes 896 upper-shell products.
- All 48 nonempty prefixes have positive Gram determinant.
  The kinetic and magnetic products are symmetric.
  \(\|x\|^2/\|w\|^2\) is \(11/4\) for A and \(5/4\)
  for both E and T.
- Restoring the seed coefficients, including the scalar
  vacuum component, reproduced all 168 corresponding
  norm, kinetic and magnetic triples from K5c6a. This
  verifies the normalization used here independently
  of the high-shell comparison.

## Replay

Run in a new results directory with absolute variables SRC
for `ledger/evidence/YM-R428c/residuals`, GRAPH for
K5c1 `desktop.bin`, EXPANDED for K5c3 `expanded.txt`
and FORMS for K5c6a `independent.txt`. Register hardware
as usual first. The
[digests](../ledger/evidence/YM-R428c/residuals/results.sha256)
include the comparison log.

    python3 -I -B "$SRC/producer.py" make "$GRAPH" "$EXPANDED" >primary.txt
    python3 -I -B "$SRC/independent.py" "$GRAPH" "$EXPANDED" >independent.txt
    python3 -I -B "$SRC/producer.py" verify "$GRAPH" "$EXPANDED" "$FORMS" >verify.log
    sha256sum -c "$SRC/results.sha256"

This step supplies exact products. A uniform error bound
requires the lower forms, root control and a separate test
over the interval.
