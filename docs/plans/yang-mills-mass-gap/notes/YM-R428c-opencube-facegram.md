# YM-R428c L3a. Direct face-character Gram data on one cube

The spatial trial family consists of the 435 products in
[the registration](../ledger/evidence/YM-R428c/facegram/design.md)
`ce8bfbf8`. Orbit summation gives 33 independent
trial functions. The two exact programs at `d16868ef`
and `139581bf` agree on all 278 nonzero electric
coefficients, including **three negative coefficients**.
Summing the electric signatures at unit multiplier agrees
with a separate sphere calculation for all 561 entries
of the symmetric Gram matrix, 491 of which vanish.
The exact symmetric elimination had 33 positive pivots.
The unweighted constant against the product of six
fundamental characters gives \(1/16\), as predicted.

## Why the comparison is exact

The boundary faces of a single open three-dimensional
spatial cube make a two-dimensional sphere. Give the
faces consistent orientations. SU(2) characters are
unchanged by inversion, so this does not change the
trial functions. For class functions \(f_p\) with finite
character expansions, Schur orthogonality gives
\[
   \int\prod_{p=1}^6 f_p(U_p)\prod_e dU_e
      =\sum_{j\ge0}(j+1)^{-4}\prod_{p=1}^6
                         \int f_p(g)\chi_j(g)\,dg .               \tag{1}
\]
Indeed each edge is traversed by two faces in opposite
directions. Integrating its two matrix elements forces
the representations to coincide and identifies the
indices at the two ends, at cost \(1/(j+1)\). Dual
connectivity forces a common label. The cyclic
identifications leave one free index at each of eight
vertices, giving \(8-12=-4\) in the dimension power.
This is the usual character contraction for a closed
surface and uses normalized Haar measure. It also
holds for absolutely and uniformly convergent character
expansions with summable dimension-weighted coefficients.

For the inner product of two character products,
\(f_p=\chi_{s_p}\chi_{t_p}\). Orthogonality and the
SU(2) tensor product give exactly the intersection
test of the registration. The largest possible
intermediate label is four. On the electric side
\(\chi_2=\chi_1^2-1\), and at most six fundamental
multiplications occur starting from zero degree.
Consequently no intermediate degree can exceed 24.
It is legitimate to compute these polynomials with
the [K5c1](YM-R428c-opencube-tensor.md) graph.
This assertion for the polynomial trial would not
extend unchanged to a general Wilson exponential.

The first program constructs every product twice
with reversed factor order. All 435 results agree.
It uses a common denominator per fundamental factor.
The Kimi K3.1 Pro program via Pi uses a monomial
expansion and inclusion-exclusion, individual face
denominators, and sparse matrix columns on the
independent ARM64 graph. Both group identical link
label multisets after applying the signed metric
inner product. The resulting rational table
`primary.txt` in `ledger/evidence/YM-R428c/facegram`
is sufficient for inserting any product of identical
diagonal link weights. The metric is positive. Signs
in the records arise in cross terms.

## Replay

Set SRC to the above absolute source directory and
RAW to K5c1 outputs. Use separate registered CPU slots
for the first two commands, with the ARM64 Mac on
the second and the desktop on the first and third.
Gather both tables for the last comparison. All
claims ended. L3a has no spectral conclusion.

```sh
python3 -I -B "$SRC/primary.py" "$RAW/desktop.bin" >primary.txt 2>primary.log
python3 -I -B "$SRC/other.py" "$RAW/mac.bin" >other.txt
python3 -I -B "$SRC/verify.py" >verify.log
sha256sum -c "$SRC/results.sha256"
```
