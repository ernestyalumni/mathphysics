# YM-R428c C7d-1. Face and hexagon transfer inputs by two exact contractions

**Result.** The RTX 3060 and RTX 3070 returned identical
24,794 field records. Reconstruction gave **1,771 of 1,771**
integers identical to a direct character integration on the
ARM64 Mac. This resolves the local face, bent pair and
corner-loop coefficients used below. It is a check on
one open spatial cube.

## Graph calculation

The [registration](../ledger/evidence/YM-R428c/hexagons/design.md)
is `8256325b`, with sources at `7a03424d`. Use the
physical graph and metric of [K5c1](YM-R428c-opencube-tensor.md).
Let S sum its six unnormalized fundamental traces, \(D=420^4\).
Both cards multiply by DS for ten successive steps, starting
with the constant or any one face. In the rational tensor
basis DS has integer entries. All external states are the
constant or simple fundamental loops with unit metric.
At step l on a contributing path of length n, the total
degree is at most \(\min(4+4l,6+4(n-l))\le25\).
Its parity is even. Thus the degree-24 graph suffices for
these matrix elements. Both endpoints cannot be hexagons
in this argument.

The 14 primes exceed or equal \(10^9\), with product
larger than \(2(12D)^{10}\), and the operator norm is
at most \(12D\). Every integer is uniquely reconstructed
in its centered interval. Reduction of a 64-bit product
uses the high limb with the reciprocal
\(\lfloor 2^{64}/p\rfloor\), so the estimated quotient
is short by at most one. Each term is reduced before
adding at most 96 neighbors. Both devices use the same
code. The independent comparison is the surface integral.

In row order the graph sign agrees with the character
on all twelve pair rows. Rows 19–22, exactly the corner
hexagons, require a minus sign. This is fixed once per
row by the leading nonzero insertion with the constant.
The raw orientation signs do not affect \(H^*H\) below.

## Direct calculation

Write \(a_f\) for separate face fields and
\[
    c_j(a)=\int\chi_j(g)e^{a\chi_1(g)}\,dg
\]
for twice-spin j with Haar probability. Fusion with
\(\chi_1\) counts walks on the nonnegative integers
starting at zero, moving up or down one without crossing
below zero. Hence the nth Taylor coefficient of \(c_j\)
is the count ending at j divided by \(n!\).

For a disk of m faces with boundary holonomy g, integrate
all internal links. The result is
\[
   \sum_j (j+1)^{1-m}\chi_j(g)\prod_{f\ {\rm in\ disk}} c_j(a_f).
\]
One proof fixes a primal tree and integrates along a dual
tree, applying character convolution
\(\chi_j*\chi_k=\delta_{jk}\chi_j/(j+1)\) at each join.
For the one-, two- and three-face disks here and their
complements this can also be done by successively merging
faces, using gauge invariance to remove excess internal
tree links. The normalized Haar measures add no factors.
Join the two disks across their common boundary. Without
an insertion the two indices must agree and the product
has factor \((j+1)^{-4}\). With a fundamental character
on the boundary the two indices must differ by one,
each allowed pair once. This gives the two formulas in
the registration, including both disks for a corner.
Differentiate once for the column face, if present.
After setting the fields equal, multiply coefficient n by
\(n!D^n\). The coefficient through power ten needs walks
only through length eleven, also after differentiation.

Kimi K3.1 Pro via Pi supplied this CPU implementation
from the abstract series and subset list. Before freezing
the code we corrected a finite-list typo in its dispatch
by iterating over the actual nonempty subset sizes. The
fusion implementation uses no graph coefficients. The
two resulting files agree byte for byte after the fixed
row convention.

## Centering and controls

The sixth unnormalized partition derivative is 2,775.
Set every field equal to a. Write V for the six-face
covariance and H for the cross-covariance of the sixteen
hexagons against the faces. On this cube C indicates any
two distinct faces, G any two adjacent faces. R marks
the two faces in a bent pair and \(R'\) the other four.
With J the four-by-six matrix of ones, the exact series give
\[
\begin{aligned}
 V&=(1-a^2/2+5a^4/24-(7/90+1/16)a^6)I
                   +(a^4-5a^6/3)C/16+O(a^8),\\
 H_{\rm pair}&=(a/2-a^3/3)R+a^3R'/8+O(a^5),\\
 H_{\rm corner}&=a^2J/4+O(a^4),\\
 H^*H&=a^2(4I+G)/4
       +a^4(-13I/12-11G/24+3C/4)+O(a^6).
\end{aligned}
\]
All 360 pair, 96 corner, 288 covariance and 216 product
coefficients through the indicated orders agree, including
the parity zeros. Omitting the complementary disk changes
48 cubic entries. Dropping the corner loops changes all
36 quartic product entries by \(1/4\). The periodic problem
has additional neighbors and coplanar pairs. The open
matrix itself is not its translation-invariant symbol.

## Replay

Set SRC to the absolute `ledger/evidence/YM-R428c/hexagons`
directory and GRAPH to the K5c1 `desktop.bin`. Use a fresh
directory, the named devices on their respective hosts and
ordinary hardware registration. Transfer both card outputs
and the independent `surface.txt` to the comparison host.

```sh
nvcc --std=c++17 -O3 -arch=sm_86 -I "$SRC/../opencube" "$SRC/hex.cu" -o hex
./hex "$GRAPH" 'RTX 3060' >desktop.txt
./hex "$GRAPH" 'RTX 3070' >laptop.txt
python3 -I -B "$SRC/surface.py" >surface.txt
python3 -I -B "$SRC/verify.py" "$GRAPH" >verify.log
sha256sum -c "$SRC/results.sha256"
```

The reconstructed [integers](../ledger/evidence/YM-R428c/hexagons/primary.txt)
and digests accompany the sources. All claims have been released.
