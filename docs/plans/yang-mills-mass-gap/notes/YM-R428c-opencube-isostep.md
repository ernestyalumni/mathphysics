# YM-R428c L1a. A finite spatial Wilson weight with certified arithmetic

## Result

On one open spatial SU(2) cube, the two GPU contractions and
an independently written CPU recurrence agree on the entire
190,905,312-byte output. This includes **23,768,880** entries
of ten spatial Wilson matrices and 23,571 pairs of squared
boundary norms. Every input orbit reaches the degree-22 or
degree-24 boundary in at least one power. All 418 forbidden
shell tests are zero. The largest asymmetry on representative
pairs is three units of \(2^{-60}\).

The [design](../ledger/evidence/YM-R428c/isostep/design.md)
at `d40f84c4` and sources at `9329baea` specify
the two contractions. The matrices here approximate the
exponential of a **compressed generator**. An estimate of
the full physical transfer still needs an exterior temporal
spin bound and a separate calculation for paths leaving the
graph and returning. There is no measured gap in this step.

## Geometry, matrix and symmetry

Use the [K5c1](YM-R428c-opencube-tensor.md) graph with
30,388 labels and 687,912 moves. Let \(A=S/12\) with S
the sum of six fundamental traces. On Haar space this is
real multiplication bounded in absolute value by one.
Its orthogonal compression \(A_R=PAP\) to degree at most
24 is a self-adjoint contraction. If \(S_{ij}\) are the
rational graph entries, weighted adjunction implies
\[
 (A_R)_{ij}=\operatorname{sgn}(S_{ij})
                          \sqrt{S_{ij}S_{ji}}/12
\]
in orthonormal coordinates. All reverse edges and integer
square-root brackets passed. The signed rational action and
metric agree under the five geometric generators on all
3,439,560 directed comparisons. Hence the rounded matrix C
of the design commutes with the cube permutation group. No
choice of physical phases on omitted states is needed for
this finite matrix identity.

There are 291 orbits on 8,168 external rows through degree
20, and 613 on the 22,220 other rows. The rounded iteration
acts by row sums and scalar rounding, and thus also commutes
with all permutations. The representative columns supply
every column. An explicit check of the 513 nonidentity
stabilizers of the representatives gave no disagreement in
the spatial matrices.

## Fixed-point error

Put \(Q=2^{60}\). The floor on magnitudes and row and
column degree at most 96 imply
\(\|C/Q-A_R\|\le96/Q\). In the normalized columns
\(\widehat v_k=v_k/Q\), the Euclidean error in one
componentwise rounding is at most
\(\sqrt{30388}/(2Q)<88/Q\). By induction,
\[
 \|\widehat v_k-A_R^k e_b\|\le 200k/Q,\qquad 0\le k\le80.
\]
Indeed the previous error is multiplied by at most
\(1+96/Q\), with at most \((96+88)/Q\) added. Every
partial signed row sum before division fits in signed 128
bits by Cauchy, since its absolute sum is at most
\(Q^2(1+96/Q)(1+16000/Q)\). The same column bound gives
the group absolute sums below \(8Q\) and squared accumulators
below \(48(Q+16000)^2\). The sum of all weights is at most
Q, so the final rounded outputs and their partial sums fit
signed 64-bit words. These bounds cover the native CPU
sums and the two-limb GPU arithmetic.

Let \(p_k=e^{-\tau}\tau^k/k!\), \(\tau=6\beta\), and
\(Z_{:,b}=z_\beta/Q\) on the external rows. For all ten
registered \(\beta\) the input program proves via the
exponential series that \(0\le Qp_k-w_k<2\) for
\(0\le k\le80\), and
\(Q\sum_{k>80}p_k\le8\). Hence the difference between Z
and the corresponding columns of \(e^{\tau(A_R-I)}\)
is bounded in Euclidean norm per column by
\[
        (16000+81(2+88)+8)/Q<25000/Q.                            \tag{1}
\]
In (1) the weighted propagation errors use \(\sum w_k/Q
\le1\), the coefficient errors use \(\|A_R^k\|\le1\),
and the final products each have one rounding. Thus
representative asymmetry could cost at most 50,000 grid
units. The observed value three is only a diagnostic.

## Why the grouped square is useful

Let \(P_\partial\) select the last two shells and let B
be nonnegative diagonal on the external rows, constant
within each input orbit. Extend the rounded powers by
the cube group to a matrix \(\widehat V_k\). Then
\[
 \|P_\partial\widehat V_k B\|^2
 \le \sum_{g\text{ external}} |g| B_g^2\,\frac{O_{k,g}}{48 Q^2}
 \le \sum_g |g|B_g^2\,\frac{F_{k,g}}{Q^2}.                       \tag{2}
\]
Here g denotes an input orbit and the saved F and O
are from its representative b. To see the first inequality,
take entrywise absolute values, which can only increase
the induced Euclidean norm. For a nonnegative matrix
commuting with the permutations on both spaces, its squared
norm is attained on a nonnegative vector constant on
each orbit. Indeed choose a nonnegative top eigenvector
of the transpose times the matrix and average it over the
group. The average is nonzero. On normalized orbit sums,
the matrix entry for output orbit h and input g is
\[
   \sqrt{|g|/|h|}\,(B_g/Q)
                   \sum_{i\in h}|(v_k)_i|.
\]
Taking its squared Hilbert–Schmidt norm gives (2).
Cauchy gives the second inequality. There were 23,042
strict improvements over the last expression at the
individual column and power level. For the true powers
one must add the column error before squaring bounds
on operator norms.

## Replay

Use an absolute SRC for `ledger/evidence/YM-R428c/isostep`
and GRAPH for the full K5c1 binary. The CPU converter
`alternate.py` and scalar `reader.cpp` were written
independently through Pi with Kimi K3.1 Pro from abstract
file and arithmetic specifications. The alternative
converter groups by minimum transformed word and rounds
a radical using its full numerator and denominator. Both
converters agree on the 8,508,184-byte input. Both RTX
devices run the same CUDA code. The separate CPU path uses
native 128-bit scalars on ARM64. The complete pilot was
verified before the production run. All hardware claims
were released.

Run in a fresh directory after resource registration.
Compile per host, copy the indicated inputs to that host
and return the outputs before each comparison. On both
Linux machines the CUDA architecture is 8.6.

```sh
python3 -I -B "$SRC/prepare.py" "$GRAPH" >prepare.log
python3 -I -B "$SRC/alternate.py" "$GRAPH"
python3 -I -B "$SRC/verify.py" inputs >inputs.log
nvcc --std=c++17 -O3 -arch=sm_86 -I "$SRC/../opencube" "$SRC/evolve.cu" -o evolve
clang++ -std=c++17 -O3 "$SRC/reader.cpp" -o reader
./evolve input.bin desktop-pilot.bin 3 'RTX 3060'
./evolve input.bin laptop-pilot.bin 3 'RTX 3070'
./reader alternate.bin mac-pilot.bin 3
python3 -I -B "$SRC/verify.py" pilot >pilot.log
./evolve input.bin desktop.bin 0 'RTX 3060'
./evolve input.bin laptop.bin 0 'RTX 3070'
./reader alternate.bin mac.bin 0
python3 -I -B "$SRC/verify.py" full >full.log
sha256sum -c "$SRC/results.sha256"
```
