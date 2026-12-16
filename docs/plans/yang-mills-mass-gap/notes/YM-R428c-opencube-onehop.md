# YM-R428c L2b. Separating a transfer approximation from its exit error

## Calculation

For one open spatial SU(2) cube we evaluated a shifted
Wilson exponential on a truncated generator and measured
the actual amplitudes for leaving that generator in the
next step. There are ten equal couplings, 291 external
orbit representatives and 8,168 external rows through
total label 20. The construction uses [L2a](YM-R428c-opencube-wider.md)
and the [L1a](YM-R428c-opencube-isostep.md) arithmetic.
The fixed inputs and checks are at `d2c9b428`,
`abad643c` and `f28bf016`.

The two independently built sparse inputs agreed in
each case. All three machines returned identical
190,914,624-byte files per R. Every representative
reached the exterior in some power. The 513 nonidentity
stabilizer tests passed at each R, and maximum
representative asymmetry was three grid units in all
three runs. A strict reduction means that O is smaller
than 48 F at a representative and power.

| R | Interior | Including exits | Entries | Exterior orbits | Forbidden zeros | Strict reductions |
|---:|---:|---:|---:|---:|---:|---:|
|24|30,388|99,784|976,728|1,736|418|22,928|
|28|99,784|294,741|3,592,992|4,614|709|22,788|
|32|294,741|798,849|11,651,694|11,473|1,000|22,498|

The largest contraction took about 7.45 seconds on the
desktop RTX 3060 and 6.15 seconds on the laptop RTX
3070. The independent ARM64 scalar implementation took
about 231 seconds on a single niced core. These are
observed executable wall times including local file I/O,
with no compilation or host-to-host copy time.

At R=24, **all 23,768,880 low entries** agree with
L1a. The boundary comparison at this R changes only
the way one counts excursions. Increasing R next changes
both the interior exponential and the allowed excursions.
None of the outputs are spectral ratios on their own.

## Exact operator

Let \(P_R\) be the orthogonal degree projection and
\(A=S/12\) the normalized sum of six fundamental traces.
In orthonormal coordinates set
\[
  A_R=P_R A P_R,\quad C_R=(1-P_R)AP_R,\quad
  F_R=\begin{pmatrix} A_R &0\\ C_R & 0\end{pmatrix},
\]
using \(P_R\) and \(P_{R+4}-P_R\) as the two blocks.
L2a gives all of these entries since one hop raises degree
by at most four. On the enlarged space \(F_R\) has norm
at most one by projection. Its exterior columns vanish.
In particular for any external vector b and \(k\ge0\),
\[
     P_R F_R^k b=A_R^k b,\qquad
     (1-P_R) F_R^{k+1}b=C_R A_R^k b.
\]
The second equality measures a departure. It never
feeds the extra row back. Returning paths belong in
the error bound on the full operator.

## Two integer constructions

The primary program uses the rational K5c1 entries x
from i to j, y from j to i. It checks \(G_jx=G_i y\)
where \(G\) is the K5c1 squared metric in rational
coordinates. All comparisons use the six prime exponents
from 2 through 13. The factors are factorials through
14 at eight vertices, label dimensions through 10, and
corner factors from L2a. A missing prime fails the test.
The magnitude of each exponent is bounded by summing
the logarithms to base two of the contributing factors,
below 2,000, within the 16-bit counters. Symmetries use
the same five generators as L1a and generate all 48
maps. We check all signed rational entries on the entire
degree R+4 graph under the generators, before dropping
the high columns. Since the cut respects the group this
also proves the rounded rectangular action is equivariant.

For the symmetric coefficient put \(u/d=xy/144\)
in lowest terms. Its sign is that of x and y. The first
converter computes \(r=\lfloor 2^{60}\sqrt{u/d}\rfloor\)
by doubling each bit. Starting at \(r_0=0\) for
\(u<d\), the invariant is
\[
        z_j=4^j u-r_j^2 d,\qquad
             0\le z_j<(2r_j+1)d.
\]
Choose the next bit one just when
\(4z_j\ge(4r_j+1)d\), subtracting the right hand side
in this case. Thus the last remainder is a root bracket.
Here d is at most \(144\cdot10^8\), so all residuals
and products fit unsigned 128 bits. Treat \(u=d\)
separately. The independent program by Kimi K3.1 Pro
via Pi builds the matrix by transposing retained
source entries, and uses Newton's method on the integer
\(\lfloor2^{120}u/d\rfloor\) with 256-bit arithmetic.
The shifted numerator needs fewer than 180 bits by
the L2a bounds. Both files include the orbit partitions
and the same checked L1a weight rows with an additional
zero. The [verification program](../ledger/evidence/YM-R428c/onehop/verify_one.py)
checks external row and representative order against
the original degree-24 data.

## Fixed-point propagation

Use \(Q=2^{60}\), the floor on magnitudes above, and
the componentwise L1a rounding rule. The normalized
matrix has error at most \(96/Q\) by the row and column
sum bounds. Write \(c,h,z\) for the following constants.

| R | c | h | z |
|---:|---:|---:|---:|
|24|200|270|25,000|
|28|270|380|30,000|
|32|400|560|40,000|

Let \(n_R\) denote the interior population. An interior
column after k steps differs from the true one in
Euclidean norm by at most \(ck/Q\). By induction the
next error in grid units is at most
\[
 ck+96(1+ck/Q)+\sqrt{n_R}/2\le c(k+1).
\]
The norm term 96 multiplies the rounded input and only
the interior input propagates. The combined interior
and exterior next-step bound follows by replacing
\(n_R\) by \(n_{R+4}\), giving at most \(ck+h\)
in grid units. These tests apply up to k=80.
The spatial Z on the low rows through degree 20
therefore has error per column at most \(z/Q\), since
\(80c+81(2+46)+8\le z\), using the original weights,
L1a Poisson tail and the 8,168-row rounding norm.
The extra step 81 has weight zero. All partial signed
matrix sums have magnitude at most
\((Q+96)(Q+81c)\) by Cauchy. The orbit absolute sums
are below \(8Q\), and the scaled squared sums are
at most \(48(Q+80c+h)^2\). The first fits unsigned
64 bits and both products fit signed 128 bits. In the
final columns each fixed weight product is rounded
once and the accumulated magnitude is at most
\(Q+81c+81\), within signed 64 bits.

Thus the saved exterior pair at step k+1 can be used
in L1a (2) for the rounded \(C_R A_R^k\), adding the
propagation cost \((ck+h)/Q\) per column when passing
to the true operator. In particular the relevant step
for k=0 is **one**. The preliminary zero pair has
no role in the return estimate. The later spectral
calculation must still include the external D tail
and all middle histories.

## Reproduction

Use SRC for the absolute `ledger/evidence/YM-R428c/onehop`
directory, WIDE for L2a outputs, OLD for L1a outputs.
Claim resources after fresh samples. Work from a fresh
directory. The two Linux hosts use their own compiled
copy of the CUDA program and the Mac uses the scalar
reader. Exchange the indicated inputs and return the
outputs before each check. The pilot for every R passed
before its full run. The two GPU programs use up to
96 representatives per batch. The scalar reader was
written independently through Pi for L1a and permits
interior buffer rows here. The independent input program
was requested from the generic arithmetic and record
layout with tools disabled.

```sh
g++ -O3 -std=c++17 "$SRC/prepare.cpp" -o prepare
g++ -O3 -std=c++17 "$SRC/converter.cpp" -o other
nvcc --std=c++17 -O3 -arch=sm_86 -I "$SRC/../opencube" "$SRC/evolve.cu" -o evolve
clang++ -O3 -std=c++17 "$SRC/reader.cpp" -o reader
python3 -I -B "$SRC/weights.py" "$OLD" >weights.log
for r in 24 28 32; do
    mkdir "r$r"
    cd "r$r"
    ../prepare "$WIDE/desktop.bin" ../weights.bin "$r" 20 >prepare.log
    ../other "$WIDE/mac.bin" ../weights.bin "$r" 20 alternate.bin other_orbits.txt
    python3 -I -B "$SRC/verify_one.py" "$OLD" "$r" inputs >inputs.log
    ../evolve input.bin desktop-pilot.bin 3 'RTX 3060'
    ../evolve input.bin laptop-pilot.bin 3 'RTX 3070'
    ../reader alternate.bin mac-pilot.bin 3
    python3 -I -B "$SRC/verify_one.py" "$OLD" "$r" pilot >pilot.log
    ../evolve input.bin desktop.bin 0 'RTX 3060'
    ../evolve input.bin laptop.bin 0 'RTX 3070'
    ../reader alternate.bin mac.bin 0
    python3 -I -B "$SRC/verify_one.py" "$OLD" "$r" full >full.log
    cd ..
done
sha256sum -c "$SRC/results.sha256"
```
