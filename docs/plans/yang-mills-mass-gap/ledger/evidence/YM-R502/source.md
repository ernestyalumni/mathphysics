# R502 primary Wilson circle control

The primary `su2_matsubara.cpp` uses directed arithmetic throughout the
calculation. A finite decimal enclosure stores signed integer endpoints
in units of \(10^{-112}\). The four endpoint products give the outward
multiplication bounds. Division treats the sign of the divisor and
rounds its endpoint quotients toward the appropriate infinity.
Integer square roots give lower and upper bounds for the fractional
powers defining the shell endpoints. Finite series have the explicit
omitted-term bounds in the design.

The reduction starts with the exact one-dimensional physical transfer.
For the Wilson parameter \(\beta\), its single-link eigencoefficient
before vacuum normalization is proportional to
\[
  \frac{I_k(\beta)-I_{k+2}(\beta)}{k+1}
   =\frac{2 I_{k+1}(\beta)}{\beta}.
\]
Here the difference follows from expanding
\(\sin\theta\sin((k+1)\theta)\) in the Weyl character integral.
The equality follows from integrating by parts in the periodic angular
representation of \(I_n\). Normalizing by the constant mode and taking
the \(L\) links of the gauge-invariant circle yields the powers in the
design. The mark is multiplication by the fundamental holonomy
character, so the code includes both neighboring character labels with
unit coefficient when they are present.

The Euclidean path walks the two ordered mark diagonals of the trace
at every time and transforms those raw time values. The spectral path
forms each unordered pair weight together with the rational gap kernel.
They share the Bessel and trigonometric interval primitives and the
native thermal denominator. They do not share the time sequence.
A further comparison evaluates the filter both from the Euclidean
Fourier intervals by partial fractions and through the positive
spectral rational function. The amplification record measures
\(w_*^{-1}\sum_i|c_i|\), the certificate's worst-case error bound per unit
of common absolute tolerance on the Fourier inputs.

`reduce.py` independently parses the printed interval endpoints as
exact decimal rationals and checks the registered record set, path and
cutoff intersections, interval widths, mutants, and both shell gates.
It reads no native field inputs.

## Build and run

The C++17 build uses the header-only Boost Multiprecision integer
library. Build in a dedicated scratch directory on the data drive.
Keep the source, binary, compiler, and reducer hashes with the
preregistration before executing the binary.

```sh
R502_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R502
mkdir -p "$R502_BUILD"
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror \
    "$R502_PACKET/su2_matsubara.cpp" -o "$R502_BUILD/r502-su2-matsubara"
sha256sum "$R502_PACKET/su2_matsubara.cpp" "$R502_PACKET/reduce.py" \
    "$R502_BUILD/r502-su2-matsubara"
```

After the registration and build seal, the local CPU claim and
resource snapshot authorize one execution. The complete stdout rows and
both diagnostics go in the dedicated evidence directory.

```sh
nice -n 10 timeout 300 "$R502_BUILD/r502-su2-matsubara" \
    > "$R502_EVIDENCE/primary.tsv" 2> "$R502_EVIDENCE/primary.log"
nice -n 10 python3 "$R502_PACKET/reduce.py" "$R502_EVIDENCE/primary.tsv" \
    > "$R502_EVIDENCE/reduction.txt"
sha256sum "$R502_EVIDENCE/primary.tsv" "$R502_EVIDENCE/primary.log" \
    "$R502_EVIDENCE/reduction.txt"
```
