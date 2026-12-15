# YM-R428c K5c3. The open SU(2) cube gap returns below six

## Result

Use K5c1's twelve-link physical rotor at `8745f2a9` and
K5c2's complementary form at `a40214d5`. The dimensionless
Hamiltonian is \(H=K-uS/2\) and \(c=|u|\). All gauge
constraints on the eight vertices are imposed and the
spectrum includes every allowed spin. The following are
outward enclosures of \(E_1-E_0\), conditional on those
two inputs. These are selected entries of the registered
19-point table.

| c | Lower | Upper |
|---:|---:|---:|
| 1/4 | 6.000620162122638789 | 6.000620162122813880 |
| 1/2 | 6.001895241401791955 | 6.001895241411466560 |
| 5/8 | 6.002289049105496702 | 6.002289049196818153 |
| 3/4 | 6.002137930381374015 | 6.002137930963761514 |
| 7/8 | 6.001098123911819102 | 6.001098126720398214 |
| 1 | 5.998800325968369479 | 5.998800337034652359 |
| 3/2 | 5.970101963920403267 | 5.970102722666721499 |
| 2 | 5.902072478138338751 | 5.902089046023704370 |

The first excitation at every measured coupling is the
uniform singlet A, followed by the triplet T and doublet E.
The prediction of an increase through c=1 failed. The gap
already lies below six at one. Since
\(\|H(c)-H(c')\|\le6|c-c'|\) for the bounded difference,
each ordered energy is continuous by min-max. Therefore
there is at least one return to six in \((7/8,1)\). There
is a maximum in the interior of \((1/2,3/4)\) when
restricted to the closed interval with these endpoints.
Neither claim locates a unique extremum or zero. The
continuous sign theorem of K5c2 covers \(0<c\le0.72\).
These results concern the small open geometry alone.

## 1. Why these seven energies are the first seven

Use P, Q, B and the face sectors from K5c2. Take a raw
face vector w in a sector, \(N=\langle w,w\rangle\) and
\(C=QHw\). With \(\delta=1\) in A and zero elsewhere,
the scalar after eliminating Q and the constant is
\[
 f(z)=6-z+\frac{3\delta c^2}{2z}
             -\frac{\langle C,(B-z)^{-1} C\rangle}{N}.         \tag{1}
\]
Its derivative on either side of the pole, below B, is
\[
 -1-\frac{3\delta c^2}{2z^2}
    -\frac{\|(B-z)^{-1}C\|^2}{N}\le -1 .
\]
At \(0<c\le2\), K5c2 gives \(B>411/64\) by interpolation
of the two endpoint forms. At one the right side of (1)
is positive even if the pole term is dropped, since
\(\|C\|^2/N\le11c^2/4\) and \(5-11/(411/64-1)>0\).
At six each scalar is strictly negative by
\(m_b(u,6)\ge m_b(0,6)\) and \(137/280>1/4\) in A.
Consequently each sector has one positive root between
one and six. There is also a negative A root since
\(f(0-)=-\infty\) and \(f(-\infty)=+\infty\). It is at
least \(-6c\). The unitary center sign gives the same
spectrum for either sign of u.

Each root is an energy with its representation multiplicity,
by reconstruction of the eliminated components. There are
seven in total counted with multiplicities. The next
ordered energy is bounded below by the Q floor by min-max
since P has dimension seven. This establishes the full
level count throughout the coupling interval, independent
of the numerical location and ordering of the three
positive roots. The ordering assertions above use the
discrete comparison table.

## 2. All-spin error control for one scalar probe

Let \(\gamma\) be the registered E=9 floor at the coupling
tested. K5c2 actually proves
\[
 B\ \ge\ \gamma I+
       \mathbf 1_{\{n>20\}}(K-33)=:D_* ,                       \tag{2}
\]
where n is the total twice-spin. To see this subtract
the additional diagonal before the exterior Schur step.
The exterior free operator then equals 33, the crossing
term is unchanged and the very same strict row tests apply.
All 19 points have positive witnesses for this threshold.

At a trial \(z<\gamma,\ z\ne0\), let Y be any finite
vector in Q. Set
\[
 r=C-(B-z)Y,\qquad
 F=6-z+\frac{3\delta c^2}{2z}
       -\frac{\langle C,Y\rangle+\langle Y,r\rangle}{N}.
\]
All vectors in the computation are real. Completing the
square gives the exact identity and comparison
\[
 0\le F-f(z)=\frac{\langle r,(B-z)^{-1}r\rangle}{N}
  \le\frac{\langle r,(D_*-z)^{-1}r\rangle}{N}
  =:\epsilon_1\le\frac{\|r\|^2}{N(\gamma-z)}=:\epsilon_0.
\]
Taking \(z\) in the appropriate analytic bracket, its
root is therefore in
\[
 [z+\min(0,F-\epsilon_1),\ z+\max(0,F)]
\]
intersected with that bracket. This uses the derivative
bound along the segment to the root and needs no extension
of the inverse through a pole. The factor one in the
derivative bound is conservative near the vacuum pole.

Trial columns with degree at most \(d=12,16,20\) give
an exact full residual with degree at most \(d+4\).
Even a perfect solution on the retained states would
generally leave the outgoing terms. Both programs include
those terms and use the K5c1 metric. The integer vectors
and trial points are certificates in their own right.
The numerical solve used to propose them may be replaced
without changing the inequalities.

## 3. Exact comparison and controls

The CPU generated probes in orthonormal coordinates by
a linear solve and a scalar root search. In the rational
coordinates it averaged over the signed stabilizer of the
face representative for compact storage and rounded the
coordinates to multiples of \(10^{-18}\). The probe grid
has step \(10^{-14}\). An orbit with a sign conflict
receives zero. Symmetry assumptions in this storage method
cannot invalidate the error estimate because the readers
use the actual expanded vector, including all zeros.

The signed orbit counts for G and A, E and T at \(d=20\)
are 289, 624 and 562 on 8,161 retained Q states. At the
two lower cuts the Q ranks are 361 and 1,915. The two
independent integer readers agree on all 228 rows,
including the inside and outside residual squares. The
outgoing norm is strictly positive in every case. The
control at \(c=1\) detects a missing outgoing shell, a
reversed vacuum pole and the doubled kinetic convention.
All three intervals for each energy intersect. Results
are combined by intersecting before subtracting the
vacuum and taking the minimum over all three sectors.

The d=20 widths of the first gap at \(1/4,1,2\) are at
most \(1.751\times10^{-13},1.107\times10^{-8}\) and
\(1.657\times10^{-5}\) respectively, within all three
registered thresholds. Every d=20 upper error is smaller
than its d=12 counterpart. At one the upward errors in
units of \(10^{-18}\) are 322827400, 10743451583,
1036739013 and 966132474 for G,A,E,T. The excited roots
are more sensitive to the cut as predicted. At \(c=7/8\)
the d=12 gap enclosure includes six. At \(c=2\) that
same cut alone fails to resolve the ordering. These
are examples where a low cost calculation is insufficient.

## 4. Reproduction and limitations

The design is `42e6332c` and the readers are `192a6d2a`.
Use `ledger/evidence/YM-R428c/levels` as SRC with the
sibling `floors` sources and checked certificate files in
place. GRAPH is the K5c1 binary. In a fresh output
directory the following replay uses the Python standard
library and the 686,943-byte trial file.

```sh
cp "$SRC/trials.txt" .
python3 -I -B "$SRC/levels.py" expand "$GRAPH" trials.txt
python3 -I -B "$SRC/levels.py" verify "$GRAPH" >primary.txt
python3 -I -B "$SRC/independent.py" "$GRAPH" expanded.txt >independent.txt 2>independent.err
python3 -I -B "$SRC/levels.py" compare >verify.log
sha256sum -c "$SRC/results.sha256"
```

`levels.txt` gives c and successive lower and upper scaled
integers for G,A,E,T and the first gap. Divide by
\(10^{18}\). `widths.txt` keeps the individual cuts,
using zero for their intersection. It lists c, cut,
ordering, sign of the shift from six, gap endpoints and
width in \(10^{-18}\) units. `primary.txt` uses the schema
in the registration and readers. To propose fresh trials
use `levels.py search` with the graph, NumPy, SciPy
and one BLAS thread. Only the subsequent exact checks
establish an enclosure.

The closure of the cube, the coupling normalization and
the multiplicities matter. The calculations use the
open spatial boundary of K5c1, continuous time and no
spatial-mesh limit. A continuum mass estimate would need
additional, size-uniform and scaling information.
