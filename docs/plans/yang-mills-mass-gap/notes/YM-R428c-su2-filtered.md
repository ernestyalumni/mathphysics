# YM-R428c C6. Adaptive channel filters and the discarded Wilson trace

## Result

Consider the interacting all-spin transfer of C5b at temporal
coupling \(t=2.3898\) and spatial coupling \(s=0.01\) on the
**fixed** spatial two-cube. For total slice rank thirteen and
period q the proposed estimates give two different obstructions.

* At \(q=6\) even the best thirteen states lose at least
  \(1.7910\,10^{-6}\) of the full trace. Every rank-thirteen
  method therefore fails a \(10^{-6}\) loss target at this
  period.
* At \(q=10^6\) using the electric vacuum unchanged loses more
  than 0.9999999999999999 of the interacting vacuum contribution.
  The corrected vacuum and winding vectors with a degree-four
  Chebyshev filter have a **full** loss upper of
  \(3.651773\,10^{-14}\) at the same period.

The second estimate uses four applications of the exact
interacting transfer per starting vector in the mathematical
construction. No million-step contraction or explicit all-spin
filtered tensors were produced. The degree gives an approximation
guarantee under exact application. Total slice rank, local spin
dimension and tensor bond dimension are different quantities.

## Labels

**Reproduced** for the independent arithmetic and source digests.
**Conjectured** for the analytic estimates pending review.
**Inconclusive** for scaling in spatial volume or toward the
continuum.

## Evidence

### 1. A full-trace estimate on the omitted part

Use the positive transfer \(A=\sqrt D e^{sM}\sqrt D\) from
C5b at `d10328f4`, including its ordering hypothesis
\(x e^{24|s|}<1\). List its eigenvalues in decreasing order
from zero. The best rank-thirteen loss for its qth power is
\[
 \eta_*=\frac{\sum_{i\ge13}\lambda_i^q}
              {\operatorname{Tr}A^q}.
\]
Indeed the eigenvalues of any orthogonal compression are bounded
one by one by the ordered eigenvalues, with equality on the first
thirteen states. This uses a positive transfer. The comparison
below concerns \(\operatorname{Tr}[(U^*AU)^q]\) with a repeated
isometry U on both time faces.

Let Q remove the **electric** constant and twelve electric loops
and put \(D'=QDQ\), including zero on the removed space. By the
codimension-thirteen min-max inequality,
\[
 \sum_{i\ge13}\lambda_i^m\le
 \operatorname{Tr}(QAQ)^m
 =\operatorname{Tr}(D'e^{sM})^m .
\]
The equality uses that Q commutes with D, followed by cyclicity.
No commutation with the magnetic term is required. Each bond
center flip preserves Q. In the magnetic expansion, a given
face must therefore occur with even total multiplicity unless
it is part of a closed odd subset, exactly as in C3. Each
individual ordered product has trace bounded in absolute value
by \(\operatorname{Tr}(D')^m\) by Schatten Hölder on its m
electric factors and the unit norms of the half traces.
Summing over assignments in time yields
\[
 \sum_{i\ge13}\lambda_i^m\le
 V(m|s|)\big[Z_m(0)-1-12x^m\big],\quad
 V(u)=\sum_j h_j\sinh(u)^j\cosh(u)^{24-j},                       \tag{1}
\]
where \(h_j\) is the C3 count of closed j-face subsets of the
cube. A separate control uses \(e^{24m|s|}\) in place of V.
A lower bound follows from \(A\succeq e^{-24|s|}D\) by
min-max at **every** ordered index and raising the scalar
inequalities to power m. There is no assignment of a fixed
electric spin to a particular interacting eigenstate.

Use C2's cap-nine trace intervals \([Z_m^-,Z_m^+]\) with their
full-spin tail. They were computed on both GPUs and independently
on the ARM processor. Put
\[
 B_m^+=Z_m^+-1-12(x^-)^m,\qquad
 B_m^-=\max(0,Z_m^--1-12(x^+)^m)
\]
with C2's bounds on x. Use \(P\ge e^{24|s|}\) from the sum
of the two C3 hyperbolic uppers. In each C5b channel d let
\(a_d=1+s^2 L_d,\ b_d=1+s^2 U_d\), so the leading eigenvalue
in units of its electric value is in \([a_d,b_d]\).
Use d=4 for the vacuum and \(d=2,0,-2\) for loop channels.
All further eigenvalues in the same units are at most
\(k_4=(x^+)^2P\) or \(k_d=x^+P\) for loops. In particular the
absolute tail beyond the first thirteen is at most \(k_4\)
per eigenvalue. Dividing by the true vacuum power, apply (1)
to the first m factors and the tail bound to the rest to obtain
\[
 T^+=\min_{m\le q}\frac{V(m|s|)B_m^+}{a_4^m}
                   \left(\frac{k_4}{a_4}\right)^{q-m}.
\]
Use \(m=2,4,6,8,12,16\) as available. The corresponding lower
is \(T^-=B_q^-/(Pb_4)^q\) for those periods and zero otherwise.

The relative winding ratios are bounded by
\(r_d^-=x^-a_d/b_4,\ r_d^+=\min(x^+P,x^+ b_d/a_4)\).
Set both vacuum ratios to one. With channel multiplicities
\(n_d=1,3,6,3\) let \(A^\pm=\sum n_d(r_d^\pm)^q\).
Then
\[
 \frac{T^-}{A^++T^-}\le\eta_*\le\frac{T^+}{A^-+T^+}.           \tag{2}
\]
It suffices to know the leading cluster across the channels.
There is no reliance on a particular ordering within it.

### 2. Choosing a filter at fixed slice rank

In one channel let X denote A divided by the electric leading
value. Denote its leading value by \(\lambda\in[a,b]\) and
bound the remaining spectrum by \([0,k]\). Use either the
uncorrected electric vector or the better certified starting
vector in C5b (4). The respective trial Rayleigh lower bounds
are \(c=1+s^2 m_2/2\) and \(c=a\). In the corrected choice
use the perturbative vector when its directed lower exceeds
the uncorrected lower, otherwise use the electric vector.
The bound c is strictly above k.

If p is the true leading squared overlap, then
\(c\le p b+(1-p)k\), so
\[
                 (1-p)/p\le D_*=(b-c)/(c-k).
\]
For a degree-j power use the polynomial \((X/k)^j\).
For a Chebyshev filter use \(T_j(2X/k-I)\), where \(T_j\)
is of the first kind. On the rest the absolute value is at
most one. At the top the value is bounded below respectively by
\(R=(a/k)^j\) and \(R=T_j(2a/k-1)\) since \(a>k\).
Both are at least one. The new squared overlap is therefore
at least \(R^2/(R^2+D_*)\). The Rayleigh quotient \(\mu\)
of the normalized filtered vector also stays at least c.
To verify this directly, the positive leading contribution
to the expectation of \(X-cI\) is amplified, while each
negative contribution on \([0,k]\) is unchanged or diminished.
By positivity and the overlap bound,
\[
  1-\mu/\lambda\le e_*=
     \min\{(b-c)/b,D_* /(R^2+D_*)\},\quad
  1-(\mu/\lambda)^q\le\delta=\min(1,q e_*).
\]
The vectors in distinct flux and momentum channels stay
orthogonal. The two zero-adjacency characters belong to
distinct transverse momenta. Taking one vector per channel
with all multiplicities gives a common rank-thirteen isometry.
Its one-step compression is diagonal by the same symmetries,
so the propagated loss is computed with the same basis on all
q steps.

Let \(W=\sum n_d(r_d^+)^q\delta_d\). The retained contribution's
relative loss is at most \(\min(1,W/A^-)\). For the entire trace
the relative loss is at most
\[
            \min\{1,(T^++W)/(A^-+T^+)\}.                         \tag{3}
\]
If \(W\ge A^-\) this is trivial. Otherwise the ratio with W
fixed increases with the true tail and decreases with the
true leading total. For a lower bound on the unfiltered
electric vacuum's error, use just the diagonal part of C5b (3)
to upper-bound its own Rayleigh value by
\(J=1+s^2(3+p_4)\), where \(p_4\) is the fourth-and-higher
diagonal upper term of that equation. The relative loss is
at least \(1-\min(1,J/a_4)^q\).

For any desired one-channel propagated tolerance \(\epsilon\)
in \((0,1)\), the sufficient condition
\(R^2\ge D_* (q/\epsilon-1)\) gives an adaptive degree rule.
For a Chebyshev filter at fixed input, the necessary growth
of the degree **in this sufficient rule** is logarithmic
in q since \(T_j(u)=\cosh(j\operatorname{arcosh}u)\) for
\(u>1\). This does not address the cost of a single application
or the convergence of a compressed implementation.

### 3. Quantitative controls

The following outward figures use \(t=2.3898,\ |s|=0.01\).
The first two numerical columns enclose the best possible
rank loss. The third replaces (1) by the exponential control.
The final column is an upper bound on the full loss for the
corrected Chebyshev filter of degree four.

| q | Best lower | Best upper | Control upper | Corrected full upper |
|---:|---:|---:|---:|---:|
| 6 | 1.7910e-6 | 7.8938e-6 | 3.1907e-5 | 7.8938e-6 |
| 12 | 1.7178e-14 | 3.6406e-13 | 5.4517e-12 | 3.6406e-13 |
| 64 | 0 | 1e-20 | 1e-20 | 2.34e-18 |
| 1000000 | 0 | 1e-20 | 1e-20 | 3.651773e-14 |

At the last period the corrected Chebyshev full upper is
\(2.6009545147814\,10^{-7}\) at degree two and
\(9.745817999\,10^{-11}\) at degree three. The uncorrected
electric vacuum lower loss is 0.99999999999999992847 at
degree zero. These are bounds on exact polynomial applications.
The positive \(10^{-20}\) values in the last two rows of
the tail columns are the first reporting unit.

At \(t=2.3898,\ |s|=0.04,\ q=64\), the first tested degree
meeting \(10^{-9}\) from the corrected start is six for
ordinary power and three for Chebyshev. At \(t=4,\ |s|=0.02\)
the optimal-rank lower at q=8 exceeds \(6.05\,10^{-6}\).
At q=64 a corrected Chebyshev degree of three suffices for
a \(10^{-6}\) full upper. All six registered predictions held.

### 4. Independent reduction

The design is at `390a9e23`, both readers at `4c1d9813`.
The inputs are pinned to C2 and C5b. The closed histogram is
checked against both C1 files. The first reader uses the
even terms of the binomial expansion of the two conjugate
powers for \(T_j\). Claude Sonnet supplied a recurrence reader.
Its input interface was adjusted to read the named file
before the freeze. Both files were byte-identical on 7,992
records before the negative checks. The deliberately missing
period already violated the vacuum lower-versus-upper inequality
while constructing the fault. The harness at `81f6256f` accepts
that early rejection and repeats all four controls. It verified
the unchanged output files and rejected a missing closed
surface, an incorrect multiplicity, the missing period and a
wrong Chebyshev argument.

The long-time powers of ratios use directed binary exponentiation
at \(10^{-40}\), with base and every multiplication rounded in
the indicated direction. Short input powers and all remaining
operations are exact rationals apart from the registered C3
hyperbolic uppers and the supplied directed trace and spectral
endpoints. The four tolerance tests on the resulting bounds
precede outward reporting at \(10^{-20}\).

From `ledger/evidence/YM-R428c/filtered`, use an existing
absolute OUT directory with cube, gap and su2 as siblings,
and Python 3.10 or later with assertions enabled.

```sh
python3 -I -B filtered.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py "$OUT/input.txt" > "$OUT/independent.txt"
python3 -I -B filtered.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

There is no all-spin filtered-vector contraction here. A tensor
implementation needs representation and application error
budgets, including amplification by the filter. The spectral
separation used to set k is proved only for the C5b regime
subject to its review. Neither the rank nor the rate is claimed
uniform on growing spatial lattices.
