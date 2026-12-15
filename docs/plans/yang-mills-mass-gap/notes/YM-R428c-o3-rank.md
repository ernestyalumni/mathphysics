# YM-R428c E. Loss of squared trace at fixed rank for the full O(3) action

## Result

At \(\beta=2\) and width 64, **every** compression to at most
\(96^2=9216\) states by isometries retains at most
0.000403452773270 of the full single-step squared trace. In particular,
the missing fraction is at least 0.999596547226730. This argument
uses continuous spins and the exponential weight. It does not use
the floating-point spectra of R428c B.

The same calculation gives a strictly exponentially decreasing bound
in the width at each of the six positive couplings tested. The bound
applies to a global rank budget. An extended tensor network whose
total represented space grows with the system size can have a quite
different rank at the same local bond dimension.

## Labels

**Reproduced** for 28 rational fourth traces, 672 directed comparisons
and both independent readers. **Conjectured** under the local review
convention for the operator proof. **Inconclusive** for the physical
gap. This is a limitation of a particular trace diagnostic.

## Evidence

The design at `a02d327f`, producer at `f698bb79` and reduction and blind
readers at `d602fc04` predate the run. The exact selection clarification
is at `d15ee1ca`. The arithmetic uses Python integers and rational
numbers, with upward root rounding by integer power comparison.

### Bounding all spatial compressions at once

Use probability area on \(S^2\) and the unnormalized bond
\(w(x,y)=\exp(\beta x\cdot y)\). Write \(H_L\) for the product of
horizontal weights around a periodic row and \(C\) for one-bond
convolution. Let \(T_L=\sqrt{H_L}\,C^{\otimes L}\sqrt{H_L}\) and
\(\lambda_L=\|T_L\|\). Positivity follows from the positive tensor
power series. Its harmonic multipliers are
\[
 i_l(b)=\frac12\int_{-1}^1 e^{bv}P_l(v)\,dv
 =\sum_{j\ge0}\frac{b^{l+2j}}{(2j)!!(2l+2j+1)!!}.
\]
The series follows by integration by parts in the Rodrigues formula.
The one-bond trace is finite by the factorial denominators. All
products and traces below are on finite rows.

Write \(Z(L,p)=\operatorname{Tr}T_L^p=Z(p,L)\), with two parallel
bonds retained when a period equals two. For \(L\ge4\), monotonicity
of sequence norms gives \(Z(p,L)\le Z(p,4)^{L/4}\).
Taking p-th roots and sending p to infinity gives
\(\lambda_L\le\lambda_4^{L/4}\). This is an upper bound on a fixed
finite row obtained by taking a different period to infinity.

Let \(C_L=A^*T_LB\) with both face maps contractions and rank at
most \(D^2\). By applying the maps to best rank approximants,
\(s_j(C_L)\le s_j(T_L)\). Define
\[
 \eta_L=\frac{\|C_L\|_{\rm HS}^2}{\operatorname{Tr}T_L^2},
 \quad A_0\le\lambda_2,\quad B_0\ge\sqrt{\operatorname{Tr}T_2^2},
 \quad U\ge\lambda_4,\quad q=U/A_0^2.
\]
The denominator is at least \(\lambda_2^L\).
Bounding each retained square by \(\lambda_L^2\) gives the second
term below. Alternatively, by Cauchy-Schwarz the retained sum is
at most \(D\sqrt{Z(4,L)}\), and
\(Z(4,L)\le\lambda_4^{L-2}\operatorname{Tr}T_4^2
=\lambda_4^{L-2}\operatorname{Tr}T_2^4
\le\lambda_4^{L-2}\lambda_2^2\operatorname{Tr}T_2^2\).
Consequently
\[
 \eta_L\le\min\{1,\ D^2 q^{L/2},\
                       D q^{L/2-1} B_0/A_0\}.                   \tag{1}
\]
The same bound holds for the sum of the leading \(D^2\) full
squares divided by the full second moment, since the corresponding
spectral compression attains that sum.

### Width two

The trial vector \(\sqrt{H_2}=\exp(\beta x\cdot y)\) has Rayleigh
quotient
\[
 \frac{\sum_l(2l+1)i_l(\beta)^2i_l(2\beta)^2}{i_0(2\beta)} .
\]
This is the trace of a four-edge convolution cycle in the numerator.
Keep only \(l=0,\ldots,8\) and use the series through \(j=24\)
below the numerator factors. Bound the denominator from above by
adding the \(j=25\) term divided by \(1-b^2/(52\cdot53)\)
to the partial sum at \(b=2\beta\). This gives \(A_0\).
The doubled four-edge cycle and Parseval give
\[
 \operatorname{Tr}T_2^2=\sum_l(2l+1)i_l(2\beta)^4
 \le i_0(2\beta)^2 i_0(4\beta)
\]
using \(i_l(b)\le i_0(b)\). The same geometric majorant is valid
through \(b=8\). Use its upward-rounded square root for \(B_0\).

### Width four from a pinned cylinder

For \(m=1,2\), apply the positive-kernel Schur test to \(T_4^m\)
with positive vector \(\sqrt{H_4}\). The row ratio is an integral
over m complete rows, with full horizontal weights in each and
one set of four temporal bonds between each new row and its
predecessor. The first predecessor is the given boundary row.
The maximum is attained at four aligned boundary spins. To see this,
expand the bond exponentials. Odd spherical moments vanish and the
even tensors are positive multiples of sums of Kronecker pairings.
A closed component contributes a factor three and each open path
contributes a dot product of boundary spins, at most one in modulus.
Aligned spins make all path factors one. The expansion is absolutely
convergent on the finite cylinder. Thus \(\lambda_4^m\) is bounded
by this one pinned integral.

Rotate this cylinder. Its four periodic columns each have m spins,
and an on-site multiplier consisting of the pin \(w(e_z,x_1)\)
and, when \(m=2\), \(w(x_1,x_2)\). There are \(8m\) exponential
factors in total. For their polynomial replacement write
\[
 p(v)=\sum_{n=0}^{12}(\beta v)^n/n!,\qquad
 \epsilon=\frac{\beta^{13}}{13!(1-\beta/14)}.
\]
For \(v\le0\) the order-thirteen remainder is nonpositive, so
\(p(v)\ge e^{\beta v}>0\). For \(v\ge0\) the polynomial is at
least one and the positive remainder is at most \(\epsilon\).
Replacing every bond therefore costs at most
\((1+\epsilon)^{8m}\) on the integral.

Use W for the polynomial on-site weight, P for polynomial convolution
and \(P_K\) for its restriction through degree K. The multipliers
\(c_l=\int_{-1}^1 p(v)P_l(v)\,dv/2\) are nonnegative by integration
by parts termwise and bounded by \(c_0\). They vanish above degree
12. The discarded transfer
\[
 E_m=\sqrt W(P^{\otimes m}-P_K^{\otimes m})\sqrt W
\]
is positive. Its operator norm is bounded by
\(a=p(1)^m c_0^{m-1}\max_{l>K}c_l\) and its trace equals
\[
 b=\left[p(1)^m-\left(\sum_{l\le K}(2l+1)c_l\right)^m\right]c_0^m .
\]
Indeed each convolution has constant diagonal and \(\int W=c_0^m\).
For \(R=\operatorname{Tr}[(P_K^{\otimes m}W)^4]\) the Schatten
triangle inequality and \(\operatorname{Tr}E_m^4\le a^3 b\) yield
\[
 U=\left[(1+\epsilon)^{2m}
     \left(\operatorname{up}_4(R)+\operatorname{up}_4(a^3b)\right)
   \right]^{4/m}.                                               \tag{2}
\]
Here \(\operatorname{up}_4\) rounds the fourth root upward at
18 places. The exponent \(4/m\) is an integer in the registered cases.
The cutoffs in (2) are computational auxiliaries and do not truncate
the O(3) model in (1).

### Angular calculation and decisions

Use unnormalized harmonics
\(2^l P_l^{(|a|)}(z)(1-z^2)^{|a|/2}e^{ia\varphi}\),
where the superscript in parentheses denotes an ordinary derivative.
The squared norm is \(4^l(l+|a|)!/[(2l+1)(l-|a|)!]\).
The multiplier W preserves total azimuth. In a two-spin block
the relative azimuth fixes the intermediate magnetic shift, leaving
only polynomial integrals of z with rational moments. The common
denominator of each rational block permits an integer calculation
of its square and the trace of its fourth power. The cutoff space
has dimension \((K+1)^{2m}\) even at beta zero, where the operator
itself has rank one.

The independent Claude readers were given the defining integrals
and arithmetic rules without producer values. The first enumerates
both signs of total azimuth and integrates harmonic norms separately.
The producer doubles nonzero sectors and uses analytic norms.
Both approaches use the same angular identities and are not
independent physical hypotheses. Every fourth trace matched as a
rational number. A second reader used Legendre recurrences in the
tail calculation. All 672 rows agreed on the directed values of U, q
and (1) at 15 places and on the two strict tests. Removing a magnetic
partner failed the dimension check. Omitting the tail changed 576
comparison records, and changing the first rank factor changed 231.
The selection replay compared exact U before decimal output and
left all five files byte identical.

Here are upward roundings for \(D=96\). At every positive beta
the strongest tested U used m=2 and K=4.

| Beta | q upper | Retained upper at L=32 | Retained upper at L=64 | First L below 1/2 | First L below 1/10 |
|---:|---:|---:|---:|---:|---:|
| 0.6 | 0.833993 | 1 | 0.455946 | 64 | 128 |
| 1.2 | 0.667517 | 0.438029 | 0.000680612 | 32 | 64 |
| 1.4 | 0.649321 | 0.320223 | 0.000319738 | 32 | 64 |
| 1.5 | 0.644787 | 0.301557 | 0.000269170 | 32 | 64 |
| 1.6 | 0.642516 | 0.298200 | 0.000251563 | 32 | 64 |
| 2.0 | 0.649436 | 0.402915 | 0.000403453 | 32 | 64 |

E1, E2 and E4 passed. E3 failed because the upper bound at
\(\beta=0.6,L=64\) is already below one half. The zero-coupling
value is exactly one as required. At beta two the observed
finite-harmonic losses are much larger than the unavoidable
loss proved here for the full action. The two statements cannot
be subtracted to recover the algorithm's error.

From `ledger/evidence/YM-R428c/rank` use an existing OUT
and the absolute path to results.sha256 as HASHFILE. Python 3.10
or later with assertions enabled suffices.

```sh
python3 -B column.py "$OUT"
python3 -I -B oracle.py > "$OUT/oracle.txt"
python3 -I -B independent.py "$OUT/oracle.txt" > "$OUT/independent.txt"
python3 -B bounds.py "$OUT"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

The scoped internal review checked the norm argument assuming
the column integrals and flagged a tie risk in displayed-value
selection, corrected in the replay. No formal proof was run.
Equation (1) does not prohibit accurate eigenvalue estimates or
accurate trace estimates by methods that do not compress a whole
face into a single space of the stated rank. It does not give a
lower bound on the mass gap or on errors at longer propagation
times. Gauge theory requires its own argument.
