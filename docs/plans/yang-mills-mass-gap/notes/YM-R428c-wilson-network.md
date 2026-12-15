# YM-R428c H. A rational Wilson network with a controlled full-trace error

## Result

For the original periodic SU(2) Wilson cost
\(\kappa=2\log Z(p,2p,2p,2p)-\log Z(2p,2p,2p,2p)\), the proposed
bound replaces **every** face weight by one finite character
polynomial with rational coefficients. On the six planning boxes of
YM-R22 the first sufficient twice-spin caps for an absolute cost error
at most \(1/360\) are **8, 9, 9, 10, 12, 14**, compared with the earlier
Taylor orders 19, 21, 22, 25, 28, 35. Both are sufficient upper bounds
on the degrees needed by their respective constructions.

On the \(6\times12^3\) comparison at \(\beta=2.3898\), cap nine
gives a proposed absolute cost error below \(0.000116\). This is
385 states per link before gauge projection. Cap five, with 91 states
per link, fails this sufficient test. The same 91-state budget does
give an error below \(10^{-6}\) on \(2\times4^3\) at \(\beta=.545\).
A finite magnetic and electric network results. The two partition
functions on these networks have **not** been contracted here.

## Labels

**Reproduced** for the independent exact arithmetic decisions.
**Conjectured** for the analytic result under the program's review
convention. **Inconclusive** for the seed value and continuum limit.
The method uses the physical transfer but is independent of the
strand majorant and its small-coupling restriction in YM-R428c D.

## Evidence

The preregistration is at `75186c2d`, the directed recurrence at
`19a98223` and the independent positive series reader at `98fa70b4`.
All three preceded execution. The error budget is the one used in
YM-R22. The new object being bounded is a difference of log partition
ratios. There is no inferred gap or Monte Carlo input in the bound.

### 1. Full and finite weights

Write \(b=\beta\ge0\), \(x(U)=\operatorname{ReTr}U/2\),
\(c(b)=\int e^{b x(U)}dU=2 I_1(b)/b\), using probability Haar
measure. Set \(a_i(b)=I_{i+1}(b)/I_1(b)\), \(d_i=i+1\), and
let \(\chi_i\) be the character of spin \(i/2\). At zero use
\(c=1,\ a_i={\bf1}_{i=0}\). Use the normalized weight
\[
 f(U)=e^{b x(U)}/c(b)=\sum_{i\ge0} d_i a_i(b)\chi_i(U).
\]
Both boxes have six faces per site and the large one has twice the
volume of the small one. This common rescaling therefore cancels
in \(\kappa\). The expansion is the elementary character integral
of YM-R131 and R428c D. For fixed b the Bessel series gives absolute
uniform convergence, including after a finite number of polynomial
weights in i.

The normalized convolution eigenvalue is \(a_i\) on all \(d_i^2\)
matrix elements of label i. For an arbitrary direction V, integration
of a representation matrix against \(f(UV^{-1})\) gives
\(a_i(b)\rho_i(V)\). This follows by centrality and the character
integral. The same norm estimate holds for inversions, conjugation
and left or right translation.

We need two monotonicities. Put \(r_j=I_{j+1}/I_j,\ j\ge1\).
The first coordinate t on the unit sphere in \(2j+2\) real dimensions
has density proportional to \((1-t^2)^{j-1/2}\). Its Laplace transform
is \(j!(2/b)^j I_j(b)\) by the even beta integrals and the positive
series. The logarithmic derivative is \(r_j\), by differentiating
the series. Thus \(0\le r_j<1\) and \(r_j'\) is the variance in
the tilted law. Since \(a_i=\prod_{j=1}^i r_j\), the coefficients
decrease with i and increase with the radius of the tilt.

For a cap K choose rational \(0\le\tilde a_i\le a_i\) with
\(\tilde a_0=1\), zero above K, and \(a_i-\tilde a_i\le1/Q\) on
\(1\le i\le K\). The registered choice rounds down on \(Q=10^{45}\).
Write \(F=\sum_i d_i\tilde a_i\chi_i\). In the following formulas A,
B, C can be any upper bounds for
\[
 \sum_{i>K} d_i^2 a_i(b),\qquad a_{K+1}(5b),\qquad e^b c(b)
\]
respectively, with \(B\le1\). Define
\[
 D_K=\sum_{i=0}^K d_i^2,\qquad R=(D_K-1)/Q,\qquad \eta=C(A+R).
\]
At zero use \(R=0\). The character bound \(|\chi_i|\le d_i\)
and \(f\ge1/C\) give \(|F/f-1|\le\eta\).
If \(\eta<1\), the interpolation
\(f_z=(1-z)f+zF,\ 0\le z\le1\), is strictly positive pointwise.
Every convolution coefficient is nonnegative. These two statements
will be used separately.

### 2. A positive marked insertion

Use a periodic four-torus with sides at least two. Its positive
bonds are distinct even between parallel vertex pairs. Give every
face the same \(f_z\). Choose one face P. Define
\[
 N_i(P,z)=\int d_i\chi_i(U_P)\prod_{P'\ne P}f_z(U_{P'})\,dU .
\]
The assertion \(N_i\ge0\) concerns the **integral** and does not
assert that a character has a fixed sign. Choose a direction of P
as time. On one spatial slice take h to be the positive square root
of the product of the spatial weights. Let D denote the product
of the normalized temporal convolutions, and let \(\mathcal G\)
be the vertex gauge projector. Each one-link convolution commutes
with left and right translation. Both D and h commute with
\(\mathcal G\). In a time step the independent Haar temporal bonds
at the sites act as the endpoint gauges of the upper spatial row.
Integrating them gives the kernel of \(D\mathcal G\). Splitting the
spatial product into half weights on adjacent steps and taking the
periodic trace gives the trace of \(T=hDh\) on gauge-invariant
functions. This is the transfer construction of YM-R129. It uses
all center sectors.

For the marked step replace its single affected convolution by the
orthogonal projector onto label i. Its kernel is \(d_i\chi_i\).
The resulting operator \(B_i\), including both h factors, is positive
semidefinite on the same physical space. If the chosen time length
is m, then
\[
 N_i=\operatorname{Tr}(B_i T^{m-1})\ge0,\qquad
 Z(z)=\sum_i ((1-z)a_i+z\tilde a_i)N_i\ge N_0>0.                \tag{1}
\]
The trace inequality follows by a positive sandwich, without any
commutation assumption between \(B_i\) and T. Trace class follows
from \(\sum d_i^2a_i<\infty\), the finite number of links and bounded
multipliers. Equivalently finite Peter-Weyl sums converge in trace
norm and the continuous product kernels give the same integrals.
The zero insertion deletes the face. Its measure has a strictly
positive density. Conditioning under a signed nonzero insertion
would not justify the next step.

### 3. The bound from two endpoint integrations

For every face in either of the two target boxes with integer
\(p\ge2\), at least one direction in its plane has length \(2p\ge4\).
Choose that direction as time for (1). In the original product Haar
integral, keep the two opposite spatial links of P at its two time
slices and fix everything else, including the temporal bonds. In the
measure for \(N_0\) no remaining plaquette contains both links.
The other temporal plaquette on this spatial bond cannot connect
the same pair of slices in period at least three. Each selected
link has four incident spatial faces and one other temporal face,
each using this link once. Those statements still hold with a
spatial direction of length two, where opposite positive bonds
must be kept distinct. Thus the two links are conditionally
independent after deletion.

For one of them call the combined relative change in its five
other factors g. Under the unmodified factors its conditional
law is a single unit-quaternion tilt of radius at most \(5b\).
Indeed the scalar part of each incident holonomy is linear in
the unit quaternion, with coefficient vector of norm one.
The modified law reweights this tilt by g, with
\((1-\eta)^5\le g\le(1+\eta)^5\). For \(i>K\), in operator norm,
\[
 \left\|\frac{\mathbb E[g\rho_i]}{\mathbb E g}\right\|
 \le b_1=\min\left(1,\frac{B+(1+\eta)^5-1}{(1-\eta)^5}\right).
\]
This uses the character calculation of section 1, the triangle
inequality on \(g-1\) and unitarity. The two averages appear as
separate factors in the trace of the ordered holonomy product.
The remaining factors are unitary. We obtain
\[
 0\le N_i/N_0\le d_i^2 b_1^2\quad(i>K),\qquad
 0\le N_i/N_0\le d_i^2\quad(0\le i\le K).                     \tag{2}
\]

Interpolate on **all** faces simultaneously. The derivative of the
log partition is a sum with one marked factor in each term.
By (1) and (2), if there are M faces,
\[
 0\le -\partial_z\log Z(z)
 =\sum_P \frac{\sum_i(a_i-\tilde a_i)N_i(P,z)}{Z(z)}
 \le M(A b_1^2+R).
\]
Termwise integration follows from the summable character bounds.
Integrate from zero to one. Write \(\kappa_K\) for the cost with F
on every face. The two log deficits are nonnegative. Twice the
small-box deficit and the large-box deficit are both in the same
interval with left endpoint zero, since the two face counts are
\(48p^4\) and \(96p^4\). Subtraction gives the full rational-network
comparison H2
\[
 |\kappa-\kappa_K|\le96p^4(A b_1^2+R).                         \tag{3}
\]
Using 1 in place of \(b_1\) yields H1. These are bounds on the
same polynomial. The ratio of its two partitions is positive.
Each character is a polynomial with integer coefficients in the
fundamental trace, by the two-term tensor product recurrence.
Link coordinates are on the unit three-sphere. Haar integrals of
monomials with odd powers vanish, and the even integrals are
\(\prod_j(1/2)_{n_j}/(2)_{\sum n_j}\) for powers \(2n_j\), as
in YM-R22. Consequently \(\exp(\kappa_K)\) is a positive rational.
The electric transfer rank is at most \(D_K^{3(2p)^3}\) before
reductions by gauge and flux symmetries. This rank estimate is
far too large to justify a dense contraction.

### 4. An electric-only comparison without the positivity gate

Keep the magnetic face weight exact and let \(P_K\) retain all
electric labels at most K on every link. Work along the short
direction, with \(E=3(2p)^3\) spatial bonds. On the physical space,
\(0\le T_K=hDP_K h\le T=hDh\). The nonzero eigenvalues of \(T_K\)
equal those of the compression of \(\sqrt D h^2\sqrt D\) to \(P_K\).
This follows by reversing the two factors of a Gram product.
The projections commute with the electric kernel, vertex gauges
and all center seams.

For any integer \(q\ge2\), scalar Jensen for the spectral measure
of \(T_K\) at each eigenvector of T and the supporting-line
inequality for the power at each eigenvalue of T give
\[
 0\le\operatorname{Tr}T^q-\operatorname{Tr}T_K^q
 \le q\operatorname{Tr}[(T-T_K)T^{q-1}].                       \tag{4}
\]
The lower bound follows by ordered eigenvalue comparison. No
operator monotonicity of the power is assumed. Since the one-link
electric projections commute, \(T-T_K\) is dominated by the sum
over links of the single-link omissions with all other labels
unrestricted. For \(q=p,2p\), each insertion in that sum is a
full-torus integral as in (1), with z zero. Even if \(q=2\), this
scalar integral can be evaluated with the other axis of its
plaquette chosen as time. Both opposite links can be integrated,
giving \(B^2\) in place of \(b_1^2\). Thus
\[
 \frac{\operatorname{Tr}[(T-T_K)T^{q-1}]}{\operatorname{Tr}T^q}
 \le E A B^2 .
\]
The same upper bound applies to
\(\operatorname{Tr}(T-T_K)^q/\operatorname{Tr}T^q\).
Indeed, in the eigenbasis of \(T-T_K\), the expectation of
\(T^{q-1}\) dominates the corresponding eigenvalue of \(T-T_K\)
raised to \(q-1\), by scalar Jensen. Set \(y=48p^4 A B^2\).
By (4), the relative trace losses at the two periods are at most
\(y/2,y\). For \(y<1\), using
\(-\log(1-t)\le t/(1-t)\) on the two deficits bounds the absolute
cost change by \(y/(1-y)\). This is H0.

For a separate vacuum estimate use the full product kernel T before
gauge projection. It has a positive top vector \(\psi\) invariant
under gauge and center transformations. Absolute value increases
the Rayleigh quotient of any sign-changing real top vector by
strict kernel positivity, proving uniqueness and hence invariance.
Write \(\lambda\) for the top eigenvalue and \(u=h\psi=h^2Du/\lambda\).
In \(\langle\psi,B_0\psi\rangle\) the two endpoint factors are u.
After inserting their displayed equations, fix the integration
variables from the two outer D factors and all remaining links.
Each endpoint then has an independent tilt from four spatial and
one temporal factor. For every \(i>K\) this gives
\[
 0\le\langle\psi,B_i\psi\rangle
 \le d_i^2 B^2\langle\psi,B_0\psi\rangle
 \le d_i^2 B^2\lambda .
\]
Here \(B_i\) denotes the marked operator from (1) at z zero,
without the coefficient \(a_i\). Summing gives
\(0\le1-\lambda_0(T_K)/\lambda\le E A B^2\) by the trial vector
\(\psi\). These electric-only estimates need no pointwise lower
bound on the truncated character polynomial and no small-b
assumption. They do leave the spatial integral untruncated.

### 5. Existence of a cutoff and arithmetic audit

For each finite b, the tail goes to zero. A simple growth bound
illustrates the distinction between the two comparisons. The
recurrence gives \(r_i(b)\le b/(2(i+1))\), so for \(i\ge b\) each
successive coefficient shrinks by at least a factor two. Since
\(a_i\le1\), summation gives
\(A\le c_0(K+2)^2 2^{\lceil b\rceil-K}\) for \(K\ge\lceil b\rceil\)
with an absolute constant \(c_0\) for the exact tail. Also
\(e^b c(b)\le e^{2b}\). Choosing K of order
\(1+b+\log(p/\epsilon)\) with a sufficiently large constant,
and enough rational digits to make R and the directed roundings
smaller than both the positivity and error margins, suffices for
H1 and H2 at \(0<\epsilon<1\). This statement allows Q to grow.
The finite table uses a fixed Q. YM-R22 already gives logarithmic
degree for \(b=O(\log p)\) by a different polynomial.

The producer encloses \(I_{i+1}(x)/I_1(x)\) for \(x=b,5b\) by
backward recurrence. At order 224 the unknown
\(I_{225}/I_{224}\) lies between zero and \(x/(2\cdot225)\).
All lower Bessel values relative to \(I_{224}\) are affine in this
boundary value. Their quotients have positive denominators and
attain extrema at endpoints. The explicit recurrence for
\(x=u/v>0\) uses integers proportional to \(u^{224-j}I_j(x)\),
with the two choices \(H_{224}=450v,\ H_{225}=0,1\).
It returns \(u^i H_{i+1}/H_1\). At \(N=160\) the successive
ratios of \(d_i^2 a_i(b)\) for \(i\ge N\) are bounded above by
\(((N+2)/(N+1))^2 b/(2(N+2))<1\) for the listed inputs.
The remainder is bounded geometrically. Evaluating the alternating
sum at \(-I\) gives \(1/C\). The independent reader uses positive
Taylor series for the Bessel functions and the exponential, with
directed integer intervals, a geometric remainder and the identity
\(\sum_i d_i^2 a_i=e^b/c\) at the identity element.

For each of the 969 rows the implementations enclosed the four
roundings
\(\lfloor Q a_K\rfloor,\lceil Q A\rceil,\lceil Q B\rceil,
\lceil Q C\rceil\) for the exact inputs. They then used the same
resulting upper rationals to test H0, H1, H2, and the H0 vacuum
estimate. All 969 records and all 51 cutoff selections matched.
The selections compare exact rational bounds. The printed bounds
are rounded up in units of \(10^{-24}\). Three faulty records
dropped a dimension factor, used one endpoint, or missed the
doubled volume. Each was detected. All six predictions held.

### 6. Selected cutoffs

The first four cutoff columns use the same \(1/360\) target.
H0 leaves magnetic weights exact. H1 and H2 describe identical
rational weights at fixed K. The last two columns tighten H2's
absolute cost budget.

| p | Beta | R22 | H0 | H1 | H2 | H2 at \(10^{-6}\) | H2 at \(10^{-10}\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2.04 | 19 | 7 | 11 | 8 | 9 | 12 |
| 6 | 2.27 | 21 | 8 | 12 | 9 | 10 | 12 |
| 8 | 2.37 | 22 | 9 | 13 | 9 | 11 | 13 |
| 16 | 2.60 | 25 | 10 | 14 | 10 | 12 | 14 |
| 32 | 3 | 28 | 11 | 16 | 12 | 14 | 16 |
| 64 | 4 | 35 | 14 | 20 | 14 | 16 | 19 |
| 6 | 2.3898 | — | 8 | 12 | 9 | 11 | 13 |
| 8 | 2.4734 | — | 9 | 13 | 9 | 11 | 13 |
| 2 | 0 | — | 0 | 0 | 0 | 0 | 0 |
| 2 | .352 | — | 2 | 5 | 3 | 4 | 5 |
| 2 | .545 | — | 3 | 6 | 3 | 5 | 6 |
| 2 | .600 | — | 3 | 6 | 4 | 5 | 6 |
| 2 | 1 | — | 4 | 7 | 5 | 6 | 8 |
| 2 | 2.3898 | — | 7 | 10 | 8 | 10 | 12 |
| 16 | 4 | — | 12 | 17 | 13 | 15 | 17 |
| 64 | 6 | — | 17 | 23 | 18 | 20 | 22 |
| 128 | 8 | — | 21 | 28 | 22 | 24 | 27 |

At \(p=6,b=2.3898\) the H2 error bounds at successive K of
8, 9, 10, 11 are below \(0.008500,0.000116,1.861\,10^{-6},
2.846\,10^{-8}\), respectively. For the same K=9 the H0 relative
top-eigenvalue error is below \(3.514\,10^{-6}\). The H0 statement
applies only to the electric cutoff. The statistical exclusion on
this comparison box in YM-N21 concerns the actual cost, a separate
quantity.

Run from `ledger/evidence/YM-R428c/all-spin` with Python 3.10 or
later, assertions enabled, an existing OUT directory and the absolute
path HASHFILE of the committed checksums.

```sh
python3 -I -B bounds.py produce > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B bounds.py verify "$OUT" > "$OUT/verify.log"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

Each row lists p, \(10^4 b\), K, the four input integers above,
and the upward roundings of the relative H0 vacuum bound and
absolute H0, H1, H2 cost bounds. A value of \(-1\) withholds a
comparison. Selection records contain p, \(10^4 b\), the target
denominator and the three first passing caps. The independent
reader was written by Claude Sonnet 5.5 without producer results.
A separate Codex Sol paper review of the sign, conditioning,
finite polynomial and cost accounting steps found no gap.

## Not done / not checked

There is no formal proof or independent end-to-end proof audit
here. The scalar sign argument uses the full Haar integral.
No relative estimate inside each nontrivial flux sector follows.
A sufficient cap does not bound the time or space required for
the remaining contraction, nor the error of a second compression
inside that network. The tests do not evaluate \(\kappa_K\).
For example, (3) at \(1/360\) would make an independently certified
\(\kappa_K\le7/360\) sufficient for \(1/45\) at that one regulator.
No such large-box value has been established here. Neither the
physical sequence required by YM-R56 nor a continuum mass gap
follows from the regulator estimate.
