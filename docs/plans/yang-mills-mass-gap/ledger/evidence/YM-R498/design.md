# YM-R498. Preregister an exact synthetic precision check

Use a positive energy-difference measure \(\nu\) and the moment family
\(m_j=\int z^{j-n}\,d\nu\), with \(j=0,\ldots,2n\).
Here \(z=\exp(-\Delta)\) in rescaled energy units. The physical reading
at the reference separation is \(m_n\). The polynomial acts on the
tilted measure \(z^{-n}\nu\).

## Fixtures and upper bound

For \(n=4,8,16,32,64,128\), set
\(D=2n+1,\; z_g=1-2/n,\; r=1-1/n,\; s=1-1/(2n)\).
The unshifted energy \(X\) has Gamma distribution with shape 8 and
rate \(D\). Denote \(z=e^{-X}\). Its moments are
\[
m_j^{\rm unshifted}=\left(\frac{D}{D+j-n}\right)^8.
\]
Shift the energy by \(-\log z_g>0\) in the second fixture, so
\(m_j^{\rm shifted}=z_g^{j-n}m_j^{\rm unshifted}\).
For a third fixture add a point mass \(\varepsilon=2^{-40}\) at \(z_*=3/2\)
to the shifted measure \(\nu\), adding \(\varepsilon z_*^{j-n}\) to its moments.
All three are finite positive measures. The second and third fixtures have
zero true mass in \([r,s]\). The third also has a negative energy difference.

Use the Chebyshev polynomial of the first kind and write
\[
p_n(z)=s^n\frac{T_n(2z/z_g-1)^2}{T_n(2r/z_g-1)^2}.
\]
Since the square is nonnegative and \(p_n\ge z^n\) on \([r,s]\),
\(\mathcal U(m)=\sum_{j=0}^{2n}[z^j]p_n(z)\,m_j\) bounds the true
shell mass from above. Compare the exact \(\mathcal U\) on each fixture
with the independent interval upper endpoint
\(\mathcal U+\eta L_n\) for \(\eta=2^{-128},2^{-256},2^{-512}\)
and \(L_n=\sum_j |[z^j]p_n|\). Report the smallest nonnegative integer
\(b\) such that \(2^{-b} L_n\le10^{-3}\). Report the thermal point's
separate contribution and the shifted support ceiling
\(s^nm_0^{\rm shifted}/T_n(2r/z_g-1)^2\).

Use \(\Pr(X\le x)=1-e^{-Dx}\sum_{k=0}^7(Dx)^k/k!\) to enclose the
true unshifted shell mass. At \(x=-\log v\) the exponential is exactly
\(v^D\) for rational \(v=r,s\). The primary logarithm enclosure uses
96 terms of the atanh series with positive geometric tail. The second
reducer uses 192 terms of the series around \(v=1\) with its own positive
tail. Require the resulting intervals to overlap, each to have width
less than \(2^{-256}\), each to certify positive shell mass, and the
primary central upper bound to exceed both interval upper endpoints.
Report the interval intersection with outward decimal rounding for display.

## Exact reduction and predictions

Primary coefficients use polynomial recurrence. The second reducer
generates them using the explicit binomial expansion of
\(T_n(1+2w)\) at \(w=-z/z_g\), with an overall factor \((-1)^n\).
For integration the primary uses rational arithmetic term by term.
The second reducer uses an integer common denominator for the moments.
In both, test coefficient alternation and
\[
L_n=s^n\frac{T_n(1+2/z_g)^2}{T_n(2r/z_g-1)^2}.
\]
Require exact agreement for every common rational field, including all
reported precision endpoints and the thermal contribution. Check that
the shifted upper bound is nonnegative and no greater than the support
ceiling. Check that shifted-plus-thermal equals shifted plus the atom's
separate contribution, and that \(\mathcal U\) for each fixture is nonnegative.

Predict that the clean shifted central upper bound is below \(10^{-2}\)
at all six degrees, and that the unshifted central upper bound exceeds 1
at degree 128. Predict that the thermal contribution alone exceeds 1
at degrees 64 and 128. Predict that interval errors alone exceed 1
at degree 32 with 128 bits, 64 with 256 bits, and 128 with 512 bits.
Keep failed predictions. A bound above 1 in a unit-mass fixture is
uninformative, even if it is a valid upper certificate.

Use a single niced desktop CPU once the sources and comparator are
committed. Preserve the ordinary exact outputs and the comparison
separately from git, then report the compact results with source pins.
The two initial reductions are distinct arithmetic methods produced
by one model family. A separately written model-family check is
needed for program reliance. This experiment uses synthetic spectra
and tests the precision of these certificate evaluations.
