# YM-R502. Exact SU(2) Wilson circle control for the full-period filter

Test the R500 identity and degree-six positive certificate. This is the genuine Euclidean Wilson action in 1+1 dimensions
on a periodic spatial circle. Use lattice time step \(a=1\), no blocked
time in the multiplication mark (\(\sigma=0\)), and two positive pads
of length two. Use \(L=2,4\) spatial links, \(\beta=1,4,8\), and residual
period \(N=8,256,2048\), with native thermal period \(P=N+4\).
No Monte Carlo sampling is needed.

## Transfer, mark, and shell truth

Normalize the one-link heat operator for the Wilson plaquette weight
\(\exp(\beta\operatorname{tr}U/2)\) by its constant eigenvalue. The
normalized scalar on the matrix coefficients of the representation
of dimension \(k+1\) is \(I_{k+1}(\beta)/I_1(\beta)\). This follows by
integrating the character against the central density and dividing by
the representation dimension. On the spatial circle the physical
Hilbert space consists of class functions of its holonomy, with one
orthonormal character \(\chi_k\) per representation. Gauge averaging
gives the character components with identical representation on all
\(L\) links, so the normalized one-step transfer is
\(x_k=[I_{k+1}(\beta)/I_1(\beta)]^L\). The physical trace is
\(Z(P)=\sum_k x_k^P\). The bounded self-adjoint multiplication mark
\(A=\chi_1\) has one unit on each of the first upper and lower diagonals
because \(\chi_1\chi_k=\chi_{k+1}+\chi_{k-1}\), with \(\chi_{-1}=0\).

The strict Turán inequality for positive integer orders follows by
writing \(I_p I_q\) as Fourier coefficients on two circles and pulling
the integral back under the twofold torus homomorphism
\((v,w)\mapsto(v+w,v-w)\). Integration over \(v\) shows that
\(I_n^2-I_{n-1}I_{n+1}\) is the integral in \(w\) with normalized
measure of \(I_{2n}(2\beta\cos w)(1-\cos(2w))\), positive at
\(\beta>0\). Also \(I_0>I_1\) by the positive one-variable integral.
Thus \(r_k=x_{k+1}/x_k\) strictly decreases in \(k\), the physical
spectrum has lowest excitation \(\omega_0=-\log r_0=L\log(I_1/I_2)\),
and the folded measure for this mark has increasing gaps
\(\omega_k=-\log r_k\). At those gaps its masses are
\[
 \rho_k=\frac{2x_k^{N+2}x_{k+1}^{2}}{Z(P)}.
\]
Use the empty shell \([\omega_0/4,\omega_0/2]\) with
\(M_0=3\omega_0/4\) and the occupied shell
\([7\omega_0/8,9\omega_0/8]\) with \(M_0=5\omega_0/4\).
Check \(\omega_1>9\omega_0/8\) by directed arithmetic before assigning
the latter shell exactly the mass \(\rho_0\).
The shells are calibration intervals around the known transfer spectrum.

## Two numerical paths and omitted labels

Keep labels \(0,\ldots,K\), with \(K=12,24\) for each cell.
The Euclidean path forms the two ordered traces
\(Z(P)^{-1}\operatorname{Tr}(T^{2+j}A T^{2+N-j}A^*)\)
and its adjoint-mark counterpart at every \(j=0,\ldots,N-1\).
Apply the literal cosine DFT to their sum. The second path uses
folded masses and evaluates the kernel through
\[
 S_m=\sum_{k\ge0}\rho_k
  \frac{(1-r_k^N)(1-r_k^2)}{(1-r_k)^2+r_k k_m^2},
 \qquad k_m^2=2(1-\cos(2\pi m/N)).
\]
It does not reuse time readings. Compare at modes \(1,2,4\) for \(N=8\).
For \(N=256\) use anchor 16 and nodes 20,22. For \(N=2048\) use
anchor 32 with nodes 40,45 (degree 2), 40,42,43,45 (degree 4),
and 40,41,42,43,44,45 (degree 6). Use \(\eta=1\) and check all
relative frequency nodes \(t_i\) lie in \([1/2,1]\) and are strictly
ordered. For both shells compare the partial fraction combination of
the Euclidean DFT readings to the direct positive spectral sum of
\(p(z)/Q(z)\) with its anchor weight, dividing both by the registered
\(w_*\) in R500 equation (2). At \(N=8\), also reseal \(C(0)\) with
the left pad shortened from two steps to one, and separately with
the denominator replaced by \(Z(N)\). Keep the numerator fixed for the denominator mutant.

For all \(k\ge K\),
\(r_k\le q=[\beta/(2(K+2))]^L<1\) by the positive Bessel series
termwise ratio. Put \(D=x_K^P/(1-q^P)\). The error in the truncated
native denominator lies in \([0,Dq^P]\). The omitted ordered trace
numerator at any time is in \([0,4D]\), since each omitted
neighbor contributes no more than \(x_k^P\) in each orientation.
The omitted normalized folded mass is at most \(2D\), using
\(Z(P)\ge1\). Use \(4ND\) as a conservative omitted Fourier allowance
after dividing the retained contributions by the full denominator
enclosure. For the direct folded kernel, positivity permits the
one-sided version of this allowance. In the direct positive
certificate use the sharper separate allowance
\(2D(1+1/\kappa)p(1)/w_*\), since \(Q\ge1\), \(p(z)\le p(1)\), and
the anchor weight is bounded by \(1+1/\kappa\). For the two \(N=8\)
mutants, use the numerator's actual total exponent in the same
geometric bound and use the actual denominator's period. These
a priori allowances apply separately to each numerical path.

The primary uses directed fixed-point integer arithmetic at scale
\(10^{112}\). Bound each Bessel value by its positive series with terms
0 through 159 and the next term times a geometric upper bound on the
tail. For cosine use the Taylor polynomial through degree 178 and a
directed remainder on the folded argument in \([0,\pi]\).
Enclose \(\pi\) using 100 terms in both alternating arctangent series
of Machin's formula. For \(\log r\), scale \(r\) by a power of two
into \([1/2,1]\), and use 145 terms of the atanh series with
a geometric majorant for the tail, also computing \(\log 2\)
from \(2\operatorname{atanh}(1/3)\). Use directed square roots for
the dyadic powers of \(r_0\) at shell endpoints.
All printed primary interval endpoints are directed decimal bounds.

## Decision rules before comparison

- The outward intervals for the two Fourier readings intersect at
  every registered mode and at both label cutoffs. Each interval has
  width at most \(10^{-80}\). The \(K=12\) and \(K=24\) intervals also
  intersect within each numerical path.
- The two outward certificate intervals intersect for every shell and
  registered degree, with widths at most \(10^{-55}\), at both cutoffs.
  The same-path intervals for the two cutoffs intersect. The lower
  endpoint of the direct positive certificate on each occupied shell
  exceeds the upper endpoint of the true mass \(\rho_0\).
- All \(N=8\) pad and denominator mutants are separated from the
  native \(C(0)\) interval. Both cutoffs establish the shell truth
  and the lowest physical excitation independently of the filter.
- Predict that the upper bound at \(N=2048\), degree six, for the
  empty shell is at most \(0.10\) times the lower endpoint of
  \(\rho_0\) in all six \((L,\beta)\) cells. Keep any failed bound
  or numerical gate visible.

Primary output enclosures use `LO HI` decimal pairs. The record prefixes
are `GAP L BETA N K` (lowest and next gap and then \(\rho_0\)),
`TAIL L BETA N K` (denominator tail upper endpoint, normalized
Fourier allowance upper endpoint), `FOURIER L BETA N K MODE`
(Euclidean and folded), `FILTER L BETA N K SHELL DEGREE`
(Euclidean and direct positive), `AMP L BETA N K SHELL DEGREE`
(the per-Fourier-reading absolute error amplification
\(w_*^{-1}\sum_i|c_i|\)), and `MUTANT L BETA N K`
(native, one-pad and denominator controls). Run only after the
design and exact build freeze, on one niced desktop CPU with a
fresh coordinate claim. No desktop GPU, laptop, or Mac mini time
is required for the primary. A separate family can verify the
ordinary-transfer and spectral reductions before program reliance.

This packet checks a time-frequency filter and its conditioning in
an exactly solvable Wilson model. The measured spacings are those
of the finite spatial circle in 1+1 dimensions.
