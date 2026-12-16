# YM-R526a. Dyadic Maxwell digit laws in finite periodic boxes

Test the Gaussian Maxwell control of R526 at 4a2666d4.
Use \(N=4L\), \(\beta=1\), and square loops of side \(L\) in the
first two axes. Average the real loop angles over the transverse
\(L\times L\) offsets. In each transverse axis the \(\log_2 L\)
bits are independent Bernoulli choices with the same \(p\).
The registered laws and the collision growth factors are

| Output label | \(p\) | \(u=2[p^2+(1-p)^2]^2\) |
| --- | ---: | ---: |
| line | \(0\) | \(2\) |
| bias | \(1/8\) | \(625/512\) |
| critical | \((1-\sqrt{\sqrt2-1})/2\) | \(1\) |
| mild | \(1/4\) | \(25/32\) |
| uniform | \(1/2\) | \(1/2\) |

The algebraic definition of \(p\) at the threshold is exact.
The producers evaluate the finite sums at rounded working
precision, with separate checks for numerical agreement.

## Two numerical paths

The primary preserves R496's folded positive planar reduction.
For \(A(m)=4\sin^2(\pi m/N)\), \(B(m)=|1-e^{2\pi iLm/N}|^2\),
and \(D(m)=|\sum_{n=0}^{L-1}e^{2\pi i m n/N}|^2\),
the numerator is \(D(m_0)B(m_1)+B(m_0)D(m_1)\).
Weight the two transverse axes by
\[
 W_p(m)=\prod_{j=0}^{\log_2 L-1}
              |(1-p)+p e^{2\pi i m2^j/N}|^2 .
\]
As always the all-zero mode contributes zero. The planar and
transverse reflection multiplicities supply the other half of
each one-axis frequency interval. Each CUDA block reduces all
five weighted columns, using compensated FP64 thread summation
and a fixed binary reduction. Normalize by \(N^4\).

The alternate CPU path constructs the probability mass of each
one-axis offset from its explicit bits, forms its direct DFT,
and computes the positive heat integral
\[
 2\int_0^\infty A_L(t)B_L(t)C_{L,p}(t)^2\,dt .
\]
Here \(A_L=N^{-1}\sum_m D(m)e^{-tA(m)}\),
\(B_L=N^{-1}\sum_m B(m)e^{-tA(m)}\), and
\(C_{L,p}=N^{-1}\sum_m|\widehat\mu_p(m)|^2 e^{-tA(m)}\),
with the full \(N\) frequencies and the direct
finite-window sum for \(D\). The CPU route neither folds the
Maxwell denominator nor uses the digit-character product.

Integrate over \(t\in[2^{-50},64/A(1)]\), partitioning into
intervals \([a,a+h]\) with \(h\le a/4\), using positive 16- and
24-point Gauss–Legendre rules in \(t\). The omitted tails are
at most \(4L2^{-50}\) and \(4L e^{-64}/A(1)\), since the heat
integrand is a positive exponential mixture of mass at
most \(4L\) and \(B_L\) has no zero mode. For an \(n\)-point
rule the Taylor polynomial through degree \(2n-1\) for each
mixture term is integrated exactly. Its uniform interval
remainder is bounded by \((h/a)^{2n}\) times the mixture mass,
using \(m!\ge(m/e)^m\) to maximize
\(e^{-sa}(sh)^m/m!\). The positive quadrature weights then
bound the total quadrature truncation by
\(8L(64/A(1))4^{-2n}\). Finite CPU DFT and quadrature use
long double. The analytical tail and exact-arithmetic quadrature
bounds are separate from floating-point error.

For \(p=0\) the characteristic factor is identically one.
For \(p=1/2\), \(W_p=D/L^2\). Permuting the four axes in the
resulting mode sum proves exactly
\[
 V_{\rm uniform}=\tfrac12(1-L^4/N^4)=255/512 .
\]
The \(p=0\) floating references from R496 at \(L=4,8,16,32,64\)
are \(3.25927983163652,\ 7.16565361954033,\ 15.1131914221047,\
31.1476585350938,\ 63.3568022441910\).

## Stages and decisions

Use L4 and L8 as the pilot, L16 and L32 as the core,
and L64 as the held-out case. Both desktop and laptop RTX
must run the same sealed primary source. The CPU check uses
one niced desktop core. Execute the pilot before the core,
and open the held-out outputs only after the pilot and core
pass the numerical agreement and endpoint checks. Run each stage
only after a fresh resource snapshot and claim. All rows use
ordered \(L\), then the law order in the table.

- Each CUDA row is `DIGIT L N LAW V`. The CPU row is
  `HEAT L N LAW V16 V24 BOUND16 BOUND24`, with its own
  16/24 rule values and mathematical tail-plus-truncation
  bounds. Reject missing rows, repeated keys, malformed
  fields, and nonpositive or nonfinite values.
- The two CUDA values agree within \(3\cdot10^{-12}(1+|V_{24}|)\).
  The independent CPU rule values agree within
  \(2\cdot10^{-10}+3\cdot10^{-12}|V_{24}|\), and each CUDA value
  agrees with \(V_{24}\) to the same tolerance. The mathematical
  heat-integral error bound of each rule must be below \(10^{-11}\).
  Check \(p=0\) against the archived R496 values to
  \(2\cdot10^{-8}\), and \(p=1/2\) against \(255/512\) to
  \(5\cdot10^{-12}\).
- Predict a strict variance decrease across the five ordered
  \(p\)'s at every size. For each law let
  \(S_k(u)=\sum_{j=0}^k u^j\). Predict that the maximal
  \(V_{L,p}/S_{\log_2L}(u)\) across the five sizes is at most
  twice its minimum.
- The late dyadic ratios \(V_{2L,p}/V_{L,p}\), at \(L=16,32\),
  should strictly decrease across the five laws.
  The outer intervals for line, bias, critical, and mild are
  \([2,2.20]\), \([1.05,1.60]\), \([1.03,1.45]\), and
  \([0.99,1.30]\), respectively. The uniform ratio is one
  up to \(2\cdot10^{-11}\).
- For an additional slope forecast, put
  \(\Delta_{L,p}=V_{2L,p}-V_{L,p}\).
  For the four nonuniform laws require both \(\Delta_{16,p}\)
  and \(\Delta_{32,p}\) positive and compare
  \(\Delta_{32,p}/\Delta_{16,p}\) to \(u\), with absolute
  margin 0.33. Predict this increment ratio above one
  for line and bias and below one for mild. These finite-size
  forecasts are separate from the asymptotic comparability in R526.
  Preserve failed forecasts without changing the numerical gates.

This is a deterministic computation in noncompact Gaussian
Maxwell theory. It checks the Fourier realization of the digit
weights and the finite-size crossover. The R526 argument supplies
the sharp asymptotic threshold.
