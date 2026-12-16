# YM-R534. Preregister a Laurent-inverse pilot for the signed flat coefficient

Use the exactly flat factor-two constrained determinant of R531,
the R483 finite-range curl, and the R490 soft external jet.
The benchmark quantity is the transverse Maxwell coefficient at
\(q\hat e_0\) for a coarse link in direction 1. If \(u=e^{iq}-1\),
the exact integrated linear coefficient vanishes by reflection,
so the coefficient of \(q^2\) is the negative integrated \(u^2\)
coefficient. A candidate approximation may have a small odd jet.

## 1. Candidate construction and residual gate

The four-dimensional curl on one parity cell has 45 free link types.
Build its integer Laurent matrices \(D_r\) by expanding
\(C_f(p)^*C_f(p)\), using the integer cell offsets in R490.
Generate a candidate inverse on the cubic \(8^4\) torus:
invert the real-momentum complex matrices by a one-thread numerical
linear algebra routine and use the normalized forward discrete Fourier
transform to get coefficients of \(e^{ip\cdot r}\).
Round real, transpose-symmetrized coefficients to the nearest
\(2^{-44}\). Retain the two candidate supports \(|r|_1\le2,3\).
Numerical inverse and transform errors are absorbed by the residual
certificate. They do not enter the proof as estimates.

For dyadic \(P\), compute \(E=I-DP\) as integer Laurent convolution
with common denominator \(2^{44}\). Verify the exact residual
independently. The interchangeable receipt format is a JSON object
`{dim,bits,D,P}`, with lists of
`[r0,r1,r2,r3,row,column,integer]`. Use zero-based matrix indices.
The entries of D are unscaled integers. The entries of P have the
common denominator \(2^{\text{bits}}\). Write one receipt per support.

The norm \(\|\cdot\|_{\mathcal W}\) is the maximum of the summed
absolute Laurent row and column sums. Any componentwise
integer accumulation needs checked bounds for its integer range,
or arbitrary integer arithmetic. Form the three coefficients
\(E_j\), \(j=0,1,2\), of the external shift \(p\mapsto p+q\)
using the factor \(\binom{r_0}{j}\). Record their exact norm
numerators and require independent agreement. The stop/go condition
is \(r_0=\|E_0\|_{\mathcal W}<1\). Predict that the radius-three
candidate satisfies it. A gate failure is a valid result and
cannot be used for a sign comparison.

The registered continuation, if needed and resources allow, is a
single \(12^4\) candidate production retaining radii four and five,
with the same dyadic precision and criteria. Run this only if neither
radius from the \(8^4\) pilot gives a signed enclosure. Memory work
must be batched to stay below 1.5 GiB in the continuation.
Use one niced desktop CPU, one linear algebra thread, and the
fresh machine claims required before each stage.

## 2. Exact sign comparison when the residual gate passes

Extract the first three external harmonic coefficients exactly
by solving at \(p=0\) with the integer flat matrix and the
power series in \(u\). Verify the exact stationarity equation
through degree two and reproduce the R490a dimension-two
classical and disk jet control. Use the longitudinal, transverse
and phase terms of R490, with all external shifts reversed
in the formal adjoint. This produces finite Laurent polynomials
\(Z_j=\frac12 Z^\parallel_j+Z^\perp_j\),
\(M_j\), and \(N_j=M_j^\sharp\) with the full formal adjoint
convention. Compute the signed coefficient of the test operator
\(P\) by replacing \(G\) and \(G^+(u)\) with \(P\) and its exact
shifted polynomial. Integrate exactly by taking the zero Laurent
coefficient. In the phase term multiply the two local stencil
factors first and pair opposite offsets.

Write \(p_j=\|[u^j]P^+\|_{\mathcal W}\) and
\(r_j=\|[u^j]E^+\|_{\mathcal W}\). On a passing gate set
\[
 \begin{split}
 b_0&=r_0/(1-r_0),\\
 b_1&=r_1/(1-r_0)^2,\qquad
 b_2=r_2/(1-r_0)^2+r_1^2/(1-r_0)^3,\qquad
 e_j=\sum_{i=0}^j p_i b_{j-i}.
 \end{split}
\]
These bound the coefficients of
\(G^+-P^+=P^+[(I-E^+)^{-1}-I]\) by the inverse recursion
around \(u=0\). The unshifted inverse norm is at most
\(g_0=p_0/(1-r_0)\) and its approximation error at most \(e_0\).
For \(a_j=\|M_j\|_{\mathcal W}\), \(h_j=\|N_j\|_{\mathcal W}\)
and \(z_2=\|Z_2\|_{\mathcal W}\), use the rigorous total radius
\[
 45\left[
 e_0 z_2+\sum_{i+j+k=2}(e_i g_0+p_i e_0)a_j h_k
 \right].
\]
A direct product telescope with a trace bound of 45 proves
this radius. For a successful sign certificate, its exact sum
with the approximate Maxwell coefficient must be strictly
negative. Predict that the approximate coefficient is negative
when the gate passes. Record a signed interval or preserve the
specific failed gate without altering the fixture after output.

Freeze all sources used for each stage before its measurements.
A same-family independent verifier may support the exploratory
receipt, and a cross-family source review is needed for program
reliance. The exact sign comparison concerns only the one-step
flat coefficient in this prescribed normalization.
