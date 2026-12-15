# YM-R428c B. Complete O(3) multiplets at temporal bond dimensions up to 96

## Result

The proposed local power filter lost more squared spectral mass in
**all 180** matched comparisons beyond width two. At \(\beta=2\),
degree four and \(D=96\), the filtered magnitude gap went from
0.03165 at width 32 to 0.01769 at width 64. The retained fractions
were \(1.4081\,10^{-5}\) and \(9.1684\,10^{-13}\).
The lower gap diagnostic was zero at both widths. The unfiltered basis
also failed at large width. No coupling passed the registered screen.

The earlier direct width-four quadrature z rate at \(\beta=2\)
was 0.17030. Changing width three to four shifted it by 29.62%,
changing the angular quadrature at width four by 16.49%.
The present filtered width-four rate is 0.17100. Agreement at that
width supplies no evidence for large-volume scaling.

## Labels

**Reproduced** for the matched raw-data reductions and small controls.
The contractions use floating-point arithmetic in finite harmonic
models. **Conjectured** under the program convention for the analytic
compression argument. **Inconclusive** for the untruncated O(3) gap,
any continuum limit and the SU(2) program.

## Evidence

The design at `6c21ed78` precedes the implementation at
`5dd1c94a`. The two reductions and the mutation check are at
`94cd7b7e`. Each 216-record sweep uses six couplings, three
caps, two filters and six widths. One device used degree three, the
other degree four. A six-record architectural repeat used the same
degree, cap, beta and filter.

### Normalization and the test

Both axes use the same harmonic truncation of
\(\exp(\beta u)/i_0(\beta)\) in probability area measure. The leaf
dimension is \(d=(\ell+1)^2\). Real Legendre harmonics are integrated
by 10 polar nodes and 20 azimuths. This integrates the local four-leg
tensor exactly in exact arithmetic through the tested degrees. The
azimuthal zero mode leaves an ordinary polynomial of degree at most
16. Truncating the action is a different source of error.

Let \(A_{lk}\) have two temporal indices and set
\(B_{lr}=\sum_k A_{lk}\otimes A_{kr}\).
A pair on a ring has transfer \(K=\sum_l B_{ll}\). The unfiltered
basis uses \(G=\sum_{lr} B_{lr}B_{lr}^T\), and the filtered basis
uses \(KGK\). The multiplicity matrices are obtained using one
magnetic index in each total angular momentum J and inversion parity.
The selected column space includes the leading scalar and polar
vector. A discrete optimization fills the remaining rank with whole
multiplets of dimension \(2J+1\) by maximizing summed eigenweight.
The device contracts each open pair with the **same** orthonormal U
on its two time faces. It streams the internal spatial bond, avoiding
the full array of open pairs. The time stride is always one.

In exact arithmetic the resulting operator is \(C_L=V^*T_LV\), where
V is the tensor product of the two spatial trees, including all earlier
isometries. This follows inductively because spatial contraction
commutes with multiplying the external temporal indices by the two
copies of the isometry. The scale of a merged pair is the product
of its incoming scales times the extracted Frobenius normalization.
At the measured ring there are two equal blocks. Its rank budget is
\(D^2\), not D. The filter changes the Gram matrix used to choose U.
It is not the global operation \(T_L^j E\) tested in R428c A.

Set \(S=\operatorname{Tr}T_L^2=\operatorname{Tr}T_2^L\) by torus
rotation, \(R=\operatorname{Tr}C_L^2\),
\(r_i=s_i(C_L)/\sqrt S\), and \(\delta=1-R/S\), using all
singular values with multiplicities. Self-adjointness suffices.
The uncompressed squared singular values divided by S are at least
\(r_i^2\), by singular-value contraction under two isometries.
Their excesses sum to \(\delta\) with zero padding. Hence
\[
 \max\{0,\log(r_0/\sqrt{r_1^2+\delta})\}
 \le g_{\rm full}\le
 \log(\sqrt{r_0^2+\delta}/r_1).
\]
The corresponding purity lies between \(\sum_i r_i^4\) and
\(\min(1,\sum_i r_i^4+2r_0^2\delta+\delta^2)\).
The compressed ratio \(g=\log(r_0/r_1)\) cannot by itself control
\(g_{\rm full}\). The formulas are exact for the specified operator
and true isometries. This implementation reports numerical diagnostics
of those inequalities without rounding enclosures. For degree three
at \(\beta=2\) the link minimum is approximately -0.007519.
Use a magnitude rate there. The degree-four minimum at the same
coupling is about 0.089775.

### Matched observations

The following table uses degree four, \(D=96,\beta=2\), with the
common constant removed from each link as above. Natural logarithms
give both absolute second moments without cancellation.

| L | Filter j | log full S | log retained R | R/S | g | Lower | Upper |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | both | 3.68276 | 3.68276 | 1 | 0.32283 | 0.32283 | 0.32283 |
| 4 | 0 | 5.34680 | 5.33262 | 0.985923 | 0.17067 | 0.08627 | 0.23209 |
| 4 | 1 | 5.34680 | 5.33023 | 0.983567 | 0.17100 | 0.07362 | 0.24207 |
| 32 | 0 | 37.38239 | 26.96853 | 3.00135e-5 | 0.04259 | 0 | 8.20 |
| 32 | 1 | 37.38239 | 26.21172 | 1.40812e-5 | 0.03165 | 0 | 8.46 |
| 64 | 0 | 74.76459 | 48.55827 | 4.15663e-12 | 0.03776 | 0 | 16.5 |
| 64 | 1 | 74.76459 | 47.04674 | 9.16839e-13 | 0.01769 | 0 | 17.1 |

For the degree-four filtered basis at D=96 the table below uses
the finer estimate as denominator for the width change. The D and
degree columns give the larger relative rate change over widths
32 and 64, with D=96 and degree four as references.

| Beta | g at 32 | g at 64 | R/S at 32 | R/S at 64 | Width | D 64 to 96 | Degree 3 to 4 | Last positive lower width |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.6 | 1.24971 | 1.25372 | 0.2271 | 0.01182 | 0.32% | 0.16% | <0.001% | 8 |
| 1.2 | 0.31023 | 0.30872 | 8.12e-4 | 7.66e-9 | 0.49% | 4.35% | 0.035% | 4 |
| 1.4 | 0.11290 | 0.08374 | 1.59e-4 | 1.52e-10 | 34.82% | 15.97% | 0.0083% | 4 |
| 1.5 | 0.07181 | 0.04204 | 8.51e-5 | 3.83e-11 | 70.84% | 10.54% | 0.0067% | 4 |
| 1.6 | 0.05394 | 0.03070 | 5.08e-5 | 1.27e-11 | 75.67% | 6.06% | 0.0185% | 4 |
| 2.0 | 0.03165 | 0.01769 | 1.41e-5 | 9.17e-13 | 78.90% | 15.34% | 0.0090% | 4 |

B1 passed. At \(\beta=1.4,\ell=3,D=96,L=4,j=1\) the rate 0.310378
differs by 0.0277% from 0.310292 at the prior quadrature.
B2 passed on the large lost fraction. B3 failed. At
\(\beta=1.4,\ell=4,D=64,L=4\), filtering reduced R/S from
0.98970 to 0.98466. B4 passed, with last positive width four.
At each degree and each of the five widths above two, j=1 improved
the retained fraction in zero of eighteen comparisons. This is a
comparison of equal rank with different selection steps. It measures
total squared weight and says nothing by itself about the accuracy
of an individual vacuum vector.

### Numerical checks and replay

In all 432 records the largest magnitude belonged to a scalar of
positive parity and the next to a polar triplet. The implementation
enforces full angular multiplets. Triplet equality is thus structural.
The direct starts in R428 are a separate rotation check. The largest
reported symmetry, norm or isometry diagnostic was below
\(4.4\,10^{-13}\). Both devices passed the explicit dense CPU tests
of K, G, and the projected tensor within \(1.8\,10^{-15}\), and
the small complete width-four spectrum within \(8\,10^{-16}\).
Both detected a missing channel and a broken multiplet.

The 30 previous degree-three width-two comparisons differed by less
than \(10^{-14}\). The full T at widths four and above was not
diagonalized in the sweep. For each fixed degree, beta and width
the maximum of the six restored squared spectra at each ordered
position must fit inside the common full mass. The largest excess
was \(4.45\,10^{-16}\) or less. The intersections with all six
loss intervals were consistent. This checks a necessary condition.
It is not an independent computation of the full width-four spectrum.

At the repeated degree-three D=32 beta=1.4 filtered cell, the absolute
differences in g and loss from the primary reader were as follows.

| L | Difference in g | Difference in loss |
|---:|---:|---:|
| 2 | 0 | 0 |
| 4 | 2.11e-15 | 1.25e-15 |
| 8 | 4.16e-16 | 0 |
| 16 | 9.16e-16 | 0 |
| 32 | 1.48e-15 | 0 |
| 64 | 4.72e-16 | 0 |

The independent Claude Sonnet 5.5 reader, written without producer
answers, agreed within \(5.1\,10^{-13}\) on all six reduced fields.
It checks the parity dimensions without assuming any fixed parity
fraction. Both readers rejected the missing row, incorrect
multiplicity and inflated scale. At tiny retained fractions, use
log R minus log S to resolve differences hidden by rounding in loss.

Peak host RSS was below 1.4 GiB on either device. With \(d=25,s=96\)
the pair routine's largest explicit CUDA buffers total
\(8(2s^4+5d^2s^2)\) bytes, under 1.5 GiB excluding library overhead.
A monitor sample is not a peak device measurement. The GPU firmware,
display driver and library overhead were not bounded by the allocator.

From `ledger/evidence/YM-R428c/gpu`, choose an existing OUT on
each machine, with the matching device visible. The runs used CUDA
12.6 and 13 and single-threaded BLAS. PRIOR holds the earlier
R428 hot.csv and gaps.csv. After collection use the same OUT for
both raw files. HASHFILE denotes the absolute path to results.sha256.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nvcc -O3 -arch=sm_86 -std=c++17 -shared -Xcompiler -fPIC contract.cu -lcublas -o "$OUT/contract.so"
python3 -B run_gpu.py "$OUT/contract.so" control
# Set DEGREE=3 on the 3070 and DEGREE=4 on the 3060.
python3 -B run_gpu.py "$OUT/contract.so" scan --ell "$DEGREE" > "$OUT/ell$DEGREE.jsonl"
# On the 3060 only
python3 -B run_gpu.py "$OUT/contract.so" repeat > "$OUT/repeat.jsonl"
# On the reduction host
python3 -I -B verify.py "$OUT" "$PRIOR" > "$OUT/verify.log"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

The acquired files concatenate separate cap runs in 32,64,96 order.
Checksums identify these exact archived records. Different numerical
libraries can change low bits or a choice among nearly tied
multiplets. The numeric gates above apply to new runs.

## Not done / not checked

The full-action harmonic approximation and floating-point rounding
are unbounded by the reported intervals. No physical large-volume
extrapolation, fit to asymptotic freedom, certification of an
infinite-dimensional gap, or transfer of O(3) numbers to gauge theory
is supported. A useful follow-up would distinguish an unavoidable rank
limit from the failure of a particular basis.
