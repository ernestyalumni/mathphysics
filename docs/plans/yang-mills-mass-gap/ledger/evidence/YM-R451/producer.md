# Running the R451 even-flow producer

Use Python 3.10 or later. Freeze both readers and the reducer, then record the low-priority CPU claim according to design.md. From this directory write the rows to an external output directory.

```sh
python3 -I -B electric.py > "$OUTPUT/r451-electric.rows" 2> "$OUTPUT/r451-electric-times.txt"
```

The file contains 39 rows. At each electric denominator \(q\) it contains the all-sector squared trace and the neutral vector moments through degree 11. The producer does not read any prior R435 partition result. The reduction checks the \(q=2\) trace against the existing matched R435 integer.

## Normalization and operator placement

With probability counting measure, the normalized temporal Fourier ratio is \((1-v)/(1+v)=1/q\), where \(v\) is the negative plaquette weight. The factor \(q^{24}\) gives \(d_x=q^{24-|x|}\). The spatial weight per face is \((3+\chi_{\partial P})/4\), so \(M\) contains the other factor \(4^{24}\). Both factors apply to the full \(K\), hence a trace of its square carries the square of their product. In a fixed charge sector the exact trace is \(\langle d,m^2*d\rangle\), with the square on \(m\) taken pointwise. Parseval gives the sum of \(\widehat{m^2}(h)\widehat d(h)^2\) divided by the neutral chart size.

All diagonal entries of \(D\) are positive. The transfer satisfies \(K=D^{1/2}(MD)D^{-1/2}\). The coordinate factors cancel on both ends of \(e_0\), since \(D e_0=d_0 e_0\). Thus the value emitted at degree \(\ell\) is the zeroth coefficient of the electric Krylov vector \((MD)^\ell e_0\). In particular the first **full** vector has coefficient \(d_0m_u\) at mask \(u\). Moving \(D\) after \(M\) in this asymmetric representation would give \(d_um_u\). The reader checks the first vector and the direct scalar value \(d_0\sum_u d_um_u^2\) at degree two.

In gauge-quotient positions with probability counting measure, the unit character \(e_0\) becomes the constant function one. If the quotient has order \(H\), write the temporal convolution kernel as \(d(x-y)=\sum_\chi d_\chi\chi(x-y)\). Its action uses the average over \(y\), or equivalently matrix entries \(d(x-y)/H\) on unscaled position arrays. The same moments are the mean of \((M_{\rm pos}D_{\rm pos})^\ell 1\). The all-sector trace is \(H^{-2}\sum_{x,y}M_{\rm pos}(x)M_{\rm pos}(y)d(x-y)^2\). These identities explain the placement and normalization for comparison to the independent position reader.
