# YM-R514. Preregister marked-word errors on the open Wilson square

Use the existing R79 open spatial-square class-character transfer.
The orthonormal class labels are \(i=1,2,\dots\), and
\(D_i=(I_i(t)/I_1(t))^4\). Multiplication by \(x=\cos\theta\)
is the bounded mark \(O=\chi_2/2\) of norm at most one. Its
character matrix has \(1/2\) on the two nearest off-diagonals,
with the half-line boundary at \(i=1\). Set \(V=e^{s(1+x)}\)
and \(H=V^{1/2}=e^{(s/2)(1+x)}\). The extra scalar relative
to R79 is harmless. The two controls use different symmetric
transfer layouts and the associated bounded insertions explicitly.

## Cases

Use the following finite outer character cutoff \(K=24\).
A cutoff \(j\) retains characters \(1,\ldots,j\).
Let \(m\) be the degree of the positive Taylor polynomial
\(H_m=\sum_{k=0}^m[(s/2)(1+x)]^k/k!\).
Use \(u=1\), the specified long pad \(v\), and the paired period
\(N=2(1+v)\). The transfer scalar \(C\) is fixed throughout its case.

| \(t\) | \(s\) | \(m\) | \(J\) | \(v\) | \(C\) |
|---:|---:|---:|---:|---:|---:|
| 2.3898 | 1/2 | 2 | 9 | 4 | 8 |
| 2.3898 | 1/2 | 2 | 9 | 8 | 8 |
| 4 | 1 | 3 | 12 | 8 | 8 |
| 8 | 2 | 4 | 15 | 8 | 64 |

## Physical equal-time spin-buffer test

Define \(A=P_K H_m D H_m P_K/C\), a positive banded finite
regulator in the magnetic-symmetric equal-time layout. Use
\(B_J=P_J A P_J\). The mark is the same bounded multiplication
in this layout. Test the direct Frobenius error in the positive
paired reading for \(W_A=A O A^v\) versus \(W_B=B_J O B_J^v\).
In computing \(H_m D H_m\), include the intermediate labels up
to \(K+m\), then compress. This is distinct from truncating
every multiplication at \(K\).

Compare \(\|W_A-W_B\|_2/\sqrt{Z}\), \(Z=\operatorname{Tr} A^N\), to

1. the R512 same-period bound
   \(2^{1-1/N}\eta_N^{1/N}+2^{1-v/N}\eta_N^{v/N}\), where
   \(\eta_N=1-\operatorname{Tr}B_J^N/Z\);
2. the R513 long-gap bound
   \(M_A[4\sqrt{\Delta_{2v}(j_0)}+
    \sqrt{\Delta_{2v}(J)}]/\sqrt Z\), using the maximum row
   sum \(M_A\) as a bound on \(\|A\|\).

Here \(\Delta_p(j)=\operatorname{Tr}A^p-\operatorname{Tr}(P_jAP_j)^p\)
and the buffer uses \(j_0=J-(2m+1)\). Check the transfer bandwidth
\(2m\), the multiplication width 1, and the exact zero pattern in
\((A O-B_J P_J O P_J)P_{j_0}\) by support propagation. Do not
infer equality of real numbers from overlapping intervals alone.

## Electric-symmetric positive-order magnetic test

Separately use \(E=P_K\sqrt D V\sqrt D P_K/C\) and
\(E_m=P_K\sqrt D H_m^2\sqrt D P_K/C\).
In this layout \(0<(1-\zeta)E\le E_m\le E\).
The inserted operator for this check is the explicit bounded
multiplication matrix \(P_KOP_K\). This is the stated operator-order
test. Its insertion is not identified with the same equal-time
mark in the magnetic-symmetric layout.

For \(K_m(s)=\sum_{k=0}^m s^k/k!\) use a geometric bound on
the tail of \(e^s\) to obtain
\[
 T^+_m=\frac{s^{m+1}}{(m+1)!}\frac{1}{1-s/(m+2)},\qquad
 \delta_m=\frac{T^+_m}{K_m(s)+T^+_m},\qquad
 \zeta=1-(1-\delta_m)^2.
\]
The relative tail at \(u\in[0,s]\) is nondecreasing, since
the derivative of \(1-e^{-u}\sum_{k\le m}u^k/k!\) is
\(e^{-u}u^m/m!\). Thus \(H_m^2\ge(1-\zeta)V\).
Check the computed \(2v\) trace-ratio criterion and the normalized
direct error for \(E O E^v-E_m O E_m^v\) against R513 (3), using
\(\|E\|\le M_E\) from the maximum row sum and normalizing both
sides by \(\sqrt{\operatorname{Tr}E^N}\).
This loss is separate from the spin-projection loss.

## Arithmetic and predictions

Use two directed interval reductions on fixed dyadic grids.
The primary builds Bessel entries by positive power series
with a geometric tail, evaluates magnetic powers by direct class
multiplication, and uses direct entrywise differences for the
Frobenius norm. The second uses backward Bessel ratio bounds,
the half-line reflection counting formula for magnetic matrix
entries, and the trace pairing for the squared error. The two
matrix word power orders differ. Require all reported enclosures
to overlap and all nonzero error upper bounds to be greater than
or equal to their corresponding lower bounds. The analytic
inequality checks require a certified direct upper endpoint no
greater than the computed bound's lower endpoint.

Predict all four spin tests satisfy both inequalities and all four
positive-order tests satisfy the magnetic inequality and trace
ratio. Predict the spin-buffer bound is smaller than the
same-period bound in at least two of the three \(v=8\) cases.
Keep all misses. Report the common normalized Frobenius errors,
the two bounds, trace losses, magnetic approximation error and
its bound. No fit or alternative parameter selection is allowed
after the seal.

Use one freshly claimed niced desktop CPU and release it
automatically. Freeze the readers and comparison before executing
the two controls. This is a finite, single open spatial square
with actual Bessel input enclosures. The outer cutoff itself is
part of the fixture, and the comparisons concern marked words
on that finite operator.
