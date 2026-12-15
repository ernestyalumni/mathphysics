# YM-R514b. Preregister the physical equal-time half-step control

Retain the R79 open square and the same equal-time mark
\(M=\chi_2/2=\cos\theta\) as R514. To preserve the banded
electric-symmetric layout, set
\[
 B=P_K \sqrt D H/\sqrt C,\quad T=B^*B,\quad A=BB^*,
 \quad \widehat M=B M B^* .
\]
Here \(H=e^{s(1+x)/2}\). With \(H\) replaced by \(H_m\), use
\(B_m,T_m,A_m,\widehat M_m\). The physical \(T\) has a cap on
its electric factor through \(B\). The electric-frame paired
word \(A^u\widehat M A^v\) has the same squared Frobenius norm
as \(T^{u+1/2} M T^{v+1/2}\), by the polar decomposition.
In particular the two compressed versions have their own polar
identifications. Direct errors below mean differences of words
in their common electric class space. This error also controls
the two positive paired readings by the norm comparison.

Use \(K=28,\ u=1,\ v=8\), and the following fixed cases.

| \(t\) | \(s\) | \(m\) | \(J\) | \(C\) |
|---:|---:|---:|---:|---:|
| 2.3898 | 1/2 | 2 | 13 | 16 |
| 4 | 1 | 3 | 17 | 16 |
| 8 | 2 | 4 | 22 | 64 |

## Physical identity and banded spin test

In the polynomial case \(B_m\) is supported on physical
characters up through \(K+m\). Construct this rectangular matrix.
Compare the exact physical squared word via
\(\operatorname{Tr}(M T_m^{2u+1} M T_m^{2v+1})\)
with the electric paired contraction
\(\|A_m^u\widehat M_m A_m^v\|_2^2\).
Also compare the two partition traces at
\(N_{\rm phys}=2(u+v+1)=20\).
Use the physical positive word with both mark occurrences in the
same layout.

Next compare the normalized direct difference between the electric
word at \(K\) and the compressed electric word at \(J\).
The intermediate insertion is \(\widehat M_m\) compressed at \(J\).
For R512 use \(\eta\) at \(N_0=2(u+v)=18\), with its right side
multiplied by \(M_{A_m}\sqrt{Z_{N_0}/Z_{N_{\rm phys}}}\);
\(M_{A_m}\) is the maximum row sum bounding both the operator norm
of the transfer and the mark norm \(\|\widehat M_m\|\).
For R513 use the interior cap \(j_0=J-(4m+1)\). The bound is
\[
 M_{A_m}^2\,[4\sqrt{\Delta_{2v}(j_0)}
                 +\sqrt{\Delta_{2v}(J)}]/\sqrt{Z_{N_{\rm phys}}}.
\]
The combined bandwidth comes from \(A_m\) of width \(2m\) and
\(\widehat M_m\) of width \(2m+1\), since \(x\) has width one.

## Positive magnetic comparison with the physical insertion

Use the same pointwise \(\zeta\) as R514. Since \(M,V,H_m\)
are commuting multipliers and \(|M|\le1\),
\[
 (1-\zeta)A\le A_m\le A,\qquad
       \|\widehat M-\widehat M_m\|\le \zeta\|A\|.
\]
The latter follows by bounding the multiplication form of
\((V-H_m^2)M\) in absolute order by \(V-H_m^2\).
The difference of the two embedded electric-frame words is thus
bounded, after normalization, by
\[
 M_A^2\sqrt{\frac{\operatorname{Tr}A^{2v}}
                       {\operatorname{Tr}A^{N_{\rm phys}}}}
      \left[ 2\zeta+\sqrt{1-(1-\zeta)^{2v}}\right].
\]
This telescopes the short step and bounded inserted operator
separately. Compare the certified direct Frobenius difference
and check the positive \(2v\) trace-ratio inequality.
Use the full multiplication \(V M\), with the \(K+1\)
intermediate character if necessary.

## Readers and decisions

Use the two R514 directed grids and independent Bessel input
constructions, each recording physical and electric squared
word values and full trace values. In one evaluate \(\widehat M\)
from \(V M\), in the other from \(M V\).
For the banded insertion use \(B_m M B_m^*\) in one and
\(\sqrt D H_m^2 M\sqrt D/C\) with sufficient halo in the other.
Require overlapping intervals for the physical/electric identity
from both paths, overlapping cross-reader quantities, and explicit
bandwidth checks. Predict all instances pass the two spin bounds
and the magnetic bound and trace ratio. Predict at least one
spin-buffer bound improvement over the same-period certificate.
Record failed predictions. Report the paired norms and error
comparison at the physical period with the specified mark.

Freeze implementation and comparator before testing. Use one
freshly claimed niced desktop CPU for both reductions, then release.
