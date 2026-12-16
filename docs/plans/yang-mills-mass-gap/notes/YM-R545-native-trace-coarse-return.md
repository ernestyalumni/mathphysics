# YM-R545. A native trace word and finite-period coarse prediction

Use the November package at
\(\mathtt{c1bb5a5566b2bad9d593980d470439f815895317}\).
The diagnostic below pins a nontrivial native field and gives
the exact ordinary finite-period comparison required to use
R535 before the two native returns. It does not supply the
required physically sized Wilson estimate.

## 1. Trace label and ordinary lattice normalization

In \(\mathtt{lean/YangMills/CorrelationHierarchy.lean}\),
\(\mathtt{Hierarchy.stressTrace}\) is the Euclidean Ward
trace in grade four. \(\mathtt{centeredTrace}\) subtracts the
selected one-point expectation times the grade-four unit.
The provided \(\mathtt{traceTwo}\) is in the selected
character. An ordinary reference reading for R106 or R525
must instead use the same tag in \(\mathtt{correlation\ none}\).
The unselected table is the barycenter and is the table to
which the ordinary Wilson cutoff readings return. In
\(\mathtt{NativeSupport/HierarchySpec.lean}\),
\(\mathtt{TraceTest.centeredInsertion}\) gives the identity
for every optional character, including none.
In \(\mathtt{NativeSupport/IssuedBridge/OriginalPhaseContours.lean}\),
\(\mathtt{traced}\) and \(\mathtt{centered}\) check the actual
reflected adjoint labels. It is not necessary to identify
the Ward trace with a bare plaquette.

A lattice token representing this tag uses the native
linear representative on the issued grade-four space, as
in the \(\mathtt{representative}\), \(\mathtt{rep}\)
and \(\mathtt{at\_project}\) steps of the unit insertion
in \(\mathtt{NativeSupport/IssuedBridge/OriginalTraceTest.lean}\).
For the uncentered trace token \(v\), the actual ordinary
lattice insertion at cutoff \(N\) and period \(p\) is
\[
 O_{N,p}(v,x)=a_N^{-4}\,
        \operatorname{places}\big[
              \operatorname{scaled}(\vartheta_N^{-1})
                             T_{N,p}^{-1}v\big](x).
\]
This is \(\mathtt{Family.O}\), \(\mathtt{TransferData.cylinder}\)
and \(\mathtt{initial}\) under \(\mathtt{lean/YM/Source}\).
For a label linear combination chosen at cutoff level this
formula is linear. If one subtracts the issued unit token
in that linear combination, \(\mathtt{Family.constant}\)
identifies its insertion as the literal constant one at
fitting cutoffs. In a translated two-point time difference
the constant and one-point cross terms cancel. An arbitrary
different finite-lattice representative of the same continuum
tag need not supply that pointwise identity.

In \(\mathtt{lean/YM/Source/Local.lean}\) the section is the
fixed finite-stencil polynomial \(\mathtt{evalC}\) in matrix
entries and conjugates, with \(\mathtt{places}\) obtained by
translation. For basis index \(i\) let \(L_i\) be its
polynomial coefficient absolute sum weighted with a compact
representation entry bound to the power of each monomial
degree. Then a direct uniform norm formula is
\[
          \|O_{N,p}(v)\|_\infty
       \le a_N^{-4}\sum_i L_i\,
                  \vartheta_N^{-g_{i,2}}|(T_{N,p}^{-1}v)_i|.
                                                                    \tag{1}
\]
The polynomial constants are independent of cutoff and
period. Equation (1) keeps the terminal-map and threshold
weights. This is a bound in terms of those input quantities,
not a proved growth rate for them.

## 2. A finite-period prediction comparison

Take the actual ordinary Wilson pair of separated word marks
\(f,g\) at a fitting cutoff. Each can occupy a bounded
time band instead of a single plane. For each band take an
extra window of radius \(R\) coarse steps on both sides and
condition on the coarse \(W\) data within it, including the
spatial bonds on its endpoint planes. Write \(F_R,G_R\) for
these two conditional predictions and \(F,G\) for the
full-coarse predictions. In the exact finite-period measure,
\[
 \mathbb E[fg]-\mathbb E[F_R G_R]
     =\int \operatorname{Cov}_{\nu_W}(f,g)\,d\bar\nu_\beta
                  +\mathbb E[FG-F_R G_R].
\]
For complex pairs this identity uses the same reflected and
conjugated test as the native word. No vacuum or infinite
period limit has been exchanged in this equality. The time-band
argument of R535 bounds the first term by the two intervening
arc contractions. For the second use the two predictor
localization estimates of R535 with endpoint buffers of
width \(R\), integrating the kernels between the outer
boundary and the first or last mark band. Changing either
endpoint incurs the product of good-window contractions
prior to reaching the test band. Thus for two separated
bands with arc gaps \(s_1,s_2\), the total absolute error is
at most
\[
 C\|f\|_\infty\|g\|_\infty
                  [e^{-b\beta n(s_1)}+e^{-b\beta n(s_2)}
                                      +e^{-b\beta n(R)}],
 \qquad n(x)=\max(0,\lfloor x/(2k+1)\rfloor-1),
 \quad k=\lceil A\beta\rceil .
\]
This form assumes the transverse restriction and Wilson
inputs of R535. It handles the native finite-period order
directly, avoiding the preliminary temporal vacuum limit
used for the spectral-vector question in R537.

If the norm product is polynomial in \(1/a_N\) and
\(a_N\beta\to0\), choose \(R\) larger than a fixed
multiple of \(\beta+\log(1/a_N)\).
For fixed positive physical separation of both bands, the
error then tends to zero at fixed period, with a predictor
width tending to the original word width. More generally
a logarithm of the norm product which is \(o(1/a_N)\)
can be absorbed with a suitable shrinking buffer.
The subsequent outer native limit would use those matched
finite-period readings. There is no assertion of a uniform
large-time decay after replacing the original marks by
their coarse predictions.

## 3. First unavailable premises

At fixed positive physical transverse sides,
\(\log V=3\log(1/a_N)+O(1)\). The R535 admissibility
requires \(\theta\beta\ge\log V\), and the sufficient
constant \(\theta\) here has not been shown to reach that
growth on the native tuning. In addition, the actual
terminal and threshold growth in (1) must be checked for the
chosen grade-four token. Finally, even after this substitution
the physical spectral band of the coarse prediction has
to be estimated in the unselected return.
The November source supplies the labels, normalized
correlators and ultraviolet trace test. Its selected
\(\mathtt{traceTwo}\) and short-distance law are not
ordinary infrared data. The scalar support certificates
R525 and R528b would need the latter. Independent audit
of this mapping is pending.
