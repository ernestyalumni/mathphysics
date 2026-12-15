# YM-R514b. Physical equal-time marks embedded in the open-square transfer

## Result

The physical and electric class-matrix contractions enclose the same
marked squared norm and period-20 heat trace in all three fixtures.
The two directed readers overlap on all 33 reported fields. Twelve of
thirteen registered decisions pass. The wider spin buffer gives a
valid bound in every case, but the R512 bound is tighter in all three.
The prediction of at least one spin-buffer improvement failed.

At \(t=2.3898,s=1/2\), the common electric-frame normalized
spin error is at most \(1.224\,10^{-66}\). R512 gives
\(3.52346\,10^{-8}\), while the wider buffer gives
\(1.31802\,10^{-7}\). At \(t=8,s=2\), the full positive
magnetic comparison gives a matched normalized marked error
of about \(0.295277\). In these fixtures the spin and magnetic
error budgets have very different sizes.

## Labels

The finite directed computations are **reproduced** with two
same-family input and evaluation paths. The relative-order
improvement below is a post-run paper derivation,
**conjectured** pending review. The original preregistered intervals
and prediction counts use the original magnetic bound.

## Evidence

The [registered design](../ledger/evidence/YM-R514/design-halfstep.md)
uses the [R79](YM-R79-square-endpoint.md) exact Bessel electric
diagonal. Let \(B=P_K\sqrt D H/\sqrt C\), \(T=B^*B\),
\(A=BB^*\), and \(\widehat M=BMB^*\) with \(M=\chi_2/2\).
The polar decomposition identifies the physical word
\(T^{u+1/2}MT^{v+1/2}\) with \(A^u\widehat M A^v\) on
nonzero transfer subspaces. In the polynomial fixture the physical
side is finite with halo through \(K+m\). Its positive trace
contraction is compared to the electric-frame squared norm.
The matched electric-frame difference controls the squared-norm
readings since the polar embedding preserves each individual norm.

The two readers use opposite orders for \(VM=MV\). They build the
polynomial marked kernel by the rectangular factors and by direct
magnetic multiplication with the extra intermediate character,
respectively. Each runs the physical period 20 check and the interval
comparison. The R512 control uses its period-18 trace, multiplied
by the explicit period-20 normalization penalty. The R513 control
uses the resulting \(4m+1\) short-word width.

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R514
python3 -E -B "$evidence/run_halfstep.py" primary > "$RUN/primary.jsonl"
python3 -E -B "$evidence/run_halfstep.py" reflected > "$RUN/reflected.jsonl"
python3 -E -B "$evidence/compare_halfstep.py" "$RUN/primary.jsonl" "$RUN/reflected.jsonl"
```

The receipt hashes in command order are

```text
f276d1cdcec9964bc9e1d1125f64557e33893b64cbf781bb1c5f1f405087a730
6af8db660aad6df731a1dc12c2f8ab183de39720958e6df2e685cbbc8adc057d
a7876e80c6af4fb199f6d87666f753eb5607082e38fbf0bd0442d402bda5b82b
```

| \(t\) | \(s\) | Direct spin error | R512 bound | R513 buffer bound | Direct magnetic error | Magnetic bound |
|---:|---:|---:|---:|---:|---:|---:|
| 2.3898 | 1/2 | \(1.22318\,10^{-66}\) | \(3.52345\,10^{-8}\) | \(1.31802\,10^{-7}\) | 0.0153862 | 0.745439 |
| 4 | 1 | \(2.72689\,10^{-66}\) | \(6.54006\,10^{-8}\) | \(1.77417\,10^{-4}\) | 0.0468298 | 1.01982 |
| 8 | 2 | \(3.11895\,10^{-62}\) | \(2.42656\,10^{-7}\) | \(3.57714\,10^{-3}\) | 0.295277 | 1.56154 |

The exact interval receipts also contain the physical and electric
partition traces and the magnetic trace ratios. Decimal entries
are rounded for display.

## Linear relative-order control for a magnetic approximation

Suppose \(0\le A-A_m\le\zeta A\) and
\(\operatorname{Tr}A^{2v}<\infty\). Variational eigenvalue
comparison gives
\[
 \|A-A_m\|_{2v}\le \zeta\|A\|_{2v},
 \qquad \|A_m\|_{2v}\le\|A\|_{2v}.
\]
Use the \(v\)-step telescope of \(A^v-A_m^v\).
Each \(v\)-factor term has one factor \(A-A_m\).
Taking every Hölder exponent to be \(2v\) bounds the term
by \(\zeta\|A\|_{2v}^v\) in Schatten two. Therefore
\[
 \|A^v-A_m^v\|_2
 \le v\zeta\sqrt{\operatorname{Tr}A^{2v}}.
\]
This can be combined with the R513 squared-trace estimate by
using the smaller of \(v\zeta\) and
\(\sqrt{1-(1-\zeta)^{2v}}\). In the physically embedded word
there is an additional short-factor contribution \(u\zeta\)
and a magnetic insertion contribution \(\zeta\). For the latter,
\(-\zeta A\le\widehat M-\widehat M_m\le\zeta A\)
follows because the pointwise bounded mark commutes with its
magnetic multiplier. This argument uses the relative order
hypothesis and integer time steps.

## Scope

All test values are finite open-square controls. The differences
between matched electric-frame contractions are usable for paired
readings in these fixtures. A higher-dimensional or continuum use
would need its own transfer comparison, normalization, and marked
errors.
