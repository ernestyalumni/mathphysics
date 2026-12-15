# L6h. Changing the time cut of the Wilson transfer

## Registered comparison

Use the 18 cases, exact spin multiplicities, labels,
\(2\le t\le p=2q\), \(b=1\), \(\epsilon=2^{-10}\),
m values, \(D=32,64,96\), rotation grid \(z=1+k/16\),
power tests and integer comparisons of
[the L6g registration](../budget/design.md), including
[its clarifications](../budget/clarifications.md).
Keep the same separately checked parity kernel, direct
CUDA masks and integer reader. Test the isospectral
electric sandwich \(A=\sqrt D_{\rm el} V\sqrt D_{\rm el}\).
Only the spin-tail proof and the resulting threshold
change. The earlier comparison used
\(T=\sqrt V D_{\rm el}\sqrt V\). The uncompressed
operators have identical positive spectra and the
same global flux labels. Truncation is applied after
choosing the time cut.

## Two profiles

Write \(C(x)=(x-1)^2/(2x)\). At z and a candidate
\(w=1+j/64\), \(0\le j\le4k\), define
\[
 A_0=\beta C(z^2),\quad
 A_3=\beta[C((z/w)^2)+10C(w)],\quad
 A_2=\beta[C((z/w)^2)+8C(w)+C(w^2)].
\]
All quantities are rational. Set \(r(a)=\lceil3ma/2\rceil\).
The direct profile uses the charge \(c_0=r(A_0)+2\).
The shifted profile uses the minimum of \(c_0\) and
\[
 c_j=\max\{r(A_3)+5,r(A_2)\},\qquad 1\le j\le4k .
\]
Ties favor the smaller j, including the direct profile.
The extra two or five bits bound \(e^b\) or \(e^{3b}\)
respectively. The second entry of the maximum allows
the two-step heat trace to close with a gauge seam.
For each profile replace the L6g threshold by
\[
 k_m(h)=c+\lceil\log_2(Mp)\rceil+10+h .
\]
Keep \(M=E\) in each single-link cap test and \(M=E/m\)
for block costs. As before \(a_n\) is the average
of \(z^{2j'}\) over left weights \(j'=-n,-n+2,\ldots,n\).
The registered power, floor, equality and tie rules
are unchanged. Freeze the proof separately before
acquisition. Check the direct profile as a control
before interpreting any gain from shifting the twist.
Report both sets of minima independently of L6g.

## Decisions

1. Require independent exact threshold schedules,
   including the winning shift index at every block
   test and each cap. Require every odd and even
   count to agree on both GPUs and the Mac, including
   the old free-product controls. Require nesting
   of each shifted mask inside its direct counterpart
   at the same row, m, D and k. Check that using
   \(A_3\) alone for a two-step heat trace understates
   the cost at \(w>1\). Dropping the temporal center
   residual when \(w<z\) must also be detected.
2. At \(q=6,\beta=2.3898\) predict a strict improvement
   from the shift over the direct electric cut, and
   a best effective size below 96 for the shifted
   electric cut at D=96. The L6g baseline is 170.24815.
   At \(q=16,\beta=16\) predict it will still exceed
   96. Predict improvements on all six R22 rows
   against L6g after optimizing.
3. Report the actual counter dimension as well as
   effective states per link. This is an exact
   dimension test with conditional error guarantees,
   not a contraction of the physical partition function.
