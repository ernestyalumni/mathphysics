# YM-R525. Damped resolvent readings for the native physical shell

R500 uses matched readings on the whole padded time orbit.
A damped forward resolvent gives a positive shell certificate
from bounded physical time windows. It preserves the native
cutoff return at each fixed period before the outer return.

## 1. Positive transform of the reflected difference

In R106 fix a positive-time word, reference delay \(d\ge0\)
and a forward time difference \(\delta>0\).
Let \(\sigma_w\) be its positive energy measure in the
unselected returned chamber. Its ordinary reflected
difference at \(t\ge0\) is
\[
 D_w(t)=\bar C_w(d+t)-\bar C_w(d+t+\delta)
       =\int e^{-(d+t)E}(1-e^{-\delta E})\,d\sigma_w(E).
\]
Thus \(0\le D_w(t)\le D_w(0)\). For \(\kappa>0\) Tonelli
gives the positive resolvent reading
\[
 H_w(\kappa)=\int_0^\infty e^{-\kappa t}D_w(t)\,dt
       =\int\frac{e^{-dE}(1-e^{-\delta E})}{\kappa+E}
                                    \,d\sigma_w(E).    \tag{1}
\]
At fixed \(\kappa_0>0\), send the anchor-weighted measure
to \(z=\kappa_0/(\kappa_0+E)\) and call it \(\mu_w\).
Then for \(s\ge0\),
\[
          H_w(\kappa_0(1+s))
                   =\int\frac{1}{1+sz}\,d\mu_w(z).     \tag{2}
\]
This is the scalar reciprocal family of R500/R503.
The vacuum atom is removed by the time difference.

For a fixed shell \([A,B]\subset(0,\infty)\), the anchor
weight is at least \(e^{-dB}(1-e^{-\delta A})/(\kappa_0+B)\).
Use the R500 positive rational certificate on the image
of \([A,B]\) under \(E\mapsto z(E)\), followed by division
by this anchor lower bound. R503 gives stable smooth tests
using freely chosen positive nodes in its specified band.

## 2. Native time windows and normalization

At fixed physical integration time \(T_0<\infty\),
the omitted tail from (1) is at most
\(D_w(0)e^{-\kappa T_0}/\kappa\).
At each fixed physical outer period large enough to contain
the placed and reflected words, use moving lattice nodes
and the cutoff return. Positions in the chosen interval
form a compact separated family. Choose a period that
contains the whole family with positive margins.
The fixed-period uniform comparison and outer compact
returns justify successive limits of fixed-window
Riemann sums. The tail above bounds the returned positive
spectral measure. A numerical certificate still needs
separate errors for the raw readings, time quadrature and
both native returns.

The literal finite lattice insertion is the appointed
native cylinder. In `lean/YM/Source/Construction.lean`
and `lean/YM/Source/Insertion.lean` the definitions
`Family.O`, `initial` and `TransferData.cylinder` give
\[
 a_N^{-d_{\rm gr}}\,
   \mathrm{places}\bigl(
      \mathrm{Frame.scaled}(\vartheta_N^{-1})
                    (T_{N,p}^{-1}v)\bigr)(x).
\]
Here \(d_{\rm gr}\) is the label grade, \(\vartheta_N\)
the clock threshold and \(T_{N,p}\) the terminal source
linear map. A basis grade \(g\) contributes
\(\vartheta_N^{-g_2}\) by `Frame.scaled` in
`lean/YM/Labels/Reference.lean`.
`WilsonFamily.finiteMoment` gives the ordinary Wilson
expectation and `moment_eq` in
`lean/YangMills/WilsonProof/WilsonBridge.lean` identifies
it with the native evaluation. The moving-node cutoff
and outer return are `FixedPointReturns` and
`Construction.originalPointReturns`, as in R106,
at November revision `c1bb5a55`.

A normalized grade-zero unit word has zero spectral
difference. A positive-grade token retains its inverse-spacing
and terminal-map weights. The bare fixed-stencil residual
bounds of R507/R510 do not by themselves control those
weights. The transform (1) uses the original normalized
words and leaves their actual ordinary correlations as inputs.

## 3. Optional direct finite-period folded bound

When both orientations of the same padded mark have a
verified finite Wilson transfer realization, fold their
thermal readings as in R500. With remaining period \(U\)
and positive measure \(\rho\) on \(\omega>0\), their sum
is \(C(t)=C_{\rm const}+\int(e^{-t\omega}
+e^{-(U-t)\omega})d\rho\), with \(\|\rho\|\le C(0)\).
Use a fine time spacing \(a\) and an integer shift
\(\delta/a\). For \(Ma\le(U-\delta)/2\) define
\[
 H_{a,M}(\kappa)=
       a\sum_{j=0}^{M-1}e^{-\kappa aj}
                      [C(aj)-C(aj+\delta)] .
\]
The difference kernel is nonnegative and equals
\((1-e^{-\delta\omega})
 [e^{-t\omega}-e^{-(U-t-\delta)\omega}]\).
The infinite forward sum is
\[
 I_a(\kappa)=\int \frac{a(1-e^{-\delta\omega})}
                              {1-e^{-a(\kappa+\omega)}}\,d\rho .
\]
The omitted forward tail and backward component have
the common bound
\[
 0\le I_a(\kappa)-H_{a,M}(\kappa)
 \le (a+1/\kappa)\|\rho\|
       \left(e^{-\kappa Ma}
            + \frac{\delta}{e(U-\delta-Ma)}\right).     \tag{3}
\]
For the first term sum the geometric tail and use
\(a/(1-e^{-a\kappa})\le a+1/\kappa\).
For the second use \(1-e^{-\delta\omega}\le\delta\omega\)
and maximize \(\omega e^{-(U-\delta-Ma)\omega}\).
The estimates include arbitrarily large thermal
differences and all diagonal contributions cancel.

Put \(x=e^{-a\omega}\), \(q=e^{-a\kappa_0}\) and
\(z=(1-q)x/(1-qx)\) in \([0,1]\).
For \(\kappa\ge\kappa_0\), \(I_a(\kappa)\) is again the
transform \(\int(1+s z)^{-1}d\mu_a(z)\) with anchor
weight \(a(1-e^{-\delta\omega})/(1-qx)\) and
\(s=(q-e^{-a\kappa})/(1-q)\).
Thus ordinary finite-period windows yield explicit
input intervals for the same positive certificate
once their transform errors and (3) are included.
At fixed rational degree one may send the cutoff to
zero, then the period and integration horizon to
infinity. With growing degree the partial fraction
amplification must multiply both terms of (3) and
the time-reading errors. The padded mark, both
orientations and normalization must match the native
word before using this finite-period option.

This supplies a different scalar reading for the
same physical gap criterion. Unconditioned
four-dimensional shell exclusion, the needed word
comparisons and the native limits remain separate
obligations.
