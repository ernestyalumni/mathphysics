# YM-R481a. Certified fourth response on the actual central square source

Read R481 a32e7121. Use d=2 then 4, beta=1/64, 1/16, 1/4,
1/2, 1, 2, 4, 8. The source is the central square
circulation in R481, excluding the boundary-only face action.
Compute \(F^{(4)}(0)\) as written in (2), using the five
marked moments \(X,Y^2,X^2,XY^2,Y^4\). Insert the angular
formulas in (4) and its preceding conditional torque bounds.
All five expressions decompose into a positive finite sum
of products of one-pair features \(r^A(4-r^2)^B x^C(1-x^2)^D\).
Here the letters in the exponents are degrees, unrelated
to the response channel names.

The directed primary uses the shifted pair factor
\(e^{2\beta-\beta r^2/2}\) through K=96 positive terms.
For a one-pair feature put \(\epsilon=C\bmod2=A\bmod2\).
Its unnormalized moment divided by \(h^\epsilon\) has
coefficient at \(X_G^n\), \(X_G=|G|^2\),
\[
 \frac{\beta^n}{(2n+\epsilon)!}\,
 \frac{(1/2)_{n+(C+\epsilon)/2}(3/2)_D}
      {(2)_{n+(C+\epsilon)/2+D}}\,
 \sum_{k=0}^{96}\frac{(\beta/2)^k}{k!}
       M\bigl(n+(A+\epsilon)/2,k+B\bigr),
\]
with \(M(n,k)=4^{n+k}(3/2)_n(3/2)_k/(3)_{n+k}\).
For each two-pair product the two parities agree. Their
outside factors contribute \(\beta^\epsilon X_G^\epsilon\).
Multiply by the zero-mark pair mass to power \(d-2\) and
take the Gaussian moment \(2^s(s+1)!\) for \(X_G^s\).
Normalize by the integrated zero-mark pair mass to power d.

Use total degree \(N=144+\lceil8\beta d^2\rceil\).
For a nonnegative feature, \((n+1)^2 p_{n+1}\le2\beta p_n\)
because the radial moment ratio is at most four, the angular
moment ratio at most one, and the two Taylor denominators
are consecutive. As in R479a this bounds the integrated
tail by the last term times \(\rho/(1-\rho)\), with
\(\rho=4\beta d^2(N+3)/(N+1)^2\).
Use the same radial exponential tail factor as R479a.
Carry at least 70 significant digits directionally and
combine the signed moment products by rational intervals.

Emit exact decimal enclosing endpoints as

    FOURTH d beta lower upper

in the order above. Require widths below \(10^{-18}\).
Predict negativity on the entire grid and agreement within
20 percent of the leading small-beta value at beta=1/64.
A failed sign prediction must preserve the valid interval
and be reported separately from any arithmetic discrepancy.

The direct CUDA reader uses a Gaussian radius and paired
Gauss–Legendre radial/angle integration at orders 96 and 192,
mirroring polar points for odd features. The independent CPU
reader uses analytic Bessel or positive angular series with
radial quadrature. Both can share the closed angular identities
but neither may use the primary implementation or its data.
Use the same Gaussian shift as R479a. For dimension two also
compute the independent character coefficient
\[
 256\left[\frac{\mathbb E(m^2-1)^2_{\rm mean}}3
   -\frac{\mathbb E(3m^4-10m^2+7)}{15}\right],
 \qquad
 \mathbb E(m^2-1)^2_{\rm mean}:=[\mathbb E(m^2-1)]^2.
\]
Here the weights of \(m\ge1\) are proportional to
\(m^2 I_m(\beta)^4\). This is minus the fourth cumulant
from the exact closed square.

Emit direct rows `Q4 d beta order value` and independent
character rows `C4 2 beta value`. Require agreement with
the directed intervals up to absolute \(2\cdot10^{-8}\);
the two orders and the two GPU builds use the same tolerance.
Freeze sources and executable digests before opening data.
Budget up to 30 minutes one niced desktop CPU, both RTX
devices up to 8 minutes, and up to 15 minutes on one ARM CPU.
These are fixed-block fourth derivatives, without a continuum
or general lattice sign prediction.
