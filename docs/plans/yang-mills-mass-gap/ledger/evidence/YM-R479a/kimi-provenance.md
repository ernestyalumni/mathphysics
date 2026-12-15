# YM-R479a Kimi Bessel quadrature reader

Kimi K3.1 supplied the independent C++ reader for design
`2d109702`. The response SHA-256 is
`dd7551b15172393cfbff1ca30efa31e7ac98d19723e285e26ced7eb47a867622`.
The frozen source SHA-256 is
`d0eb16430b4f28e72908157a8cead053f23ed17ffb9e1991012cd092994ca7c5`.

Extraction removed the Markdown fence. The output loop now emits 64
`QUAD d beta channel order value` rows in dimension, coupling,
channel, and ascending quadrature order. Eight
`CHAR 2 beta C value` receipts follow in coupling order.
The quadrature and character arithmetic are unchanged.

The polar average on the three-sphere is the positive Bessel series
for `Q`. Its derivatives give the pair mean and the two variance
weights in equation (1) of R479. Compensation in the radial and
Gaussian sums helps retain the small difference in channel C.
The unshifted Bessel argument is below 230 at all registered
quadrature points, so the intermediate exponentials fit even
when Apple ARM `long double` has the precision of `double`.
The Gaussian shift removes a common factor from every
numerator and denominator.

For dimension two the four-cycle character convolution has transfer
eigenvalues proportional to `I_m(beta)` with multiplicity `m^2`
at identity. The second derivative of the character of the representation of dimension
`m` is `-m(m^2-1)/3` at unit angle. The four angles and edge
norm give the factor `4/3` in the registered character control.

Build with a C++17 compiler and without fast-math so the compensated
sums retain their intended arithmetic. Record the deployed binary
digest and wait for the common seal before executing the program
with no arguments and no input. The audit used a syntax-only
compile and produced no numerical data.
