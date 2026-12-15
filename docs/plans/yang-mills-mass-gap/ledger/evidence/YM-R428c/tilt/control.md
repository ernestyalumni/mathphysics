# L5g correction before rank output

The first run of fd143d21 stopped before the first rank at the
zero-moment control. For identical distributions P=Q, the exact
condition is Q(A)≤t. Finite-order Hölder applied to their ratio
is slack even in this example because it bounds the moment on
A by the moment over the whole space. For s>1 it gives the
necessary allowance \(n=t^{(s-1)/s}\) and the sufficient
allowance \(b=t^{s/(s-1)}\). They strictly bracket t for
0<t<1 and converge to t as s tends to infinity.

Replace only the false equality check in design.md. Require
strict bracketing, narrowing with s and agreement with the two
power identities to within 1000 price grid units of the roots,
using integer powers. The formulas for the positive moments,
orders, probabilities, claimed temperature, rank reducers,
predictions and reporting rules are unchanged. Preserve the
partial first output under its own hash. No new polynomial
or fit is involved.
