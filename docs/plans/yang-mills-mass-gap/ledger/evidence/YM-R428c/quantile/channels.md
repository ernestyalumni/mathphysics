# Channel and reader separation

The two series implementations share the format,
prime ordering and root selection in `common.hpp`.
They enumerate modes separately and use different
projection algorithms. The first prime is the pilot
for both directions and both cases. The later
channels are processed in increasing index, downward
then upward. A row is published to the scratch output
only after a successful exit and a size check.
The driver uses one foreground process, with a limit
of 1,600 seconds on each polynomial.

The rank reductions are a separate measurement on
finished arrays and will be frozen before evaluating
any ranks. The acquisition pilot uses only the
series equality check, the vacuum, the missing
one-particle term and the six-state excitation.
It has no dependency on the model supplying one
of the rank reductions.
