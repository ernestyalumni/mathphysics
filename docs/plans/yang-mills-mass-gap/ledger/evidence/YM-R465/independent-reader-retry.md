# R465 independent registry correction

On the first zero-coupling replay the independent reader
authenticated the R461 matrix library and then rejected its
registry because it contained the two unused R461 cells.
R465 is defined for the strict subset 0, 2, 4 and 5. Check
containment of those cells in the authenticated library.
The R465 parser continues to reject all other acquisition
cell IDs. This startup correction did not change any
posterior, label decision, trace, or output tolerance.
Replay from the same sealed zero-coupling acquisitions.

The next startup check required the original short beta spelling,
while the registered sampler writes scientific notation. The
reader now parses finite beta and compares its binary64 value to
the identical pinned R461 value. This only matches the declared
serialization convention. The values, data, RNG replay, and
gate tolerance are unchanged.

A third parser mismatch treated the first coordinate in a LINK
row as an added frame ID. The design deliberately reuses the
R461 LINK layout. Check exactly five coordinate/direction
tokens after LINK, compare to the pinned geometry order, and
read the four quaternion components. The surrounding FRAME and
END continue to validate the frame ID. Neither posterior
computation nor Philox replay was changed.
