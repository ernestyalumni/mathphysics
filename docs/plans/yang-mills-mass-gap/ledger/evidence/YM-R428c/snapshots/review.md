# Review before launch

A Claude Sonnet reader received the integer graph format, column
definitions, metric and output convention only. No implementation,
measurement rows or data files were supplied. The CPU code rotates
three blocks of four edge labels, builds incoming sparse rows once,
and uses prefix differences for the action of D S on projected
vectors. Its metric is calculated directly with integer factorials.
The two signed cyclic terms are symmetric under reversing the
generator. The CPU cut index is the original word ordering filtered
at degree d. The input checks in the preparer pin the actual graph
and expanded vectors even though the independent reader accepts a
more general format.

The GPU code builds compact indices per degree for the incoming
rows and reduces each 256-bit signed integer by Horner with sign
extension. The GPU computes R0 and D in the field. A single shift
and add in the Horner loop fits an unsigned 64-bit integer.
The reciprocal reduction uses floor(2^64/p), since p is odd.
The floor of the resulting approximate quotient undershoots by
at most one. All reduced terms are below p, and a shared sum
has at most 8168 terms each bounded by 96 p. The one-hop action
has at most 96 summands. No field sum can wrap at 64 bits. The
independent direct result must match every residue as well as the
centered lift in the full test.

The six geometric generators in preparation include the two
transpositions needed for E and T. The projector on E is applied
to the full vector before any caps. In particular projecting only
the six seed entries would leave the possible sign contamination
in the rounded Q coordinates. The trial files and their K5c3
origins stay unchanged.
