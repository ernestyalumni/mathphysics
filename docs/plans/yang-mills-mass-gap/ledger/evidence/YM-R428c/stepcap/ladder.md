## Correction to the ladder ceiling before replay

The primary reader at c2044b45 stopped at the first ladder
of case 16 with directed integer endpoints 0 and 1 for a
ceiling. Its lower bound before rounding crossed zero.
For s>0 every half-line matrix element is strictly positive
because the direct walk of length |i-j| has positive weight
in the exponential. The tail sum is also positive. Use
this sign to return 1 in units of 1/Q only if the directed
upper endpoint itself is positive and at most 1/Q. For
s=0 and all other cases continue requiring agreement
of both endpoints. No arithmetic contract, prediction,
comparison or independent source changed. Keep the
partial case 0..15 records and stderr in the private log.
