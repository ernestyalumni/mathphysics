# YM-R473a. Periodic slab repetition exact control

This is the finite Z2 calibration of R473. Use shapes (3,2,2)
and (2,2,2), order as shown. Coordinates start at zero in x,y,z.
Unit cubes, positive-direction links, and plaquettes are anchored
at every site. The two side-two links between the same endpoints
are distinct variables. Each plaquette orientation has axes i<j.
Each plaquette contributes to the boundary of two cubes. Let d_c
be the number of negative boundary faces of cube c.
For q=1/2 and 2/3 compare the uniform-link Haar mean of
q to the power sum_c alpha_c d_c.

Use eight allocations in the order below. The final entry uses
integer remainder in {0,1,2,3}.

| ID | Allocation |
|:---|:---|
| off | constant 0 |
| flat | constant 2 |
| xstripe | 1+x |
| zstripe | 3z |
| checker | 1+((x+y+z) modulo 2) |
| spike | 3 at the origin, 1 elsewhere |
| sparse | 3 at (0,0,0), 2 at (1,1,1), 0 elsewhere |
| mixed | (17x+5y+11z+3xy) modulo 4 |

Use shape order above, then q order above, then allocation order
above. For one allocation output Z for the original variant base,
then x0,x1,...,y0,...,z0,... where xj is the whole array with
slice x=j repeated, then u0,u1,u2,u3 where uj is uniform j.
Output reduced base-ten integers in each Z record.

    Z nx ny nz q allocation variant numerator denominator
    SLAB nx ny nz q allocation axis relation
    CUBE nx ny nz q allocation relation

After the last Z per allocation output SLAB in x,y,z order,
comparing Z(base)^(axis length) with the product of the repeated
slice values in that axis. Output CUBE comparing Z(base)^V with
the product over the V uniform replacements selected by each
site label. The relation is LT, EQ, or GT. Use literal q strings
1/2 and 2/3.

Require byte-identical canonical reductions. Every inequality
must be LT or EQ. Constant allocations and slab comparisons of
patterns constant along the slicing axis must be EQ. Predict
a strict cube comparison for the spike on the odd shape at both
q. The direct algorithm must also check ranks 22 and 14, total
multiplicity, and even Bianchi weights at every cube. Check
reversal of the entire energy histogram for both shapes. Each
complete coordinate sheet has even area, so the all-negative
curvature is an exact coboundary. This reversal check is a
direct-reader control, outside the canonical comparison.

Use a direct GF(2) curvature image and CUDA Gray enumeration,
with exact rational reduction. Use an independently derived
plane-transfer contraction with gauge orbit averaging and exact
rational reduction on another machine. Freeze sources and
binary digests before running. Sample and claim the two RTX
devices, and one low-priority Mac or desktop CPU for the
independent transfer reader. Budget two minutes of GPU time
and 128 MiB per device for the two shapes, and a 15-minute
CPU window. No Monte Carlo draws enter this test. The result
validates finite cubical repetition in this Abelian control.
