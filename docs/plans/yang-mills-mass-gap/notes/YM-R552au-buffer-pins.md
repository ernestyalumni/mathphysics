# YM-R552au. Pinned holonomy tests for the tile estimate

## Result

The SU(2) tile estimate of R552at cannot use a buffer of
radius polynomial in \(\log(2+\log(1/a_k))\).
An Abelian version fails even for the full buffer by magnetic
flux. The same embedded Abelian pins admit a strictly clean
SU(2) filling by a smooth core. The long-buffer SU(2)
probability estimate remains open.

## Labels

**Conjectured** for the paper constructions. **Source-claims**
for the schedule, flag definition and chord convention. The
Abelian control uses its own Haar law and has no implication
of nonexistence for the full SU(2) law.

## Evidence

### 1. Short buffers fail for the actual group

Use R552at `d0e572879` (4). Write \(t\) for the threshold and
\(s=\log(1/a_k)\). The normalized matrix chord for fundamental
SU(2) is \(2|\sin(\theta/2)|\) at eigenangles \(\pm\theta\),
by `chord_price`. For \(0<t<1\) set
\(\alpha=2\arcsin(t/2)\). A clean site requires every incident
plaquette to have angle at most \(\alpha\). Here
\[
 t=\widehat\beta_k^{-1/2}
       \exp((\log\log\widehat\beta_k)^2)=s^{-1/2+o(1)} ,
 \qquad \alpha\sim t .
\]
The tile side is between \(p_0\) and \(2p_0\) with
\(p_0=O(\log^4(2+s))\).

Replace the buffer \(r\) in that estimate by an integer \(b\).
If
\[
                   (2p_0+2b+6)^2\alpha <\pi/2,                 \tag{1}
\]
there is a tile \(T\), a union of other tiles \(A\) and an
open set of exterior pins for which the numerator is zero
and the denominator positive. This holds for any everywhere
positive finite density as in R552at. In particular it rules
out \(b=o(t^{-1/2})\) at large \(k\).

Use a 12-plane at coordinates 3 and 4 in the interior of \(T\).
Take a rectangular lattice loop enclosing the projection of
\(N_b(T)\) on that plane and two sites farther out on each
side. Its edges have bases outside the integration region,
and the number of enclosed plaquettes is at most the square
in (1). Take \(A\) to be all tiles meeting this filled rectangle
except \(T\). The loop may be chosen in a nonwrapping lift.
On \(\mathcal H_{A\cup T}\) its angle is at most the number
of enclosed faces times \(\alpha\). Indeed append plaquettes
row by row, cancel shared edges, and use conjugation invariance
and subadditivity of the unit quaternion distance to one. In
particular any exterior with loop angle above \(\pi/2\) forbids
the event.

For compatibility with \(\mathcal H_A\), realize a center sheet.
Set the 2-links at one fixed interior second coordinate to
\(-1\) on an interval of first coordinates starting well inside
the projection of \(T\) and ending far outside the rectangle
and the tiles it meets. Use all third and fourth coordinates.
Set every other link to one. Only 12-plaquettes at the two
jumps have nonidentity holonomy. In the selected plane the
inner one has all its vertices strictly inside \(T\). Its
copies in the transverse directions are in tiles with the
same first two intervals as \(T\), hence none touch \(A\),
whose tiles all have the selected transverse intervals. The
far jump also misses \(A\). The pinned loop has holonomy
\(-1\). All required clean inequalities for \(A\) are strict.
Small open product neighborhoods therefore work, including
a positive-measure set of exterior values. At the proposed
\(r=hL\) of R552at the left side of (1) diverges. The short
buffer argument stops there.

### 2. Long buffers and a commuting control

Consider the literal analog on diagonal links with product
U(1) Haar and the same \(t\) and tile geometry. For large \(k\),
even R552at's full \(r\) cannot give a positive lower factor
uniformly in the tile and other clean constraints. The proof
uses a three-dimensional cube in a single time slab.

On a large lifted spatial box place the origin at a cube center
so lattice vertices have half-integer coordinates. Construct
time-independent links with unit temporal links, and with
the following properties, proved in Section 3.

* Outside radius \(R_0\) every plaquette is strictly clean,
  where \(R_0=O(t^{-1/2})\) with a sufficiently large constant.
* The oriented sum of the principal Abelian plaquette angles
  on a large enclosing cubical surface is \(2\pi\) up to sign.

Take the surface a distance greater than \(3r+10R_0+20p_0\)
from the origin and allow ample additional box margin. All
sizes fit in large tori since \(k\) is fixed first. Complete
the links arbitrarily farther out, allowing return flux away
from the specified region. Use a time coordinate in the
interior of one time interval of the tiling. List all tiles
meeting the filled spatial cube at that time. Put those
intersecting a central ball of radius \(2R_0+10\) at that
time in a list \(\mathcal T\), and let \(A\) be the union of
the others. Enlarge the original spatial construction to cover
the listed tiles plus several lattice layers. Then
\(\mathcal H_A\) holds strictly. Denote by \(W\) the indicator
that the boundary links are in a small neighborhood of the
constructed ones where all surface angles remain away from
the principal cut and the flux stays fixed. This is possible
because the sum is an integer multiple of \(2\pi\) by link
cancellation on the closed surface.

The integral with \(W{\bf1}_{\mathcal H_A}\) is positive.
The one imposing in addition clean status on every tile of
\(\mathcal T\) is zero. Indeed on every elementary spatial cube
all six oriented angles would sum to a multiple of \(2\pi\)
of absolute value at most \(6\alpha<2\pi\). Summing these
zero identities forces zero boundary flux. Yet \(W\) depends
only on the exterior of every \(N_r(T)\) for \(T\in\mathcal T\).
Applying a positive version of R552at (4) successively as in
its (5) would give a positive final integral. This contradiction
handles the almost-everywhere pin quantifier without having
to choose a particular tile at which clearing fails.

This construction uses commuting links **also in the interior**.
The Abelian identity used for the six angles does not apply
to an unrestricted SU(2) filling.

### 3. Same pins with a noncommuting clean core

Identify the Lie algebra with imaginary quaternions, with
bracket twice the cross product. For spatial position \(x\ne0\)
write \(n=x/|x|\), and take the one-form
\[
            B=-\tfrac12 n\times dn .
\]
The covariant derivative \(dn+[B,n]\) vanishes by the vector
triple product. Differentiating in two constant coordinate
directions \(i,j\), and writing \(n_i=\partial_i n\), gives
\[
 F_{ij}=\partial_iB_j-\partial_jB_i+[B_i,B_j]
        =-n_i\times n_j+\tfrac12 n_i\times n_j
        =-\tfrac12 n\, n\cdot(n_i\times n_j).                   \tag{2}
\]
Use edge transports for \(\dot U=-B(\dot x)U\), taking inverse
transports as link matrices in the convention mapping final
to initial fiber. At the vertices choose frames sending \(n\)
to a constant unit imaginary quaternion \(I\). Covariant
constancy means all transformed links commute with \(I\).
Thus they belong to its diagonal circle, including near the
origin since no edge hits the singularity.

On each square face avoiding the origin the frame can be made
smooth on that face. In fact its radial image lies in an open
hemisphere since one half-integer coordinate is constant.
Rotating the hemisphere center to \(I\) and then using shortest
rotations to align the point gives such a frame. In it the
connection commutes with \(I\), and the flux angle modulo
\(2\pi\) is, up to a common orientation sign, half the oriented
area of the radial image by (2) and ordinary Stokes on the
face. Changing the vertex frames by elements of the circle
does not change the angle. On distant faces the area is
\(O(|x|^{-2})\) by the derivative of \(n\), so there is no
branch ambiguity there. The radial images of the outward faces
of the enclosing surface tile the unit sphere, giving the
announced flux and strict distant cleanliness. Extend constantly
in the time direction.

Now replace \(B\) by
\[
                  B_R=\chi(|x|/R)B ,
\]
where \(\chi\) is smooth, zero up to one and one from two
onward, and extend by zero at the origin. Take the same vertex
frames. These new link matrices agree exactly with the previous
ones on edges lying outside radius \(2R\). The curvature has
uniform norm at most \(C/R^2\) for an absolute constant depending
on \(\chi\). Indeed \(B=O(1/|x|)\), its derivative is
\(O(1/|x|^2)\), and \(\nabla\chi=O(1/R)\) on the transition
annulus. For every unit square its holonomy angle is at most
the integral of the curvature norm. To see this directly
choose a frame by parallel transport along the left edge
and then each horizontal line. The horizontal coefficient
vanishes everywhere, the vertical one vanishes on the left,
and the right vertical coefficient is the horizontal integral
of the curvature in this frame. Bound the path length on the
right edge. Time plaquettes are trivial.

Choose \(R\) a large fixed multiple of \(t^{-1/2}\) so that
\(C/R^2<t/2\), and \(R_0\ge 2R+4\) of the same order. All
plaquettes in the construction are then strictly clean. The
time-independent modification can be used through the full
time circle. The two fields agree outside the spatial core
and on the pinned surface. In particular the SU(2) integral
with all the selected tiles clean and the analogous open
boundary restriction is positive by continuity. This shows
why the commuting contradiction does not settle (4) of
R552at. It supplies no quantitative Haar ratio and does
not address arbitrary additional pins.

### 4. Source checks

`FAT` denotes the path of `YM-R552at-tile-erasure.md` in the
notes directory. These commands displayed the conventions.
`S` is the local November source repository, `V` its pin
`c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show d0e572879:$FAT |sed -n '23,31p;52,61p'
git show d0e572879:$FAT |sed -n '84,116p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Gauge/MatrixGroup '114,129p;169,179p'
so YM/RG/Masks '33,42p'
so YM/RG/History '70,76p'
```

## Not done / not checked

**GAP:** No decision on the full buffer SU(2) probability
estimate, avoidance pressure or weak variance estimate.
The explicit filling is for a particular class of pins.
No measurements.

## Resume here

Review the incidence of all plaquettes at the tile boundary
and the flux normalization in (2). Test whether R552at can
use a bound averaged over the exterior law in place of the
uniform conditional probability.
