# YM-R508. Exact finite checks of the covariant Wilson reference and Hessian

Check Sections 1–2 of R507, *A covariant reference field for the
ordinary one-step residual*, on two periodic four-dimensional fine
lattices. The ordered extents are \((4,4,4,4)\) and \((4,6,4,4)\).
Fine coordinates use the first coordinate as the fastest digit.
The coarse cell is \(a(x)=\lfloor x/2\rfloor\). The positive link lift
is \(1\) inside a cell and \(W_{a(x),\mu}\) when \(x_\mu\) is odd,
including the periodic seam. Use the first-parity rooted forest.
A positive link at parity \(p\) is a forest link when bit \(\mu\)
and all preceding bits vanish, a prescribed second half when
\(p=2^\mu\), and free otherwise. Test that every forest link is the
identity and all straight two-link products from even roots copy
the prescribed \(W\).

## Exact fields and directions

Use Hamilton quaternion units \(i,j,k\). Write \(R(b,s)\) for the
unit quaternion with scalar \((1-s^2)/(1+s^2)\) and vector
\(2s/(1+s^2)\) on axis \(b\), with axes numbered \(0,1,2\).
Put \(u(a)=3a_0+5a_1+7a_2+11a_3\), and use the periodic ordered unit
list \(\mathcal U=(1,i,j,k,-1,-i,-j,-k)\).
The identity frame \(m=0\) has \(g(a)=1\).
For nonidentity gauge frames \(m=1,2\) take
\[
g(a)=\mathcal U_{(u+2m)\bmod 8}\,
 R((u+m)\bmod 3,((u+3m)\bmod 5-2)/5)
\]
except at \(a=0,e_0,e_1\), where frame 1 uses \(1,i,j\), and frame 2
uses \(1,R(0,2/3),R(2,-3/5)\). The two outgoing links at the origin
are noncommuting in both pure-gauge frames. Use coarse links
\(W_{a,\mu}=g(a)V_{a,\mu}g(a+\hat\mu)^{-1}\).
Frames 0, 1 and 2 have \(V=1\). Frame 3 uses \(m=1\), with
\(V_{a_*,0}=R(0,1/29)\). Frame 4 uses \(m=2\), with
\(V_{a_*,0}=R(0,1/17)\) and \(V_{a_*+\hat0,1}=R(1,-1/23)\).
All other seed links are identity. The seam anchor is
\(a_*=(n_0-1,n_1-1,0,n_3-1)\), where \(n\) is the coarse shape.
Use the additional coarse gauge rotation
\[
h(a)=\mathcal U_{(3u+1)\bmod 8}\,
 R((u+1)\bmod 3,((2u+1)\bmod 7-3)/9).
\]
Rotate the coarse links first and independently lift that rotated field.

On each frame test two exact Lie algebra directions on the free links.
For the probe named `dense`, use the site index \(z\), let
\(p=(3z+7\mu)\bmod 11\), and when \(p<3\) take the seed vector
\((p+1,(-1)^{z+\mu},2-p)/7\). Otherwise it is zero.
The probe named `hinge` uses the fine anchor
\(x_*=2a_*+(1,1,1,0)\).
Put the seed generator \(j\) on \((x_*,0)\) and
\(\operatorname{Ad}_{V_{a_*,0}^{-1}}k\) on \((x_*+\hat0,1)\).
Both links are free, cross coarse boundaries, and share exactly
one positively anchored \((0,1)\) fine plaquette. Turn either seed
direction into the actual direction \(v\) by \(\operatorname{Ad}_{g(a(x))}\).
For the extra gauge rotation use \(\operatorname{Ad}_{h(a(x))}v\).
Keep all other links fixed and use left link velocities.

## Two readers and registered decisions

The primary reader multiplies rational quaternion jets of the four
oriented link factors exactly through order two. It independently
computes the left plaquette velocity by accumulating prefix transports.
If \(b_i\) are the transported link velocities, it uses
\(A=\sum_i b_i\) and \(\dot A=\sum_{i<j}[b_i,b_j]\).
The second reader uses Gaussian-rational \(2\times2\) matrices, tuple
coordinates, and differentiated one- and two-factor insertions.
It obtains the same curl by suffix transports of right velocities and
then converts to left velocities by conjugation with the plaquette.
Both readers compare, face by face,
\[
A=P'P^{-1},\qquad
\dot A=P''P^{-1}-A^2,\qquad
-\tau(P'')=\|A\|^2\tau(P)-\tau(\dot A P).
\]
Here \(\tau\) is normalized trace and the Wilson cost is \(1-\tau(P)\).
An inverted factor has the opposite transported velocity. Compare
exact covariance of the reference links and of \(P,P',P'',A,\dot A\)
under the additional coarse gauge rotation.

- Every fine plaquette with zero or one crossing direction has
  identity reference holonomy. Each with two crossing directions
  copies the positively anchored coarse holonomy exactly, including
  both kinds of seam. The two-copy counts are 384 and 576.
- The counts of nonidentity fine reference plaquettes in the five
  frames on either shape are \(0,0,0,24,44\).
  Frames 3 and 4 must have a curved doubly crossed seam plaquette.
  At least one pure-gauge frame per shape must fail a mutant that
  drops the coarse factor from every positive wrapping link.
- All directions pass the facewise Hessian decomposition and coarse
  gauge covariance. In the three flat frames the full Hessian equals
  the squared curl with zero curvature term. The three gauge-related
  flat frames have identical Hessian sums at a fixed shape and probe.
- For the hinge, the curvature term summed over all faces is
  \(2(P_{\rm seed})_i\), where \(P_{\rm seed}\) is the unrotated
  coarse plaquette at \((a_*,0,1)\) and the subscript is its \(i\)
  component. The two nonflat values are positive, so a mutant that
  drops the commutator from the Hessian fails there. In the three
  flat frames this term is zero.
- Compare the byte-identical canonical case rows from both readers.
  Each row gives shape index \(0,1\), frame index \(0,\ldots,4\), probe
  name, fine/copy/curved/curved-seam counts, number of failed placement
  comparisons under the seam mutant, full Hessian, unweighted curl,
  trace-weighted curl, curvature correction, and SHA-256 over the
  exact \((P,P',P'',A,\dot A)\) tuples of all faces in native site and
  increasing pair order. Rational fields use reduced signed fractions,
  with denominator one implied for integers. Format digest inputs as
  one space-separated tuple of 20 coordinates per face with trailing
  newline. There are 20 rows.

No new Wilson measurements or approximation to a Markov distribution
are needed. Freeze design, reader sources and reduction before tests.
Use one low-priority desktop CPU. A full matrix spectral enclosure is
optional and requires a separate design. This is a finite algebra
control of the reference and the Hessian decomposition. It leaves the
uniform spectral lower bound, local cutoff probabilities, and
successive effective actions to the separate analytic program.
