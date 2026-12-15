# K5c5 registration. A certified count of open-cube gap returns

K5c3 05e2d48e found the open SU(2) gap above six at 7/8
and below six at one. K5c2 a40214d5 proves strict increase
over the free value for all 0<c<=0.72, c=|u|. This new
follow-up asks whether there is exactly one positive return
to six in 0<c<=2. Use the same full physical rotor with
all spins, twelve links, six plaquettes, no windings.
No new eigenvalue estimates from a fitted curve are allowed.
Neighboring columns only supply trial vectors whose residuals
will be bounded for the entire parameter interval.

## 1. Prescribed trial data

Use the canonical K5c1 binary and the K5c3 expanded output
with verified SHA-256, degree cut 20 only. Set Q=K>=9,
B=Q(K-cM)Q, M=S/2, x=QMw, N=<w,w>, and use the G,A,E,T
marks of K5c3, G and A both the uniform face vector.
For each s, take the 12 stored trials at c=k/8, k=5..16.
For a stored trial vector Y from K5c3 use y_k=-Y/c, since
the right hand side there was -cx. The intended target
is (B-z)^(-1)x. The actual root is not an input.

For k=5..15 form the exact symmetric Gram matrix of

 x, y_k, y_(k+1), K y_k, K y_(k+1), Q M y_k, Q M y_(k+1)

in this order, using the physical metric and dividing by
N. The columns reach at most degree 24. Retain all
upper-triangular pairs including zeros, 11*4*28=1232.
Compare against another model family's CPU implementation.
Verify the normalized x squares 11/4,11/4,5/4,5/4 in
G,A,E,T and each symmetry of K and Q M Q. Include the
blocked outgoing-shell control at c=1, and check that
omitting the minus in -Y/c fails at least one positive
resolvent variational lower bound.

## 2. Enclosures for a fixed cell

For any [l,r] inside [k/8,(k+1)/8], put gamma equal to
the smaller of the two K5c2 threshold-nine endpoint
floors. It is a common lower bound on B through (k+1)/8
for both signs of c by convexity and center symmetry.
Use y(q)=(1-s)y_k+s y_(k+1), s=8q-k.
For a trial y define normalized scalar products
 a=<x,y>/N, n=<y,y>/N, h=<y,Ky>/N, m=<y,QMy>/N,
 L(c,z;y)=2a-h+zn+cm,
 R(c,z;y)=||x-Ky+c QMy+zy||²/N.
Then the normalized resolvent m_s(c,z)=<x,(B-z)^(-1)x>/N
belongs to [L,L+R/(gamma-z)]. It increases separately
in c>=0 and z<gamma by the center-even series and the
positive resolvent derivative. Bound it on a rectangle by
using y(l) at the low corner for L and y(r) at the high
corner for the upper endpoint.

For e(c)=-E0(c), use that it is increasing on c>=0 by
even concavity of the lowest energy before sign reversal.
At either endpoint q>0 take G data and y(q). Find the
positive root of
 (1+q² n)t²+[6-q²(2a-h+q m)]t-3q²/2=0.
Round down and up at 10^-16 by exact integer square root.
The rounded lower value bounds e(q) below. At the rounded
upper t, add q² R(q,-t;y(q))/(gamma+t) for the upper
bound, since the exact scalar vacuum equation is increasing
in t with derivative >=1. Thus the whole cell has
 e in [e_l,e_h] from the outer two endpoints.
Require e_l>0 and e_h<6<gamma.

At z=6-e define
 D_s=e+delta 3c²/(2z)-c² m_s(c,z), s=A,E,T
with delta=1 only for A. Use the direct interval bounds
 e_l+delta 3l²/(2(6-e_l))-r² m_hi,
 e_h+delta 3r²/(2(6-e_h))-l² m_lo.
Here the m range is on [l,r] times [6-e_h,6-e_l].
For the G resolvent use instead [-e_h,-e_l].

## 3. Derivative test on the preregistered crossing window

For G and A, use the single fixed trial y((l+r)/2)
independently for each sector. With z_lo,z_hi as above
and Rmax the maximum at the four corners, put

 err=up_sqrt(Rmax)/(gamma-z_hi),
 b=2 up_sqrt(n) err+err².

Use the least upper square-root grid point in units 10^-16.
The true derivative m_z lies in [max(0,n-b),n+b] and
m_c in [max(0,m-6b),m+6b] throughout the rectangle.
The subscript c is a partial derivative with z held fixed.
Require nonempty intervals. Write
 e'=(3c/e+2c m_G+c² (m_G)_c)/
      (1+3c²/(2e²)+c² (m_G)_z).
Use the upper numerator and lower denominator for an
upper bound on e'. Then form the direct upper bound on

 D_A'=e'[1+3c²/(2 z²)+c²(m_A)_z]
             +3c/z-2c m_A-c²(m_A)_c

using z=6-e. Require this upper bound strictly negative.
The derivative estimate uses the exact resolvent vector,
not a derivative of the interpolating columns.

## 4. Fixed decisions

Partition [0.72,2] at 0.91,0.97 and all interior k/8.
Use exact rational cuts and test each closed starting cell.

- Below 0.91 inclusive, require all three lower D positive.
- Above 0.97 inclusive, require the upper A value negative.
- On [0.91,0.97] require both E,T lower D positive and
  the A derivative upper strictly negative.

If a required sign fails, subdivide into the two equal
closed halves and retry down to depth 12 from that cell.
Retain failed leaves explicitly. A single failed leaf
withholds the uniqueness conclusion. Never infer a sign
from samples alone. Provide the final leaf partition with
each sufficient margin rounded down in integer units of
10^-16. Verify the full covering, all marks, inclusion of
endpoints, gamma and the derivative controls independently.
Both readers must agree on every recorded integer margin.
Zero rounded positive margins count as unresolved.

If the complete test passes, bracket the unique crossing
on the millionth grid. Separately bisect [910000,970000]
as integers, mid=floor((lo+hi)/2). In the first pass
advance lo only on strict positive A lower bound at
mid/10^6, otherwise decrease hi. In the second pass
decrease hi only on strict negative A upper bound, else
increase lo. Take the first lo and second hi when each
pair is consecutive. This selects sufficient endpoints
without assuming monotonicity of the computed bounds.
Require both signs verified at the reported endpoints.
If any step fails, report the successful subintervals
and the remaining gap.

Prediction before constructing any new moments: there is
exactly one positive crossing through two, it lies between
0.93 and 0.96, and these tests certify it in a bracket
of width at most 0.0002. Predict no unresolved leaf, and
that the E and T signs are positive on the entire central
window. A failure of these particular inequalities alone
does not contradict uniqueness. Retain the K5c3 point
comparisons independently of this stronger test.

Run on one niced CPU with fresh snapshots in STATUS,
freeze all sources before each calculation, use blinded
independent arithmetic reductions and keep the original
files on any failure. This numerical proof attempt is
confined to the original open geometry.
