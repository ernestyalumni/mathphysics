# YM-R428c K5c5. A unique positive return to the free gap on the open cube

## Proposed result

Take the physical SU(2) rotor on the twelve links of the
open spatial cube. Fix its spatial mesh. Write
\(H=K-uS/2,\ c=|u|\) in K5c1 normalization. Conditional
on the K5c1 tensor at `8745f2a9` and the K5c2
complement and initial interval at `a40214d5`, the
following result is supported by two exact arithmetic
implementations of the interval certificate.

There is exactly one \(c_*\in(0,2]\) with
\(\Delta(c_*)=6\). It satisfies
\[
            0.944484<c_*<0.944498.
\]
The gap is strictly larger than six on \(0<c<c_*\) and
strictly smaller on \(c_*<c\le2\). The first excitation
at the crossing is the uniform cubic singlet. The
ground and first excited branches remain separated from
one another there. This is a return to the **free value**
of a positive finite-geometry gap. It says nothing about
a critical point or a change of phase.

K5c3 at `05e2d48e` proved at least one return between
7/8 and one. Its trial vectors supply inputs here, with
the right hand side rescaled as below. The new comparison
covers entire closed intervals and checks a derivative
near the zero. It does not assume that the gap itself
is monotone on either side of the crossing.

## 1. The scalar whose sign matters

Keep the physical Hilbert space of K5c1, with K5c2's
P and Q projections, \(M=S/2\), \(B=Q(K-cM)Q\).
For the unnormalized mark w of a face sector, write
\(x=QMw,\ N=\|w\|^2\) and
\[
 m_s(c,z)=\langle x,(B-z)^{-1}x\rangle/N .
\]
The two labels G and A use the **same** uniform mark and
resolvent. They will have different trial vectors because
G is tested near the negative vacuum energy.

Write \(e(c)=-E_0(c)\). It is increasing for \(c\ge0\)
in the non-strict sense by evenness and concavity of
the lowest energy. For \(c>0\) the vacuum and uniform
mark trial gives \(e>0\). Put \(z=6-e\). On the region
\(0<z<\gamma\le B\) define the three scalars
\[
 D_s=e+\frac{3\delta c^2}{2z}-c^2 m_s(c,z),
 \qquad s=A,E,T,\quad \delta=1_{s=A}.
\]
These are the Schur scalars of K5c3 (1) evaluated exactly
six units above the vacuum. If all three are positive,
only the negative vacuum pivot contributes below z.
If \(D_A<0\), at least two ordered energies are below z.
If \(D_A=0\) and \(D_E,D_T>0\), the first excitation is
at z. Thus the respective gap statements are \(>6,<6,=6\).
No further assertion on the ordering of E and T is needed.

On adjacent knots \(k/8,(k+1)/8\) take \(\gamma\) to be
the smaller K5c2 lower bound at threshold nine. The
endpoint bounds concern the full Q form. They hold
for both signs of c by the matched center flip and
extend between signed endpoints by affine interpolation.
For \(z<\gamma\), each \(m_s\) increases separately in
z and nonnegative c. For z use the derivative of the
inverse. For c insert \(d=(K_Q-z)^{-1}\) and
\(J=d^{1/2}QMQd^{1/2}\). The center flip fixes x and
reverses J. Averaging the two inverses of \(I\pm cJ\)
in this matrix element gives \((I-c^2J^2)^{-1}\).
Both endpoint forms are strictly positive after the
shift. The bounded operator J is compact, so the
denominators stay positive. This supplies the asserted
monotonicity even though matrix entries can have either
sign. In particular endpoint estimates for m on a
rectangle are valid. They would not suffice for D
without enclosing its other factors as well.

## 2. Uniform error from exact scalar products

Normalize all scalar products and squared norms in this
section by N. For a real trial y in Q define
\[
 L=2\langle x,y\rangle-\langle y,(B-z)y\rangle,\qquad
 R=\|x-(B-z)y\|^2.
\]
Completing the square gives
\(L\le m_s\le L+R/(\gamma-z)\).
The K5c3 probes at cut 20 approximate
\((B-z)^{-1}(-cx)\). Divide those columns by \(-c\)
at the knots and interpolate linearly to obtain y.
Only the vector is interpolated. The inequality uses
the original operator at the argument being tested.

All needed entries are Gram products of x, the two
neighboring columns, their K images and their Q M Q
images. Every image stays within total degree 24.
In particular, R includes leakage through the input
degree cut. No value from that omitted part is silently
set to zero.

For the ground equation
\[
 G(e)=6+e-\frac{3c^2}{2e}-c^2 m_G(c,-e)=0,
\]
we have \(G'(e)\ge1\) at fixed c, and the same is true
after replacing m by L with y fixed. The replacement
increases G. Its positive root t is a lower bound for
e and obeys
\[
 (1+c^2\|y\|^2)t^2+
  [6-c^2(2\langle x,y\rangle-\langle y,B y\rangle)]t
       -3c^2/2=0 .
\]
For rounded endpoints \(t_-\le t\le t_+\), use
\[
 t_-\le e\le t_++c^2R(c,-t_+)/(\gamma+t_+).
\]
This uses the actual rounded upper endpoint in the
residual. On a cell \([l,r]\), the lower estimate at l
and upper estimate at r enclose e throughout. Both
readers check \(0<e_l\le e_h<6<\gamma\).

## 3. A derivative test near a candidate zero

Take the rectangles with \(l\le c\le r\) and either
\(-e_h\le z\le-e_l\) for G, or
\(6-e_h\le z\le6-e_l\) for a positive test. For value
bounds on each use the two monotone corners. For a
derivative bound use **one fixed trial y** per rectangle,
at the midpoint in c. Since the residual vector is
affine in \((c,z)\), the squared residual is convex.
Its maximum is attained at a corner. Set
\[
 \epsilon=\sqrt{\max R}/(\gamma-z_{\rm hi}),\qquad
 b=2\|y\|\epsilon+\epsilon^2.
\]
The vector \((B-z)^{-1}x\) lies within \(\epsilon\) of y.
Consequently
\[
 |m_{s,z}-\|y\|^2|\le b,\qquad
 |m_{s,c}-\langle y,QMy\rangle|\le6b .
\]
The partial derivatives are nonnegative by Section 1.
The bounds use the true derivatives of the resolvent,
so the motion of the trial column never enters.

The negative ground root is simple by K5c3. Implicit
differentiation gives
\[
 e'=\frac{3c/e+2c m_G+c^2 m_{G,c}}
           {1+3c^2/(2e^2)+c^2m_{G,z}},\qquad
 D_A'=e'(1+3c^2/(2z^2)+c^2m_{A,z})+
             3c/z-2c m_A-c^2 m_{A,c}.
\]
Use the negative rectangle in the first equation and
the positive one in the second. All individual
nonnegative terms are bounded in the required direction.
The registered comparison tests \(-D_A'\) together
with \(D_E,D_T\).

## 4. Certificate and scope

The design is `6f8235ea` and the implementations are
`5c515bf9`. All 1,232 scalar products agreed. The
partition has maximum subdivision depth seven and the
two implementations match on all 365 closed cells
and 34 further point tests. A second union check sums
endpoint multiplicities separately on each of the
three intervals. The least sufficient margins rounded
**down** in units of \(10^{-16}\) are as follows.

| Region | Conditions | Cells | Minimum integer margin |
|---|---|---:|---:|
| [0.72,0.91] | \(D_A,D_E,D_T>0\) | 155 | 132138621124 |
| [0.91,0.97] | \(-D_A',D_E,D_T>0\) | 16 | 11303671425618 |
| [0.97,2] | \(-D_A>0\) | 194 | 167941740625 |

There were no unresolved cells. The first and last
regions give opposite signs at the endpoints of the
middle interval. The derivative and the other two
signs there give exactly one zero. K5c2 covers the
remainder down to every positive c. The sufficient
point signs at 0.944484 and 0.944498 have margins
187551023 and 92732464 respectively in the same
units. The interval width \(14\cdot10^{-6}\) satisfies
the preregistered threshold. The point bisections
select verified endpoints without relying on numerical
monotonicity of the approximants.

Use `ledger/evidence/YM-R428c/cross` as SRC. GRAPH
is the verified K5c1 binary and TRIALS is K5c3's
`expanded.txt`, reproducible from `trials.txt` via the
standard-library `levels.py expand` command in K5c3.
The check uses the sibling `floors` and `levels` sources.
Run in a new output directory.

```sh
python3 -I -B "$SRC/moments.py" "$GRAPH" "$TRIALS" >products.txt
python3 -I -B "$SRC/gram.py" "$GRAPH" "$TRIALS" >other-products.txt
python3 -I -B "$SRC/sweep.py" cells >sweep.log
python3 -I -B "$SRC/interval.py" other-products.txt "$SRC/../floors/certified.txt" cells.txt >other-cells.txt
python3 -I -B "$SRC/cover.py" >cover.log
python3 -I -B "$SRC/sweep.py" compare >verify.log
sha256sum -c "$SRC/results.sha256"
```

The supplied table `primary.txt` lists k, mode L/M/R,
the two rational endpoints, subdivision depth and the
integer margin. Depth minus one designates individual
point probes used in bracketing, including intermediate
unsuccessful probes. `products.txt` supplies the exact
Gram matrices for a replay starting at the interval step.
Sol independently checked the scalar, monotonicity and
derivative argument on paper. This is a candidate
computer-assisted result pending separate source review.
The positive return on this open graph carries no claim
about a periodic lattice at fixed physical volume, nor
about the continuum limit.
