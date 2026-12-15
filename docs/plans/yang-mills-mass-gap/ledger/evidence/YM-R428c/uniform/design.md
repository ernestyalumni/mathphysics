# K5c7b. Registration for a uniform open-cube trial certificate

## Question

Can the rank-seven Y rule of K5c6b `23d2779d` be
certified at **all** \(0\le c\le2\) and **all real**
propagation times \(2\le p\le256\) on the open spatial
SU(2) cube of K5c1? The answer requires uniform estimates
between trial nodes. No inference about spatial volume
or the lattice spacing is permitted from this geometry.
Use K5c7a's complete residual forms at `711b81a4`
and the fixed lower forms of K5c2 `a40214d5` and K5c3
`05e2d48e`. Use only training couplings
\(0,1/2,1,3/2,7/4\), total degree twenty and the three
link caps \(J=3,4,5\), examined separately. The Y space
contains the free seven-dimensional seed P. As before
retain two scalar, two E and three T states using the
lowest two scalar Ritz roots and lowest root of each
other type. The trial subspace for the small Ritz problem
is the same for the whole parameter interval.

## Certificate

Write \(B=Q(K-cM)Q,\ Q=1-P,\ M=S/2,\ x=QMw\),
\(N=\langle w,w\rangle\), with the unnormalized face
representative w for A,E,T. Use the A data also for the
ground G. Set \(\delta=1\) for G,A, zero otherwise.
For any q in the corresponding Q trial span put
\[
 \begin{aligned}
       r&=c x-(B-z)q,\\
       F&=6-z+\delta\frac{3c^2}{2z}
               +\frac{\langle q,(B-z)q\rangle-2c\langle x,q\rangle}{N}.
 \end{aligned}
\]
For G parameterize \(z=-c^2 b\), with the pole interpreted
as \(-3/(2b)\) including at c zero. For the positive
branches use \(a=z\). For G set \(a=b\).
Group r by K5c7a bucket h and put
\[
 \gamma=411/64,\qquad d_0=\gamma,\qquad
 d_h=\gamma+h-33\quad(h>0),\qquad
               \epsilon=\sum_h\frac{\|r_h\|^2}{N(d_h-z)}.
\]
By completing the square both the true and projected scalar
Schur functions at this argument are in \([F-\epsilon,F]\).
The true one is smaller. The derivatives on the positive
branch are at most \(-1\). The ground functions have
derivative in b at least \(c^2+50/3\) within \([1/5,3/10]\),
which brackets both roots. Thus \(|F|+\epsilon\)
is an upper bound for the trial positive energy excess.
For the ground multiply it by at most \(12/62\).
The proof and all branch qualifications will be supplied
with the result. The numerical test only establishes
bounds on these explicit polynomials and denominators.

## Witness proposal, independent of acceptance

Define the Q basis vectors \(v_i=u_i/U\), with
\(U=10^{18}\) and u as in K5c7a, **including the factor
three on E** from its integer projection. The coefficients
of the trial vector will compensate for this scale.
For each of eight intervals write \(c=(j+t)/4\),
\(0\le j<8,\ 0\le t\le1\).
Represent a and the coefficients of \(q=\sum_i y_i v_i\)
by degree-eight polynomials interpolating their values
at \(t=l/8,\ l=0,\dots,8\). Propose node values by solving
the small Galerkin equation
\[
        \langle v_i,(B-z)q\rangle=c\langle v_i,x\rangle
\]
and bisecting the resulting scalar F near its root.
Use the negative parameter b in \([1/5,3/10]\) and
the positive z in \([1,49/8]\). At zero use the exact
values \(1/4,6,6,6\) and zero vectors. Use high-precision
arithmetic for proposals, nearest grid
\(10^{-30}\) for witness integers. There are 65 distinct
nodes per cap and type. Store rows

    J type m a y1 ... yn

where type is G,A,E,T in that order, m is 0 through
64 for \(c=m/32\), and the variables a and y are scaled
integers. No assertion depends on precision of the solve.
If proposal arithmetic fails preserve the input,
register corrections and require the same acceptance test.

## Directed verification

On each of the four closed quarters of every t interval
use **degree 36 Bernstein coefficients**, elevating also
lower-degree polynomials. Enclose each polynomial by its
smallest and largest coefficient on that cell. Apply
to \(a,z,a F\), and to \(\|r_h\|^2/N\) individually.
Compute all of these as exact rational polynomials.
The pole cancellation precedes arithmetic. No polynomial
has degree above 36. Let
\[
 \begin{aligned}
       L_a&=\min\mathrm{Bern}(a),\qquad
       U_a=\max\mathrm{Bern}(a),\qquad
       Z_*=\max\mathrm{Bern}(z),\\
       D_F&=\max|\mathrm{Bern}(aF)|/L_a,\qquad
       D_h=\frac{\max\mathrm{Bern}(\|r_h\|^2/N)}{d_h-Z_*}.
 \end{aligned}
\]
Require \(1/5\le L_a\le U_a\le3/10\) for G.
For positive branches require \(1\le L_a\le U_a\le49/8\).
Require all denominators positive, all upper squares
nonnegative and \(Z_*<\gamma\). Compare exactly between
independent readers using decimal grid \(A=10^{24}\).
Emit rows

    J type m floor(A La) ceil(A Ua) ceil(A Z*) ceil(A DF) ceil(A D0) ceil(A sum_{h>0} Dh)

where m is the left cell index \(4j+i=0,\ldots,31\)
in units \(1/16\) of c. Take the ceilings of the
three **separate** error terms as shown and sum the
integers. This sum divided by A must be at most
\(2/10^6\) on G, \(39/10^6\) on A,E,T. A uniform
pass for a cap requires every test on all its cells,
with no substitution of one cap for another between
cells. For a failed cap report the initial consecutive
passing cells, first missing certificate and any later
pass. A miss does not imply failure of the trial.

## Consequences, predictions and controls

- Require independent agreement at every one of 384
  exact cell rows. Require a constant and a linear
  test of Bernstein elevation. Count nonzero high-shell
  contributions. At c-interval \([31/16,2]\), A, J=5,
  expect a nonzero omission error above degree 20.
  Log how much would be lost by setting it to zero.
  Check the interpolation nodes, including coincident
  endpoints, and the fixed K5c7a digest.
- Predict a complete pass at J=5, and a miss at J=3
  near two. J=4 is the main open test. Expect a full
  certificate through \(c=1\) at J=4. Preserve the
  same error thresholds even if prior sample values
  suggest a stronger claim.
- On any common certified interval the one-sided
  energy errors are at most \(3.9\,10^{-7}\) for
  the vacuum and \(3.9\,10^{-5}\) for the six
  excitations. Test the K5c4b primary criteria using
  these inequalities and an analytic tail conversion
  valid for every real \(2\le p\le256\). The extra
  target is .99 retention **against all excited heat
  weights**, with common true vacuum reference,
  throughout \(16\le p\le256\). This needs a separate
  discarded-state proof.
- Use two independent exact readers. Freeze the
  witness generator and verification before measuring
  and retain the exact witnesses on Expansion. Use
  niced CPU jobs after fresh coordination.
