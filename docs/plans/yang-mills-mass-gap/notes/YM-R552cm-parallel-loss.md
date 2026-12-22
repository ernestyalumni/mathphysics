# YM-R552cm. Parallel Wilson pairs and the variance lost in one time step

## Result

Freeze a common exterior for disjoint pairs of spatial
links one step apart. If both five-staple sums have norm
at least four, at most one third of the centered variance
passes through that pair. Any number of such pairs pays
two thirds of their jointly exposed score variance once.
There are explicit bounds on simultaneous exceptions and
their change of weight under the CL experiment. Exposure
of the required variance on physical scales remains open.

## Labels

**Conjectured** pending review. **Source-claims** for
CL `acce3bc71` Sections 1–3, CK Sections 1 and 3 and
the normalized face comparison CH (1). All statements
use the full periodic four-dimensional SU(2) Wilson law
at isotropic \(\beta\ge0\). The argument below concerns
the unselected ring. There is no boundary condition
chosen to improve a transition.

## Evidence

### 1. Which variables can be updated together

Take CL with \(C=X_0,\ X=X_D,\ Y=X_{P-D}\), \(2D<P\).
Use every elementary time cut \(Z_i\) starting one
step after \(X\) through \(Z_m=Y\), for sufficiently
late cutoffs. Denote the physical step by \(a_*\).
Take all sides at least four. Use a fixed retained
set of \(M\) coordinates of the CK reveal, possibly
all of them. Histories include the earlier coordinates
even if they are omitted from the sum.

For each term of the CL brackets fix the history
\(R_j\), the probe \(u\) of \(U_j\) and \(0<\theta<1\).
Lift its input law to the **full field** by the mixture
\[
 {\cal M}=(1-\theta)\mathbb P(\cdot\mid R_j)
          +\theta\mathbb P(\cdot\mid R_j,U_j=u).
\]
Here \(\mathbb P\) denotes the issued Wilson probability.
The \(Z_i,Z_{i+1}\) law is precisely \(\nu_i B_i^c\)
of CL (2)–(4). With \(g=g_i(Z_i)\) the score of CL,
\[
 E_i-E_{i+1}=
   \left\langle\mathbb E_{\cal M}
                    {\rm Var}_{\cal M}(g\mid Z_{i+1})\right\rangle .
                                                                    \tag{1}
\]
Brackets sum over \(j\), average over the actual
history, integrate \(q_j(u)\,du\) and then
\((1-\theta)d\theta\). For all coordinates
\(E_m=I(X:Y\mid C)\). We keep the original scores
in (1) through all extra conditioning.

Choose a deterministic set \(A\) of positive spatial
links on the slice with no two in one spatial plaquette.
Each \(e\in A\) specifies the pair \(x_e,y_e\) at that
location on \(Z_i,Z_{i+1}\). Such sets cover the slice
in at most 13 colors by greedy coloring, since one link
meets at most \(4\cdot3\) others in spatial faces.
Use one color at a time. Let \(H\) be **all** links
except these pairs, including temporal links, the other
spatial links of both slices, and the earlier slice
\(X\). In particular the conditioning at \(R_j,U_j\)
involves only \(H\). Both components and hence their
mixture under \({\cal M}\) have the same Wilson
conditional specification given \(H\). This follows
by first disintegrating given \(H\), then conditioning
its law on the readings. It holds for almost every
probe under its prescribed measure. No absolute
continuity of the pinned full field against the
unpinned one is needed.

Given \(H\), the pairs are independent. The one
temporal face joining the two links in a pair gives
the only joint term. Rotating the output by the two
fixed temporal links puts the pair density into the form
\[
  {\rm const}\ \exp\{\beta(b\cdot x+x\cdot y+d\cdot y)\}
                         \,dx\,dy .                              \tag{2}
\]
The vectors \(b,d\) are the sums of the other five
oriented unit staples at the input and output, in
the respective frames. They are functions of \(H\).
Sharing temporal links or staples in the exterior
does not give unconditional independence. No face
uses links of two different pairs.

### 2. A bound uniform in the coupling at good pins

Let \(\rho\) be the norm of conditional expectation
between the centered marginal \(L^2\) spaces of (2).
When \(|b|,|d|>1\),
\[
        \rho^2\le\min\left(1,\frac{3}{(|b|-1)(|d|-1)}\right).   \tag{3}
\]
For \(\beta=0\) the norm is zero. Otherwise let
\(F\) be Lipschitz in quaternion chord distance, with
constant \(L\). Under a unit-sphere tilt of radius
\(t>0\), the covariance matrix of the quaternion
has norm at most \(1/t\) by CK Section 3. Its trace
is at most \(3/t\) by the following comparison.
Write \(r=r_1(t)\) for the axial mean and
\(w=1-3/(2t)\). The trace is \(1-r^2\).
For \(t>3/2\), \(r>w\). In fact \(r(3/2)>0\),
and at a first contact the equation of CK Section 1
would give \(r'=1-w^2-3w/t=9/(4t^2)>w'\).
Thus \(1-r^2\le3/t\) there, and the same bound
is trivial for \(t\le3/2\).

Using two independent tilted draws bounds the variance
of \(F\) by \(L^2\) times that trace. Now extend
\(x\mapsto\mathbb E[F(y)\mid x]\) to the closed
unit ball by using tilt \(\beta(d+x)\). Its derivative
in unit direction \(h\) is \(\beta\) times the
covariance of \(F(y)\) and \(h\cdot y\). Along every
straight chord the radius is at least \(\beta(|d|-1)\).
Cauchy–Schwarz gives Lipschitz constant at most
\(\sqrt{3}L/(|d|-1)\). In the reverse direction
replace \(d\) by \(b\).

The composition on centered input functions is
positive compact self-adjoint with norm \(\rho^2\).
Indeed the kernels relative to the marginals are
smooth on compact spheres at this finite regulator,
and the two maps are adjoints. Any eigenfunction
of nonzero eigenvalue has a smooth representative
by integration. Apply the two Lipschitz inequalities
to a top centered eigenfunction if the norm is
positive. Its Lipschitz constant is nonzero, so
cancellation proves (3). This avoids replacing
a chord by the longer spherical arc.

Call a pair good if both norms are at least four.
Then \(\rho^2\le1/3\). A baseline valid at all
pins is \(1-\rho^2\ge e^{-2\beta}\). Indeed for
two inputs \(x,x'\) the log ratio of the output
densities has range at most \(2\beta|x-x'|\).
The posterior-pair identity and affinity bound of
CL (5), (8) therefore pay at least
\(e^{-\beta|x-x'|}\ge e^{-2\beta}\) times the
input variance for every centered input test.

A coupling-independent strict improvement over
\(\rho^2\le1\) cannot hold at every pin as
\(\beta\to\infty\). Set \(b=d=0\). For one pair
these pins are realizable. The ten other faces
use four spatial staples and one outer temporal
staple at each end. Set the temporal links to
identity and specify each staple via the opposite
parallel spatial link, keeping the transverse spatial
links at identity. Those ten links are distinct at
the stated side lengths. Choose the five unit values
at each end to be the fifth roots of unity in a
circle subgroup, correcting orientations as needed.
Both marginals are Haar and a linear coordinate
transmits with correlation \(r_1(\beta)\to1\).
Open neighborhoods have positive original Wilson
probability and the correlation of that test is
continuous in the pins. This concerns arbitrary
pair probes. It does not exhibit a bad CL score.

### 3. Counting a mode only once

At fixed \(H\), write \(g\) as a function of the
remaining \(x_e\). Expand it orthogonally as
\(\sum_{S\subseteq A}g_S\) in products of constants
and centered marginal spaces, centered on precisely
the coordinates in \(S\). This is the expansion of
the identity by the commuting marginal averages
and their complements. Write \(G=G(H)\) for the good
set. The output maps preserve the constant and
centered spaces, so the images for different \(S\)
remain orthogonal. On term \(S\) the squared norm
factor is at most \(\prod_{e\in S}\rho_e^2\), by
applying one conditional expectation at a time.
Total variance, conditioning further on \(H\) in
(1), therefore gives
\[
 E_i-E_{i+1}\ \ge\
 \left\langle\mathbb E_{\cal M}
 \sum_{S\ne\varnothing}
    (1-\textstyle\prod_{e\in S}\rho_e^2)\|g_S\|_{H}^2
 \right\rangle .                                                 \tag{4}
\]
The norms are in the conditional input product
measure. After \(H\) is given, observing the full
output slice is exactly observing all \(y_e\).
Every term meeting \(G\) earns at least \(2/3\).
Define
\[
 V_i(A)=\left\langle\mathbb E_{\cal M}
                      {\rm Var}_{\cal M}(g\mid H)\right\rangle ,
 \qquad
 V_i(G)=\left\langle\mathbb E_{\cal M}
       {\rm Var}_{\cal M}(g\mid H,(x_e)_{e\notin G,\ e\in A})
                       \right\rangle .
\]
Then
\[
       E_i-E_{i+1}\ge
       \max\{(2/3)V_i(G),\,e^{-2\beta}V_i(A)\}.                   \tag{5}
\]
The good set is determined by the common exterior.
There is no product of penalties over spectator
pairs. One can take the best bound over colors
or an average, with no permission to add different
colors for one time step.

For a check, a normalized product of centered
functions on \(k\) pairs has conditional variance
one, but summing its one-input resampling variances
with all other inputs given yields \(k\).
This overcount occurs even on the actual conditional
product in (2). A local alternative uses the sums
\(D_1,D_2\) of squared norms after applying respectively
one or two distinct centering projections from \(G\),
with ordered distinct pairs in \(D_2\). For each \(H\)
the terms have multipliers \(r=|S\cap G|\) and
\(r(r-1)\). Thus the sum of weights meeting \(G\)
is at least \(D_1^2/(D_1+D_2)\) by Cauchy–Schwarz,
zero when the denominator is zero. The same inequality
holds with all three quantities averaged first using
the brackets and exterior laws.

### 4. Joint exception estimate and the price of the score

Write \(c(\beta)=\int e^{\beta {\rm ReTr}(U)/2}\,dU\),
\(L_\beta=e^\beta/c(\beta)\). For any prescribed
\(k\) pairs of \(A\), under the **unconditioned** ring,
\[
 \mathbb P(\text{all }k\text{ bad})\le
            [\,2L_\beta^5 e^{-\beta}\,]^k=:p_*^k .               \tag{6}
\]
If \(|b|<4\), the sum of the five face prices
\(1-{\rm ReTr}(U_p)/2\) on its side is
\(5-x\cdot b>1\). The output has the same argument.
Choose the violating side at each pair, at most
\(2^k\) choices. These \(5k\) faces are distinct.
On the event their normalized product is at most
\(L_\beta^{5k}e^{-\beta k}\). Delete them after
this bound and use CH (1) relative to the original
normalized face law. There is no iteration of a
conditional deletion inequality. The sphere cap
of chord radius \(\beta^{-1/2}\) around identity for
\(\beta\ge1\) gives \(L_\beta=O(\beta^{3/2})\)
by its volume and half-trace at least
\(1-1/(2\beta)\). One can cap (6) by one.

For an event \(F\) of the original field independent
of the **choice** of probe parameters, meaning a
fixed measurable set with no extra arguments, one has
\[
 \left\langle\mathbb E_{\cal M}
                [1_F g_i^2]\right\rangle
       \le M(2+48\beta)\mathbb P(F).                             \tag{7}
\]
Statistical independence is unnecessary. To see the
change of weight, fix \(j,R_j\) and \(z=Z_i\).
Write \(a=p_{j,Z_i}(u)/q_j(u)>0\) and
\(g_i=(a-1)/(1+\theta(a-1))\). In the unpinned
component of \({\cal M}\), the integrated multiplier is
\[
 \int_0^1(1-\theta)^2 g_i^2\,d\theta\le
 \begin{cases}1 & a\le1,\\ a-1 & a>1.\end{cases}
\]
For the second case drop the numerator weight and
integrate, obtaining \((a-1)^2/a\). Integrating
against \(q_j(u)\,du\) therefore costs at most two,
since \(\int q_j a=1\) pointwise at \(z\).
In the pinned component the multiplier satisfies
\[
 \int_0^1\theta(1-\theta)g_i^2\,d\theta
                 \le |\log a|\le48\beta .
\]
For \(a\ge1\) bound the integrand by
\((a-1)/(1+\theta(a-1))\). For \(a<1\) change
\((a,\theta)\) to \((1/a,1-\theta)\). Use the
density bounds of CL (1). Integrate this component
over \(u\) with its actual density to recover the
original field given \(R_j\), then average histories.
This proves (7) even when \(F\) sees the pinned slice.

In particular, \(V_i(A)-V_i(G)\) consists only
of nonempty terms supported on bad pairs. It is
at most
\[
        M(2+48\beta)\min(1,|A|p_*).                              \tag{8}
\]
Indeed these terms vanish unless some pair is bad,
an \(H\)-event, and their conditional weight is at
most the conditional second moment. For the portion
supported on at least \(k\) bad pairs one can replace
\(|A|p_*\) by \(\binom{|A|}{k}p_*^k\) using (6).
The volume factors matter. Even exponential decay
in the bare coupling need not pay (8) on a growing
grid. Direct use of \(V_i(G)\) avoids subtracting
this possibly excessive cost.

### 5. A sufficient exposure criterion through both returns

Here is a version requiring no separate polynomial
bound at the starting slice. Use all coordinates.
Suppose for each sufficiently large fixed \(D\)
there exist \(c_D>0,\ d>3\), independent of period
and cutoff, such that on a set of elementary steps
of total physical length at least \(\lambda_D P\),
\(\lambda_D>0\), one has
\[
 \max_{\text{colors}} V_i(G)
    \ \ge\ c_D a_* E_i (E_i/P^3)^{1/d}.                          \tag{9}
\]
This concerns only the CL scores. The \(P^3\) is a
chosen physical volume scale. Require (9) for every
sufficiently late issued period, then all sufficiently
late cutoffs at that period. No limit of individual
time-step fractions is needed. This is a sufficient
hypothesis, not a prediction about typical pins.

Indeed while energies stay positive, convexity of
\(e\mapsto e^{-1/d}\) for \(e>0\) and (5) give on
those steps
\[
 E_{i+1}^{-1/d}-E_i^{-1/d}
       \ge \frac{2c_D}{3d}a_* P^{-3/d}.
\]
The other increments are nonnegative. Dropping the
initial inverse power gives
\[
 J_D=E_m\le
       \left(\frac{3d}{2c_D\lambda_D}\right)^d P^{3-d}.          \tag{10}
\]
If an energy vanishes the conclusion holds directly.
At \(d=3\) this estimate alone only gives boundedness.
For an alternative with a paid initial budget use
CL (6)–(7) with fractional loss
\((2/3)\max V_i(G)/E_i\) at positive energies.

Take the cutoff first, then the same outer return.
The right side of (10) vanishes in that order.
For each future word fit \(D\) beyond its full
support width plus the largest delay before both
returns. CJ (6) would then control the reflected
comparison. Increase the word translation only
after the returns. CI still requires the separate
single-slice sign and all native premises.

### 6. Free Gaussian check of the exterior freeze

This auxiliary argument uses a different field. It
tests whether the conditioning geometry alone forces
one to lose powers of the mesh. On an even spatial
torus in three dimensions take the real scalar field
with quadratic action
\[
 \tfrac12\sum_{v,\mu}(\phi_{v+\mu}-\phi_v)^2
            +\tfrac12 s^2\sum_v\phi_v^2,\qquad 0\le s\le1 ,
\]
on a time ring with a fixed entire time-zero slice.
Take consecutive interior slices \(x,y\), with
\(x\) preceding \(y\). Use an arbitrary real square
integrable function \(f(x)\) under this Gaussian
bridge, without the binary tilt or any extra probes.
Let \(H_A\) be all variables except the \(x,y\)
pairs on one checkerboard color \(A\). Put
\(\kappa=8+s^2\). Then
\[
 \max_A {\mathbb E}{\rm Var}(f\mid H_A)
  \ \ge\ \frac{1-6/\kappa}{2(\kappa+6)}
                {\mathbb E}{\rm Var}(f\mid y)
  \ \ge\ \frac1{120}{\mathbb E}{\rm Var}(f\mid y).               \tag{11}
\]
The same lower bound holds if one adds the output
\(y\) to both exterior observations on the left.

Here is the Gaussian fact used twice in the proof.
For a joint Gaussian pair the largest correlation
of centered square integrable functions is the largest
linear correlation. Whiten the two marginals after
dropping deterministic directions and diagonalize
the cross covariance by separate orthogonal changes.
For each matched standard normal pair of correlation
\(r\), conditioning the exponential
\(e^{tX-t^2/2}\) on its partner changes \(t\) to \(rt\)
in the same exponential. Thus products of normalized
Hermite polynomials have singular factors given by
products of powers of the correlations. These products
are a complete orthonormal basis by the exponential
generating function and independence. For completeness,
a square integrable function orthogonal to all polynomials
has identically zero Gaussian-weighted Laplace transform
by analyticity and vanishing Taylor coefficients, hence
is zero by Fourier uniqueness. Removing the constant
term gives the assertion.

Let \(O\) denote all times other than \(x\), including
\(y\), and \(J\) the spatial adjacency matrix. Given
\(O\), the precision of \(x\) is \(\kappa I-J\).
In particular its conditional covariance is at least
\(I/(\kappa+6)\). Given just \(y\) and the original
fixed pin, the covariance of \(x\) is at most \(I\).
Indeed the term \(\|x-y\|^2/2\) contributes identity
to the marginal precision, and minimizing the rest of
the positive quadratic form over the other free times
adds a positive semidefinite form. Gaussian integration
has the same quadratic part as this minimization.
Thus given \(y\) the squared linear correlation of
\(x\) with the remaining times is at most
\(1-1/(\kappa+6)\) by the conditional covariance
ratio. The Gaussian fact yields
\[
 {\mathbb E}{\rm Var}(f\mid O)
          \ge (\kappa+6)^{-1}{\mathbb E}{\rm Var}(f\mid y).
\]

Now at fixed \(O\) the two colors have maximal
correlation at most \(6/\kappa\). Indeed the
diagonal precision blocks are \(\kappa I\) and
the off-diagonal block has norm at most six.
Singular value decomposition gives scalar pairs
with correlations at most \(6/\kappa\), then use
the Gaussian fact again. On centered functions
the sum of the two conditional expectation projections
has norm at most \(1+6/\kappa\). To see this,
the map adding a function of each color has squared
norm at most that bound by the cross inner product,
and composing it with its adjoint gives the sum.
Thus the two complementary variances sum to at
least \(1-6/\kappa\) times the variance at fixed
\(O\). Conditioning on \(O\) and the other input
color is exactly conditioning on \(H_A,y\).
Average and take the better color to prove (11).
The numerical bound uses \(8\le\kappa\le9\).

This check does not establish (9). It compares
exposure to actual loss for a Gaussian bridge.
It supplies neither the nonlinear size required in
(9) nor a correlation theorem for the Wilson pins.

### Source checks

Displayed in the terminal from the worktree, with
the CH, CK and CL note paths in the variables below.

```sh
git merge-base --is-ancestor acce3bc71 HEAD
sed -n '27,53p' "$FCH"
sed -n '61,75p' "$FCK"
sed -n '42,58p;210,223p' "$FCK"
sed -n '80,124p;188,202p' "$FCL"
sed -n '171,218p' "$FCJ"
```

## Not done / not checked

**GAP:** No proof of (9) or the required cumulative
loss on the running family. In particular a small
bad fraction does not imply large exposed variance
even if all bad terms can be paid. Conditioning on
the exterior may explain almost the entire score.
No computation, native sign or gap conclusion.

## Resume here

For Wilson fields compare score variance given the
output with variance after also conditioning on all
other times. Treat this and the subsequent spatial
color comparison separately as in Section 6. Test
whether the common exterior leaves a physically useful
part of the score under the actual CL mixture.
