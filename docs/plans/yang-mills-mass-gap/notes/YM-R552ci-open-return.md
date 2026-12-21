# YM-R552ci. Removing the early cut for the required future readings

## Result

A thermal comparison reduces the needed future tests to
one bounded function of one slice at three lags on the
issued ring. It uses neither an adaptive early cut nor
a conditional prediction in the signed test. It allows
diverging ground-normalized traces. Two neighboring
Wilson layers give the finite spin error (10).
The thermal comparison and returned sign are open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for the R552am, BD, BF and BO native passage cited below.
This responds to the independent R552cg review's shared
clock example. It bypasses the full adaptive BP input.
For the spin step use R552ch `51ab440ed` (CH). The
three-delay spectral test itself comes from R105 and
R551. Here the readings are ordinary slice autocorrelations.

## Evidence

### 1. The two original-ring hypotheses

Fix an integer \(h\ge1\) in physical schedule units and
\(0<q<1\). Work first at one ordinary regulator on the
issued period \(P\) with positive self-adjoint transfer
powers \(K_t\) divided by the corresponding ground
scalar, \(S(t)={\rm Tr}\,K_t\). Keep all sectors, the same
spatial torus, mesh, spatial half weights and coupling.
Time arguments are aligned. Use \(\mathcal L=\limsup_p
\limsup_N\) on the prescribed issued sequence, cutoff
first at each period. Every fixed interval below must
eventually fit strictly inside the period.

For a segment of duration \(D<P\), let
\[
 p_D(x)=\sqrt{K_{P-D}(x,x)},\quad
 W_D=\langle p_D,K_D p_D\rangle,\quad
 \delta_D=1-S(P)/W_D .
\]
Take as the first hypothesis, for every fixed positive
integer duration needed below,
\[
                  \mathcal L\delta_D=0 .                         \tag{1}
\]
One can always enlarge a support inside a fixed integer
window and use that window for the comparison.

For an invariant complex function of one full spatial
slice with \(|f|\le1\), set
\(C_f(d)=\mathbb E[\overline{f(X_0)} f(X_d)]\), writing
the physical time as subscript. Use the actual ring
expectation. Set
\[
 \begin{split}
 B_q(f)&=-q C_f(0)+(1+q)C_f(2h)-C_f(4h),\\
 \sigma_q&=\sup_{|f|\le1} B_q(f).
 \end{split}
\]
Reversibility makes these readings real. Our second
hypothesis is
\[
                  \mathcal L\sigma_q=0 .                         \tag{2}
\]
Functions may vary with cutoff and period. They never
receive an early cut as a second argument. Centering
does not affect the sign. We will get the native open
exclusion \((0,-\log(q)/(2h))\) under the same bounded
copied-template and Gram assumptions as R552bo.
The test can be stronger than the native conclusion.

### 2. Remove the return kernel on a fixed segment

Integrate the exterior of the segment. With the
ordinary positive path measure inside, its endpoint
weight is \(K_{P-D}(y,x)\). By positivity as an operator
and kernel continuity,
\[
       0\le K_{P-D}(y,x)\le p_D(y)p_D(x).
\]
One can obtain the right inequality from the
two-by-two Gram matrix by averaging over shrinking
neighborhoods. This works for odd numbers of steps.
The new endpoint weight on the right factors. Call
the resulting normalized segment law \(\nu_D\),
and the actual segment law \(\mu_D\). Then
\[
 S(P)\le W_D\le S(P-D),\qquad
 \nu_D\ge(1-\delta_D)\mu_D,\qquad
 {\rm TV}(\nu_D,\mu_D)\le\delta_D\le1-\frac{S(P)}{S(P-D)}.        \tag{3}
\]
The upper bound on the mass uses \(\|K_D\|\le1\).
The TV convention is supremum over events. The exact
\(\delta_D\) is invariant under common rescaling per
elementary step. The last bound uses ground normalization.
The open law is reflection symmetric and separates past
and future given any separating full spatial slice.
It need not be stationary. Every comparison using
stationarity below is under the **original** ring.

For example the subextensive log condition of R552t
Section 2 suffices with the following chord on the
shorter-period side. If \(P>2D\), log convexity gives
\[
 \log\frac{S(P-D)}{S(P)}
 \le\frac{2D}{P}\log\frac{S(P/2)}{S(P)}.                         \tag{4}
\]
Use the aligned half-period or the same chord with
a nearby aligned shorter time and adjusted fraction.
It is enough that the log on the right divided by
\(P\) tends to zero in the ordered return. A bounded
trace ratio to the vacuum is unnecessary. Even
\(S(P-D)/S(P)\to1\) is just a sufficient test for (1).

### 3. What this does to BP

For a terminal reading \(f(y)\) as in (2), let \(D_j\)
be the R552bp mean variance conditional on \(B,X_{t-jh}\),
where \(B=X_0,\ t=(a+2)h,\ y=X_t\). For \(j=1,2\),
\[
 |D_j(f)-(C_f(0)-C_f(2jh))|
             \le 8\delta_t+6\delta_{2jh}.                        \tag{5}
\]
Indeed the best squared prediction loss changes by
at most four times TV, since disk-valued predictors
suffice and each loss is in \([0,4]\). On the open
segment of length \(t\) the extra observation \(B\)
has no value given the ancestor. Comparing both losses
to their ring versions costs \(8\delta_t\).
Now place the ancestor at the midpoint of a segment
of length \(2jh\). On that symmetric open segment
the two endpoints are conditionally independent and
identically distributed given the midpoint. Prediction
loss from the midpoint equals half the mean squared
difference of the two readings. Compare back to the
ring at cost \(4\delta_{2jh}\) for the loss and
\(2\delta_{2jh}\) for the half difference. Stationarity
and reversal on the ring finish (5). In particular
(1) makes (2) equivalent to a vanishing optimal BP
defect on this restricted class at each fixed offset.

For the BP martingale let \(w\) be an invariant
disk-valued mark strictly after \(t\), fitting in
a fixed segment of duration \(D\) starting at \(B\).
In the ring put \(M=\mathbb E[w\mid B,y]\),
\(f(y)=\mathbb E[w\mid y]\). The same two-loss
comparison and the projection identity give
\[
                 \|M-f(y)\|_2^2\le8\delta_D .                   \tag{6}
\]
Thus when using \(M\) in BP, each variance changes
by at most \(2\sqrt{8\delta_D}\) from the one for
\(f\), by contractivity of orthogonal residuals.
With (5) this gives BP (1) on the required martingale
tests with vanishing error for every fixed finite
run and fitting fixed mark window. The BO and BP
orders take the two returns before increasing these
windows. This argument gives no comparison for
arbitrary two-argument \(f(B,y)\). In particular
it does not rule out the clock decoder of the CG review.

### 4. Direct passage to the reflected chamber

Here is an independent route avoiding the early
projection limit. Let \(w\) be a disk-valued bounded
invariant future mark in a band \([0,L]\) with
the required inner margin. Set
\(f(X_0)=\mathbb E_\mu[w\mid X_0]\) in the full
ring. Use the reflected conjugate \(\Theta w\)
with the correct reflection action on the links.
For an aligned \(d\ge0\), open the segment
\([-L,d+L]\) as in Section 2. Then
\[
 \left|\mathbb E_\mu[(\Theta w)(\tau_d w)]-C_f(d)\right|
                  \le 12\delta_{2L+d}.                          \tag{7}
\]
In fact under the open law the two outside bands
separate given \(X_0,X_d\). Each conditional mean
depends only on the nearer of those two slices.
At \(d=0\) use the single separating slice. Under
the ring the means conditional on those individual
slices are \(\overline f\) and \(f\) by reflection
and translation. For either band reading \(v\)
and its single slice \(X\),
\[
 \mathbb E_\nu|\mathbb E_\nu[v\mid X]-\mathbb E_\mu[v\mid X]|
                        \le4\,{\rm TV}(\nu,\mu).
\]
To see this, pair the difference with its aligning
phase measurable on \(X\). Under \(\mu\) the residual
\(v-\mathbb E_\mu[v\mid X]\) pairs to zero and it
is bounded by two. This proves the estimate by
TV duality. Use it twice under the open law, and
pay twice \(2\delta_{2L+d}\) for the two changes
of measure on bounded products. This proves (7)
for the **same** \(f\) at all delays.

As in R552bd Section 4, R552bf Section 4 and R552bo
Section 5, use every bounded copied template product
at sufficiently fine fixed opening, with its fine
conditional pullback and full positive-time margin.
Scale it into the unit disk by a fixed constant.
Conditional independence of the disjoint seed cones
and reflection symmetry identify the required reflected
pairings with the fine ones. Use arbitrary sufficiently
large fixed integers \(k\), shifting the mark by \(k\)
before forming \(f\). For each \(k\) enlarge \(L\)
once, then apply (7) at \(d=0,2h,4h\).
After cutoff and the same outer return, (1)–(2)
give in R552am's common Gram space
\[
      \langle u,X^k(1-X^h)(X^h-q)u\rangle\le0,\qquad
                  0\le X\le I .                                 \tag{8}
\]
Here \(u\) is the centered auxiliary vector before
the extra shift, \(X\) the square of the Gram shift.
Mean products cancel. This step uses the separated
bounded products, with no unbounded insertion
or simultaneous growth of \(k\) and the regulator.

Put \(z=q^{1/h}\). On \([0,z]\) the magnitude of the
negative part of the polynomial is at most \(qz^k\).
On any closed interval inside \((z,1)\) its positive
part is at least a fixed positive multiple of the
left endpoint to power \(k\). Sending \(k\) to infinity
in (8) gives zero mass on \((z,1)\). Pass to every
centered determining vector by R552am (4), then to
their closed span. The native subspace is reducing
and \(X=e^{-2H}\) there. This gives the stated open
exclusion under those native hypotheses. No assertion
on multiplicity at zero follows.

### 5. The finite-spin sign with no conditional predictors

There is a useful positivity on the actual ring,
even though stationarity alone would not imply it.
Let \(P_d\) be the conditional operator from one
slice to another at lag \(d\), in the actual one-slice
probability \(\pi\). The operators need not form a
semigroup. If \(4h\le P/2\), then
\[
                 0\le P_{4h}\le P_{2h}\le I,\qquad
             M=(1+q)P_{2h}-P_{4h}\ge0 .                         \tag{9}
\]
In a real eigenbasis of the transfer, the quadratic
reading \(C_f(d)\) sums the squared moduli of the
matrix entries of multiplication by \(f\), weighted
by \(e^{-d E_i-(P-d)E_j}/S(P)\). Symmetrize \(i,j\)
using that the multiplication matrix is symmetric
even for complex \(f\). The resulting weights are
nonnegative multiples of
\(\cosh((P/2-d)(E_i-E_j))\), decreasing up to the
midpoint. Positive lags annihilate any transfer null
indices. At lag zero one also has contraction by
ordinary conditional expectation. The statement follows
first for bounded functions and then by density.
This comparison leaves the full signed form
\(B_q(f)=\langle f,(M-qI)f\rangle_\pi\) undecided.

For isotropic SU(2) and the geometry of CH, retain
the first \(J+1\) character labels on the two elementary
temporal layers meeting the slice at zero. Let
\(m=3V_{\rm space}\), \(A=\sum_{i>J}(i+1)^2 a_i\)
as in CH, \(\Lambda=(1+A)^{2m}-1\).
Define \(\sigma_{q,J}\) using the **original** \(C_f\)
and only functions \(f=p(n,d)\) with \(n,d\) arbitrary
complex and real invariant spin polynomials, respectively,
of linkwise twice-spin at most \(2J\). Use the disk
maximizer \(p\) of R552cg Section 1, with signed
denominator allowed. No coefficients depend on an
early observation. Then
\[
       0\le \sigma_q-\sigma_{q,J}\le (8+5q)\Lambda .              \tag{10}
\]

To prove this, write \(\pi(dx)=D(x)dx\) relative to
slice Haar. For a trial \(f\), take the numerator
\(N=D M f\) and denominator \(D\). Form \(\widetilde N\)
by inserting \((1+q)f(X_{2h})-f(X_{4h})\) and integrating
all variables outside the zero slice with the two layers
truncated. Divide by the **original** partition function.
Form \(\widetilde D\) with insertion one. Testing
against any aligning phase on the zero slice in CH (5)
gives
\[
 \|N-\widetilde N\|_{L^1(dx)}\le(2+q)\Lambda,\qquad
 \|D-\widetilde D\|_{L^1(dx)}\le\Lambda .
\]
The common spatial weight of the zero slice factors
out of both fields. What remains depends on each link
through at most two incident temporal polynomials,
each of degree at most \(J\) in its matrix entries
on SU(2). The inverse uses conjugate entries. Tensoring
the two representations gives twice-spin at most
\(2J\). Gauge invariance follows by change of variables
on the unobserved links. Dividing out the positive
spatial factor therefore leaves the same maximizing
function \(p(\widetilde N,\widetilde D)\) in the
stated class. By (9), expanding \(B_q\) at \(f\)
and dropping the nonnegative quadratic remainder
from \(M\) gives the CG (2) tangent bound
\(4\|N-\widetilde N\|_1+q\|D-\widetilde D\|_1\).
This proves (10). The actual test is clipped and
need not be a polynomial.

Choose \(J\) through cutoff as in CH (9) so that
\(\Lambda\to0\) at each fixed period. Thus (2) is
equivalent to the same ordered vanishing for these
restricted original readings. This does not bound
the total dimension or solve the signed optimization.

### 6. Two transfer checks

On a stationary fair bit with transition eigenvalue
\(e^{-\lambda t}\) at time \(t\), \(\lambda>0\),
(1) holds by (3). The ring autocorrelation of the
bit sign is
\[
       \frac{e^{-\lambda d}+e^{-\lambda(P-d)}}
            {1+e^{-\lambda P}} .
\]
Its signed limit is \((1-z)(z-q)\) for
\(z=e^{-2h\lambda}\). Thus (1) leaves precisely the
possibility of positive sign on a slow bit. Constants
drop out. Since every bit function is affine in the
sign with slope of modulus at most one on the unit
disk, this also checks the threshold for the supremum.

For a check with many states take the shared clock
of the independent CG review. On \(J=\lfloor\sqrt P\rfloor\)
fair bits let \(H_0\) be the tensor product of
stationary binary transitions with nonconstant
eigenvalue \(1/2\). Use the semigroup
\(\exp(t(H_0-I))\). All nonconstant energies are at
least \(1/2\), so \(S(P-D)-1\le 2^J e^{-(P-D)/2}\)
for fixed \(D\). Equation (1) holds. For any disk
multiplier, at each fixed lag \(d\) the contribution
to \(C_f(d)\) with excited index on the longer arc
is bounded by \(S(P-d)-1\), by summing the squared
matrix entries in each column. The remaining terms
are the vacuum column divided by \(S(P)\).
For \(q\ge e^{-h}\) the vacuum-column signed
polynomial is nonpositive. Thus (2) holds uniformly,
including varying tests. The adaptive clock reading
uses both the initial bits and the terminal bits.
The sign here never needs that reading. Both checks
are abstract controls outside Wilson theory.

Source checks used the notes directory `N` and the
path `FCH` of R552ch. The commands displayed the
relevant passages in the paper worktree.

```sh
sed -n '155,179p' "$N/YM-R552t-far-slice.md"
sed -n '68,95p;160,206p;216,249p' "$N/YM-R552bo-slab-innovation.md"
sed -n '21,38p;46,63p' "$N/YM-R552bp-two-slice-angle.md"
sed -n '196,230p' "$N"/YM-R552bd-*.md
sed -n '216,257p' "$N"/YM-R552bf-*.md
sed -n '202,224p' "$N/YM-R552am-replacement-budget.md"
head -45 "$N/YM-R551-coarse-three-delay-test.md"
sed -n '149,164p;218,260p' "$FCH"
```

## Not done / not checked

**GAP:** no proof of (1) or (2) for the running Wilson
family. The spin estimate pays for a test restriction.
Tensor approximation errors require separate bounds. The upstream
native construction is assumed here. No experiments
or unconditional gap claim.

## Resume here

Audit the endpoint diagonal majorant and the conditional
means in (7). A useful next target is the optimal
single-slice signed form itself, including how a positive
direction can be certified after the two returns.
