# YM-R552bv. A Poisson equation on the original three-leg Wilson slab

## Result

A weighted identity for the conditional Wilson generator
gives a sufficient angle bound from a Poisson response
inside the middle leg alone. The normalized threshold
is \(1/2\) for the short bridges of R552bs. On the
larger R552bu nodes a finite bound at each nonzero
tolerance suffices. The optimized identity is exact
for linear tests on a scalar Gaussian bridge.
No running-coupling response bound is known here.

## Labels

**Conjectured** pending review. **Source-claims** as in
R552bs. Compare the weighted one-form argument in R214,
the two-slice marginal score test R552bq and the scalar
bridge calibration R552bs. Here the multiplier is real,
and only its endpoint values are prescribed.

## Evidence

### 1. Law, gauges and tests

Condition on the two endpoint spatial fields of any
three-leg arc of R552bs `300f718e4` (1) or R552bu
`6364ef893` Section 1, including the repeated endpoint
at the root. Use the full fine Wilson bridge with all
internal fields. The two observed inner spatial slices
are \(U,V\) at fine time indices \(l,r\), \(r-l=n\ge1\).
Both are strictly between the pinned endpoints. The joint
law of \(U,V\) is invariant under independent spatial gauge
actions by changes of variables at these times. Consequently
for an upper bound on the covariance of two separate tests
one can first gauge average each, preserving means and the
cross expectation while decreasing their separate variances.

Use temporal gauge as in R552bq `6b43a7bb9` Section 3.
Fix temporal links to identity at every crossing except
the last one, leaving both endpoint frames unchanged.
This preserves all the readings of invariant tests used
here. In particular **all** crossings from \(l\) to \(r\)
have temporal links identity. Keep the final temporal
links among the free variables. On the resulting product
of unit quaternion spheres let \(d\mu\propto e^{-W}\)
times product Haar be the pinned law. Write \(\beta\)
for the conventional coefficient multiplying the scalar
part of a plaquette in the log density.

Group free variables by spatial time slice, including the
last temporal links in the last free group. Write
\[
       L_i=-\Delta_i+\nabla_i W\cdot\nabla_i,\qquad
       L=\sum_i L_i,\qquad L_w=\sum_i w_i L_i .
\]
The weights are real constants on each group, allowed
to depend on the pins and the tests. For smooth real
invariant tests \(f(U),g(V)\) centered and of unit
variance in this bridge, orient the signs so that
\(c=\langle f,g\rangle\ge0\). It is strictly below one
at every fixed regulator by the positive joint density.
Set \(F=f+g\) and solve
\[
                   L\phi=F,\qquad \mu\phi=0 .
\]
This smooth solution exists uniquely at a fixed regulator
by ellipticity and compact connectedness as in R552bq.
No uniform global spectral estimate is assumed. Even if
the gauge-fixed action lacks independent slice symmetries,
this is an equation on the full gauge-fixed space.

### 2. The identity and the cost

Take \(w_i=1\) for \(i\le l\), \(w_i=-1\) for \(i\ge r\).
Integration by parts with the source gives
\[
 \langle f-g,L_w\phi\rangle=\|F\|^2,\qquad
 \langle L\phi,L_{w^2}\phi\rangle=\|F\|^2 .                      \tag{1}
\]
For example in the second pairing only the source
derivatives at \(l,r\) contribute. There \(w_i^2=1\).
No pointwise condition \(w_i^2=1\) is needed in between.

For \(i\ne j\) the crossed generator product is
\[
 \langle L_i\phi,L_j\phi\rangle
     =\mathbb E_\mu\big[
        \|\nabla_i\nabla_j\phi\|_{\rm HS}^2+
            \nabla^2_{ij} W(\nabla_i\phi,\nabla_j\phi)\big] .      \tag{2}
\]
Differentiate \(L_j\phi\) in group \(i\), commute the
product derivatives on different factors, and integrate
\(L_j\) by parts. Only the derivative of its drift adds
a term. Nonadjacent groups have zero mixed potential
Hessian. On a crossing \(i=l,\ldots,r-1\) the only mixed
potential is \(-\beta\sum_e U_{i,e}\cdot U_{i+1,e}\),
by the temporal gauge. Here \(e\) indexes spatial links.
In the mixed Hessian the inner product is the ambient
quaternion inner product on the two tangent vectors.
Spacelike plaquettes make no direct mixed contribution.

Subtract the second equality of (1) from the squared
norm of \(L_w\phi\) and combine each pair once. This yields
\[
 \begin{split}
 \|L_w\phi\|^2-\|F\|^2
  &= -\sum_{i<j}(w_i-w_j)^2\langle L_i\phi,L_j\phi\rangle\\
  &\le\sum_{i=l}^{r-1}(w_i-w_{i+1})^2 B_i,\\
 B_i&=\frac{\beta}{2}\mathbb E_\mu
             [|\nabla_i\phi|^2+|\nabla_{i+1}\phi|^2].
 \end{split}                                                     \tag{3}
\]
For a sharper \(B_i\) use
\(\beta\mathbb E_\mu\sum_e\nabla_{i,e}\phi\cdot
\nabla_{i+1,e}\phi-\mathbb E_\mu\|\nabla_i\nabla_{i+1}\phi\|_{\rm HS}^2\).
It is automatically nonnegative for these oriented tests.
Indeed take a single jump of size two across this edge.
The left side is nonnegative by (1) and Cauchy–Schwarz,
and the omitted nonadjacent contributions are nonpositive.
One can also keep every nonadjacent negative term in the
exact first line of (3). If the last group includes temporal
links, its gradient in the coarse upper bound may be reduced
to spatial components since the crossing in question uses
only spatial links there.

Define the optimized or linear cost by
\[
  A_*=\frac{1}{\|F\|^2\sum_{i=l}^{r-1}B_i^{-1}},\qquad
  A_{\rm lin}=\frac{\sum_{i=l}^{r-1} B_i}{n^2\|F\|^2} .
\]
Use \(A_*=0\) for a zero edge. The minimum of the right
side of (3) is \(4A_*\|F\|^2\) by choosing successive
drops proportional to \(B_i^{-1}\), or making the whole
drop on a zero edge. Linear interpolation costs
\(4A_{\rm lin}\|F\|^2\). Since the first equality of (1)
implies \(\|L_w\phi\|^2/\|F\|^2\ge(1+c)/(1-c)\),
\[
         \frac{c}{2(1-c)}\le A_*\le A_{\rm lin}
           \le \frac{\beta}{n^2}\,
                      \frac{\langle F,L^{-1}F\rangle}{\|F\|^2}.   \tag{4}
\]
For the last step sum the gradient bound, use each
slice at most twice, and integrate by parts. In particular
any upper bound \(A\) on either cost implies
\(c\le 2A/(1+2A)\). The stronger full inverse estimate
would suffice too. A local or averaged bound on the
middle part of the solution may waste less.

### 3. What suffices on the issued law

Here are sufficient hypotheses **on the raw conditional
Poisson solutions**, keeping the quantifiers explicit.
For every fixed \(0<\eta<1\), take tests initially
bounded by one, with both standard deviations at least
\(\eta\), then center, normalize and orient as above.
Test smooth invariant functions first. Permit exceptional
endpoint pairs of probability tending to zero through
cutoff at each fixed issued period, according to the
actual joint pin distribution in R552bu. The exceptional
set may depend on the tolerance and the position. Use a
measurable exceptional envelope common to the test class.

* At every shortest triple of R552bs, require a common
  \(A<1/2\) for \(A_*\), independent of tolerance, position
  and sufficiently late period.
* At each larger node of R552bu require only some finite
  \(A\) for that tolerance at that node and fixed period,
  independent of the later cutoff. This second condition
  can instead be replaced by the thermal input R552bt.

For the first claim set \(\rho=2A/(1+2A)<1/2\), enlarging
it slightly if zero. A lower standard deviation costs at
most \(\eta\) in absolute covariance for the original
bounded tests. Gauge average before the threshold check.
An arbitrary bounded gauge-invariant test can be approximated
in the marginal \(L^2\) at fixed regulator by smooth invariant
tests bounded by one, by smoothing on the compact product
and gauge averaging. For example use nonnegative smooth
approximate identities, with convergence first in Haar
\(L^2\) and then in each fixed bounded-density law. The
covariance bound including the additive \(\eta\) therefore
passes to all tests. This proves the claim about the mean
defect in R552bs (2) by taking cutoff then \(\eta\downarrow0\).

For the second claim apply the test to the two binary
answers conditional on the exterior in R552bu (1).
The endpoints alone determine their two-variable law.
If either original conditional standard deviation is at
most \(2\eta\), product disagreement is at most joint
disagreement plus \(4\eta\) by the covariance formula.
If both exceed \(2\eta\) but one gauge-averaged standard
deviation is below \(\eta\), the same conclusion holds.
Otherwise approximate and apply (4) at tolerance
\(\eta/2\), obtaining some \(\rho_\eta<1\) independent of
cutoff. The joint disagreement then dominates
\((1-\rho_\eta)\) times the product disagreement, since
averaging does not increase the two standard deviations.
On the exceptional set use one. Thus joint disagreement
tending to zero forces product disagreement tending to
zero by first fixing \(\eta\), then decreasing it.
No scale-uniform coefficient on the longer bridges enters.
With either option this yields precisely the conditional
exclusion in R552bs.

### 4. Exact calibration

Take a one-dimensional real Gaussian bridge with endpoints
fixed and finite symmetric tridiagonal positive precision
matrix \(R\) on its interior variables. Let the off-diagonal
entries be \(-\beta\), \(\beta>0\), and take constant diagonal
\(2\beta+\mu^2\), \(\mu\ge0\). Take two positions \(l,r\)
at equal distances from the respective ends. Center the
bridge, let \(\sigma\) be the common standard deviation,
and set \(f=X_l/\sigma,\ g=X_r/\sigma\).
Write \(v^\pm=R^{-1}(e_l\pm e_r)/\sigma\). The linear
solution \(\phi=(v^+)^\top X\) has \(L\phi=f+g\)
since \(L_i\phi=v_i^+(RX)_i\). All entries of \(v^+\)
are positive by the discrete minimum principle with
zero endpoints and nonzero nonnegative forcing.
The mixed second derivatives vanish. Use the sharper
\(B_i=\beta v_i^+v_{i+1}^+\) in (3), with equality in
the weighted identity since there are no other cross terms.

Write \(c={\rm Corr}(X_l,X_r)\).
The choice
\[
             w_i=\frac{1+c}{1-c}\,\frac{v_i^-}{v_i^+}
\]
equals \(1,-1\) at the two marks by evaluating the
covariance matrix there. It is constant on both exterior
legs by uniqueness of the homogeneous difference problem
with those endpoint values for the proportional solutions.
It gives \(L_w\phi=(1+c)(f-g)/(1-c)\) and saturates
Cauchy–Schwarz in (1). Thus \(A_*=c/[2(1-c)]\)
exactly. For the massless bridge of \(3n\) steps with
marks at \(n,2n\), inversion of the second difference gives
\((R^{-1})_{ij}=\min(i,j)(3n-\max(i,j))/(3n\beta)\).
In particular \(c=1/2\), \(v^+\) is constant on the
middle leg and \(A_*=A_{\rm lin}=1/2\). These are linear
Gaussian checks of (4), with finite moments and integration
by parts justified directly. They do not test the full
Wilson class of Section 3.

### Checks

Local paper session with the matching program note paths.

```sh
git show 6b43a7bb9:$FBQ | sed -n '159,191p'
git show master:$N/YM-R214-discrete-rate.md | sed -n '37,46p'
git show 6364ef893:$FBU | sed -n '24,49p'
git show 300f718e4:$FBS | sed -n '49,70p'
```

## Not done / not checked

**GAP:** no estimate below \(1/2\) on the issued short
bridges, nor a proof of the qualitative longer-bridge or
thermal input. The inverse in (4) is taken on a full
conditional slab and may be expensive. No measurement
or inference from a single test to all bounded marks.

## Resume here

Check whether an approximate solution with certified
residual can upper bound the cost without prior knowledge
of the inverse. For a candidate vector field with the
prescribed divergence, use the variational upper bound
on the full inverse term, keeping the massless Gaussian
calibration to track loss on the two exterior legs.
