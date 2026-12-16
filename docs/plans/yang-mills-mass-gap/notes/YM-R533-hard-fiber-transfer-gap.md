# YM-R533. A hard-fiber transfer gap from full-plane bridge mixing

Use the exact straight factor-two SU(2) Wilson fiber with time-static
spatial coarse observations of uniformly small coarse curvature and
identity temporal coarse observations. The flat fiber is included.
Assume the global excess and arbitrary-exterior threshold estimates
of R516, R518 and R524, and the weighted covariance bound in the
convex chart of R501. Use the positive even-plane kernel \(K\)
from R488 and R505 §2. Let \(V\) be the number of transverse fine
sites. For constants \(\theta,g>0\) and sufficiently large \(\beta\),
there is a full nonvacuum gap
\[
     \lambda_i(K)/\lambda_0(K)\le e^{-g}\quad(i>0),
                           \qquad \log V\le\theta\beta.             \tag{1}
\]
The constants are independent of the coarse background in the stated
class and the transverse geometry. They refer to coarse time units.

## Full-plane bridge estimate

Choose a period greater than \(4k\) coarse steps, even if necessary.
Condition on the even planes \(-k,k\). Let \(J\) be the free spatial
link variables in the rooted even plane at zero. These represent
the spatial-link plane modulo its site gauges with the coarse roots
fixed. The R488 slab kernel acts on the gauge-invariant range, which
is identified with the compact plane quotient. All its nonzero
eigenvalues are on that range. The bridge of the quotient-plane
variables is the ordinary finite-period conditional law on these
planes with the coarse observations fixed.

First condition on all free variables outside the endpoint planes'
interior region \(D\), then average any variables not fixed by the
bridge endpoints. Use a slab \(Q\) around the central plane with
width proportional to \(k\), walls at distance of order \(k\) from
both the central plane and \(D^c\). The rooted action has fixed
range. The size of \(Q\) is at most \(CV(k+1)\), while its two
interaction boundary layers each have size at most \(CV\).
The arbitrary-outside estimate in R524 with a fixed threshold
\(r_0>0\), followed by a union bound, gives
\[
 \mathbb P\{\max_{e\in Q\cup\partial Q}|y_e|>r_0\mid
                         \text{endpoints}\}\le CV(k+1)e^{-a\beta}. \tag{2}
\]
Here the log coordinates are centered at the exact stationary field.
At sufficiently small \(r_0\) the local conditional Hessian has a
uniform positive floor even at nonflat \(W_s\), by the stationary
Hessian in R516 and the uniform finite-range variation bound as in
R501. The proof of (2) concerns sites well inside \(D\) and permits
arbitrary values at its exterior.

For any fixed exterior of \(Q\) with a good boundary, replace its
conditional law by the one restricted to the product of good balls.
The TV cost is the conditional bad-interior probability. After
averaging this cost and paying one on a bad boundary, (2) bounds the
total cost. For the restricted law interpolate the boundary logs to
zero, keeping the inside chart restriction fixed.

Here are the support factors for the whole \(J\)-marginal. Given
any \(J\)-measurable \(|f|\le1\), take its conditional mean inside
the \(J\)-balls with \(Q\setminus J\) fixed. This is a function on
\(\partial J\) only. Each of its log derivatives is bounded by
\(C\beta\) by differentiating the density and estimating the
covariance with the bounded single-link score. Its Euclidean
Lipschitz norm is therefore at most \(C\beta\sqrt V\).
The action score \(G\) for varying the exterior logs is supported
in the inner boundary layer of \(Q\). Bounded mixed derivatives
and fixed interaction overlap give it Lipschitz norm at most
\(C\sqrt V\) on the good balls. The covariance of \(G\) with the
test equals its covariance with the conditional mean. Their
supports are separated by order \(k\), so R501 bounds the
covariance by \((C/\beta)(\beta\sqrt V)(\sqrt V)e^{-ck}\).
The additional \(\beta\) in differentiation of the density leaves
the interpolation error \(C\beta V e^{-ck}\).

It follows that the central bridge marginal has TV distance at
most
\[
         \delta= C V\big((k+1)e^{-a\beta}+\beta e^{-ck}\big)        \tag{3}
\]
from a common plane law \(\mu\), namely the central marginal of the
restricted \(Q\)-law at zero boundary logs. The same fixed periodic
realization and conditional center are used to compare all endpoint
values; \(\mu\) does not depend on either one.

## Bridge to spectrum

At fixed transverse lattice and \(\beta\), use the strictly
positive continuous quotient kernel \(K(x,z)\), with base law
\(\rho\), simple top eigenvalue \(\lambda_0\) and positive
eigenfunction \(\psi_0\). The vacuum Markov kernel is
\[
     P(x,dz)=\frac{K(x,z)\psi_0(z)}{\lambda_0\psi_0(x)}\,\rho(dz).
\]
The central marginal of its \(2k\)-step bridge with endpoints
\(x,y\) is proportional to \(K^k(x,z)K^k(z,y)\rho(dz)\), since
the ground-state factors telescope. The finite-period endpoint
conditional law has the very same bridge: the exterior slabs
supply a factor depending only on \(x,y\), which cancels.

Average (3) over \(y\) drawn from \(P^{2k}(x,dy)\). The resulting
\(P^k(x,\cdot)\) is within \(\delta\) of \(\mu\). Thus the row TV
diameter is at most \(2\delta\) and
\(\operatorname{osc}(P^k h)\le2\delta\operatorname{osc}(h)\)
for bounded real \(h\). A nonzero eigenfunction of \(K\) has a
bounded continuous representative, and \(\psi_0\) is bounded away
from zero on the compact quotient at each fixed geometry. The
ratio of a nonvacuum eigenfunction to \(\psi_0\) is a bounded
nonconstant eigenfunction of \(P\). Inserting it proves
\[
                      (\lambda_i/\lambda_0)^k\le 2\delta .
\]
The use of an almost-everywhere bridge version gives the same
essential oscillation bound. Zero eigenvalues are immediate.

Take \(k=\lceil A\beta\rceil\) with \(cA\ge a\). When
\(\log V\le\theta\beta\) for \(\theta<a/4\), the right hand side
is at most \(e^{-a\beta/2}\) at sufficiently large \(\beta\).
This yields (1), for instance with \(g=a/[2(A+1)]\).

## Scope

The full-plane bridge comparison, followed by the usual Dobrushin
oscillation contraction, gives a true gap of the conditional
transfer and removes the distance-independent term in R524 on
these controlled sections. The argument pays for the entire
transverse section and does not control infinite spatial volume
at fixed \(\beta\). Its exact bridge uses the time-static
straight-path constraints. The ordinary pushforward spectrum
after coarse integration remains open. For the underlying Wilson
reflection positivity see
[Osterwalder and Seiler](https://doi.org/10.1016/0003-4916(78)90039-8).
Independent proof review is pending.
