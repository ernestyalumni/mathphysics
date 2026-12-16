# YM-R536. Exact finite Wilson bridge calibration

Check the finite conditional-kernel steps used by R533 and R535 on a
two-plaquette spatial ladder with open spatial boundaries and periodic
time. The gauge group is \(\mathbb Z_2\). The action is the genuine
plaquette Wilson law with positive weights, with inhomogeneous couplings
and no hard coarse observation. The geometry isolates exact bridge
identities and deterministic contractions.

## Geometry and weights

Use vertices 0,1,2 on the bottom row and 3,4,5 on the top row, with edge
order `(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)`. Left and right spatial
plaquette edge sets are `(0,2,4,5)` and `(1,3,5,6)`. Each link is one
sign bit. Fix the five spanning-tree links 2 through 6 in each slice by
site gauge transformations. Quotient state \(x\in\{0,1,2,3\}\) is the
two plaquette parities, with the left bit first. Its representative has
the two bits on edges 0 and 1. The root of the plane is vertex 0.

Temporal face bit \(m_e\) has weight \(r_{t,e}\) for zero and one for
one. The endpoint spatial face weight on plane \(j\) is
\(w_j(x)=b_{j,0}^{1-x_0}b_{j,1}^{1-x_1}\). Up to a constant, these
are Wilson couplings \(\frac12\log r_{t,e}\) and
\(\frac12\log b_{j,i}\). For a slab from \(t\) to \(t+1\), sum over
every temporal site spin except the root spin, which only duplicates the
sum. A site assignment \(g\) gives face mask
\(m=x\mathbin{\oplus}y\mathbin{\oplus}dg\). The alternative computes
the weighted parity distribution of seven independent face bits and uses
entry parity \(x\mathbin{\oplus}y\). Multiply the temporal sum by
\(w_{t+1}(y)\) for the slab matrix \(K_t(x,y)\).

Use time zero at the left endpoint. Values \(b_j\) follow the specified
period on the test path, including the terminal boundary. It is an open
path of length \(n\) for independently varied endpoints, and can be
closed with added slabs to condition on two distinct periodic planes.
The original period there has duplicate endpoint state \(x=y\).

- **A:** \(n=16\), mark at 8. Temporal slabs 12 and 13 have every
  \(r=1024\). Elsewhere use \(r_{t,e}=1+((t+e)\bmod 2)\). For
  \(12\le (j\bmod16)\le14\), use \(b_{j,0}=b_{j,1}=1\). In the
  remaining cases define \(j_* = j\bmod16\) and use
  \((1+(j_*\bmod2),1+((j_*+1)\bmod3))\), so \(b_{16}=b_0=(1,2)\).
  Good windows are [1,3],
  [4,6], [9,11]. Treat [12,14] as defective with coefficient 1.
- **B:** \(n=10\), mark at 5. All \(b=1\). Every temporal edge
  has \(r=2\) for \(t<5\), and \(r=1024\) for \(5\le t<10\).
  Use good window [1,3] on the left and coefficient 1 on the right.

## Frozen comparisons and decisions

1. Report all local integer kernel entries and all 128 whole-path
   midpoint probabilities in `BRIDGE FIXTURE X Y Z NUM DEN` rows.
   Fractions are reduced with positive denominator. Site-spin kernel
   plus forward/backward messages and parity kernel plus integer path
   products are separately implemented. Require exact agreement.
2. On both fixtures, add the reflected copy of the path and separately
   add a two-slab exterior with temporal weights 1024 then 2, external
   spatial weights `(3,2)`, and destination weights matching plane 0.
   For every endpoint pair, compute the mark conditional in each full
   period and require equality with the original midpoint probability.
   Require the exact joint endpoint laws of the two completions to differ.
   As an open-period mutant, omit the terminal condition and sum over
   it at fixed initial state. In B at \(x=y=0\), require TV > 1/4.
3. For every good two-step window, let \(\delta\) be the maximum TV
   from the short-bridge midpoint with endpoints `(0,0)`. Require
   \(2\delta<1/4\) and use coefficient \(2\delta\). In the defective
   A window, require TV > 1/2 between equal-zero and equal-three
   endpoint short bridges. Assign that window coefficient 1.
4. For each fixture let \(c_L,c_R\) be the products of the window
   coefficients on the two sides of the mark. Check all midpoint law
   comparisons with terminal endpoints fixed against \(c_L\), all with
   initial endpoints fixed against \(c_R\), and all paired-endpoint
   comparisons against \(c_L+c_R\). Check reverse time explicitly
   through the fixed-initial endpoint test. In B, TV of `(0,0)` versus
   `(3,3)` must exceed 1/2 and violate the erroneous one-arc bound
   \(c_L\).
5. On the original torus require the exact two-mark indicator covariance
   for states zero at time 0 and the mark to obey the two-arc envelope.
   In B require the absolute covariance to exceed \(c_L\), so one-arc
   accounting fails for a physical periodic covariance as well.

In the last check one may use
\(|\operatorname{Cov}(1_{X=0},1_{Z=0})|\le c_L+c_R\), since the
oscillation of the conditional probability bounds its covariance with
an indicator. This loose normalization simplifies the mutation.

Run on one niced desktop CPU in <120 seconds and <128 MiB. Freeze both
standard-library readers and the comparison before executing. An offline
model-derived independent reader, if frozen, checks the same 128 midpoint
fractions. The finite calibration does not use measurement-based TV
inference. It tests the deterministic bridge algebra of R533 and R535
on exact Wilson weights in the stated fixture. The SU(2) hard-fiber
coercivity, uniform bounds, and annealed coarse tails are outside scope.
