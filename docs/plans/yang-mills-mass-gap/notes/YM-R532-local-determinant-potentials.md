# YM-R532. Local invariant potentials for the one-step log determinant

On the straight factor-two SU(2) Wilson fiber, fix coarse fields
with every plaquette angle at most \(\epsilon_0\), where
\(\epsilon_0\) is sufficiently small independently of volume.
Assume the constrained stationary branch and its uniform Hessian
bound as in R516. Let \(H_*(W)\) be its classical action and let
\(D(W)\) be the constrained fine Hessian in product Haar tangent
frames there. Both \(H_*(W)\) and \(\tfrac12\log\det D(W)\) have
exact decompositions into local gauge-invariant terms with
exponentially summable coarse Hessians. The support radius of
each term is part of its bound. All constants are independent
of the torus sizes and coarse holonomies.

This gives a gauge-invariant local representation for these two
first-step contributions. The statement is conditional on the
stationary branch and applies on its small-curvature domain.

## 1. Local constrained centers

Use the copied lift \(U^\circ(W)\) and log variables \(y\) of
the independent links at that lift. The free-action gradient
is finite range in \(W,y\), uniformly on the entire lattice.
Fix a deterministic patch \(Q\) of free links, and solve the
stationary equations on \(Q\) with \(y=0\) on its exterior.
The infinite or full-period stationary equations use the same
gradient. The restricted reference Hessian is a principal
submatrix of the full reference Hessian. Thus the positive
lower bound and finite-range upper bound remain uniform on
every patch. The reference sup gradient is \(O(\epsilon_0)\)
even next to the exterior, since all plaquettes at \(y=0\)
have angles \(O(\epsilon_0)\). The fixed inverse Hessian
contraction from R516 gives the restricted center \(y^Q\)
with sup size \(O(\epsilon_0)\).

The equations defining \(y^Q\) only use the W-links entering action
terms with a free variable in \(Q\). This support is contained
in a fixed thickening of \(Q\) on the coarse lattice. Coarse
gauge transformations preserve the copied section and rotate
each free-link log by the appropriate adjoint transformation.
They carry \(y^Q\) to the transformed center by uniqueness.
Thus both the exterior condition and the restriction commute
with these gauges. In particular the definition is a function
only of the local restriction of \(W\) among coarse fields
in the small-curvature class.

For the estimates below, fix any such real \(W\) as a base
point and independently perturb its links by small complex
logs \(w\), with \(\|w\|_\infty\le\eta\).
Use the analytic \(SL(2,\mathbb C)\) continuation of the
quaternion matrix words and of the right translation frames.
Inverse matrices and ordinary traces extend holomorphically.
Reference source and Hessian row bounds are uniform in this
polydisk since coarse link values at the base point are
unitary and every word has bounded length. The same real
reference Hessian, used as the preconditioner at the real
base, gives the contraction for complex \(w\), on a sup ball
of radius \(C(\epsilon_0+\eta)\). It works uniformly for all
\(Q\), including the full period. The complex stationary
solutions stay holomorphic by uniform iterations of the
contraction, in finite-dimensional complex coordinate spaces.
Fix \(\epsilon_0,\eta\) small enough that all comparisons
below have margins independent of the number of links.
The only use of the complex logs is to get local derivatives
on the original real small-curvature domain.

Write \(y^*\) for the full-period solution. In \(Q\), subtract
the two equations along the line segment between \(y^*\)
and \(y^Q\), treating \(y^Q\) as zero outside.
The linear operator on the inside is a finite-range
averaged Hessian, uniformly close in absolute row and column
sums to the real positive reference submatrix. The right
side depends on \(y^*\) only in an exterior layer of fixed
thickness, and is bounded in sup norm. The inverse of the
averaged matrix is uniformly exponentially local. For example,
the normalized Neumann series converges in Euclidean operator
norm by closeness to the positive reference and has support
growing at most linearly in the power. This works on the
complex polydisk as well. Consequently
\[
              |y_e^*-y_e^Q|\le C e^{-c d(e,Q^c)}
                    \quad (e\in Q).                           \tag{1}
\]
For \(Q\) equal to the whole period the difference is zero.
All distance statements use the finite periodic graph.
Disconnected finite boxes with assigned local exterior lifts
satisfy the same estimates wherever the stated curvature
class and reference Hessian bounds apply.

## 2. Local approximation of each diagonal determinant term

At a real stationary field the Hessian in local Haar tangent
frames is the usual action Hessian using orthonormal imaginary
quaternion generators on each free link. Use the same frame
convention for the local center and its complex continuation.
Let \(D_Q\) be the Hessian for the free variables of \(Q\)
at its restricted center. The full and the local Hessians
have finite range. At real small-curvature fields both
spectra lie in a common \([m,M]\) by the reference Hessian
and the sup stationary bounds. In the complex polydisk,
for a fixed real \(M_0\ge M\), both
\(T=I-D/M_0\) and \(T_Q=I-D_Q/M_0\) have operator norm
at most \(\theta<1\), shrinking \(\eta\) and \(\epsilon_0\)
as needed. At overlapping sites far from \(Q^c\), their
matrix entries differ by \(Ce^{-c d(e,Q^c)}\) by (1) and
bounded local derivatives in the field. This holds also in
the complex matrix norms.

For a free link \(e\), let \(Q_r(e)\) be its radius \(r\)
ball and define
\[
  \phi_{e,r}(W)=\tfrac12\operatorname{tr}_e
                               (\log D_{Q_r(e)}(W))_{ee}.
\]
The finite three-dimensional block trace is invariant under
the coarse gauge rotations of the tangent frames.
It is a local function of \(W\) in a fixed thickening of
that ball. Define the log by the uniformly convergent series
\(\log D=(\log M_0)I-\sum_{n\ge1}T^n/n\), and similarly
for restricted matrices.

For \(n\) such that all \(n\)-step finite-range paths from
\(e\) remain within the radius \(r/2\) ball, both contributions
to the \((e,e)\) block equal the corresponding power of the
compression to that smaller ball. The compressed matrices
still have norms at most \(\theta\). Their difference in
operator norm is \(O(e^{-c r})\) by (1), finite range and
the row and column bounds. Telescoping powers then gives
an error at most \(Cn\theta^{n-1}e^{-c r}\). The sum of
longer log-series terms is \(O(e^{-c' r})\) by the geometric
tail. Hence
\[
 \left|\phi_{e,r}-\tfrac12\operatorname{tr}_e(\log D)_{ee}\right|
                            \le C e^{-c' r}                     \tag{2}
\]
on the same uniform complex neighborhood of any real base
point. This proof uses a centered matrix block and no
extensive determinant error.

Set \(\psi_{e,0}=\phi_{e,0}\) and
\(\psi_{e,r}=\phi_{e,r}-\phi_{e,r-1}\) for \(r\ge1\).
These local gauge-invariant terms vanish when both balls
contain the whole lattice. Equations (1)–(2) give an exact
telescoping representation
\[
           \tfrac12\log\det D(W)=\sum_{e,r}\psi_{e,r}(W).
                                                                    \tag{3}
\]
The differences obey \(C e^{-c' r}\) bounds on complex
neighborhoods. For any two real directional variations with
sup log norm at most one, apply the two-variable Cauchy
estimate to \(W\) perturbed by the log combination of both
directions. Fixed radii with sum less than \(\eta\) yield
\[
                   \|\nabla^2\psi_{e,r}\|
                                  \le C_2 e^{-c' r}.             \tag{4}
\]
The displayed bound works for unit Euclidean directions also,
since their sup norm is at most one. The Hessian is the
second derivative in coarse translated log frames, as in
the local defect criterion. The weighted sums of these local
norms, with any fixed polynomial support factors and small
exponential weight in the support radius, are finite. The
number of centers with a given link in their radius-\(r\)
support grows at most polynomially, uniformly on the torus.

## 3. The classical contribution and the scale limit of this argument

The same telescope, with a plaquette energy density at the
restricted center in place of the diagonal log, gives
\(H_*(W)\) as a sum of local gauge-invariant terms with
(4). This only uses (1), finite range, and the Cauchy estimate.
Consequently subtracting a scalar multiple of the exact
classical action when matching the soft Hessian coefficient
in R531 preserves the local representation.

This is an explicit local invariant decomposition of a
one-step contribution of the actual Wilson pushforward. It
keeps the background curved, with a uniform curvature
threshold, and has no total-volume factor in the local
Hessian norms. It does not control the large-field part or
give the size \(O(1/\lambda)\) of the *complete* defect
required by [One Cube Estimate, v7, Corollary 663 and
Remark 664](https://hexagonmath.org/2610.00341v7). The
construction estimates the separate one-loop and classical
terms. It does not show cancellation in the weighted local
norm after running the coupling, or uniform contraction of the
higher terms under repeated blocking. The normalized
nonperturbative induced law and the infrared estimate remain
separate tasks.

Local effective-action decompositions and decaying background
propagators are established in the constructive RG literature.
See [Bałaban's background propagators](https://doi.org/10.1007/BF01240355)
and [renormalization group II](https://doi.org/10.1007/BF01239022).
The calculation here specifies the local Dirichlet-center
telescope for the stated one-step straight-path fiber.
Independent proof review is pending.
