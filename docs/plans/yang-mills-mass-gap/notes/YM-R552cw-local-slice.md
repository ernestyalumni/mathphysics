# YM-R552cw. Local score visibility and the cost of thin paths

## Result

The decrement-normalized visibility on any observed part of
a Wilson slice has an exact ordered test by positive finite sums.
Only the true two-time marginal and one conditional score enter.
Adding a network of thin paths to retained observations improves
visibility by at most (9), even if the retained decrement has no
uniform lower bound. A free cubic grid has fourth-order suppression
in the squared path error. The resulting obstruction concerns
bare path observations. Visibility of dense patches remains open.

## Labels

**Conjectured** pending review. **Source-claims** for the native
application of CV `a4c3f7e25`, CU Section 1 for slice positivity
and CK Section 1 for the Wilson link multipliers. R78a's shortest
cycle argument motivates the support count below. Here it acts
on a conditional density with possible exposed endpoints.

## Evidence

### 1. The observable and the actual slice pair

Keep the unselected ordinary periodic SU(2) Wilson law of CV.
Fix integer physical \(h\ge1,\ k\ge h\), a bounded invariant
complex disk \(w\) of future width \(L\), and
\(P>2(L+k)+4h\). Use aligned times and all margins. Require both arcs joining
times zero and \(2h\) to exceed one elementary time step. Write
\(w_k=\tau_k w,\ W=w_k-w_{k+2h}\). Let \(Z\) be an observation
of \(X_0\) whose sigma field is stable under spatial gauge
changes, for example all links in a patch. Use its time translate
\(Z'\) at \(2h\) and \(Z_-\) at \(-2h\). Define
\[
 M=\mathbb E[W\mid Z],\quad Qg(Z)=\mathbb E[g(Z')\mid Z],
 \quad D(g)=\tfrac12\mathbb E|g(Z)-g(Z')|^2,\qquad
 V_\delta(Z)=\sup_g\frac{|\langle g,M\rangle|^2}{D(g)+\delta}.
\]
Here \(\delta>0\), the supremum uses invariant measurable
\(|g|\le1\), and the inner product uses the true law of \(Z\).
Projection respects gauge invariance by stability and symmetry.
On these readings \(0\le Q\le I\) by compression of CU's
positive lag operator. Thus \(D(g)=\langle g,(I-Q)g\rangle\).
The pair measure before observation has density
\(K_{2h}(x,y)K_{P-2h}(y,x)/S(P)\) in slice Haar. Powers of
\(Q\) below compose this same marginal prediction. In general
\(Q^j\) does not predict the actual slice at \(2jh\).

For every square-integrable \(g\), stationarity gives
\[
 \langle g,M\rangle
  =\mathbb E\big[(\overline{g(Z)}-\overline{g(Z_-)})w_k\big],
 \qquad |\langle g,M\rangle|^2\le 2D(g).                        \tag{1}
\]
In particular \(0\le V_\delta(Z)\le2\) without any memory
or sign bound. This use of a time difference is essential.

### 2. A test by fixed numbers of conditional predictions

For \(m\ge1\) let
\[
 F_m=\sum_{j=0}^{m-1}Q^j M,\qquad
 A_m=\langle M,F_m\rangle.
\]
The summands of \(A_m\) are nonnegative, \(A_m\le2\), and
\[
 A_m-4m^2\delta\ \le V_\delta(Z)\le
       \left(\sqrt{A_m}+\sqrt{\frac{2}{(2m+1)\delta}}\right)^2 . \tag{2}
\]
Indeed \(D(F_m)=2A_m-A_{2m}\le A_m\). Applying (1) gives
\(A_m^2\le2A_m\). As \(|M|\le2\), the trial \(F_m/(2m)\)
is an invariant disk. Its ratio is at least
\(A_m^2/(A_m+4m^2\delta)\), proving the lower estimate.
Also \(\|Q^m M\|^2\le A_{2m+1}/(2m+1)\) since the terms
decrease. Write \(M=(I-Q)F_m+Q^m M\), pair the first term
by decrement Cauchy–Schwarz and the second by the disk norm.
This proves (2) even in the presence of fixed modes.

Let \(\mathcal I=\liminf_p\liminf_N\) mean cutoff first at
each issued period, then the same outer sequence. For any
uniformly bounded real table \(B\) independent of \(m,\delta\),
\[
 \lim_{\delta\downarrow0}\mathcal I[V_\delta(Z)-B]
                =\sup_{m\ge1}\mathcal I[A_m-B].                 \tag{3}
\]
The observation may vary with both regulators but is fixed
across the comparison in \(m,\delta\). For the lower bound
fix \(m\) and send \(\delta\) down after both returns.
For the upper bound fix \(\delta\), use \(A_m\le2\) to
make the additive excess in (2) uniformly small with a
sufficiently large fixed \(m\), then take the returns.
No interchange with an inverse of \(I-Q\) is required.

For the native application use \(B=(\theta-\eta)G_k\) with
\(G_k=\mathbb E[(\Theta w_k)(w_k-w_{k+2h})]\), and fix
\(q<\theta\le1\). It suffices for the right side of (3)
to be nonnegative for every copied template of CV, every
\(\eta>0\) and arbitrarily large fixed \(k\) for each.
The patch can be chosen separately for each such comparison.
Since the whole slice includes the patch, CV (4) follows.
Only with the separate CI sign and CV's native hypotheses
does this yield its exclusion of width \(\log(\theta/q)/(2h)\).
One can start with \(A_1=\mathbb E|M|^2\). Longer finite sums
can account for slow patch directions without assuming a
uniform rate of convergence in \(m\).

### 3. Conditional Wilson densities on an appended network

Add to \(Z\) the path products \(U=(U_e)\) of a finite
simple graph of paths in the time-zero spatial slice. Assume
each path has \(b\ge1\) selected fine links, each used exactly
once on that path and on no other path. No plaquette contains
two selected links in the union. Other path segments may
overlap. Let \(\mathcal E\) be the exterior of the selected
links, including the rest of spacetime. Require \(Z\) to be
\(\mathcal E\)-measurable. Both \(W\) and the translated
observation \((Z',U')\) are exterior readings. Use
four-dimensional isotropic coupling \(\beta\ge0\) and sides
of at least three mesh units.

Conditionally on \(\mathcal E\) the selected links are
independent, each with quaternion exponential tilt of length
at most \(6\beta\) from the six staples. The fixed intervening
factors act by rotations, and inversion takes Fourier matrices
to adjoints. Thus the \(U_e\) have independent conditional
densities \(1+d_e\) against probability Haar, with
\[
 \int d_e=0,\qquad \|d_e\|_\infty\le
 d=\frac{1+x}{(1-x)^3}-1,\qquad x=e^{-b/(1+6\beta)}.            \tag{4}
\]
In detail, CK (1) bounds the twice-spin \(i>0\) multiplier
norm of each selected factor by \(e^{-i/(1+6\beta)}\).
Ordered multiplication and Fourier inversion cost
\(\sum_{i\ge1}(i+1)^2x^i=d\). The common exterior is
important here.

Call a graph vertex free if a gauge rotation there leaves
\(Z\) unchanged pointwise. Use any specified subset of such
vertices, calling the others roots. When testing an invariant
\(g(Z,U)\), average the conditional product density over
independent Haar rotations at free vertices, acting on path
endpoints. This preserves its integral against \(g\) and
\(|g|^2\) at that exterior. Intermediate gauge rotations
cancel in each path. One may use invariant versions by compact
group averaging. The exterior itself need not be fixed by
these rotations. This is a projection of the test density,
without a change of the Wilson conditioning.

Write \(p_{\mathcal E}\) for the resulting density in product
Haar \(\lambda\). Let \(\mathcal S\) consist of the nonempty
edge sets with no free vertex of degree one in their support.
Then
\[
 \int (p_{\mathcal E}-1)^2\,d\lambda
       \le A:=\sum_{S\in\mathcal S}d^{2|S|}.                     \tag{5}
\]
Expand the product before projection. Different supports are
orthogonal since each active factor has Haar mean zero.
Endpoint rotations preserve each support space, and averaging
is an \(L^2\) contraction. A free leaf integrates one factor
to zero. This proves (5) without bounding a joint density
from below.

If the graph has \(n_v\) vertices and maximum degree \(s\),
put \(a=s^2d^2\). Let \(\ell\) be the minimum of the girth
and the shortest graph distance between distinct roots,
with missing terms infinite. For \(a<1\) one has
\[
               A\le \exp\!\left(\frac{n_v a^\ell}{1-a}\right)-1.
                                                                    \tag{6}
\]
Each connected component either contains a cycle or is a
tree with at least two root leaves. Connected sets of \(j\)
edges number at most \(n_v s^{2j}\) by a walk traversing
each edge twice in the doubled graph. Each walk determines
its support. Exponentiate the connected sum to overcount
unordered collections of distinct components. With no
admissible component take \(A=0\).

### 4. An incremental bound with the true decrement

Put \(\rho=2\sqrt A\). For any invariant reading \(v(Z,U)\)
with \(\mathbb E[v\mid Z]=0\),
\[
           \|\mathbb E[v\mid\mathcal E]\|_2\le\rho\|v\|_2.      \tag{7}
\]
To see this, take two conditionally independent exteriors
given \(Z\). Their projected densities \(p_1,p_2\) integrate
the same function \(v(Z,\cdot)\) against the same Haar space.
Using zero on a common zero set,
\[
 \int\frac{(p_1-p_2)^2}{p_1+p_2}\,d\lambda\le4A .
\]
Where the denominator is at least one, use
\(2[(p_1-1)^2+(p_2-1)^2]\) pointwise. Below one the
fraction is at most one, while this same bound is at least
one. Cauchy–Schwarz bounds the squared difference of the
two means by \(4A\int |v|^2(p_1+p_2)\,d\lambda\).
Average and divide by two to obtain (7). The independent
draws here only evaluate a conditional variance.

For an invariant disk \(g(Z,U)\) write
\(g_0=\mathbb E[g\mid Z]\), \(v=g-g_0\), \(y=\|v\|_2\),
\(z=\sqrt{D(g_0)+\delta}\). Then \(g_0\) is an invariant disk.
Conditional on the exterior of both selected sets at times
zero and \(2h\), the sets are independent since no plaquette
joins them at these separated times. Their conditional
prediction norms are at most \(\rho y\) by (7), translation
and projection onto the smaller exterior. Hence
\(D(v)\ge(1-\rho^2)y^2\). The cross term in \(D(g)\) is
\(-2\operatorname{Re}\mathbb E[\overline v g_0(Z')]\)
by reversibility and orthogonality. Subtract \(g_0(Z)\)
inside the pairing and apply (7). With \(V=V_\delta(Z)\)
this gives
\[
 \begin{split}
 D(g)+\delta&\ge z^2-2\sqrt2\rho zy+(1-\rho^2)y^2,\\
 |\mathbb E\overline g W|&\le\sqrt V z+2\rho y .
 \end{split}                                                    \tag{8}
\]
The second line uses only the single exterior at zero, so
\(W\) may read the other slice.

For \(3\rho^2<1\), completing the square at
\(z-\sqrt2\rho y\) gives
\[
 0\le V_\delta(Z,U)-V_\delta(Z)
   \le\frac{\rho^2(2+\sqrt{2V})^2}{1-3\rho^2}
   \le\frac{16\rho^2}{1-3\rho^2}.                               \tag{9}
\]
The last bound uses (1). This holds uniformly in \(\delta>0\),
including when \(Z\) has extremely persistent directions.
In the special case of constant \(Z\), the numerator is at
most \(2\rho y\) in modulus and \(D(g)=D(v)\), giving the
sharper bound \(4\rho^2/(1-\rho^2)\) for \(\rho<1\).

### 5. Mesh consequences and checks on scope

Take a periodic cubic network of straight segments on a
spatial slice of side \(n\) mesh units. Use at least five
coarse sites around each direction. For possibly unequal
axis spacings of at least \(b+2\), omit the first and last
link of each segment and choose \(b\) of the remaining
links. Parallel lines are separated transversely by at
least \(b+2\), and orthogonal lines can meet only at
coarse vertices, away from the selected links. This verifies
the plaquette condition, including across seams. With
constant \(Z\), all vertices are free, \(s=6,\ell=4\) and
\(n_v\le n^3\). Indeed a contractible cycle has length at
least four, and any winding cycle uses at least five edges.
Equations (4)–(9) give \(V_\delta(U)=O(n^3 x^8)\) when
\(n^3 x^8\to0\). A sufficient gate is therefore
\[
             b/(1+6\beta)-(3/8)\log n\longrightarrow+\infty .    \tag{10}
\]
This uses gauge invariance. CK's \(3/2\) coefficient
controlled general product information. Here there is
no assertion of such an information bound with \(3/8\).
With arbitrary retained links one can always use all
vertices as roots and \(\ell=1\), with the original
\(3/2\) sufficient for vanishing gain. If \(Z\) consists
only of closed gauge-invariant observations off the
selected links, all vertices are still free.

For the November schedule with the `History.Selected`
hypothesis in the fundamental SU(2) convention, write
\(D_N\) for the denominator. At fixed issued \(p\),
\(n=P_pD_N,\ D_N\to\infty\) and the bare coupling obeys
\[
 \beta(N,p,N)\le 2(\mathrm{bar}+
                 \mathrm{slopeConstant}\log D_N).
\]
Indeed `Scale` gives the side, mesh and scale, and
`History` gives the central coupling, the `Conv.band`
inequality via `represents` at \(m=N\), and the bare
density via `starts`. The matrix price and Wilson law give
\(1-\operatorname{ReTr}/2\) per face in this convention.
This uses the stated history and its own coupling, with
no inference from the abstract type of a Wilson family.
For instance, at fixed sufficiently large \(P_p\) use one
coarse site per physical unit along each axis and
\(b=D_N-2\). Then even the all-root gain vanishes faster
than every inverse power of \(D_N\). The conclusion holds
at each such period before the outer return.

Consequently a bare grid alone cannot furnish a positive
fraction in CV (4) for a template whose returned \(G_k\)
is positive on a common extraction at all large fixed
\(k\). Even tiny positive values at those fixed shifts
matter. The same argument shows that adding such a grid
to previously retained data cannot repair a shortfall
surviving the two returns when the joint observation meets
the selection hypotheses. This statement concerns the
specified observed sigma fields, not insertion identities
on the underlying continuum chamber.

Two checks illustrate the bounds. A tree with only one
root has \(A=0\), consistent with removing all its path
variables by leaf rotations at fixed retained data. At
the other extreme, for an ordinary stationary binary
mode with correlation \(e^{-\lambda t}\), observed in
full and marked by the sign at time zero, put
\(u=e^{-2h\lambda}\), \(\lambda>0\). The score is
\(e^{-k\lambda}(1-u)\) times that sign and \(Q\) acts
by \(u\) there. Thus \(A_m=e^{-2k\lambda}(1-u)(1-u^m)\).
Direct scalar optimization gives
\(V_\delta=e^{-2k\lambda}(1-u)^2/(1-u+\delta)\), agreeing
with (3) and illustrating why fixed low orders alone may
lose a large fraction when \(u\) is near one.

### Source checks

Paper worktree and November source checkout `S`, read only.
The relevant passages can be displayed with

```sh
git merge-base --is-ancestor a4c3f7e25 HEAD
N=docs/plans/yang-mills-mass-gap/notes
sed -n '35,93p;99,144p;157,193p' "$N/YM-R552cv-opposite-cut.md"
sed -n '42,60p' "$N/YM-R552cu-midpoint-sign.md"
sed -n '26,141p' "$N/YM-R552ck-block-memory.md"
sed -n '29,34p' "$N/YM-R78a-leading-cycle.md"
V=c1bb5a5566b2bad9d593980d470439f815895317
git -C "$S" show "$V":lean/YM/Lattice/Scale.lean | sed -n '26,65p;92,110p'
git -C "$S" show "$V":lean/YM/RG/History.lean | sed -n '65,76p;198,234p'
git -C "$S" show "$V":lean/YM/Gauge/MatrixGroup.lean | sed -n '109,120p'
git -C "$S" show "$V":lean/YM/Wilson/Law.lean | sed -n '29,63p'
git -C "$S" show "$V":lean/YangMills/WilsonLattice.lean | sed -n '23,59p'
```

## Not done / not checked

**GAP:** No proof of the CI sign or a lower bound on (3)
for a sufficient family of Wilson observations. Paths
without enough private links, smeared fields and dense
local curvature data can evade (10). No measurements,
Lean verification or continuum gap claim.

## Resume here

Use (3) for a dense spatial patch. Try a bounded approximation
of its conditional score and propagate that error through
a fixed number of actual pair predictions. The first useful
benchmark is whether a fixed fraction of the decrement
survives at arbitrarily large physical shifts.
