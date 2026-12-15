# YM-R479b. Global comparison for exact Wilson star elimination

Use the central graph and connectors of R479. For any connector
field \(g\) put
\[
 h(g)=\min_{\{q_v\}}\sum_{e=(u,v)}
                    [1-\tau(q_u g_e q_v^{-1})] .
\]
This is the minimum Wilson cost of the eliminated links.
Let \(\Delta F(g)=\log Z(I)-\log Z(g)\). Uniformly over
all connector fields at sufficiently large \(\beta\),
\[
        (\beta-C_d\log(2+\beta))h(g)
            \le \Delta F(g) \le \beta h(g).                 \tag{1}
\]
All spin integrations in this comparison are unrestricted.

## Upper bound

Make a node gauge change taking a classical minimizer to
constant spins. For the resulting connectors \(g'_e\),
\(h=\sum_e[1-\tau(g'_e)]\). In the flat ferromagnet put
\(m_e=\mathbb E[q_u\cdot q_v]\le1\). Its matrix cross
moment is \(m_e I/4\) by rotational symmetry. Jensen gives
\[
   \log Z(g')-\log Z(I)
      \ge\beta\sum_e m_e(\tau(g'_e)-1)\ge-\beta h(g).
\]

## Small tree-chord chart

Put the connector spanning tree at identity by node gauge
changes. Near the flat orbit use small chord logarithms \(u\).
Anchor one integration spin by the common left SU(2) symmetry.
At \(u=0\) the classical spin cost \(H(u,q)\) then has a
unique minimum and positive-definite Hessian, the anchored
graph Laplacian in three components. Uniform convexity on a
fixed small spin chart persists for small \(u\). Compactness
gives an energy margin on its exterior. The implicit
function theorem gives the unique global minimizing spin
configuration in that chart, with smooth coordinates \(x_*(u)\).

The Hessian of \(h(u)=H(u,x_*(u))\) at zero is the cycle
projection on the tree-zero edge coordinates. It is positive
definite there since an edge gradient that vanishes on the
tree vanishes everywhere. Thus \(h(u)\ge c_d\|u\|^2\) on a
smaller chord chart.

Center the spin variables at \(x_*(u)\) using a smooth
cutoff flow on the compact product. Write \(W=H-h(u)\).
On a fixed inner chart its coordinate \(z\) satisfies
\(W\asymp|z|^2\) and \(D_uW,D_u^2W=O(|z|^2)\). The latter
follows by differentiating both \(W(u,0)=0\) and
\(D_zW(u,0)=0\). On the complement \(W\) has a positive
uniform margin. The flow and Haar log Jacobian have bounded
parameter derivatives. After removing \(e^{-\beta h(u)}\),
a ball of radius \(\beta^{-1/2}\) lower-bounds the
normalizer by \(c_d\beta^{-3(2d-1)/2}\). The inner moments
\(\mathbb E[|z|^{2k}1_{\rm inner}]\) are \(O_d(\beta^{-k})\),
and exterior probabilities are exponentially small.
The differentiated full integral thus gives
\(D_u^2(F-\beta h)=O_d(1)\): the mean of the second
derivative and the variance of the first derivative are
both bounded. Global adjoint symmetry gives zero linear
term at \(u=0\), so
\(\Delta F(u)\ge \beta h(u)-C_d\|u\|^2\ge(\beta-C'_d)h(u)\).

Away from the tree chart, compactness gives a positive lower
bound on \(h\) since its zeros are precisely pure gauges.
The shifted integral satisfies \(J(g)\le e^{-\beta h(g)}\)
and \(J(I)\ge c_d\beta^{-3(2d-1)/2}\).
Thus \(\Delta F(g)\ge \beta h(g)-C_d\log(2+\beta)\) there.
Dividing the additive loss by the lower bound on \(h\)
gives (1).

## A lower bound at every coupling

The positive identity wire ensemble gives
\(Z(g)/Z(I)=\mathbb E P\), where \(P\in[-1,1]\) is the
product of normalized loop traces. Fix a shortest simple
cycle \(c\), and let \(t=\tau(g_c)\). Insert a designated
copy of \(c\) as in R479. From an old diagram \(D\) the
total inserted mass relative to its mass is
\(r(D)=4\beta^{|c|}\prod_{v\in c}(4+n_v)^{-1}\).
The new diagram's trace product is \(tP(D)\).

Restrict old diagrams to those with \(n_v\le C_d\beta\)
at the vertices of \(c\) and at most \(M_d\) original copies
of that simple loop, for \(\beta\ge1\).
The expected \(n_v\) is at most \(2(d-1)\beta\), so
the upper occupancies have probability at least \(3/4\)
with large enough constants. The expected number of copies
of \(c\) is \(\mathbb E r(D)\), bounded independently of
\(\beta\ge1\). To see this, for \(s>0\) the Laplace
transform \(\mathbb E e^{-s n_v}\) is the ratio of flat
graph partitions with the couplings incident to \(v\)
scaled by \(e^{-s}\). After removing the constant spin
weights, the ratio of shifted integrals is bounded by
\(J(e^{-s}\beta)/J(\beta)=O_{d,s}(1)\). The anchored
coercivity gives the matching upper and lower bounds
\(J(\beta)\asymp_d\beta^{-3(2d-1)/2}\).
The removed constant weights give the factor
\(\exp[-2(d-1)(1-e^{-s})\beta]\). Hence low occupancy
\(n_v<c'_d\beta\) has exponentially small probability.
Away from that event, \(r(D)\) is uniformly bounded.
The crude polynomial bound on \(r\) suffices on the
exceptional event. Markov then chooses \(M_d\) so that
the intersection of both old restrictions has probability
at least \(1/2\).

Weight the old deficiency \(1-P(D)\) by
\(\min(1,r(D))\) times the old mass. Weight the inserted
deficiencies by \(\min(1,r(D))/r(D)\) times their
inserted mass. Their combined deficiency from each old
diagram is at least this common weight times \(1-t\),
because \(2-(1+t)P(D)\ge1-t\). Deletion of the
designated loop is unique. Each new diagram has at most
\(M_d+1\) choices of the designated loop, and its weight
fraction is at most one. The total old and new deficiency
is at most \((M_d+2)(1-\mathbb E P)\).
On the old set \(r(D)\) is bounded below. This proves a
positive multiple of \(1-t\) uniformly for \(\beta\ge1\).
For \(\beta\le1\) use the empty old diagram alone.
Its probability is bounded below and its inserted mass
has ratio \(4(\beta/4)^{|c|}\). Thus
\[
       \Delta F(g)\ge 1-\mathbb E P
         \ge c_d\min(1,\beta^{|c|})[1-\tau(g_c)] .
\]
Sum over the finite list of shortest cycles with a rescaled
constant. Triangles for \(d\ge3\) determine all holonomies
up to vertex gauges. To see this, split a cycle by its
chords. A chordless four-cycle alternates two axes and cones
to any vertex in a third part. Longer chordless cycles
cannot occur in a complete multipartite graph. For \(d=2\)
the sole square suffices.

## An exact simultaneous local elimination

On an even torus with sides at least four, choose one
coordinate-wise parity vector class of vertices. A
plaquette has at most one corner in that class. The star
link sets are disjoint, and their two-edge connectors
use only retained links. Integrating all those stars
therefore gives the exact effective action equal to the
unaffected plaquette action plus the sum of the star
functions above, with a common flat normalization per
star. The global estimates apply to each term even when
retained connector paths overlap. The resulting action
contains new loop interactions. Further integration
does not automatically have the same star factorization.

The marked-cycle proof and the parity-class scope were
independently audited within Codex. The all-boundary
comparison is a fixed-block result. Neither a uniform
bound for many renormalization steps nor a physical mass
gap follows.
