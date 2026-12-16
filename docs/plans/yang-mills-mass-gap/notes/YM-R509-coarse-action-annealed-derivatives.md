# YM-R509. Annealed locality of derivatives of the exact coarse action

Use the ordinary one-step SU(2) Wilson pushforward by the
straight factor-two observations \(W\) in R507. Let
\[
 Z_\beta(W)=\int e^{-\beta H_W(V U^\circ(W))}\,dV,\qquad
 F_\beta(W)=-\log Z_\beta(W).
\]
Here \(V_e\) are the product-Haar free coordinates in
the shifted reference frame. The induced coarse law
\(\bar\nu_\beta\) has density proportional to \(Z_\beta(W)\)
relative to product coarse Haar. Fixed forest variables
and prescribed second halves are understood. There is no
Gaussian replacement in \(Z_\beta\).

For finitely many distinct coarse links \(E_1,\ldots,E_m\),
consider derivatives in independent unit-speed group
directions, with \(m\) fixed. The mixed derivative has an
annealed absolute value bounded by a distance-decaying
term plus an exponentially small beta term. The bound
uses R507 in the exact ordinary law.

## 1. Local differentiated marks

Choose \(W_{E_j}(t_j)=e^{t_j\xi_j}W_{E_j}\),
\(|\xi_j|\le1\), and use the same \(V\) coordinates at
all \(t\). This is a valid differentiating frame because
right translation by \(U^\circ(W(t))\) preserves
product Haar. For each nonempty \(B\subset\{1,\ldots,m\}\)
let \(H_B\) be the derivative of the Wilson energy
once in every parameter in \(B\), at zero. Only
plaquettes whose list of prescribed or copied coarse
inputs includes all of \(B\) contribute. For fixed
\(m,d\), \(H_B\) is bounded and has bounded chart
Lipschitz norm on a finite-range free stencil near
the marked links. For \(B\) meeting both sides of a
separation greater than the plaquette range,
\(H_B=0\). These properties follow by differentiating
finite group products, since each lifted free or
prescribed link contains at most one differentiating
coarse link. Components along gauge-covariant
directions can also be chosen before differentiating.
The local conditional estimates use bounded functions
in the given rooted chart and do not require their
score components to be invariant under a change of
the test directions.

Differentiation in the finite-dimensional compact
integral gives
\[
 \partial_1\cdots\partial_m F_\beta(W)
   =-\sum_{\pi}(-\beta)^{|\pi|}
             \kappa_W(H_B: B\in\pi),                  \tag{1}
\]
where \(\pi\) runs over partitions and \(\kappa_W\) is
the joint cumulant in the exact fixed-\(W\) fiber.
This follows by differentiating the logarithm of
\({\mathbb E}_W\exp[-\beta(H_{W(t)}-H_W)]\).
For \(m=2\) the result is
\(\beta{\mathbb E}_W H_{\{1,2\}}
   -\beta^2\operatorname{Cov}_W(H_{\{1\}},H_{\{2\}})\).
The score covariance sign and the local direct term
are both retained.

## 2. Localization across a cut

Separate the \(m\) links into nonempty two groups with
cross-distance \(D\) large compared to the plaquette
range. Terms in (1) with a block meeting both groups
vanish. In a surviving term, all its differentiated
marks belong to one side or the other. For products
\(f,g\) of any subcollections on the opposite sides,
use R507 with \(Q\) the union of radius-\(R\)
neighborhoods around the free support of \(f\),
where \(R\) is a sufficiently small constant fraction
of \(D\) or smaller. The number of patches is bounded
by a function of \(m\), and \(|Q\cup\partial Q|\le
C_m(1+R)^d\). Each component uses the same copied
reference on its local coarse inputs. R507 uses the
Hessian on a principal set of variable links and
the original fine links outside. Hence the same proof
applies to the union, including when neighborhoods
overlap. The complement includes the free support of
\(g\). Every smallness test uses faces in the fixed
finite-range enlargement. Take patch radii up to a
fixed fraction of the shortest periodic extent so that
each component has the required local neighborhood.

At fixed \(W\) one may center \(g\) at
\({\mathbb E}_W g\) and subtract \(F^\circ_Q(W)\)
from \(f\) inside the fiber covariance exactly. Conditional
Jensen and the annealed bound (3) of R507 then give
\[
 \int |\operatorname{Cov}_W(f,g)|\,d\bar\nu_\beta(W)
       \le C_m(1+R)^d(e^{-cR}+e^{-b\beta}).             \tag{2}
\]
Equation (2) uses the original pushforward to average
the bad-event probability. It gives no uniform
pointwise covariance for all \(W\) in its support.

For a surviving cumulant in (1) replace its joint
law by the product of its two within-group marginal
laws at the same \(W\). Its joint cumulant is then
zero. The combinatorial formula for cumulants is a
finite polynomial in joint moments. A pure-side
moment is unchanged, and the change of any mixed
moment is a covariance of two bounded products
covered by (2). Telescoping the finite moment
products proves the same annealed bound on the
absolute cumulant, with a larger \(C_m\). For
\(\beta\ge1\) this proves
\[
 \int|\partial_1\cdots\partial_m F_\beta(W)|
                    \,d\bar\nu_\beta(W)
 \le C_m\beta^m(1+R)^d(e^{-cR}+e^{-b\beta}).             \tag{3}
\]
For nearby marks, bounded local derivatives in (1)
give \(C_m\beta^m\). A cut of cross-distance at least
\(\operatorname{diam}\{E_i\}/(m-1)\) is obtained by
removing a longest edge of a minimum spanning tree
in the coarse torus metric. If a shorter cross edge
existed it would lower the tree weight. This gives
(3) with radius also controlled by the diameter and
shortest extent. In particular (3) bounds ordinary
mixed score responses on a growing local neighborhood.

## 3. What the first pushforward preserves

The actual coarse plaquette of \(W\) is a product of
four transported fine plaquettes. With angles in
\([0,\pi]\), the group triangle inequality and
\(1-\cos\theta\ge 2\theta^2/\pi^2\) give
\[
                 1-\tau(W_P)\le C\sum_{p\subset P}s_p .
\]
For any deterministic set \(G\) of coarse plaquettes,
the union of the fine templates has at most \(4|G|\)
distinct faces and bounded overlap. The ordinary R473
joint curvature estimate on that union gives, at sufficiently
small fixed \(\gamma>0\),
\[
 \log{\mathbb E}_{\bar\nu_\beta}\!
         \exp\!\left(\gamma\beta
           \sum_{P\in G}(1-\tau(W_P))\right)
          \le C|G|\big(1+(\log\beta)/V\big).             \tag{4}
\]
One can use the neutral uniform pressure form of R83d
in (4), at the extents where that premise is verified.

The first induced law thus has a joint curvature tail
and averaged local derivative bounds. The additive
rare-field term in (3) cannot be summed over an
arbitrarily large lattice. These statements supply
neither pointwise locality of the effective action
in every coarse background nor the covariant conditional
Hessian of the next eliminated shell. They provide
specific one-step inputs to compare with the hypotheses
of a multiscale construction.

## Relation to published work

[One Cube Estimate, v7](https://hexagonmath.org/2610.00341v7), Proposition 144, gives the induced-action Hessian identity as mean action curvature minus force covariance. Its Propositions 148 and 149 concern stronger whole-tower estimates under additional hypotheses. The bounds above use an annealed estimate at the first Wilson pushforward only.
