# YM-CMV6a. Finite-window averaged posterior bisection without exterior pins

## Proposed result

The bisection inequality of CMV6 has a finite-window version on
an ordinary hidden-observed joint marginal. Its normalized block
energy uses intersections of translated ambient cubes with that
window. No exterior hidden field or observation outside the
chosen marginal is pinned. This is suitable for comparison of
finite-window Gibbs trial laws if the needed conditional TV can
be established inside that marginal.

This is an abstract variance comparison, not proof of the
conditional TV hypothesis for the actual Wilson native
posterior. Independent review is needed. No measurements or
Lean execution.

## 1. Exact finite-window conditional estimate

Let \(\Lambda\) be a rectangular nonwrapping block of cells in
a fitting four-dimensional periodic ambient lattice.
Let \(Z_\Lambda\) be the hidden coordinates of those cells;
the variables may include continuous fine links and discrete
tags. Let \(Y_{\mathrm{obs}}\) be any chosen subset of
observations. Work with the ordinary joint marginal of these
hidden and observed variables from the underlying law.
In particular all other hidden variables and output observations
are integrated out.

For a subset \(R\subseteq\Lambda\), define
\[
 V_R(f)=\mathbb E\mathrm{Var}(f\mid
                       Y_{\mathrm{obs}},Z_{\Lambda\setminus R})
\]
for a bounded real function \(f(Z_\Lambda)\).
Use its original pointwise oscillation \(o_R(f)\) on
configurations agreeing on \(\Lambda\setminus R\).
Given a covering by overlapping regions \(U,V\subset R\),
\(U\cup V=R\), take
\(H=(Y_{\mathrm{obs}},Z_{\Lambda\setminus R})\),
\(A=Z_{R\setminus U}\), \(B=Z_{R\setminus V}\).
The same projection proof as CMV6 (2) gives
\[
    V_R(f)\le V_U(f)+V_V(f)+2\bar\eta_R o_R(f)^2,\qquad
    \bar\eta_R=\mathbb E_H\mathbb E_{A\mid H}
       {\rm TV}(\operatorname{law}(B\mid H,A),
                            \operatorname{law}(B\mid H)).       \tag{1}
\]
The TV distance is in event convention. This is conditional
TV entirely **inside the chosen ordinary marginal**; there
is no new conditioning on hidden variables outside \(\Lambda\)
or observations outside \(Y_{\mathrm{obs}}\).

For an integer \(u\ge32\) at most the ambient site side,
write \(V_x\) for the translated ambient \(u\)-cube. The
exact normalized finite-window forms are
\[
      \mathcal E_{u,\Lambda}(f)=u^{-4}\sum_x V_{V_x\cap\Lambda}(f),
   \qquad
      \mathcal J_{u,\Lambda}(f)=u^{-4}\sum_x o_{V_x\cap\Lambda}(f)^2.
\]
The sum includes all ambient cube bases; empty intersections
give zero. We will control (1) by these forms without
introducing an artificial period on \(\Lambda\).

## 2. Tile-padded bisection and deterministic cover counts

Set \(l=\lfloor u/4\rfloor\) and \(h=\lfloor u/32\rfloor\).
In each coordinate of \(\Lambda\), divide its interval of
length \(m_i\) into consecutive tiles of length \(l\),
appending a final remainder to the last tile. If \(m_i<l\)
use a single tile of length \(m_i\).
Otherwise all tiles have lengths at least \(l\) and
strictly less than \(2l\). Let \(N_i=\max(1,\lfloor m_i/l\rfloor)\)
and \(N_T=\prod_i N_i\) be the number of product tiles.

A tree region is the product of intervals formed by taking
a consecutive tile-index group in each coordinate and padding
the aggregated interval by \(h\) at both ends, truncating
to the original interval of \(\Lambda\).
Begin at the root with all tiles. For any group of at least
two consecutive tiles, split the index group at an interior
cut and take the two padded children. Their union is precisely
the parent. The two exclusive sets are separated by the
overlap at the cut, of width \(2h\), because the cut is
internal and both adjacent tile lengths are at least \(l>h\).
Other axes are unchanged. Recurse until all groups have
one tile. There are exactly \(N_T\) padded-tile leaves and
\(N_T-1\) internal splits. Each leaf side length is at most
\(2l+2h\le 9u/16\). This construction works also for a window
with a short axis, on which no split is necessary.

Every padded leaf \(S\) is contained in at least \((u/4)^4\)
truncated ambient cubes \(V_x\cap\Lambda\): in each axis
an ambient interval of length \(u\) can start at at least
\(u-\mathrm{length}(S_i)+1\ge u/4\) distinct positions
containing that interval, including those for which
the ambient cube extends outside \(\Lambda\).
Taking the intersection with \(\Lambda\) retains all of \(S\).
All these starting positions are distinct on the fitting
ambient torus. Moreover any \(V_x\cap\Lambda\) can contain
at most \(6^4\) of these padded leaves, because each
associated unpadded product tile is contained in \(V_x\).
In a coordinate with \(m_i\ge l\), such tiles are disjoint
intervals of length at least \(l\ge u/5\), and the ambient
\(u\)-interval can contain at most \(u/l\le5\) of them.
Wrap of an ambient interval cannot increase its total
number of cells. A coordinate with \(m_i<l\) has just one
tile. The conservative bound of six possible tiles per axis
therefore holds even at the boundary of the window.

The conditional variance of any padded leaf \(S\) is no
larger than that of a containing truncated cube, by nesting
the conditioned exterior sigma fields. Average that inequality
over all containing cubes for each \(S\) and sum the leaves.
The counts just proved give
\[
      \sum_{S\ {\rm leaf}} V_S(f)
            \le (24)^4 \mathcal E_{u,\Lambda}(f).               \tag{2}
\]
This uses containment and an exact multiplicity bound instead
of averaging a translation of the root window.

For the global range, telescope over the unpadded disjoint
product tiles of \(\Lambda\). Their oscillation sum bounds the
range \(O_f\), so by Cauchy–Schwarz
\(O_f^2\le N_T\sum_{S\ {\rm unpadded}}o_S(f)^2\).
Each such tile also has at least \((u/4)^4\) containing
truncated cubes and the same multiplicity bound \(6^4\).
Its oscillation is bounded by that of each containing cube.
Consequently
\[
                   O_f^2\le (24)^4 N_T\mathcal J_{u,\Lambda}(f).
                                                                    \tag{3}
\]
These two counts are independent of the ambient physical
period and the shape of the outer observation window.

## 3. Finite-window posterior variance and defect

Assume \(\bar\eta_R\le\delta\) for every internal split of
the padded tile tree, with some \(\delta\ge0\).
The root conditional variance is \(\mathbb E\mathrm{Var}(f\mid
Y_{\mathrm{obs}})\) under the chosen marginal.
Apply (1) down the tree and use \(o_R\le O_f\) for every
internal node. Combining with (2)–(3) proves
\[
 \boxed{\quad
  \mathbb E\mathrm{Var}(f\mid Y_{\mathrm{obs}})
     \le (24)^4\mathcal E_{u,\Lambda}(f)
           +2(24)^4\delta\,N_T(N_T-1)\mathcal J_{u,\Lambda}(f).
 \quad}                                                         \tag{4}
\]
This gives a common block coefficient, with an explicit
defect cost depending only on the number of tiles in
the window. In the case \(\delta=0\) it is an ordinary
conditional variance bound. In the application to a local
window of physical side polynomial in \(\log(1/a_k)\)
and physical \(u a_k\) bounded below, \(N_T\) grows at
most polynomially in that logarithm. A superpolynomial
mesh decay of \(\delta\) more than pays the displayed
defect. No exterior physical-period volume occurs.

The split premise is exactly the averaged conditional TV
between exclusive hidden regions, conditioned on the chosen
observations and on all hidden coordinates within
\(\Lambda\setminus R\), including any tags there.
The actual exterior beyond the marginal \(\Lambda\) is
integrated. A finite-window trial comparison must hold for
the resulting actual joint marginal and these interior
conditioning operations. Pins along the lateral boundary
of a split can still affect local factors; (4) does not
assume they are automatically harmless.
The relation of this finite-window posterior estimate
to a complete coarse-to-fine local variance and covariance
argument requires its own marginal cube and observation
support comparisons, in particular for observation updates
near the window boundary. No such comparison follows
from (4) alone.
