# YM-R487. Joint curvature tails on the flat coarse fiber

Consider SU(2) Wilson conditioned on all straight factor-two
coarse links equal to one, with the fiber and forest of R483.
Use periodic even sides \(L\ge4\) in dimension \(d\ge2\).
The proposed estimates concern this conditional law and
localized derivatives evaluated at the flat coarse data.

## 1. Positive coarse slabs with hard observations

Allocate each fine plaquette equally among all coarse closed
two-cell cubes containing it. Its multiplicity is \(2^k\),
where \(k\) fixed transverse coordinates lie on even planes.
Let \(M_c\) denote the allocated energy of cube \(c\), so
\(\sum_c M_c=H\). Write \(Z(\alpha)\) for the conditional
integral with action \(\beta\sum_c \alpha_c M_c\). Use
\([v]\) for a constant pattern of entries \(v\).

Slice along any axis on even planes. Boundary transverse
coarse paths have product one, with unconstrained links on
odd middle planes. A crossing coarse path fixes the product
of two successive fine crossing links at a marked all-even
transverse site. These pairs and the boundary-plane paths
are pairwise edge-disjoint. Haar disintegration therefore
leaves independent product coordinates and a conditioned
reference measure on each even plane.

A gauge change on the odd middle plane sets its first
crossing links to one. The remaining crossing variables are
their two-link products, equal to one at marked sites and
independent Haar at other sites. Their integration implements
the boundary gauge projection \(\Pi\) supported on the
unmarked sites. It preserves the conditioned reference
measure and the hard path observations, whose endpoints
are marked. The middle-plane gauge change preserves the
Haar integral.

The allocated couplings for the two fine crossing steps
coincide, because their transverse cube anchors and face
multiplicities coincide. Within-plane weights supplied by
this slab at bottom and top coincide as well. Let \(D\)
be the crossed kernel, \(M_b\) the common boundary
multiplication, and \(M_o\) the odd-plane multiplication.
Before restoring the remaining crossing variables the slab
kernel on the conditioned boundary is \(A^*A\), where
\(A=M_o^{1/2}DM_b\) maps that boundary space into the
unconstrained middle plane. The crossed kernel is real
symmetric in its two fields. Simultaneous site covariance
and invariance of the two reference measures make the
kernel commute with \(\Pi\). The integrated slab is
the positive trace-class operator \(\Pi A^*A\Pi\).

The cyclic product trace is the original integral.
Schatten Hölder bounds it by the product of the traces
of repeated individual slabs, each to reciprocal slab
count. Repeating in every axis as in R473 gives
\[
 \log Z(\alpha)\le\frac1{V_c}\sum_c\log Z([\alpha_c]),
 \qquad V_c=(L/2)^d.                                    \tag{16}
\]
This allows two and odd numbers of coarse slabs. At
\(L=4\) the two slabs between the same even planes
have distinct crossing variables. Repetition preserves
the hard observations and the common conditioned
boundary measure.

## 2. Joint moments

At unit coarse data, R483b (4) and the smooth energy upper
bound give two-sided quadratic comparison of \(H\) in
the free link logarithms. Thus the partition at uniform
coupling \(t\ge1\) lies between
\((c_d t^{-3/2})^N\) and \((C_d t^{-3/2})^N\), where
\(N=(d-1)(2^d-1)V_c\). The same comparison with constants
depending on a lower bound on \(t>0\) covers a compact
interval of smaller positive \(t\). For fixed
\(0<\gamma<1\) this yields
\(\log[Z([1-\gamma])/Z([1])]\le C_{d,\gamma}N\) at
each \(\beta\ge1\).

For a deterministic set of fine faces \(F\), the coarse
cubes \(D(F)\) incident to them have cardinality
\(\le2^{d-2}|F|\) and
\(\sum_{c\in D(F)}M_c\ge\sum_{p\in F}s_p\).
Soften their couplings by \(\gamma\) and apply (16) to
the partition ratio. Then
\[
 {\mathbb E}_{\rm flat} \exp\bigl(\gamma\beta
                      \sum_{p\in F}s_p\bigr)
                   \le \exp(C_{d,\gamma}|F|).         \tag{17}
\]
The path comparison from R483b (4) gives the local
bound \(|y_e|^2\le C_d\sum_{p\in C_e}s_p\) for each
free link, with bounded sizes and overlap
multiplicities for \(C_e\). Hence for each free link
set \(S\) there exist dimension-dependent constants
\(c_d,C_d>0\) such that
\[
 {\mathbb E}_{\rm flat}\exp(c_d\beta\sum_{e\in S}|y_e|^2)
                               \le e^{C_d|S|}.        \tag{18}
\]
All scaled local moments are uniformly bounded. The
argument applies to any deterministic set \(S\) and
uses the same constrained reference in every repeated
slab and both normalization factors.

R473 gives the repeated slab argument for the ordinary
Wilson law. The product-Haar straight-path fiber and
its global energetic comparison in four dimensions
appear in Bhattacharjee, Bhattacharya, Lockwood and
Romanov, arXiv:2610.00341v5, §12.2.
[Source](https://hexagonmath.org/pdf/2610.00341v5#page=81)
