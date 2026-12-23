# YM-PAIR1g. Independent rational cover and exact geometry inventory design

Reviewed d081ff1b865cdcbad08752b79ac0bb0535268a4d,
YM-PAIR1g-field-bound.md, Sections 3–5, with the
interpolation inequality (5) as the analytic input.
**ACCEPT** for the large-field screens, body-centered
cubic cover, uniform interpolation margin and directed
vertex error budget. The independently enumerated
geometry below uses no correlation or spectral evaluations.
A prospective source implementation and its independent
enumeration gate are frozen separately. The entire
strict-half certificate still needs certified vertex bounds.

## 1. Symmetry and large-field screens

For the two fields, simultaneous proper rotations preserve
Haar and \(x\cdot y\); exchanging the fields adjoints
the normalized prediction operator. Every field pair has
a representative \(b=r e_1,\ d=u e_1+v e_2\), with
\(0\le\sqrt{u^2+v^2}\le r,\ v\ge0\) after exchange.
When the span has dimension zero or one the unused
axes may be chosen freely. Isometries on the field span
extend to proper rotations by choosing the orientation
of its nontrivial orthogonal complement. Thus the Gram
matrix of the pair, up to simultaneous row/column exchange,
is a complete invariant, including collinear and zero
fields and the sign of the inner product.

The chord contraction of R136 uses
\(a(k)=(\log Z)'(k)/k\), with \(a(0)=1/4\) and \(a\)
decreasing. On a chord connecting \(d+\beta x\) and
\(d+\beta x'\), the field length is bounded below by
\((|d|-\beta)_+\) because the segment between \(x,x'\)
lies in the unit ball. The corresponding Lipschitz
contraction is bounded by \(\beta a((|d|-\beta)_+)\).
Applying the analogous reverse bound to the top nonzero
centered singular functions, as in R133, gives (6).
The PAIR1 upper barrier gives
\(a(k)\le 1/(1+\sqrt{9+k^2})\).

At the fixed target \(\beta=11949/5000\), a maximum
field length at least \(32/5\) gives \(k>4\) for that
field, hence \(\rho\le\beta/\sqrt{24}<1231/2500\).
For the last strict inequality one can use
\(\sqrt{24}>489/100\) and
\(11949\cdot50=597450<601959=489\cdot1231\).
When both field lengths are at least \(49/10\), both
\(k>5/2\). Then
\(\rho\le\beta/(1+\sqrt{61}/2)<1231/2500\), since
\(\sqrt{61}>39/5\) and \(\beta/(49/10)<1231/2500\).
Both screens therefore establish the full node threshold
even for a vertex outside the target representative domain.

The remaining domain is covered by the closed set
\[
 D=\{(r,u,v):0\le r\le32/5,\quad v\ge0,\quad
                   u^2+v^2\le\min(r^2,(49/10)^2)\}.
\]
The equality cases at \(r=32/5\) and at
\(\sqrt{u^2+v^2}=49/10\) with \(r\ge\sqrt{u^2+v^2}\)
are already screened, but retaining them in the cover
is convenient. The origin, collinear boundary and
equal-length boundary also belong to this closed set.

## 2. Body-centered cubic tiling and interpolation

Put \(h=31/50\) and \(\delta=h/2=31/100\).
A cube pyramid runs from the cube center to one of its
six square faces. Two such pyramids on opposite sides
of a shared face form a bipyramid. Its intersection
with the face is divided by the face center into four
triangles. The tetrahedra with the two cube centers
and one square edge as vertices split these bipyramids
exactly, since cutting each tetrahedron at the face
gives those two half-tetrahedra. This gives a tiling
of every cube, with agreement across faces, including
closed cell boundaries. Each tetrahedron is congruent
to the scaled four points
\((0,0,0),(1,0,0),(1/2,1/2,1/2),(1/2,1/2,-1/2)\).
Its two distinguished edges have unit length, the other
four have length \(\sqrt3/2\), and its volume is \(1/12\)
in unit side coordinates. Its circumcenter is
\(o=(1/2,1/4,0)\) in those coordinates, with squared
circumradius \(5/16\). For each scaled tetrahedron
and barycentric weights \(w_j\) with \(p=\sum_jw_jp_j\),
\[
 \sum_j w_j|p_j-p|^2=\frac{5h^2}{16}-|p-o|^2 .
\]
The coordinate map \((r,u,v)\mapsto (r e_1,u e_1+v e_2)\)
preserves Euclidean distances in the eight-field vector.
Thus (5) applies in this three-dimensional affine
slice to the actual oriented vertices, before any
canonical symmetry lookup.

The coefficient in (5) is \(1/8\). The corresponding
uniform interpolation exponent is
\(5h^2/128=4805/320000\), as in (7).
Writing \(U=1231/2500=.4924\), one has
\(2U=315136/320000<315195/320000=1-5h^2/128\).
The elementary positive series bound \(e^x\le(1-x)^{-1}\)
for \(0\le x<1\) then yields the explicit strict estimate
\[
    \rho(p)\le U e^{5h^2/128}
           \le \frac{157568}{315195}
           =\frac12-\frac{59}{630390}.
\]
This margin is conditional on rigorous true-node bounds.

## 3. Exact count of the rectangular superset (1551 keys)

Use integer coordinates \(P=(p,q,w)\) representing
the fields \((\delta p\,e_1,\delta q\,e_1+\delta w\,e_2)\).
All three entries are even at cube corners, and all
are odd at cube centers. Define
\[
   G(P)=(m,n,t)
       =(\max(p^2,q^2+w^2),\min(p^2,q^2+w^2),pq).
\]
The actual Gram invariants are scaled by
\(\delta^2=961/10000\). Equal integer keys are exactly
the symmetry equivalence described in Section 1.
The two analytic screens in these units are exactly
\[
             m\ge427\quad\text{or}\quad n\ge250,
\]
because \(961(426)<409600<961(427)\) and
\(961(249)<240100<961(250)\). There is no numerical
rounding or equality ambiguity in these thresholds.

Every tetrahedron has diameter \(h\), so any of its
vertices \(P'\) touching a point \(P\) of \(D\) is at
physical coordinate distance at most \(h\) from \(P\).
Fold negative \(r'\) to \(|r'|\), changing the sign of
\(u'\) at the same time, and fold \(v'\) to \(|v'|\).
Though the signed coordinates can change on folding, the
two field lengths are preserved. Their difference
obeys
\[
 \sqrt{u'^2+v'^2}-|r'|
 \le \sqrt{(u'-u)^2+(v'-v)^2}+|r'-r|
 \le \sqrt2\,h
\]
since the target satisfies \(s\le r\). Thus after
discarding the analytic screens, an integer vertex with
folded \(r/h=i\) has both coordinate magnitudes of \(d/h\)
at most \(i+1\); a half-integer vertex with
\(r/h=i+1/2\) has their magnitudes at most \(i+3/2\).
If \(i\ge8\) the \(r\) length is already at least \(4.9\),
so a surviving \(d\) length must be below \(4.9\).
In integer h units this caps each coordinate magnitude
at seven, and in half-integer h units at \(7.5\).
The possible \(r/h\) indices after the \(6.4\) screen
are the integer \(0,\ldots,10\) and half-integer
\(0.5,\ldots,9.5\). This proves the rectangular lists
in PAIR1g Section 4 without clipping a tetrahedron
at a curved boundary.

The following independent integer count uses the entire
rectangular list. To enumerate a row with parity \(e=0,1\)
and \(i\), set \(p=2i+e\), and let \(L\) be the doubled
upper index for \(|u|/h,v/h\): for \(e=0,\ i<8\),
\(L=2i+2\), for \(e=0,\ i\ge8\), \(L=14\);
for \(e=1,\ i<8\), \(L=2i+3\), for \(e=1,\ i\ge8\),
\(L=15\). Enumerate \(q=-L,-L+2,\ldots,L\) and
\(w=e,e+2,\ldots,L\). The raw row sizes reproduce (8).
The exact screens are applied in order: first \(m\ge427\),
then \(n\ge250\). In order of \(i\), the surviving row
counts are:

| vertex parity | surviving row counts |
|---|---|
| even | 6, 15, 28, 45, 66, 91, 120, 147, 104, 104, 104 |
| odd | 8, 18, 32, 50, 72, 98, 126, 150, 96, 96 |

| parity | raw | max-screen | min-screen after max | surviving raw | distinct surviving Gram keys |
|---|---:|---:|---:|---:|---:|
| even | 884 | 6 | 48 | 830 | 805 |
| odd | 824 | 18 | 60 | 746 | 746 |
| total | 1708 | 24 | 108 | 1576 | 1551 |

No key is duplicated across parities: for even triples
both squared norms are zero modulo four, while for
odd triples they are one and two modulo four.
Within the odd list \(p^2\) is odd, \(q^2+w^2\) even,
so the key determines \(p>0\), then signed \(q\) from
\(pq\), and finally \(w>0\) from the other squared norm.
It uniquely identifies the listed odd point.
The even list has 25 symmetry repetitions, including
zero and exchange cases; the exact surviving key count
above was obtained by integer Gram set enumeration.
There are 110 surviving keys with span dimension at
most one. Each such key has determinant
\(mn-t^2=0\).
A representative is selected from its rectangular
rational points, preferably one with \(p^2\ge q^2+w^2\)
if such a listed point exists, then lexicographic order.
If exchange would require an irrational Cartesian
representative, simply keep the listed rational representative
with its original two field lengths. Numerical certificate
inputs must retain these rational fields; if a solver uses
normalized axial bases with algebraic lengths, those are
to be enclosed or handled exactly in that solver.
The symmetry key does not authorize rounding.

This 1551-node family already suffices for the entire
uniform-vertex strategy and is the simpler inventory
if a tetrahedron geometry list is not used.

## 4. Optional exact-inequality pruned cover (1391 keys)

A smaller directed family is available using a conservative
tetrahedron bounding-box test. It only removes cells
geometrically incapable of intersecting \(D\).
The candidate cubes are indexed by integer cube lower
corner \((i,j,k)\) in h units, with
\(0\le i\le10,\ -8\le j\le7,\ 0\le k\le7\).
Put \(a=\max(j,-j-1)\) and \(A=a^2+k^2\).
Retain a cube iff
\[
 A\le(i+1)^2,\qquad 3844 A\le240100 .
\]
The minimum planar norm on its \((u,v)\) rectangle
is \(h\sqrt A\), achieved at the point of the rectangle
closest to the planar origin. Its maximal allowed
\(r\) is the upper cube value capped at \(32/5\).
Since \(49/10<32/5\), these two tests are exactly
the existence criterion for the cube to meet \(D\).
All cube index limits include their endpoints, and
the use of closed inequalities keeps any touching cells.
At \(r=0\) or \(v=0\) the nonnegative cube indices
suffice because the closed cubes on their positive
sides cover the boundary.

There are 734 selected cubes with successive r-layer
counts
\(6,12,22,34,52,70,90,112,112,112,112\).
Take all their square faces, deduplicated across cubes.
There are 2515 distinct faces, giving 10060 tetrahedra
before pruning (all four face-edge tetrahedra for
each face). This includes neighbor centers outside
selected cubes when a shared face's pyramid requires
them. It covers all selected cubes.

For each tetrahedron use its raw \(\delta\)-integer
vertices, and let \(\ell_r,\ell_u,\ell_v\) and
\(h_r,h_u,h_v\) denote their componentwise minima
and maxima. Discard if \(h_r<0,\ 31\ell_r>640\),
or \(h_v<0\). Otherwise set
\(a_0=\min_{x\in[\ell_u,h_u]}|x|\) and
\(v_0=\max(\ell_v,0)\). Discard if
\[
 961(a_0^2+v_0^2)>
                \min(961h_r^2,409600,240100).
\]
If the tetrahedron meets \(D\), all these tests
must pass since its coordinate box contains the
intersection point. Thus the surviving tetrahedra
give another exact cover, including every boundary
point of \(D\). They need not all actually meet \(D\).
No nonconvex clipping or approximate quadratic root
calculation is involved.

The independent integer face and vertex enumeration gives:

| count | number |
|---|---:|
| candidate cubes | 734 |
| distinct square faces | 2515 |
| candidate tetrahedra | 10060 |
| retained tetrahedra after box test | 8266 |
| retained raw oriented vertex triples | 1952 |
| distinct analytic Gram keys in retained tetrahedra | 400 |
| distinct nonanalytic Gram keys in retained tetrahedra | 1391 |
| retained tetrahedra with four analytic vertices | 167 |

Every retained nonanalytic vertex, after folding,
passes the rectangular list membership check in
this enumeration. The geometric proof also shows
that a tetrahedron with a nonanalytic vertex outside
the list could safely be removed, since that would
contradict its touching \(D\). The pruned key set
is therefore a subset of the 1551 keys in Section 3.
It can serve as the smaller certificate family after
an independent enumeration and complete vertex-to-
tetrahedron map comparison. Keep the raw oriented
vertex triples in that map, since symmetry folding
may move their barycenter. All these counts concern
coordinate geometry and exact integer arithmetic;
no spectral values were evaluated.

## 5. Directed budget and prospective adaptive refinement

The normalized exact-denominator operator in PAIR1e
has norm one. If the central numerator is replaced
with a termwise relative pointwise error at most
\(\epsilon\), the absolute error on a test is dominated
by \(\epsilon S|f|\), since the exact kernel is positive.
Its operator norm is at most \(\epsilon\), and the
second singular value changes by at most \(\epsilon\)
by the variational singular-value estimate.

With two-sided Loewner Gram comparisons by factor
\(\kappa\) the true and quadrature Gram ranges agree.
Each true Gram square root factors through the
corresponding quadrature root with norm factor at
most \(\sqrt\kappa\), using the inequality of their
squared forms. The cap singular values of the
product are thus at most \(\kappa\) times the
quadrature singular bounds at each rank. The bounds
must include the correct block multiplicities and
the second singular value across all blocks. After
all cap and directed Gram errors, an upper cap value
of \(0.4923\) suffices when \(\epsilon\le10^{-4}\).
This proves the source's budget to the actual
\(\rho\le .4924\) threshold. A floating cap value or
the exploratory grid maximum provides no such bound.

With individual rigorous rational upper bounds \(U_j\),
the sufficient test (9) follows from
\(\log(2U_j)\le 2U_j-1\) in (5). Its maximum on a
tetrahedron can be obtained exactly by enumerating
every nonempty relative face of its barycentric weight
simplex. On a face of dimension \(k\ge1\) the
quadratic Hessian in free barycentric coordinates
is minus one quarter of the Gram matrix of its
independent edge vectors. It is strictly negative
definite. A maximum in that relative face interior
must solve the rational stationary linear system and
have all face weights nonnegative. Boundary maxima
are included by the smaller faces, and vertices
are tested directly. Strict negativity of the
largest admissible stationary or vertex value
certifies the cell.

A prospective adaptive variant starts with cube side
\(4h\), using the same exact face pyramids and
geometric bounding boxes scaled to the coarse grid.
In each selected cube, test all relevant tetrahedra
incident to its six faces with the sufficient
quadratic test. If all pass, that cube needs no
refinement. Otherwise divide just that cube into
eight half-side cubes and repeat, retaining children
whose boxes intersect \(D\). A tetrahedron extends
outside its owner cube, but this causes no gap:
the tested tetrahedra cover that cube, and separate
child covers cover every refined cube. A conforming
mesh across neighboring refinement levels is not
needed for a pointwise upper bound. At stages
\(4h,2h,h\), all nodes lie in the final
\(\delta\)-integer coordinate lattice, since coarse
centers become finer corners. Cache the analytic
screen or rigorous spectral upper bound by the same
integer Gram key and preserve raw oriented coordinates
per tetrahedron. A failed upper-bound test at the
registered final depth is unresolved. Any finer
stage or different directed threshold needs its
own prospective budget. This design uses no values
from a new field evaluation.

The rectangular family is sufficient independently
of the optional pruned geometry and adaptive
shortcuts. None of these covering results supplies
the missing rigorous node spectral bounds, or the
separate physical Wilson score exposure estimate.
