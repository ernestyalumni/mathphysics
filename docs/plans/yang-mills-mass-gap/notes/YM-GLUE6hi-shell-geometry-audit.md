# YM-GLUE6hi. Independent finite shell geometry and typed transition audit

Paper audit of Astra's GLUE6h 57f45f1c2, Sections 1–3.
The geometry and finite-mask counting are accepted with the
scope described below. The row entries are exact maximal
counts with only the parent-box exclusion. Extra pinned
cells cut those counts down. This note supplies a smaller
reachable-mask template and proves the lattice-anchor
separator distance even with variable-width cells and
truncated free regions. It needs no search or physical
cross-ratio evaluation.

## 1. Cell-index geometry and inherited pins

Let the coarse-cell torus have at least five cells along
each of its four axes. Its cell indices use circular
maximum norm distance. For a source cell c define

    B(c) = {c+u : u in {-1,0,1}^4}.

Each of the 81 offsets represents a distinct cell. For a
noninitial call, let the parent source be c-a, with

    a in {-1,0,1}^4 minus {0},
    i = #{k : a_k != 0}.

The current source was a free cell of the parent buffer
before the parent step pinned all those free cells. The
pinned set after that step therefore contains the entire
B(c-a), including the previously pinned cells it met.
All other pinned cells are inherited too. For the next
candidate child at c+b, where b is a nonzero one-step
offset, this entails the necessary condition

    c+b outside B(c-a)
    iff ||a+b||_infinity = 2
    iff a_k=b_k=+1 or a_k=b_k=-1 for at least one k.       (1)

The first equivalence holds on the torus as well as on
the integer grid. Every component of a+b lies in [-2,2].
With period at least five, its circular distance to zero
is its absolute value. There is no accidental identification
of a distance-two cell with a parent-box cell.

Thus one parent excludes an exact rectangle of
2^i 3^(4-i) cells of the current 81-cell box. The current
source itself belongs to that excluded rectangle. The exact
numbers of cells left by this exclusion, for types i=1,2,3,4,
are 27,45,57,65, respectively. A genuinely available child
must also avoid all additional pins, so these numbers are
upper bounds for the full recursive history.

## 2. Typed rows and weights

Let j denote the number of nonzero coordinates in the
candidate outgoing step b. With no parent exclusion, the
number of such nonzero offsets is 2^j binom(4,j). To count
the excluded offsets, in a coordinate with a_k!=0 the
allowed choices for failure of (1) are b_k=0 and b_k=-a_k.
For a_k=0 the choices are b_k=0,±1. Mark a nonzero
coordinate by t. The generating polynomial for the
excluded offsets is therefore

    (1+t)^i (1+2t)^(4-i).

The respective coefficient lists for powers t^1..t^4
are (7,18,20,8), (6,13,12,4), (5,9,7,2), (4,6,4,1).
The full counts are (8,24,32,16). Subtract to obtain

    M =
      [1,  6, 12,  8]
      [2, 11, 20, 12]
      [3, 15, 25, 14]
      [4, 18, 28, 15].

The row sums agree with the independent rectangle
calculation above. These are exact counts in the enlarged
parent-only allowable offset set. If further inherited pins
remove some of those cells, the actual numbers are the
corresponding entries minus the counts removed by those
pins. All entries therefore remain bounded by M for
arbitrary truncated free subsets. There is no assumption
that such a free region remains rectangular.

For w=(10,16,20,23)^T, direct integer products give

    Mw=(530,872,1092,1233)^T,
    (Mw)_i/w_i = 53, 109/2, 273/5, 1233/23.

The exact maximum is 273/5 = 54.6 < 55.
The unrestricted initial weighted count is

    (8,24,32,16) dot w = 1472 < 3*10*55.

If the initial pin set is precisely the time band of one
cell thickness, then all offsets with zero temporal
component are additionally pinned. The exact initial
candidate counts in that case are (2,12,24,16), with
weighted sum 1060, though the stated 1472 is a valid
uniform upper bound and the original prefactor is sufficient.

Consequently the induction in GLUE6h (5) is valid for
truncated regions. At each step a child cell has distance
to a fixed far support at least the parent's distance
minus one. For distance at least d>=2, the type-weighted
child term is bounded by
epsilon (Mw)_i/10 times lambda^(d-2) osc(f), which is at
most (w_i/10) lambda^(d-1) osc(f) if 55 epsilon<=lambda.
The initial step is bounded by its weighted sum 1472 and
the same inequality. At distance one the trivial oscillation
bound suffices. The induction is on a lower bound on the
distance, with no requirement that the chosen child actually
move closer to the support. The support remains free because
an invocation at distance at least two only pins its one-step
box, disjoint from that support.

## 3. Finite local pinned-mask template

Translate the current source to c=0 and let
S={-1,0,1}^4 be its local cell box. A prior source center p
has its one-step box intersect S only if circular maximum
distance from zero to p is at most two. Choose the unique
coordinate representatives p in [-2,2]^4. Since each
period is at least five, these representatives are distinct.
For u in {-1,0,1} and p_k in [-2,2], the possible differences
are in [-3,3]. A difference of absolute value two or three
cannot acquire circular distance at most one. Thus the
intersection in the local cell grid is exactly the product

    S intersect B(p) = product_k J(p_k),

where

    J(-2)={-1},       J(-1)={-1,0},
    J(0)={-1,0,1},
    J(1)={0,1},       J(2)={1}.

This explicit family of 5^4 rectangles describes all
possible local intersections, including boxes crossing a
chosen periodic coordinate seam.

There is a sharper restriction for a noninitial source.
Before its parent box was pinned, the current source was
free. It cannot have belonged to the one-step box of any
pre-parent source. Hence any earlier center that contributes
a local intersection, other than the parent, must have
maximum norm exactly two relative to the current source.
There are only

    5^4 - 3^4 = 544

such center offsets. The parent offset p=-a, with maximum
norm one, is mandatory. A safe finite enlarged local mask
family for a child is obtained by taking the union of:

- the rectangle for the mandatory parent center;
- rectangles for any subset of those 544 possible
  pre-parent centers;
- the initially pinned band, if it intersects S.

For the one-cell time band used in GLUE6h (6), the band
contributes either no local sites or one time-cell layer
at offset -1 or +1 for a child. It cannot be the offset-zero
layer, since the child was originally free. For the initial
source in the band the zero layer is of course present.
Any further initially pinned regions, if admitted, may be
represented by arbitrary extra common pinned cells of S.

The enlarged family need not consist only of reachable
histories. The actual sources follow a path of successive
one-step offsets whose nonconsecutive previously centered
boxes cannot contain the later source. These constraints
only reduce the allowed masks. One can safely enumerate
the enlarged union family without testing path reachability.
Even before applying this restriction there are at most
2^80 distinct masks with the central source fixed.

The metric cell geometry is finite at a fixed integer mesh
s. In each axis record the widths (l_k,c_k,r_k) of the
left, central and right intervals. All are integers in
[s,2s-1], hence there are at most s^12 choices for these
twelve entries. In the stated transfer application the
three temporal widths are fixed at s, leaving at most s^9
choices. The actual pin values remain continuous arguments
of the local kernel. This is a finite GEOMETRY template
and does not discretize the group variables.

## 4. Separator distance in lattice anchors

Work in an unwrapped local coordinate chart with central
cell anchors given by the product of intervals

    C = product_k [0,c_k-1],

and the three-cell buffer by

    B = product_k [-l_k,c_k+r_k-1],

where all interval endpoints are integer site anchors.
The actual link variables are the four outgoing positive
links owned by each anchor. A free cell is a cell whose
owned link variables have not been pinned. Let N be all
free cells in B. The other cells, including the central
source, are pinned. The separator Sigma consists of the
free owned links whose anchors lie on the outermost site
layer of B, meaning at least one coordinate is
-l_k or c_k+r_k-1. Let I be the remaining free owned
links of B.

If x is any source anchor and y is any separator anchor,
choose a coordinate k on which y lies on that outer
layer. In the left case x_k-y_k>=l_k>=s. In the right case
y_k-x_k>=r_k>=s. The alternate circular distance in this
axis is also at least s: at least two full cells lie outside
the three-cell buffer, with total width at least 2s, and the
direct separation of anchors inside B is at most the
buffer's width minus one. The alternate arc thus has
length at least 2s+1. In circular maximum anchor distance,

    dist(C, Sigma) >= s.                                   (2)

This applies equally if the changing source links are only
a touched subset of the source cell (for example the part
of its parent's separator that lies in the cell). If some
outer layer sites are pinned, they are absent from Sigma;
deleting such sites preserves (2). If no free layer sites
remain, Sigma is empty and no separator discrepancy can be
charged.

Every anchor of a link in I is at least one lattice step
inside the coordinate extent of B, on all axes. An
elementary plaquette has anchor diameter one in circular
maximum distance. Hence every plaquette meeting I has all
its link anchors in B, even when B crosses a coordinate
seam. In particular no plaquette meets both I and the free
region R outside B. By (2) and s>=2, none meets both C
and Sigma. The buffer has a complete neighbor cell
between C and its outside, so dist(C,R)>=s+1 and no
plaquette meets both. These are anchor statements. A
positive link anchored on the outermost layer can end
at a vertex immediately outside B, but no additional
link variable is created by that endpoint.

An irregular collection of common pinned cells cuts
holes in the free region. Such holes contain no
integrated/free variable and do not allow a direct
plaquette from I to R. The separation statement is
therefore still exact with the original outer anchor
layer as the separator. It is unnecessary to treat
the boundary of each pinned hole as an additional
free separator.

As a check on the conditional factorization, after
integrating I all terms meeting I are accounted for by
the inside kernel K. Any term not meeting I that
depends on x depends only on pinned variables, since
it cannot meet Sigma or R. All terms involving R
thus retain the same exterior reweighting W(y,R)
in both conditionals. When Sigma is fixed, R is
independent of the choice of x and any additional
common fill of I. The arbitrary shape of a fixed
pin hole does not change this factorization.

This establishes the geometry hypotheses required by
the shell recursion exactly. It does not estimate any
physical local kernel's normalized density cross ratio.
The physical benchmark test and running cutoff
trajectory remain open. No hardware claim or computation
was necessary for this audit.
