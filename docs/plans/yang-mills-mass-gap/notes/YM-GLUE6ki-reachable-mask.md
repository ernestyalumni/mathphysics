# YM-GLUE6ki. Exact reachable child masks for the two-site shell test

Independent geometry audit of Astra's GLUE6k 08a000055,
Section 1 and the source/separator locations in Sections 2–3.
The seven-center source sequence is valid. In addition,
a stronger explicit sequence leaves precisely one free cell
in the final buffer. Both constructions obey the actual
increasing pinned-set recursion, including the restriction
that a child's changing links lie on the parent's free
separator. No physical cross ratio is calculated in this note.

## 1. Reachability rule

Use the cell coordinates (t,x,u,v), the one-cell pinned
time band of GLUE6h, and the max-distance-one neighborhood
B(c)=c+{-1,0,1}^4. At each source c, its entire B(c) is pinned
for the next recursive call: the formerly free cells are newly
pinned and all previously pinned cells are kept. A sequence
of source centers c_0,...,c_m is an admissible branch if

- c_0 lies in the initial pinned band;
- c_j for j>=1 lies outside that band;
- consecutive centers have cell maximum distance one;
- every pair of nonconsecutive centers has cell maximum
  distance at least two.

The last two conditions imply c_j belongs to the preceding
B(c_{j-1}) but is free before that box is pinned. It therefore
occurs among the children of that invocation. For a genuine
child there is at least one nonzero coordinate displacement,
so its cell sits on an outer face of its parent's box in
at least one direction. Its owned links on that outermost
site layer are included among the parent's free separator
links. This is true in every step, even if other cells of
the parent box have already been pinned.

All coordinates below may be interpreted on the periodic
torus of at least 32 cells along each axis, each cell of side
s=2 lattice sites. Every displayed displacement is far below
half a period so the relevant maximum distances are their
ordinary integer values. A test in time cell13 is at least
ten cell steps from each source of either sequence and is
outside all boxes pinned so far. Hence the distance stop
in GLUE6h's recursion never prevents these branches.

## 2. Astra's seven-center mask

Set

    C=(0,0,0,0),    P=(-1,0,0,0),
    Q=(1,0,0,0),    Y=(1,-1,0,0).

Place the initial band at cell time2, with all its spatial
cells pinned. Astra's sequence, with u=v=0, is

    c0=( 2,1), c1=( 1,2), c2=(0,2), c3=(-1,2),
    c4=(-2,1), c5=(-1,0)=P, c6=(0,0)=C.

All consecutive maximum distances are one. For each
j=2,...,6 the minimum distance from c_j to c_0,...,c_{j-2}
is exactly two. This follows directly from the displayed
pairs: each two-step difference has a coordinate of size two,
and the earlier horizontal and vertical portions separate
every more distant pair. Explicitly the only earlier pairs
with time difference below two can be tested by their x
coordinate, which differs by at least two when the centers
are nonconsecutive. Only c0 lies in the pinned band. Thus
the sequence is admissible in the sense of Section 1.

The cell Q is in B(c0) because the time and x displacements
are (-1,-1). In contrast, the distances from Y to c0,...,c5
are respectively

    2, 3, 3, 3, 3, 2.

Y also lies outside the initial band. It is therefore free
in the terminal buffer B(C), even though Q is already pinned.
The parent P pins the entire t=-1 and t=0 planes of cells in
B(C). In particular C is free before that parent pins it.
This verifies the exact mask properties used in GLUE6k.
Other free cells in the t=1 plane are allowed in this simpler
construction.

## 3. A stronger singleton-free-mask construction

The original geometry question is stronger than the GLUE6k
proof needs: can the final free subset of the entire 3^4
current-cell buffer be exactly {Y}? The answer is yes.

Keep C,P,Q,Y as in Section 2, but place the initial pinned
band at time cell3. Use the following 22-center sequence.
Each row after the first is a source child.

| Index | t | x | u | v |
|---:|---:|---:|---:|---:|
| 0 | 3 | 1 | -1 | 0 |
| 1 | 2 | 1 | 0 | 0 |
| 2 | 2 | 1 | 1 | 0 |
| 3 | 2 | 0 | 2 | 0 |
| 4 | 2 | -1 | 2 | 0 |
| 5 | 2 | -2 | 2 | 1 |
| 6 | 2 | -2 | 1 | 2 |
| 7 | 2 | -1 | 0 | 2 |
| 8 | 2 | -1 | -1 | 2 |
| 9 | 2 | -1 | -2 | 1 |
| 10 | 2 | -1 | -2 | 0 |
| 11 | 2 | -1 | -2 | -1 |
| 12 | 2 | -1 | -1 | -2 |
| 13 | 2 | -1 | 0 | -2 |
| 14 | 1 | -1 | 1 | -2 |
| 15 | 0 | -1 | 1 | -3 |
| 16 | -1 | -1 | 1 | -3 |
| 17 | -2 | 0 | 1 | -2 |
| 18 | -3 | 0 | 0 | -1 |
| 19 | -2 | 0 | 0 | 0 |
| 20 | -1 | 0 | 0 | 0 |
| 21 | 0 | 0 | 0 | 0 |

Only row0 meets the initial band. Every consecutive pair
has maximum distance one. For verification of all
nonconsecutive distances, pairs with time separation
at least two are immediate. The remaining checks are:

- Row0 versus rows2–3 has u displacement at least two,
  and row0 versus rows4–13 has x displacement at least two.
- Within the time2 portion, rows1–2 are separated from
  rows4–13 by x displacement at least two. Row1 versus
  row3 has u displacement two. Row3 is separated from
  rows5–6 by x displacement two and from rows7–13 by
  u displacement at least two. Row4 versus row6 has v
  displacement two and versus rows7–13 has u displacement
  at least two. Row5 versus rows7–13 has u displacement
  at least two. Row6 versus rows8–11 has u displacement
  at least two and versus rows12–13 v displacement four.
  Row7 versus rows9–11 has u displacement two and versus
  rows12–13 v displacement four. Row8 versus rows10–13
  has v displacement at least two. Row9 versus rows11–13
  has v displacement at least two; row10 versus rows12–13
  has v displacement two, and row11 versus row13 has u
  displacement two.
- Row14 is separated from rows1–2 by x displacement two,
  rows3–10 by v displacement at least two, and rows11–12
  by u displacement at least two. It is separated from
  row21 by v displacement two.
- Among rows15–21, any nonconsecutive pair with time
  displacement less than two is separated in v: row15
  versus rows20–21, row16 versus rows19–21, and row17
  versus rows19–20.

These exhaust the nonconsecutive pairs. Each later center
is therefore free until its parent pins it, as required.

Y remains free: row0 has time separation two from Y;
rows1–13 lie on the outer rim of the transverse cube
[-2,0] x [-1,1]^2 about Y's transverse coordinates,
strictly outside that cube in at least one coordinate;
rows14–15 have v displacement at least two from Y;
and rows16–20 have time displacement at least two from Y.
Thus no earlier box hits Y. (The center C in row21 is
not yet updated when its free buffer is formed.)

The following five earlier centers cover the entire
t=1 face of B(C) except Y:

    (2, 1, 0, 0)       row1
    (2,-1, 2, 0)       row4
    (2,-1, 0, 2)       row7
    (2,-1,-2, 0)       row10
    (2,-1, 0,-2)       row13.

Indeed the first box covers all t=1 cells with x=0,1.
For x=-1 the second and fourth boxes cover u=±1;
the third and fifth cover v=±1. The lone uncovered
cell on that face is x=-1,u=v=0, namely Y.
The parent in row20 covers the t=-1,0 planes.
All 81 cells of the terminal B(C) are therefore pinned
except Y, and the final free set is exactly N={Y}.
This is an explicit reachable mask, not only an allowable
union of local prior-box rectangles.

## 4. Source and shell link membership at s=2

In physical lattice anchor coordinates, a coarse cell
index j owns the outgoing links at anchors 2j+{0,1}^4.
Hence the current buffer B(C) occupies [-2,3]^4 in anchor
coordinates. The source C owns [0,1]^4. The parent's box
B(P) occupies time-anchor interval [-4,1] and spatial
anchor intervals [-2,3].

In Astra's notation h=(2,-1,1,1), and its source changed
link is

    D = U_t(b),   b=h-e_t+e_x=(1,0,1,1).

The anchor b belongs to C and lies on the upper time
layer of B(P). Since C was free before its parent step,
D belongs to the parent's FREE separator, not to the
integrated links of its parent. Its endpoint at time2
does not change ownership: anchor convention assigns
it to C. The endpoint lies in Q. Thus the actual
source alternatives used in GLUE6k are available even
under the more restrictive inherited-separator changes.

For the current buffer, h belongs to Y and all coordinates
lie strictly between the outer extremes -2 and 3, so
the links X=U_x(h), T=U_t(h) are hidden integrated links.
The anchor of S=U_t(h-e_x) is (2,-2,1,1), on the
outer x layer. The anchor of V=U_x(h+e_t) is (3,-1,1,1),
on the outer time layer. All four L_{k,+}, L_{k,-}
with k=u,v have anchor h+e_t or h+e_t-e_k, respectively.
Those anchors have time3, x=-1, and u,v in {0,1}, so
all six variable separator links S,V,L belong to free Y
and lie on the current outermost anchor separator.

The following plaquette-incidence checks use only geometry
and apply to either mask, even if other cells are free:

- Every plaquette through D has its time1 anchors in the
  parent's pinned t=0 coarse plane. Its time2 spatial
  partner anchor is b+e_t or b+e_t-e_k for k=x,u,v.
  These belong to pinned Q except k=x in the negative
  direction, where the anchor is h in Y. Thus only that
  xt square at h-e_t can touch a current hidden link.
- A spatial link anchored at time3 can have current
  hidden anchors in only its single backward-time square.
  All its other plaquettes have time anchors at least
  three, so they do not meet I. This gives the sole
  backwards time square for V and each L.
- S is anchored on the x=-2 outermost layer; its only
  possible square touching an interior x anchor is its
  forward-x square. That square has T at h. The other
  links in the square are anchored on the current shell.
- The six squares through T are precisely the two each
  in the tx,tu,tv coordinate planes. The forward-x one
  shares V, the backward-x one shares S, and the remaining
  four share the four L anchors specified above. This
  verifies the complete geometrical incidence inventory,
  regardless of the values or pin status of the other
  participating links.

These checks substantiate the geometric premises of
Astra's physical-kernel argument. This paper audits no
SU(2) integral or normalized density ratio. Both the
weaker mask actually used by Astra and the stronger
isolated mask satisfy the source restriction of the
GLUE6h recursion. No device claim or numerical search
was used.
