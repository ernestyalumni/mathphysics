# YM-GLUE6li. Independent corner sign and plaquette-incidence audit

Paper audit of Astra's GLUE6l 614d69032, Sections 1–3.
The common center signs are simultaneously feasible. Each
of the four proposed flipped pins changes exactly one
plaquette in the full active action. The five shell link
incidences, cancellation of the marked one-link terms,
and the remaining local change of frame are valid.
This is a geometry and sign audit; the numerical lower bound
on the normalized shell odds is outside its scope.

## 1. Source path with earlier siblings

The GLUE6j variance recursion reveals the parent source
and earlier siblings only, leaving the next child free.
It is different from the full-parent-box pin update of
GLUE6h. In cell coordinates set C=0, Q=t, Y=t-x and
initial band time1, with Q penultimate and Y last in
the deterministic band order. In the increment of Q,
the pinned band contains all its cells except Q,Y.
Choose x as the first free child of Q, then -t as the
first free child of x, and C as the last free child
of -t. Consecutive maximum distances are one. At the
first two choices only the current source is newly pinned,
since there are no earlier children. The last choice
pins all remaining cells of B(-t) except its chosen
child C. This pins the entire time -1 and time 0 planes
of B(C), apart from C itself. The time 1 plane is already
pinned except Y, with Q newly pinned at the first step.
Thus C remains free and the exact free neighbor set at
C is N={Y}. The construction works on a torus with
at least 24 cells per axis, where a test at time cell9
is sufficiently far for all these recursion calls.

In site coordinates the free link anchors comprise

    C_A = {0,1}^4,
    H = {(2,-1,u,v) : u,v in {0,1}}.

C owns all 64 links at its 16 sites. Y is the two-by-two-
by-two-by-two diagonal cell with anchors
t=2,3, x=-2,-1, u,v=0,1. Its free outermost shell is the
48 links at anchors with t=3 or x=-2; the remaining
16 hidden links are the four outgoing links at H.
The active action in GLUE6l (3) therefore contains exactly
the plaquettes touching links owned at C_A union H.

For a full independent incidence inventory, fix distinct
directions i,j and put A=C_A union H. The base anchors
of all active ij plaquettes are exactly

    A union (A-e_i) union (A-e_j).                           (1)

Each C_A-touch set contributes 32 bases (16 ordinary
bases and two disjoint 8-site negative faces).
Each H-touch set contributes 12 bases for tx, 10 for each
of tu,tv,xu,xv, and 8 for uv. The only overlap of the
C_A and H touch sets is the four tx plaquettes based at
(1,-1,u,v), u,v=0,1. Indeed a C anchor and an H anchor
on the same square must differ in both t and x, so the
plane must be tx. Hence the full number of distinct
nonconstant active-action plaquettes is

    6*32 + (12+4*10+8) - 4 = 248.                           (2)

Formula (1) accommodates any plaquette crossing the
boundary of the three-cell anchor box. In the present
geometry all such bases and link anchors are within
that box. The lattice interpretation uses outgoing link
ownership, so a positive link's far endpoint is not
an additional free variable.

## 2. Exact GF(2) sign system

Use h=(2,-1,0,0), b=(1,0,0,0), and the marked links

    D=U_t(b), X=U_x(h), T=U_t(h),
    R_u=U_u(h), R_v=U_v(h).

For a center sign on a common pin e write U_e=(-1)^s_e,
s_e in F_2. Its contribution to a plaquette scalar is the
sum mod2 of the bits on the pinned edges of the plaquette;
inversion has the same center sign. Choose all pins
identity except the four proposed in GLUE6l (2):

    e1=U_x(h-v), e2=U_t(b-v),
    e3=U_u(h-v), e4=U_v(h-u).

Their anchors are all in the pinned cells of the reachable
mask. In cell coordinates h-v belongs to (1,-1,0,-1),
h-u to (1,-1,-1,0), and b-v to (0,0,0,-1).
They are distinct links and none is owned by the free
source C or free hidden/shell cell Y.

There is a particularly simple incidence certificate for
the entire active action. A link anchored at v=-1 whose
direction is not v can belong to an active plaquette
only in the positive-v plane: the free anchor sets
C_A and H have v=0,1. For any other transverse plane
all anchors remain at v=-1; the negative-v square
has anchors at v=-2,-1. The same argument applies
to u=-1. Consequently each of the above four pinned
links appears in exactly ONE active plaquette, as follows.

| Pinned link | Active plaquette base and plane | Target free link |
|---|---|---|
| e1 | h-v, xv | X |
| e2 | b-v, tv | D |
| e3 | h-v, uv | R_u |
| e4 | h-u, uv | R_v |

The first and third rows have the same anchor but
different planes. The four active plaquettes are distinct.
For the displayed row order and column order e1,e2,e3,e4,
the incidence matrix over F_2 is exactly the identity.
To require each of those four terms negative and every
other active term's center sign unchanged, set
(s_e1,s_e2,s_e3,s_e4)=(1,1,1,1), all other pinned bits
zero. Every other active plaquette has zero incidence
on these columns by the unique-positive-normal argument.

This certifies feasibility over a common pin configuration,
not a collection of independent staple assignments. It
also excludes unintended sign changes anywhere in the
full 248-term active action, including terms touching
the free source rather than I. If another link variable
is on one of the listed plaquettes, its actual orientation
is retained; only the overall center coefficient changes.

## 3. Shell incidence and signed accounting

The five variable separator links are

    V=U_x(h+t), W_k=U_k(h+t), J_k=U_k(h-x), k=u,v.

The first three anchors have t=3 and x=-1. Every plaquette
through one of those links can meet an active anchor only
in its negative-t plane, because the greatest active time
anchor is 2. Conversely that backward-time square does
contain a hidden link at h. Thus each V,W_u,W_v occurs
exactly once among the active terms in (1). The last two
anchor coordinates have x=-2 and t=2; a square through
one of them can meet the active anchor set only in its
positive-x plane, which contains R_k at h. This likewise
gives exactly one active square for each J_u,J_v.

The four W/J squares are distinct, and none is the V
square. Their Haar integrations can therefore be performed
one at a time conditional on the other variables.
Each integrand contains the selected Haar variable in a
single plaquette factor, multiplied on either side by
unit quaternions (with possible inversion). Haar invariance
makes the integral independent of those other links.
No unweighted source factor is removed in this step.

For the pure terms through one marked link, all other
factors are fixed pins or fixed separator identities.
A positive sign means the term is Re of that link
and a negative sign minus its Re. From the exact
incidence matrix in Section 2, the six-square inventories
are:

| Target | Canceling pure pair | Other remaining squares |
|---|---|---|
| D | negative u (+), negative v (-) | negative x contains X; positive x,u,v retained |
| X | negative u (+), negative v (-) | negative t contains D; positive t contains T,V; positive u,v retained |
| T | none; negative x,u,v all (+) | positive x contains X,V; positive u,v removed by W |
| R_u | negative t (+), negative v (-) | negative x and positive t removed by J_u,W_u; positive x,v retained |
| R_v | negative t (+), negative u (-) | negative x and positive t removed by J_v,W_v; positive x,u retained |

The negative v square through T contains U_v(h-v),
U_t(h-v), U_v(h-v+t), all identity. Neither U_x(h-v)
nor U_u(h-v) is one of its edges. Similarly the negative
u square through T has U_u(h-u), U_t(h-u), U_u(h-u+t),
all identity; U_v(h-u) is a different link. The negative
x square through T uses only the fixed separator
identities U_x(h-x), U_t(h-x), U_x(h-x+t).
Thus the three aligned T coefficients really are all
+1 after the four common flips. The source D negative-u
and negative-v squares are included in its ACTUAL
source action, since the source is free, and cancel
as written. The three positive spatial squares through
D are retained without any assertion about the values
of their free partners.

The two shared marked plaquettes have the stated
geometric orientation, using
U_i(a) U_j(a+i) U_i(a+j)^(-1) U_j(a)^(-1):

- At h-t in the tx plane the two other edges are
  identity, giving scalar part Re(D X^(-1)).
- At h in the xt plane, U_t(h+x)=1 and the remaining
  edges give scalar part Re(X V^(-1) T^(-1))
  = Re(V (T^(-1)X)^(-1)) by inverse and cyclic scalar
  invariance of unit quaternions.

This is independent of a choice of vector-component
quaternion multiplication convention once the same
group convention is used for every factor.

## 4. Remaining local left action

After those four Haar integrations and the four pure-pair
cancellations, apart from the explicitly retained
D-X and X-T-V terms and the three T fields, precisely
three spatial plaquettes involve X,R_u,R_v. They are
the positive xu, xv and uv squares based at h.

For example the xu square reads X A B^(-1) R_u^(-1),
where A,B are links not owned by h. Put R_u=X R'_u,
and similarly R_v=X R'_v. The scalar becomes
Re(X A B^(-1) (R'_u)^(-1) X^(-1)), independent of X.
The xv square is identical in structure. The uv square
R_u A' (B')^(-1) R_v^(-1) becomes
X R'_u A' (B')^(-1) (R'_v)^(-1) X^(-1), again with
X absent from the scalar. Haar conditional on X gives
unit Jacobian for this change of the two remaining
variables. No other link or common pin is changed, and
the three positive source plaquettes through D remain.

This establishes the exact sign and incidence premises
of GLUE6l (4), including the common-pin feasibility and
local change of variables. It does not evaluate the
normalized shell odds or its lower numerical bound.
No Wilson sampling, combinatorial program, or hardware
claim was used.
