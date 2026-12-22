# YM-N41C0v — Finite union of coupled signed corner certificates

**Status.** Prospective paper fallback extending C0u (23208920b).
It retains the same six raw finite-cap moments and common physical
rotation. No new moment, ratio sign, full-graph estimate, or
continuum estimate has been obtained. The option set below is fixed
before inspecting the all-ancestor cap-two physical input.

## 1. Pointwise choice of weights

Use the nonnegative normalized ANOVA energies of N41 (16), writing

    ell = e^0 + w^0 + gamma(e^perp + w^perp),   gamma=3/5.

As in C0u, the common-rotation terms satisfy
B <= sqrt(b_A b_B), J <= sqrt(j_A j_B), where
b=e^0+gamma e^perp and j=w^0+gamma w^perp.
Hence

    (B+J)^2 <= ell_A ell_B <= (ell_A^2+ell_B^2)/2.       (1)

Assume a uniform bound u<=U_*<1. For each positive rational lambda,
define

    A_lambda = 2(1+lambda),
    B_lambda = 2(1+1/lambda) U_*,
    a_lambda = (A_lambda e^0+B_lambda w^0)/2.

Young's inequality applied to the A-only contribution of (16)
gives

    (sqrt(e_A^0)+sqrt(u_B w_A^0))^2 <= a_lambda(A).      (2)

This holds for every lambda>0 and regardless of the B ancestor,
because u_B<=U_*. For each positive rational L and lambda,
define

    S_(L,lambda) = 2a_lambda + L ell.                   (3)

Let G be any fixed finite nonempty set of pairs (L,lambda).
Suppose that for every individual ancestor x there exists a pair
(L_x,lambda_x) in G such that

    ell(x) <= L_x,    S_(L_x,lambda_x)(x) < T_* .        (4)

The option need not be the same at different ancestors. For the
two actual corners A and B, apply (2) with their respective
lambda values. Apply (1) and ell_C^2<=L_C ell_C separately
for C=A,B. The numerator of N41 (16) is at most

    a_(lambda_A)(A) + a_(lambda_B)(B)
       +(L_A ell_A+L_B ell_B)/2
    = [S_(L_A,lambda_A)(A)+S_(L_B,lambda_B)(B)]/2.

The denominator is bounded below by (1-U_*)^2. Thus a uniform
strict bound in (4) implies

    e_joint < T_* / (1-U_*)^2.                           (5)

In particular U_*=.075 and T_*=(5/24)(1-.075)^2=1369/7680
give e_joint<5/24 and the N38k true-return comparison with
q=1/2. The argument uses neither a global common L nor a global
common lambda, and remains valid for unequal ancestors or their
relative gauge rotation.

## 2. Directed finite-cap budgets

Let c=.56 be the uniform full mean lower bound in C0s and
m=.000424,h=.002078 the strict cap-two mean and L2 norm error
upper bounds. Set d=1+m/c. These symbols denote the actual
exact rational allowances, with C0r/C0s providing the separate
physical proof.

The orthogonal normalized energies (e^0,e^perp,w^0,w^perp)
in S_(L,lambda) have weights respectively

    A_lambda+L, gamma L, B_lambda+L, gamma L .          (6)

They are nonnegative. The unnormalized operator taking H to the
weighted four-component vector has norm at most sqrt(W), with

    W = max(A_lambda+L, B_lambda+L, gamma L).

Therefore the C0s argument gives, using exact finite ratios
and the original central laws,

    sqrt(u) <= d sqrt(u_K) + m/c,
    sqrt(ell) <= d sqrt(ell_K) + h/c,
    sqrt(S_(L,lambda)) <= d sqrt(S_(L,lambda),K)
                                      + sqrt(W) h/c.   (7)

For each grid option choose positive rational finite upper
thresholds u_f (common to all options), ell_f(L), and
s_f(L,lambda). For a fully rational certificate choose rational
upper square-root values t_u,t_ell,t_s,r_W satisfying

    t_u^2>=u_f, t_ell^2>=ell_f, t_s^2>=s_f, r_W^2>=W,
    (d t_u+m/c)^2 <= U_*,
    (d t_ell+h/c)^2 <= L,
    (d t_s+r_W h/c)^2 < T_* .                           (8)

All root bounds and root ceilings must be nonnegative. Each
comparison is rational and checked before applying that option.
One may set the finite thresholds to exact rational squares
of the chosen t values. For any option with too large a tail
allowance, omit it from the prospective grid. The strict last
inequality gives one positive gap below T_* per valid finite
option. Because the grid is finite, the least of those positive
gaps is uniform across every choice made in the cover.

This estimate applies to each finite ratio at each ancestor,
with its own option. It requires only the same C0s norms and
mean error, with no new mixed moment bound.

## 3. Signed raw tests using the same degree

Write the exact finite moments as (M,Z,U,V,U0,V0). Here the
raw U is distinct from the constant U_*. The raw ANOVA
identities give

    ell_K = [gamma V+(1-gamma)V0-Z]/M^2,

    S_(L,lambda),K =
        [(A_lambda-B_lambda)U0
         +(B_lambda+(1-gamma)L)V0
         +gamma L V -(B_lambda+L) Z]/M^2
          + B_lambda - A_lambda.                       (9)

Indeed e^0=U0/M^2-1, w^0=(V0-U0-Z)/M^2+1 and
e^perp+w^perp=(V-V0)/M^2; substituting in (3) yields (9).
The three lower tests for u_f, ell_f and s_f consequently have
un-rounded expressions

    (1+u_f) M^2 - Z,

    ell_f M^2 + Z - gamma V - (1-gamma)V0,

    C M^2 + (B_lambda+L) Z - (A_lambda-B_lambda)U0
      - [B_lambda+(1-gamma)L] V0 - gamma L V,

    C = s_f+A_lambda-B_lambda.                         (10)

Assume that the six rounded raw values each differ from the
corresponding exact finite moment by at most epsilon=2e-14,
using D1 separately. Write M_- = rounded M - epsilon
and M_+ = rounded M + epsilon. C0s gives M_->0.

For the first two directed lower tests, use M_- squared and
subtract respectively epsilon and 2epsilon from the corresponding
rounded linear raw terms in (10). For the third, the coefficient
C can be negative. Use M_- squared when C>=0 and M_+ squared
when C<0. Subtract the exact total absolute raw coefficient charge

    epsilon [ |A_lambda-B_lambda| + 2 B_lambda + 2 L ] . (11)

For each companion upper use the opposite mean square endpoint
and add the corresponding absolute raw error charge. This follows
from monotonicity of the square on the positive interval and
the triangle inequality for the rounded linear terms. A uniform
lower test is sufficient for the exact finite ratio. A negative
companion upper is a true failure of that option at its witness
ancestor, not a failure of the entire finite union.

Each expression uses only M^2 and a linear combination of the
same five second moments. At rim cap K=2 the separate quaternion
degree remains at most 4, and the cleared product-simplex degree
is at most 8 in each group. No higher-degree polynomial square
or additional contraction is needed.

## 4. Complete union of covers

One global u lower certificate suffices. For each leaf of a
common finite partition of every stereographic chart, record a
single option (L,lambda) and prove nonnegativity of *both* of
its directed lower polynomials for ell_f and s_f throughout
that leaf. Their thresholds must satisfy (8). Options may repeat
across leaves, may differ between neighboring leaves, and may
differ on different charts. A point on a shared leaf boundary
belongs to at least one of the covering closed simplices. The
proof of (4) needs only one successful option at that point.

In a Bernstein implementation every accepted leaf contains two
complete control arrays for the same option and the same leaf
vertices. Independent replay verifies both arrays by direct
affine substitution of the original signed power polynomials.
It cannot combine one ell sign from one option with the S sign
from another because the allowed L for the latter would then
be unproved. Every initial root and both children of every
subdivision must occur. A single failed option at a witness
does not exclude coverage by some other option. To prove a
genuine union failure at one rational point from companion
uppers, establish that each option has a strictly negative
upper in at least one of its two tests at that same point
(or the separate uniform u test fails). A resource limit with
unresolved leaves supplies no verdict.

With a strict lower margin for at least one option at every
point in the compact chart, continuity provides a neighborhood
where both inequalities for that option still have positive
margin. A sufficiently fine partition fits in these neighborhoods:
for fixed degree the direct affine control coefficients converge
uniformly to the constant term as leaf diameter tends to zero,
by affine monomial expansion and the bounded falling-factorial
matrix. This gives a route to terminating certificates under
that additional strict margin, provided the subdivision schedule
actually refines the mesh. It does not assert such a physical
margin.

Example prospective grid for a subsequent explicitly registered
fallback is the Cartesian product of

    L in {.08,.10,.12,.15,.18,.20,.22,.23,.25,.30,.35},
    lambda in {1/10,1/8,1/6,1/5,1/4,1/3,1/2,3/4,1,3/2,2}.

The common u_f=.074 and its C0u propagation are already fixed.
For the other tests any later executable design must fix the
rational ceilings and thresholds by (8), with the proof of
those inequalities, before physical option evaluation. No
execution or candidate selection from physical data is
registered here.

## 5. Symbolic controls

First recover C0u exactly. U_*=.075, L=.25, lambda=1/4 give
A_lambda=2.5, B_lambda=.75, W=2.75 and the weights
(2.75,.15,1,.15). Equation (9) then reads
S=(1.75 U0+.85 V0+.15 V-Z)/M^2-1.75.
Equation (11) gives 3.75epsilon. The C0u finite thresholds
(.074,.245,.171) and rational root ceilings
(.272030,.494975,.413522,1.659) are a special case of (8).
This provides an exact normalization and signed-charge control.

A separate algebra example shows why the union can be genuinely
stronger than a single option, without asserting that the
following ANOVA energies arise from the physical kernel.
Take two nonnegative full-energy corners with all nontrivial
color energies zero, e^0=.07,w^0=0 at the first and
e^0=0,w^0=.22 at the second. Each has u<=.075. Then ell is
respectively .07 and .22. Any common L must be at least .22.
At the first corner, S >= .07(2(1+lambda)+.22).
Already at lambda=1/6 this exceeds 1369/7680, since
.07(2(7/6)+.22)=.178733... >1369/7680. Consequently
a common lambda would have to be below 1/6. At the second,
S >= .22[.15(1+1/lambda)+.22], which for lambda<1/6
exceeds .22(1.05+.22)=.2794 >1369/7680. Thus no one
common pair can succeed on these two abstract corners.

Allow separate options. For the first choose L=.08,
lambda=1/10, giving S=.07(2.2+.08)=.1596.
For the second choose L=.23, lambda=1/2, giving
S=.22(.45+.23)=.1496. Both satisfy (4) with strict
margin. This checks the pointwise selection logic and
illustrates its potential, without making a finite-cutoff
rounding or physical sign claim about this synthetic pair.

The fixed-graph isotropic comparison remains conditional
on the actual cap-two signs, verified physical input and
separate C0s assumptions. Spatial gluing and running-scale
bounds remain open.
