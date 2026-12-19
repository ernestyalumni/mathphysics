# YM-CMV6. Averaged posterior variance via overlapping bisection

## Proposed result

An averaged conditional total-variation estimate for the two
complementary coordinate regions of overlapping posterior block splits
implies a weak physical-size posterior cube variance inequality.
An exact translated-leaf count makes the coefficient of the
conditional variance sum independent of the fine mesh and the
fitting torus volume. The defect has an explicit physical-period
cost. This is a possible sufficient criterion for the posterior
variance premise in CMV2, including its shift-averaged application.

The actual estimate of conditional TV needed here is not proved by
LEM8z or its outward extension alone. It must hold under actual
exterior fine and possibly tag pins at the lateral boundaries
of the overlapping regions. The ordinary local native reset
and convex comparison are relevant but do not establish that
condition by themselves. Paper candidate pending independent
review. No numerical measurement or Lean execution.

## 1. Exact two-block variance inequality with an oscillation defect

Let \(Z\) be a finite product hidden coordinate field, possibly
including discrete tags as well as continuous links. Let \(Y\)
be the observed field. Their joint probability law can be arbitrary
with regular conditional distributions on the coordinates used.
For any region \(R\) in the hidden coordinate cells, write
\[
     V_R(f)=\mathbb E\mathrm{Var}(f\mid Y,Z_{R^c})
\]
for a bounded real test \(f\). Its oscillation \(o_R(f)\)
is the supremum of changes under any two hidden configurations
agreeing on \(R^c\); a uniform upper bound on that oscillation
suffices. With observations fixed, the allowed full configuration
space may be larger than the actual conditional support.
The formula uses the actual posterior conditional variances.

Cover \(R\) by two overlapping regions \(U,V\subset R\)
with \(U\cup V=R\). Write
\[
       H=(Y,Z_{R^c}),\quad A=Z_{R\setminus U},\quad
       B=Z_{R\setminus V}.
\]
The complementary coordinate sets of \(A\) and \(B\) are
disjoint, separated by the overlap \(U\cap V\). Define
\[
 \eta_R(H)=\mathbb E_{A\mid H}
      \left\|\operatorname{law}(B\mid H,A)
                    -\operatorname{law}(B\mid H)\right\|_{\rm TV},
 \qquad                 \bar\eta_R=\mathbb E_H\eta_R(H),         \tag{1}
\]
in event-total-variation convention. Only the averaged
condition \(\bar\eta_R\) is required.

At each fixed exterior \(H\) use its conditional Hilbert
space and two orthogonal projections \(P=\mathbb E[\cdot\mid H,A]\)
and \(Q=\mathbb E[\cdot\mid H,B]\). Center \(f\) conditionally,
so its conditional mean is zero. The nonnegativity of
\(\|f-Pf-Qf\|_{2,H}^2\) gives
\[
 \mathrm{Var}(f\mid H)\le
     \|f-Pf\|_{2,H}^2+\|f-Qf\|_{2,H}^2+
                              2\langle Pf,Qf\rangle_H .
\]
The absolute conditional range of the centered \(Pf\) is
bounded by \(o_R(f)\), and the total range of \(Qf\)
is no larger than that same number. Because \(Qf\) is a
function of \(B\) at fixed \(H\),
\[
 |\langle Pf,Qf\rangle_H|
    =|\mathbb E_{A\mid H}[Pf\,
                  \mathbb E[Qf\mid H,A]]|
    \le o_R(f)^2\,\eta_R(H).
\]
Here the conditional expectation of \(Qf\) given \(H\) is
zero, and total variation bounds its changed expectation
by its range times the TV distance in (1).
All statements also hold when the projections preserve
only almost-everywhere versions. Averaging over \(H\) proves
the exact two-block weak inequality
\[
             V_R(f)\le V_U(f)+V_V(f)+
                                      2\bar\eta_R o_R(f)^2.      \tag{2}
\]
Indeed the two conditional variances on the right condition
on \(H\) plus the respective complement; these sigma fields
are exactly \(Y\) together with \(Z_{U^c}\) or \(Z_{V^c}\).
In particular the variance terms are the actual single block
resampling forms. There is no need to establish a uniform
pointwise TV bound or a strong mixing estimate in arbitrary
exteriors. Pins on shared exterior fields are sampled from
the actual augmented posterior joint law in \(\bar\eta_R\).
The inequality requires their effects to have been included
when estimating that average.

## 2. Deterministic bisection and normalized leaf count in four dimensions

Take a four-dimensional periodic cell lattice of side \(m\)
and an integer target cube side \(u\) with \(32\le u\le m\).
Set \(h=\lfloor u/32\rfloor\ge1\). Construct a binary
tree of overlapping product regions as follows. Initially
the region is the whole torus. Whenever a side of a current
region exceeds \(u\), split it in that coordinate.
For a full periodic coordinate circle, take the two
half intervals and expand them by \(h\) at both cut
points. For a proper cyclic coordinate interval, split
into its two half intervals and expand each by \(h\)
toward the middle. Leave all other coordinate intervals
unchanged. The children cover the parent; their two
exclusive sides are separated by the overlapping band,
including both bands in a full-circle split.
All regions are products of cyclic intervals, with
an arbitrary fixed deterministic splitting order.

For a side length \(s>u\), the greater child length is
at most
\[
               s/2+2h+1 .
\]
Since \(u\ge32\), \(2h+1\le u/8\). After \(d\) splits along
a given coordinate on any branch, that length is at most
\(m/2^d+u/4\). For
\(d_*=\lceil\log_2(2m/u)\rceil\), this is at most
\(3u/4\), and that coordinate must have ceased splitting.
There are at most \(4d_*\) splits along any branch.
Hence the number of leaves \(N_{\rm leaf}\) and number
of internal nodes \(N_{\rm int}\) satisfy
\[
    N_{\rm leaf}\le2^{4d_*}\le(4m/u)^4,\qquad
    N_{\rm int}=N_{\rm leaf}-1.                                  \tag{3}
\]
Every leaf has every side length at most \(u\), so is
contained in some \(u\)-cube with a specified cyclic base.
The complement separation of internal nodes is physically
comparable to \(h\) along the split direction; for proper
intervals the other directions include their ordinary
conditioned exterior, as in (1).

Assume that for the split at every internal node of every
translate of this tree the averaged TV condition
\[
                           \bar\eta_R\le\delta                   \tag{4}
\]
holds with a common nonnegative \(\delta\). The hypothesis
could be weakened to an averaged bound over these translated
nodes since only their summed contribution is used.
Iterating (2) on the finite tree yields
\[
 \mathbb E\mathrm{Var}(f\mid Y)
 \le \sum_{S\ {\rm leaf}} V_S(f)
            +2\delta\sum_{R\ {\rm internal}}o_R(f)^2 .
\]
A leaf conditional variance is at most the variance with
the exterior of its containing \(u\)-cube pinned, by
monotonicity of integrated conditional variance. Average this
inequality over all \(m^4\) translations \(z\). If \(x_S\)
is the chosen containing-cube base of leaf \(S\), the
map \(z\mapsto x_S+z\) runs through all cube bases exactly
once. With the normalized augmented block form
\(\mathcal E_{u,\mathrm{aug}}(f)=u^{-4}\sum_x V_{V_x}(f)\)
the exact averaged leaf count is
\[
 \frac1{m^4}\sum_z \sum_{S\ {\rm leaf}} V_{S+z}(f)
       \le N_{\rm leaf}(u/m)^4\,\mathcal E_{u,\mathrm{aug}}(f)
       \le256\,\mathcal E_{u,\mathrm{aug}}(f).                   \tag{5}
\]
This needs neither a disjoint leaf partition nor a bound on
site overlap of the leaves. Translating the entire deterministic
tree produces the exact normalization. It also does not
need the individual posterior at fixed observed \(Y\) to
be translation invariant.

To control the remaining oscillation term, let \(M=\lceil m/u\rceil\)
and \(O_f\) be the total range of \(f\).
Cover the whole torus by \(M^4\) translated \(u\)-cubes,
assigning any overlaps to distinct coordinate pieces.
Coordinate telescoping and Cauchy–Schwarz, then averaging
all translations of this cover, give (as in CMV5)
\[
         O_f^2\le M^8(u/m)^4\mathcal J_{u,\mathrm{aug}}(f)
                        \le16 M^4\mathcal J_{u,\mathrm{aug}}(f),
 \qquad \mathcal J_{u,\mathrm{aug}}(f)
                         =u^{-4}\sum_x o_{V_x}(f)^2 .
\]
Every \(o_R(f)\le O_f\). Combine with (3)–(5) to obtain
\[
 \boxed{\quad
    \mathbb E\mathrm{Var}(f\mid Y)
       \le 256\,\mathcal E_{u,\mathrm{aug}}(f)
                  +8192\,\delta(m/u)^4
                                \lceil m/u\rceil^4
                                         \mathcal J_{u,\mathrm{aug}}(f).
 \quad}                                                         \tag{6}
\]
Thus one may take a posterior block constant \(1/256\)
with corresponding weak coefficient
\(32\,\delta(m/u)^4\lceil m/u\rceil^4\)
when the variance form is written with energy coefficient one.
These constants are conservative.
If \(u a_k\) is bounded below by a positive physical length
and \(m a_k\) is a fixed issued physical period, the defect's
geometric coefficient is bounded at that inner return.
Hence \(\delta\) tending to zero for each fixed issued period,
or decaying sufficiently rapidly against the eighth power of
physical period in the outer return, gives a vanishing returned
defect. One cannot discard that coefficient from a bound only on
the iterated outer limit of \(\delta\).

## 3. Comparing the augmented posterior energy to fine cubes

In an ordinary Wilson one-step observation, take the actual
root-tree-gauge active variables and unobserved site and bond
tags grouped by their coarse base cells (LEM8y and LEM8zr).
The observable is an original gauge-invariant fine \(f\),
represented by its value in tree gauge; it ignores the tags.
The conditional root variance of \(f\) under the augmented
posterior then equals its conditioned fine variance.
A coarse cube of side \(u\) contains active links with
fine bases in its corresponding cube of side \(Lu\), by the
centered cell convention. The independent removed tree
gauge coordinates can be included in any conditional
projection without changing the variance of \(f\) in the
active variables, since they are independent of the active
field and observations and \(f\) is gauge invariant
(LEM8zrs Section 2). Given the exterior augmented variables
and these gauges, all original fine links outside that fine
cube are determined. Hence enlarging to the augmented
conditioning field lowers integrated conditional variance:
\[
  \mathbb E\,\mathrm{Var}(f\mid Y,Z_{V_x^c})
       \le\mathbb E\,\mathrm{Var}(f\mid Y,F_{\widetilde V_x^c})
       \le\mathbb E\,\mathrm{Var}(f\mid F_{\widetilde V_x^c}),
\]
where \(\widetilde V_x\) is the associated fine cube.
Oscillation on the augmented block is at most the
oscillation on \(\widetilde V_x\) of the fine function:
reconstruct both configurations with the same tree gauges,
so their original exterior links agree. No uniform
pointwise comparison of the gauge-coordinate conditional
densities is needed.

To compare all fine bases with the fine normalized form,
average over the \(L^4\) shifts of the anchored observation
grid exactly as in CMV2 Section 4, available by ordinary
translation invariance. With the appropriate translated
fine conditional law for each shifted observation, the
uniform averaged TV hypothesis (4) transfers by translation.
The associated fine cubes have side \(u_f=Lu\) and bases
\(Lx+q-d_0\), where \(d_0\) is the fixed cell-center offset.
As the coarse base \(x\) and fine shift \(q\) vary, this
lists every fine base once. Hence
\[
 \mathbb E_q\,\mathcal E_{u,\mathrm{aug},q}(f)
 \le (Lu)^{-4}\sum_z
                \mathbb E\mathrm{Var}(f\mid F_{V_{z,u_f}^c})
                  =\mathcal E_{f,u_f}(f),
\]
and the averaged oscillation form is at most
\(\mathcal J_{f,u_f}(f)\) by the same exact count.
This proves the shift-averaged conditional posterior
variance bound sufficient for the proof of CMV2:
\[
 \mathbb E_q\,\mathbb E\mathrm{Var}(f\mid Y_q)
 \le256\,\mathcal E_{f,u_f}(f)
          +8192\,\delta(m/u)^4\lceil m/u\rceil^4
                                           \mathcal J_{f,u_f}(f).
\]
The posterior term in CMV2 is already averaged over these
shifted observations. Thus one need not claim that the
normalization against all fine bases is correct for a single
fixed phase of the coarse grid without these shifts.

## 4. Exact mixture and complement-correlation controls

One cannot drop the conditional-mean variance when splitting
a posterior by good/bad or frozen information. Take a fair
binary latent \(H\in\{-1,1\}\) and observe \(X=H\) with
independent flip probability \(p\), \(0<p<1/2\).
For \(f(X)=X\), the conditional variance within each latent
component is \(4p(1-p)\), while the ordinary total variance
is 1. The variance of the conditional mean is
\((1-2p)^2\), so it tends to 1 as the within-component
variance tends to zero. In a strictly positive Gaussian
mixture a similar issue occurs even with uniform component
curvature: if \(X\mid H\sim N(bH,1)\), each component has
flat precision 1, but for \(f(X)=X\) the within-component
variance is 1 and the variance of the conditional mean is
\(b^2\). Alternatively the bounded sign function has
conditional mean \(H(1-2\Phi(-b))\), with component
variance \(1-(1-2\Phi(-b))^2\). Its conditional mean variance
tends to 1 as \(b\) increases while the component variance
tends to zero. These examples test precisely the missing
term of a conditional mixture argument.

There is also a direct check of the need for the last term
of (2). For two signs \(A,B\) with mismatch probability
\(\theta\in(0,1/2)\), each sign fair and all four configurations
positive, take \(f=A+B\). Its variance is \(4(1-\theta)\).
The two single-site conditional variances are each
\(4\theta(1-\theta)\), whose sum is
\(8\theta(1-\theta)\). Their ratio to the total variance
tends to zero as \(\theta\to0\).
The two complement marginals have TV dependence of order one:
given either \(A\), the conditional probability of
\(B=A\) is \(1-\theta\) instead of \(1/2\).
Consequently the exact averaged TV defect from (1) is
\(1/2-\theta\), and cannot be discarded merely because
both conditional laws given the other sign have small
variance. This is consistent with (2).

## Remaining conditional estimate

To use this reduction for the actual native observation, one
must bound (1) under the actual fully observed fine-and-tag
posterior, with the common exterior fine and tag pins of
every internal split, averaged over those pins and the
observation. In particular the overlapping region can meet
its conditioned lateral exterior. An unconditioned collar
comparison in the whole torus, such as LEM8z or its outward
variant, does not automatically control these new pinned
conditional laws. The local reset comparison must account
for tags pinned at an exterior boundary that can read free
coordinates, and for any coupling along those lateral
boundaries. The abstract estimate (6) leaves exactly that
premise explicit. It makes no claim of an actual posterior
variance estimate absent this control.
