# YM-CMV1. Weak cube Poincare transport through the native stochastic history

## Proposed result

A weak cube Poincare inequality for an actual finer native marginal
transports to any coarser native output marginal with an explicit
cost determined by geometric expansion of physical cubes, and a
single product-seed variance cost. There is no accumulation of one
such seed cost per renormalization step. This holds for the real
gauge-invariant test functions of R552an, including when the frame
selection is discontinuous in individual fine configurations.

The result is conditional on a finer-law weak variance bound. It
does not establish the missing bound at the issued physical running
couplings. Paper candidate pending independent review. No
measurements or Lean execution.

## 1. Setting and statement

Consider the ordinary actual finer native marginal at level \(N\),
or any intermediate level used as the start of the argument.
Write \(F\) for its field and \(Y\) for the level-\(k\) output,
\(k<N\), using the same native history and couplings. Let the
side lengths in sites of the fine and final coarse tori be
\(L m\) and \(m\), respectively, where \(L=a_k/a_N\) is the
integer total scale factor. All cell conventions group the four
positive-direction outgoing links with their base site. Work on a
fitting torus, so all cube sides below are at most the corresponding
side length. Cubes denote sets of sites, with all coordinates of
their cells.

Assume a deterministic representation of the entire forward
channel by independent auxiliary seed variables \(\xi\),
independent of \(F\), such that \(Y=\Phi(F,\xi)\) has its actual
native output law. Assume the following locality property: each
output cell depends only on finer field coordinates and on seeds
whose physical base sites have periodic max-distance at most \(H\)
from its center (its base site). Section 3 gives this property for
the native history, with \(H\) independent of the later fine cutoff.
Fine and coarse cells need not have matching fields, only aligned
site grids and this finite dependence property.

For a side \(u\) fine cube \(V_x\) and a side \(v\) coarse
cube \(W_y\) use
\[
 \begin{split}
 \mathcal E_f(g)&=u^{-4}\sum_x
                 \mathbb E\,\mathrm{Var}(g\mid F_{V_x^c}),&
 \mathcal J_f(g)&=u^{-4}\sum_x\mathrm{osc}_{V_x}(g)^2,\\
 \mathcal E_c(h)&=v^{-4}\sum_y
                 \mathbb E\,\mathrm{Var}(h\mid Y_{W_y^c}),&
 \mathcal J_c(h)&=v^{-4}\sum_y\mathrm{osc}_{W_y}(h)^2.
 \end{split}
\]
Here each oscillation means the supremum of changes of the
function over fields agreeing on the complement of the cube.
Assume the actual finer law is invariant and has a density
against product Haar, and its weak inequality is
\[
   \omega_f\mathrm{Var}_F(g)
          \le \mathcal E_f(g)+\varepsilon_f\mathcal J_f(g),
       \quad \omega_f>0,\quad \varepsilon_f\ge0                 \tag{1}
\]
for all bounded continuous real gauge-invariant \(g\). Assume
equivariance of the forward probability kernel (pathwise seed
equivariance is unnecessary).

Set
\[
 R=\lceil H/a_N\rceil,\qquad
 \rho=\lceil H/a_k\rceil+1,
\]
and take any integer final cube side satisfying
\[
   v\ge \left\lceil\frac{u-1+2R}{L}\right\rceil+1,\qquad
   v\ge 2\rho+1,\qquad v\le m .                                \tag{2}
\]
Define \(w=v-2\rho\), and
\[
 A=(Lv/u)^4,\qquad B=(v/w)^4 .
\]
Then the actual final marginal satisfies
\[
 \boxed{
   \omega_c\mathrm{Var}_Y(h)
       \le \mathcal E_c(h)+\varepsilon_c\mathcal J_c(h),\qquad
   \omega_c=\frac{\omega_f}{A+B\omega_f},\quad
   \varepsilon_c=\frac{A\varepsilon_f}{A+B\omega_f}.
 }                                                               \tag{3}
\]
This holds for every bounded real measurable gauge-invariant \(h\).
In particular \(\varepsilon_c\le\varepsilon_f\) and the constants
do not count the number of intermediate levels. Fine and coarse
conditional variances in (1) and (3) refer to their own actual
probability laws, not a prescribed local action or independent
replacement for that conditional law.

## 2. Exact variance comparison

Write \(g(F,\xi)=h(\Phi(F,\xi))\) and
\(\bar g(F)=\mathbb E_\xi[g(F,\xi)]\), so that
\[
  \mathrm{Var}_Y(h)=\mathrm{Var}_F(\bar g)
                           +\mathbb E_F\mathrm{Var}_\xi(g(F,\xi)).
                                                                    \tag{4}
\]
The first term uses the fine weak inequality; the second is
controlled by a product-seed block inequality. Both are charged
to the output conditional variances.

The function \(\bar g\) is bounded, measurable and gauge invariant
by the forward kernel equivariance and invariance of \(h\).
It may be discontinuous. To apply (1), smooth it by convolution
on the fine compact product gauge group with a product of
continuous approximate identities. For fields \(F,F'\) agreeing
outside any \(V_x\), the translated pairs \(FZ,F'Z\) also agree
there for each common right multiplier \(Z\). Thus the
smoothed function's oscillation on \(V_x\) does not exceed that
of \(\bar g\). Gauge-average the smoothed function to obtain
a continuous invariant function, still with each oscillation
no larger because gauge transformations act linkwise.
The smoothing converges in product Haar \(L^2\) and is uniformly
bounded, hence converges in the finer-law \(L^2\) by absolute
continuity. Gauge averaging is a contraction for this norm,
since the fine law is invariant. The conditional projections of
(1) are \(L^2\)-continuous. Consequently (1) also holds for
\(\bar g\), with its original pointwise oscillation bounds.
This argument avoids continuity assumptions about \(\Phi\).

For each fine cube \(V_x\) take a cyclic coordinate lift
\(x+[0,u-1]^4\); assign it the final coarse base
\[
                       y(x)=\lfloor(x-R{\bf 1})/L\rfloor\ \bmod m.
\]
If an output cell can depend on any of its coordinates,
there is a periodic representative of that output base \(Lz\)
in the fine coordinate box
\(x+[-R,u-1+R]^4\). In each axis the difference between
the lower and upper floors after dividing by \(L\) is at
most \(\lceil(u-1+2R)/L\rceil\). Thus all affected output
cells lie in \(W_{y(x)}\), by (2). This includes dependence
through all seeds or field variables in the subsequent history.
The integer base mapping has exactly \(L^4\) preimages for
every coarse base, since the periodic fine side is \(Lm\).

For fixed seeds, changes of \(F\) inside \(V_x\) can therefore
change \(g\) only by changes of the output in \(W_{y(x)}\).
Averaging over the common seeds gives
\(\mathrm{osc}_{V_x}(\bar g)\le\mathrm{osc}_{W_{y(x)}}(h)\).
Moreover, conditional Cauchy–Schwarz for averaging over the
seeds gives
\[
  \mathbb E\mathrm{Var}(\bar g\mid F_{V_x^c})
       \le \mathbb E\mathrm{Var}(g\mid F_{V_x^c},\xi).
\]
The exterior \(Y_{W_{y(x)}^c}\) is measurable in
\((F_{V_x^c},\xi)\) by the exact same-seed locality above.
Conditional variance decreases in expectation upon enlarging
the conditioning sigma field, so
\[
  \mathbb E\mathrm{Var}(g\mid F_{V_x^c},\xi)
       \le \mathbb E\mathrm{Var}(h(Y)\mid Y_{W_{y(x)}^c}) .
\]
The fine conditional mean term in (4) is therefore bounded by
\[
 \mathrm{Var}_F(\bar g)\le
       \frac{A}{\omega_f}\left(
                    \mathcal E_c(h)+\varepsilon_f\mathcal J_c(h)\right).
                                                                    \tag{5}
\]
The factor is exactly \(L^4v^4/u^4\) from the counted bases.

For the second term of (4), group **all** seed variables from all
intermediate levels by their final-coarse parent cells:
a seed with physical base \(q\) belongs to group
\(\lfloor q/a_k\rfloor\bmod m\).
All seed groups are independent, including when conditioned on
\(F\), because the underlying seeds were chosen independently.
Their internal dimensions can grow with the number of steps.
Let \(S_z\) be the seed-group cube with side \(w\) based at \(z\).
If a group at \(y\) is altered, only output cells within
\(\rho\) coarse cells in max-distance of \(y\) can change:
every seed base in that group is in the half-open physical
cell based at \(a_ky\), and its effect radius is \(H\).
Thus changing the seed groups in \(S_z\) with \(F\) held
fixed affects only \(W_{z-\rho{\bf1}}\), since
\(w+2\rho=v\). It follows that \(Y_{W_{z-\rho{\bf1}}^c}\)
is measurable in the fine field and the seeds outside
\(S_z\). We then have
\[
 \mathbb E\mathrm{Var}(g\mid F,\xi_{S_z^c})
       \le \mathbb E\mathrm{Var}(h(Y)\mid Y_{W_{z-\rho{\bf1}}^c}).
                                                                    \tag{6}
\]

For clarity, the exact product-seed block variance bound is
\[
 \mathbb E_F\mathrm{Var}_\xi(g(F,\xi))
 \le w^{-4}\sum_z
               \mathbb E\mathrm{Var}(g\mid F,\xi_{S_z^c}).       \tag{7}
\]
At each \(F\), decompose \(g\) orthogonally by the subset of
seed groups in which the components have zero mean, with other
groups constant. Conditional expectation on the complement of
a seed cube annihilates precisely the components meeting that
cube. Every nonempty support subset meets at least \(w^4\) of
the translated seed cubes, because each one of its groups
belongs to exactly \(w^4\) cubes on the fitting periodic torus.
Summing the conditional variances proves (7).
A single centered function of one seed group attains equality
in this count. It explains why the cube-block normalization
is essential; separate individual-seed bounds would introduce
an unnecessary factor of the cube volume.

Combining (6)–(7) gives the second term of (4) at most
\(B\mathcal E_c(h)\). Adding this to (5) and multiplying by
\((A/\omega_f+B)^{-1}\) proves (3).
This argument applies directly to the entire forward channel:
the product space in (7) consists of one group per final site,
not a disjoint variance contribution for each intermediate level.

## 3. Native deterministic channel and locality

Use November source pin
c1bb5a5566b2bad9d593980d470439f815895317 under lean/YM,
and R552ac (7), R552aj Sections 1, 3 at dde25a6a5.
RG/Block.lean 27–46 defines the actual site and bond choices,
frames, connectors and predicted links. The probability
law of choices factors into site frame masses followed by
conditional bond predictor masses. The normalization is
proved in RG/Block.lean 109–130. Choose independent
uniform seeds for the site and bond tags, using a fixed
enumeration of the appropriate finite choice set and the
local probabilities to sample each tag. Base all site seeds
at their site and all bond seeds at the base of their bond.
The tagged prediction of each output bond depends only
on its own predictor seed, the frames of its two endpoints
and the fine paths read there. This representation is
measurable, despite changes of branch, and uses no globally
coupled tag choices.

The final noise in RG/Block.lean 48–67 is an independent
normalized group noise on each coarse bond, shifted by that
prediction. We may sample the relative group element
independently at each bond from the stated probability Haar
density, which depends on the fixed step coupling but not
the input. This is one further seed per coarse bond.
The resulting conditional law of the output field is exactly
the density in line 67. Iterating these constructions with
fresh independent seeds gives the original native law by
RG/History.lean 214–229 and its probability kernel identity
at 149–150. Equivariance under the simultaneous fine and
embedded-grid gauge action is History.lean 117–119. It
suffices for invariance of \(\bar g\), independent of
whether the common deterministic seed sampler transforms
equivariantly for every seed value.

For one step from level \(i+1\) to \(i\),
RG/Patch.lean 44–49 gives patch radius \((J(i+1)+3)L_i\)
in fine site units, where \(L_i\) is the scale factor.
The frame paths and path comparisons use points in this
patch (lines 93–104 and following branch definitions),
and axis-ordered connecting legs remain in the rectangular
patch. RG/Block.lean 31–37 gives the connector, reading
frames centered at the base and its neighboring endpoint
and the straight connector path. Allowing the other endpoint
(one coarse unit), boundary links, and all local branch tests,
the input coordinates and seed anchors for each output cell
are within the conservative physical radius
\((J(i+1)+6)a_i\) of its base. This also bounds site frame
seed bases and predictor/noise seed bases because those lie
at the endpoints or outgoing-bond base. This is the halo
of R552ac (7), now interpreted for a simultaneous
deterministic sampling representation. Repeated composition
enlarges max-distance bounds additively, giving
\[
                   H_k=\sum_{i\ge k}(J(i+1)+6)a_i              \tag{8}
\]
as a locality bound uniform in \(N\). Indeed
RG/History.lean 92–94 gives \(J(i+1)\le J(0)+i+1\),
and the scale factors of at least three give geometric decay
of \(a_i\). Hence \(H_k\) is finite and tends to zero.
For finite \(N\) the actual halo uses a shorter sum and is
no larger. The grouping of intermediate seed variables by
their final-coarse parent cells in Section 2 is therefore
valid over the entire fitting ordinary native history, rather
than merely at one step.

## 4. Physical-size cube consequence and limitation

Suppose the available fine inequality (1) has cube size
\(\ell_-\le u a_N\le\ell_+\) for two positive constants
\(\ell_-,\ell_+\), and common \(\omega_f\ge\omega>0\)
over the fitting cutoffs and periods. With \(H=H_k\) take
\[
           v_k=\left\lceil\frac{\ell_++2H_k}{a_k}\right\rceil+4 .
\]
This is independent of the later cutoff and fits the large
issued periods. The first requirement in (2) holds because
\[
 \frac{u-1+2\lceil H_k/a_N\rceil}{L}
        \le\frac{\ell_++2H_k}{a_k}+1
\]
even for the integer rounding. For
\(\rho=\lceil H_k/a_k\rceil+1\),
\(w_k=v_k-2\rho\) is a positive integer for all sufficiently
fine \(k\), with \(w_ka_k\ge\ell_+\).
Also \(v_ka_k\le\ell_++2H_k+5a_k\).
It follows that
\[
   A\le \left(\frac{\ell_++2H_k+5a_k}{\ell_-}\right)^4,\qquad
   B\le \left(\frac{\ell_++2H_k+5a_k}{\ell_+}\right)^4.
\]
Therefore \(\omega_c\ge(A/\omega+B)^{-1}\) can be bounded
below independently of \(k,N,p\) for all sufficiently fine
replacement levels and fitting periods, and
\(\varepsilon_c\le\varepsilon_f\).
If the finer weak defect has zero ordered return, the coarser
weak defect does also. This yields the weak inequality part
of R552an on the actual native outputs, provided the corresponding
fine inequality has already been established. Its separate uniform
influence or covariance requirement is unaffected.

If only microscopic or shrinking physical fine cubes are
known, the factor \(Lv/u\) may diverge while \(k\) stays
fixed in the prescribed ordered returns. The conclusion
then need not yield a physical-size coarse cube inequality
with a common positive constant. Also no converse transfer
has been proved, since conditioning on all output variables
can alter hidden fine-field or seed laws substantially.
Thus (3) is a quantitative descent of a known weak block
inequality. It cannot supply an inequality at the physical
running couplings from the source's local kernel structure
alone.
