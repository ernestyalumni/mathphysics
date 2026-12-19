# YM-CMV2. Reverse cube variance bound via local posterior coupling

## Proposed result

A coarse weak block variance inequality and an averaged fully observed
fine-posterior block variance inequality can imply the desired
unconditional fine weak block inequality, if changes of a coarse
cube admit an appropriately local coupling of the actual fine
posteriors. Exact equality of the posterior-coupled fine exteriors
pays the coarse-update energy by local fine conditional variances.
Rare distant disagreements are paid by local oscillations with
summable weights. Averaging over translations of the aligned
observation grid preserves the physical cube normalization and
avoids a factor equal to the number of fine sites per coarse cell.

A two-spin noisy-observation example below verifies the necessity of
some such extra local premise: both the coarse and fully observed
posterior inequalities can have a uniform positive constant while
the unconditional fine constant tends to zero. The forward channel
being local does not alone supply the coupling premise.

This is a conditional paper argument for R552an/CMV1. It does not
establish its posterior or coarse hypotheses at the issued
couplings. Independent review is needed. No numerical measurement,
Lean run or model calls.

## 1. The actual two-level probability law

Let the fine torus have side \(Lm\), its aligned coarse torus
side \(m\), and \(L=a_k/a_{k+1}\) an integer scale factor.
The finer actual marginal \(\nu_f\) of the native history is
translation and gauge invariant. In particular the top Wilson
law has these symmetries; RG/History.lean 111–119 and the
actual kernel push show they persist on the site's own grid at
each selected intermediate marginal. Let \(F\) have this fine law.
The aligned native channel from CMV1 gives \(Y\) with the actual
coarse law \(\nu_c\).
In the one-step native setting the complete likelihood against
probability product Haar is
\[
 K(y\mid F)=\sum_t
     \prod_x p_x(t_x\mid F)
     \prod_e p_e(t_e\mid F,t_{\mathrm{endpoints}})
                  n_e(y_eQ_e(F,t)^{-1}),                         \tag{1}
\]
where \(t\) indexes the finite site-frame and bond-prediction
tags, \(p\)'s are the given normalized masses and \(n_e\)
is the positive normalized noise density. These are precisely
RG/Block.lean 27–74, 109–130 at November pin
c1bb5a5566b2bad9d593980d470439f815895317.
Each noise variable can be sampled as a separate relative group
element independent of the input. The tag selection uses separate
independent uniforms at each site and bond, with the bond tag
mass conditional on its endpoint frames. This representation
has the local dependence established in CMV1.

For fixed \(y\), however, the full posterior fine law is
\[
        \pi_y(dF)=\frac{K(y\mid F)\nu_f(dF)}
                              {\int K(y\mid F')\,\nu_f(dF')}.
                                                                    \tag{2}
\]
The denominator is strictly positive by the noise and normalized
tags. One can also sample from the posterior on \((F,t)\)
with weights from (1), the relative noise then determined by
the observed \(y\) and prediction. The underlying independent
seeds prior to observing \(Y\) generally become dependent
conditional on \(Y\). The arguments below always couple the
actual posterior fine marginal (2), possibly by coupling such
augmented posteriors. They never use conditional independence
of these posterior seed variables.

Let \(f\) be a bounded real gauge-invariant fine test and
\(g(y)=\int f\,d\pi_y\). Since coarse gauge transformations
extend to fine gauge transformations on the embedded sites,
joint equivariance and fine invariance imply that \(g\) is
gauge invariant. The positive likelihood representation gives
a pointwise version on the full finite coarse space. Measurability
and boundedness suffice. CMV1's product Haar smoothing and gauge
averaging extend weak inequalities for continuous invariant
tests to such \(g\), retaining each original pointwise
cube oscillation as an upper bound.

Write \(\mathcal E_f,\mathcal J_f,\mathcal E_c,\mathcal J_c\)
for the exact expressions in CMV1 Section 1, with physical
fine and coarse cube sides \(u,v\) in lattice units. The side
\(u\) of a fine cube and \(v\) of a coarse cube can be different,
and all cubes fit their tori.

## 2. Hypotheses on posterior, coarse law and coupling

Suppose the averaged fine-posterior inequality holds:
\[
 \omega_p\,\mathbb E_Y\mathrm{Var}(f\mid Y)
 \le u^{-4}\sum_x\mathbb E\,\mathrm{Var}(f\mid Y,F_{V_x^c})
                          +\varepsilon_p\mathcal J_f(f),
                   \qquad \omega_p>0,\ \varepsilon_p\ge0.       \tag{3}
\]
A uniform conditional weak inequality for the fine posterior
at almost every observation, integrated over that observation,
suffices for (3). The averaged form also allows conditional
defective estimates from a separate argument. The coarse law
is assumed to satisfy
\[
        \omega_c\mathrm{Var}_Y(g)
          \le\mathcal E_c(g)+\varepsilon_c\mathcal J_c(g),
                \qquad \omega_c>0,\ \varepsilon_c\ge0,           \tag{4}
\]
for ordinary invariant coarse functions.

For a coarse cube \(W_y\), sample \(Y,Y'\) conditionally
independently given the common exterior \(Y_{W_y^c}\).
Their exact marginal laws are each \(\nu_c\). Let the near
fine cube \(V_0\) of side \(u\) have base \(Ly-d_0\), where
\(d_0\) is a fixed integer buffer offset. It can be chosen to
enclose the physical region directly read by the observed
coarse cube with a margin. Define a collection of surrounding
fine cubes \(V_j\) with bases \(Ly-d_0+u j\) modulo \(Lm\).
In each coordinate of \(j\), take a consecutive range of
\(\lceil Lm/u\rceil\) integers centered to include zero.
The cubes cover the periodic fine torus. They may overlap
where a last site interval wraps.

Require a measurable coupling \((F,F')\) of
\(\pi_Y,\pi_{Y'}\) for the coarse resampling pair. For all
nonzero \(j\) in the cover write \(D_j=\{F|_{V_j}\ne F'|_{V_j}\}\).
We assume the averaged disagreement bound
\[
                  \mathbb P(D_j)
                       \le\delta e^{-2\alpha\|j\|_\infty},
        \quad j\ne0,\quad \alpha>0,\quad \delta\ge0 .             \tag{5}
\]
The probability here includes the sampling of the coarse
resampling pair and its actual posterior coupling. The offset
and the same constants are used for all coarse cubes.
If \(\varepsilon_c>0\), also assume the pairwise version
of (5), for every fixed pair of observation fields agreeing
on \(W_y^c\), with probability under their posterior
coupling. The pairwise version implies the averaged one.
When \(\varepsilon_c=0\), the averaged version alone suffices.

Condition (5) asks for coupling of the actual fine
configurations with exact agreement on each far cube,
not just small difference in a metric of the link values.
On continuous gauge groups this is a total-variation-type
coupling of finite coordinate restrictions. It can be weakened
in a different comparison if intermediate fine configurations
have suitable law bounds, but metric closeness by itself does
not pay a conditional variance for arbitrary bounded \(f\).

Define the finite constants
\[
 K_\alpha=\sum_{j\in\mathbb Z^4}e^{-\alpha\|j\|_\infty},\qquad
 C_\delta=1+\delta(K_{2\alpha}-1),\qquad
 a=(u/(Lv))^4 .                                                  \tag{6}
\]

Then the unconditional fine law satisfies
\[
 \boxed{\quad
 \omega\,\mathrm{Var}_F(f)\le \mathcal E_f(f)+
                           \varepsilon\,\mathcal J_f(f),\quad
 \frac1\omega=\frac1{\omega_p}+\frac{2a}{\omega_c},\quad
 \frac{\varepsilon}{\omega}
     =\frac{\varepsilon_p}{\omega_p}
        +\frac{a}{\omega_c}
                      (\delta K_\alpha^2+\varepsilon_c C_\delta^2).
 \quad}                                                         \tag{7}
\]
In (7) the term containing \(\varepsilon_c\) is zero if the
coarse inequality has zero defect and its pairwise hypothesis
was omitted. The assumptions and constants also permit any
fitting finite torus and a positive defect at that torus.

## 3. Local bound for coarse conditional mean updates

By the fine posterior mean definition and Jensen,
\[
   \mathbb E\,\mathrm{Var}(g(Y)\mid Y_{W_y^c})
       =\tfrac12\mathbb E|g(Y)-g(Y')|^2
       \le \tfrac12\mathbb E|f(F)-f(F')|^2 .                      \tag{8}
\]
The unconditional marginals of \(F,F'\) in this coupling
are both the actual fine law by (2) and the resampling pair
construction.

On the event \(G\) that the two fine exteriors \(V_0^c\)
agree, use the exact fine-law conditional mean
\(m_0(F_{V_0^c})=\mathbb E_{\nu_f}[f\mid F_{V_0^c}]\).
It is common to the two fine configurations on \(G\). Thus
\[
 \mathbb E[{\bf1}_G|f(F)-f(F')|^2]
 \le2\mathbb E|f(F)-m_0(F_{V_0^c})|^2
    +2\mathbb E|f(F')-m_0(F'_{V_0^c})|^2
 =4\mathbb E\mathrm{Var}_{\nu_f}(f\mid F_{V_0^c}).              \tag{9}
\]
This holds even if the coupled interior draws are not
conditionally independent. The equality uses the correct
fine unconditional marginals. No assumption about the fine
heatbath spectral gap is used in (9).

On the complement \(G^c\), exterior disagreements are covered
by the nonzero \(V_j\), so
\[
          \mathbb P(G^c)\le\delta(K_{2\alpha}-1).
\]
Use a partition of the fine coordinates into subsets of the
cover cubes, made by assigning each overlapping coordinate to
one cube (the near cube can have priority).
Define \(o_j=\mathrm{osc}_{V_j}(f)\).
Changing the differing coordinates of each partition piece
successively from \(F\) to \(F'\) gives
\(|f(F)-f(F')|\le\sum_j{\bf1}_{D_j}o_j\), including
\(D_0=\{F|_{V_0}\ne F'|_{V_0}\}\).
The intermediates enter only a deterministic oscillation
bound on this exceptional event; no claim about their
distributions is required. Weighted Cauchy–Schwarz now gives
\[
 \mathbb E[{\bf1}_{G^c}|f(F)-f(F')|^2]
 \le \delta K_\alpha
       \left[(K_{2\alpha}-1)o_0^2+
                     \sum_{j\ne0}e^{-\alpha\|j\|_\infty}o_j^2\right].
                                                                    \tag{10}
\]
In fact the sum of Cauchy weights is at most \(K_\alpha\).
For each \(j\ne0\), the expected indicator on the exceptional
event is no larger than that in (5), while for \(j=0\) it
is bounded by \(\mathbb P(G^c)\). This avoids a factor of
the total fine volume from a global oscillation.

If the pointwise coupling version holds, there is also a
bound on the ordinary coarse oscillation of the posterior mean:
\[
 \mathrm{osc}_{W_y}(g)\le o_0+
               \delta\sum_{j\ne0}e^{-2\alpha\|j\|_\infty}o_j .
\]
Another weighted Cauchy–Schwarz therefore yields
\[
    \mathrm{osc}_{W_y}(g)^2
        \le C_\delta\left[o_0^2+
                \delta\sum_{j\ne0}e^{-2\alpha\|j\|_\infty}o_j^2\right].
                                                                    \tag{11}
\]
When the pairwise version is unavailable, (10) still
controls the coarse energy but does not bound the worst
pair of observations in (11).

## 4. Fine-grid count and the full variance estimate

A comparison restricted to a fixed aligned coarse grid
would sum (9) only over one fine subgrid, and replacing that
sum by the full nonnegative fine cube sum directly would cost
a factor \(L^4\). Instead use shifted copies of the exact
channel. For \(q\in\{0,\ldots,L-1\}^4\), observe
\(\Phi(\tau_q F,\xi)\) with the same aligned source kernels,
where \((\tau_q F)(x)=F(x+q)\).
Because the fine law is translation invariant and the kernel
is unchanged in its own coordinates, the output law is
exactly the same \(\nu_c\) for every shift.
The posterior law and its coupling assumption are the
translated original ones. The fine-posterior hypothesis (3)
holds for shifted observations by applying it to translated
fine tests and shifting the fine cube bases.
All of these shifts are only choices of an auxiliary observation
in a proof for the original fine law. They do not change
the native family or assert that the fixed native push is
invariant under arbitrary finer shifts.

For each fixed \(j\), the fine cube base of this shifted
comparison is \(Ly+q-d_0+uj\).
As \(q,y\) range over the \(L^4\) shifts and all coarse
bases, this lists every fine base exactly once. Thus for
any function \(Q(x)\) on fine cube bases the exact count is
\[
 \frac1{L^4}\sum_q\frac1{v^4}\sum_y
                         Q(Ly+q-d_0+uj)
                   =a\,\frac1{u^4}\sum_x Q(x).                  \tag{12}
\]
Apply this to the energy and oscillation terms (9)–(11)
and use \(K_{2\alpha}\le K_\alpha\).
For the posterior-mean functions \(g_q\) the result is
\[
 \begin{split}
 \mathbb E_q\mathcal E_c(g_q)
       &\le a(2\mathcal E_f(f)+\delta K_\alpha^2\mathcal J_f(f)),\\
 \mathbb E_q\mathcal J_c(g_q)
       &\le a C_\delta^2\mathcal J_f(f).
 \end{split}                                                     \tag{13}
\]
For the first line the half in (8) turns the 4 in (9) into 2,
and its exceptional coefficient is at most
\(\tfrac12 K_\alpha(K_{2\alpha}-1+K_\alpha-1)\le K_\alpha^2\).
The second line uses (11) only when needed.

The law of total variance for each shifted channel gives
\[
 \mathrm{Var}_F(f)
  =\mathbb E\,\mathrm{Var}(f\mid Y_q)+\mathrm{Var}_{Y_q}(g_q).
\]
The first term is at most
\((\mathcal E_f(f)+\varepsilon_p\mathcal J_f(f))/\omega_p\)
by (3) and the monotonicity of average conditional variance
when including \(Y_q\) in the conditioning sigma field.
Bound the second term by (4) and then average over \(q\).
Equation (13) proves (7).

If \(u a_{k+1}\) and \(v a_k\) stay between fixed positive
physical size bounds, \(a\) is bounded. Uniform positive
constants in (3)–(4), and a uniform \(\alpha>0\), thus
give a uniform positive fine constant. Vanishing returned
posterior and coarse defects together with vanishing \(\delta\)
give a vanishing fine defect in (7). No hidden factor proportional
to the RG mesh ratio or physical volume enters this conclusion.

## 5. Exact two-spin failure without posterior locality

This finite probability control is independent of the native
SU(2) dynamics. It tests the logical reverse implication.
Take two signs \(F_1,F_2\), with equal signs of probability
\(1-\theta\) (split uniformly between ++ and --) and unequal
signs of probability \(\theta\) (split uniformly between +- and
-+). For \(0<\theta\le1/5\) the finer law is strictly positive
and invariant under swapping the two sites.
Observe only the first sign with positive independent bit-flip
noise \(p=\theta^2\). The coarse sign \(Y\) is uniform,
and its single-site heatbath gap is 1.
This is a localized anchored noisy observation, and the shifted
observation at the second site has the same output law.

For any positive two-sign joint law, the generator of heatbath
on individual sites is \(2I-P_1-P_2\).
In the mean-zero Hilbert space the two conditional projections
are rank one, with ranges spanned by the normalized centered
second and first sign, respectively. Their sum has eigenvalues
\(1+|\rho|,1-|\rho|\) in their span, where \(\rho\) is the
ordinary Pearson correlation. Thus the fine heatbath gap is
\(1-|\rho|\). In the original law \(\rho=1-2\theta\),
so this gap is \(2\theta\), tending to zero.

Conditional on \(Y=+1\), the posterior weights of the four
states ++,+-,-+,-- are
\((1-\theta)(1-p),\theta(1-p),\theta p,(1-\theta)p\).
The conditional first sign mean is \(1-2p\).
Given the first sign, the conditional second sign mean is
\((1-2\theta)F_1\). Therefore the posterior Pearson
correlation squared is
\[
 \rho_{\rm post}^2=
       \frac{(1-2\theta)^2\,4p(1-p)}
            {4\theta(1-\theta)+4p(1-p)(1-2\theta)^2}
      \le\frac{p}{\theta(1-\theta)}
      =\frac{\theta}{1-\theta}\le\frac14 .
\]
The same holds for \(Y=-1\). Consequently both fully observed
posterior single-site heatbath gaps are at least \(1/2\),
uniformly as \(\theta\to0\), with zero posterior and coarse
defects. Nevertheless the original fine gap tends to zero.

The marginal probability laws of \(F_2\) under \(Y=+1\) and
\(Y=-1\) have total variation distance
\((1-2\theta)(1-2p)\), tending to one. On the coarse
resampling event \(Y\ne Y'\), which has probability \(1/2\),
any coupling of the fine posteriors must therefore disagree
in the exterior second sign of the local first-site cube
with probability at least this distance. If the near cube
is the second site instead, the exterior first sign has
distance \(1-2p\). Either way the local single-site exterior
coupling does not have vanishing error. A near cube enclosing
both sites would be a different fine heatbath.
This example demonstrates why (5), or another comparison
paying the coarse-update term in fine-local energy, is a
separate substantive premise even with exact posterior and
coarse variance bounds and a strictly positive local noise.

## Remaining target

The required augmented posterior coupling for the native noisy
observation has not been constructed. R552an/CM1 sensitivity
estimates for conditional coarse cubes are also distinct from
(5), which concerns changes in the fine conditional law after
varying a coarse cube. CMV1 gives the forward variance transport
from a known fine inequality; (7) points to a possible sufficient
reverse comparison using additional posterior control. It does
not infer a physical mass gap from either local channel structure
or the abstract two-spin example.
