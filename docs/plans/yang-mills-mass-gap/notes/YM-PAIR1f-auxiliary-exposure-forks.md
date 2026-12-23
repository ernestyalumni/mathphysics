# YM-PAIR1f. Nested conditional forks for an auxiliary exposure probe

**Status:** derived probability identities and prospective experiment
design only. No acquisition, source implementation, GPU or numerical
test. The folded middle-row rejection amendment below selects
the H redraw before any source or sample. Baseline PAIR1b
179b550f1, PAIR1d and PAIR1e 93378e89e;
NA1r conditional fork bracket; GLUE6r single-link sampler.
This is an ordinary finite-volume Wilson auxiliary probe in place of
the density-ratio score. No quantitative comparison to the CL score,
proof of its exposure, or continuum inference is established.

## 1. Which conditional laws are needed

Let \(\pi\) be the ordinary Wilson probability on a finite time ring,
using the spatial-link slice convention of PAIR1b. Let \(C\) be the
fixed-data spatial slice, \(u\in[-1,1]\) a bounded gauge-invariant
spatial plaquette at an early slice \(X\), and \(Z\) a later complete
spatial slice on the arc to the next copy of \(C\). In this note
\(C,Z,H\) denote both the data and their generated sigma fields.
Write \(S=C\vee Z\), and let \(H\) fix the complement of a spatial
color/window containing \(Z\) and a later queried slice. Thus
\(C\subset H\); in particular the early probe \(u\) is \(H\)-measurable.
Generally \(H\) and \(S\) are incomparable beyond \(C\).

Define the auxiliary conditional prediction and two energies by
\[
 g=P_Su=E_\pi[u\mid C,Z],\qquad
 E=\|(I-P_C)g\|_2^2,\qquad V=\|(I-P_H)g\|_2^2,
\]
where \(P_F\) is the \(L^2(\pi)\) conditional expectation projection.
Equivalently these are averaged conditional variances given \(C\)
and \(H\), respectively. They obey \(0\le V\le E\le1\) by the
nested projection relation \(C\subset H\). More explicitly put
\[
 A=E_\pi[g^2],\qquad B=E_\pi[(P_Hg)^2],\qquad
 D=E_\pi[(P_Cu)^2].
\]
Since \(P_Cg=P_Cu\), one has
\[
 E=A-D,\qquad V=A-B,\qquad E-V=B-D.                 \tag{1}
\]
The factor \(V/E\) is meaningful for this auxiliary probe when \(E>0\).

The original PAIR1b score is the CL mixture density ratio at the
query slice, with its probe-conditioned and old-reading laws and
brackets over revealed coordinates, probe values and mixture weight.
Here \(g\) is a conditional mean of one fixed ordinary plaquette,
and the outer law is \(\pi\). Even a positive, accurately measured
auxiliary \(V/E\) does not imply a corresponding bound for that score.

## 2. Exact ideal nested replicas

Draw one outer Wilson configuration \(W\sim\pi\) and retain
\(C,H,Z_0,u(W)\). Given \(H\), obtain a fresh independent conditional
free-window configuration \(W^H_1\) and its full slice \(Z_1\).
Under equilibrium, \(Z_0\) and \(Z_1\) are conditionally independent
with the actual common law \(\pi(Z\mid H)\). For each of these slices
make two fresh independent backward draws of the early plaquette:
\[
   F_{jk}\sim{\cal L}_\pi(u\mid C,Z_j),\qquad
          j=0,1,\quad k=0,1 .
\]
Conditional on the recorded \(C,Z_0,Z_1,H\), the four draws are
independent and each branch uses **only** its own \(C,Z_j\).
In particular \(H\) is not a pin to a backward draw. The actual
Wilson law given both spatial slices factors into the two time
arcs, with all temporal links of each arc integrated over that
arc. The early plaquette belongs to the first arc. Its backward
draw may therefore use only that open bridge, pinning the two
spatial endpoint slices and freely sampling all other links on
the bridge. A Wilson local update across a pinned spatial slice
does not connect the two temporal slabs on its opposite sides.

Also draw two independent \(C\)-conditioned copies \(J_0,J_1\)
of the early plaquette, using disjoint seeds and conditioning
on \(C\) alone. A \(C\)-conditioned copy can use the full opened
ring with \(C\) duplicated as its two fixed spatial endpoints.
None of the other outer spatial or temporal variables are passed
as pins to this draw.

Conditional independence then gives the exact signed products
\[
 \begin{split}
 E[F_{00}F_{01}]&=A,\\
 E[F_{00}F_{10}]&=B,\\
 E[J_0J_1]&=D .
 \end{split}                                                     \tag{2}
\]
It is valid to share \(F_{00}\) between the first two products;
their statistical covariance must be retained. The equivalent
symmetric exposure product is
\[
 \widehat V=\tfrac12(F_{00}-F_{10})(F_{01}-F_{11}),\qquad
 E[\widehat V]=V.                                      \tag{3}
\]
Indeed its conditional mean at the two slices is
\((g(C,Z_0)-g(C,Z_1))^2/2\), whose mean given \(H\) is
\(\operatorname{Var}(g\mid H)\). Signed per-history estimates
may be negative. Truncating them changes the identity.

For (2), a correctly sampled original \(u(W)\) could serve as
one of the two \(A\) factors, since its conditional law given
\(C,Z_0\) is correct. But using \(u(W)\) in the \(B\) product
would condition that early plaquette on \(H\), which already
contains its value. In general it gives \(E[uP_Hg]\), a
different quantity. For the proposed design all predictions
in (3) come from fresh backward draws or the reset-only
predictors below. Sharing an outer interior or random seed across
supposedly independent branches is likewise invalid.

Identity (2) is an ideal exact conditional-replica construction.
The existing Wilson single-link heat bath generates the correct
one-link distribution given all other links, but a finite sequence
of these updates from a common observed bridge does not give
independent exact whole-bridge draws given its two endpoint slices.
A distinct chain initialized from fixed endpoint data is
conditionally independent, but its finite-time mean may be biased
for \(g\). Calling those finite updates exact replicas would
overstate what the sampler establishes.

## 3. A practical directional bracket without bridge equilibration

The NA1r fork identities yield an exact expectation bracket
for \(E,V\) if the outer law is equilibrium and the specified
conditional transitions preserve their conditional Wilson laws.
No mixing-time estimate for the backward bridge or the entire
\(C\)-conditioned ring is needed for these inequalities.

For \(Q=S\) or \(C\) let
\[
       W_Q=E_\pi\operatorname{Var}(u\mid Q).
\]
Take two new \(Q\)-conditioned heat-bath paths \(F^Q_0,F^Q_1\)
started from the observed equilibrium interior, independently
conditional on the full outer configuration. Take two more
independent \(Q\)-only predictors \(P^Q_0,P^Q_1\) from a deterministic
initial interior depending only on \(Q\), using fresh seeds and
no other outer interior information. All four use the same
registered finite sweep length \(t\) for that \(Q\).
Write \(m_Q=E[u\mid Q]\) and \(a_Q=E[P^Q_0\mid Q]\).
The NA1r identities are
\[
 \begin{split}
 L_Q&=\tfrac12 E[(F^Q_0-F^Q_1)^2]
      =W_Q-E\operatorname{Var}(K_Q^t u\mid Q),\\
 U_Q&=E[(u-P^Q_0)(u-P^Q_1)]
      =W_Q+\|a_Q-m_Q\|_2^2 .
 \end{split}                                                     \tag{4}
\]
The first uses conditional invariance and independent seeds;
the second uses the exterior-only conditional independence.
Consequently \(L_Q\le W_Q\le U_Q\), and
\(\|a_Q-m_Q\|_2^2\le U_Q-L_Q\). Equation (1) also shows
\[
 E=W_C-W_S,\quad
 \max(0,L_C-U_S)\le E\le\min(1,U_C-L_S).             \tag{5}
\]
The two subtraction directions differ and must be kept as shown.

Let \(a(C,Z)=a_S\) be the mean of the reset-only backward
predictor at the registered finite length. Define
\(V_a=\|(I-P_H)a\|_2^2\). For a fresh exact \(H\) redraw of
\(Z_1\), use four independent reset-only predictors
\(P_{00},P_{01},P_{10},P_{11}\) at the same \(t\), pinned
endpoints \(C,Z_j\), coordinate frame and probe definition.
Their conditional independence includes independence from the
outer \(u\) and from the random decisions inside the \(H\) redraw,
given the actual endpoints. Then
\[
 V_a= \tfrac12 E[(P_{00}-P_{10})(P_{01}-P_{11})].                \tag{6}
\]
The two base predictors \(P_{00},P_{01}\) also serve as the
\(S\)-only predictors in the upper bracket \(U_S\) of (4).
All four reset predictors use disjoint streams even when the
two endpoint configurations coincide.

Set \(\delta=U_S-L_S\). By orthogonal projection contraction
and the reverse triangle inequality,
\[
 \left|\sqrt V-\sqrt{V_a}\right|
 \le \|(I-P_H)(g-a)\|_2
 \le \|g-a\|_2\le\sqrt{\delta}.                        \tag{7}
\]
Thus one useful directed interval is
\[
 \begin{split}
 V_L&=[\max(0,\sqrt{V_a}-\sqrt\delta)]^2,\\
 V_U&=\min(E_U,(\sqrt{V_a}+\sqrt\delta)^2),\\
 E_L&=\max(0,L_C-U_S),\qquad E_U=\min(1,U_C-L_S).
 \end{split}                                                     \tag{8}
\]
In exact expectation \(E_L\le E\le E_U\), \(V_L\le V\le V_U\).
For \(E_U>0\) the quotient lower \(V_L/E_U\) is valid when
\(E>0\); a positive \(V_L\) itself establishes \(E>0\).
If \(E_L>0\), the quotient upper is \(\min(1,V_U/E_L)\).
Otherwise the denominator is not certified positive by (5).

This construction pays predictor bias through the measured
NA1r bracket width. The approximate conditional mean can
differ from the exact auxiliary \(g\). It does not
require the two \(Q\) bracket kernels to have the same free
link set. Within each \(Q\), however, the two equilibrium
and two exterior predictors must use the same conditional
specification; the \(S\) predictors in (6) and in (4)
must be identical in law at each fixed \(t\).

If exact \(H\)-redraw is too costly, a second directional
bracket is available in principle using the same projections:
apply NA1r to the deterministic function \(a(C,Z)\) under
the \(H\) conditional law, using two independent reset
backward predictors to estimate each repeated value
of \(a\). For an equilibrium-start \(H\)-fork pair with
slices \(Z_1,Z_2\), the signed product
\(\tfrac12(P_{10}-P_{20})(P_{11}-P_{21})\) estimates the
\(H\) lower bracket exactly in expectation when the
\(H\) transition is conditionally invariant. For two
independent \(H\)-only predictors with slices \(Z_1',Z_2'\),
use independent original-slice predictors \(P_{00},P_{01}\)
and prime-predictors \(P'_1,P'_2\). Their signed product
\((P_{00}-P'_1)(P_{01}-P'_2)\) estimates the upper bracket.
Use both bounds for \(V_a\) in (7). This optional alternative
would require a separate prospective execution registration.
The first proposed pilot uses an exact small \(H\) rejection redraw.

## 4. Small finite conditional geometry

Fix an even \(4^3\) spatial torus and time period 8, direction 0
as time. Take \(C\) at time 0, \(X\) at time 2, \(Z\) at time
3, and a later queried slice at time 5. The free window is
\(T=\{3,4,5\}\), strictly between \(X\) and the next \(C\).
The early test is the single normalized real trace of the
positively oriented (1,2)-plaquette based at time 2, spatial
origin, with no flow. All test and color coordinates are fixed
before data. This is a small finite lattice, not a proposed
choice of physical volume or cutoff trajectory.

Choose the positive spatial direction-1 links with even
spatial tail parity. On the even torus there are 32 such
links per row, and opposite parallel edges of a spatial
plaquette have opposite tail parity. Only these columns
on the three rows are free given \(H\); all temporal links
are pinned. The full three-row window contains 96 free
links. This is an instance of the PAIR1b color condition
and includes input and output times separated by two.

The backward \(S\)-bridge has three temporal slabs (0,1,2)
of 64 temporal links each, and two interior spatial rows
(1,2) of 192 spatial links each, for 576 free links.
The two complete fixed spatial slices supply endpoint
staples. The \(C\)-only opened ring leaves all seven
other spatial rows and eight temporal slabs free, hence
1856 free links. The full outer torus has 512 sites,
2048 positive links.

Given \(H\), different selected columns are exactly
independent. For one column the joint density is
\[
 \text{const.}\ \prod_{j=3}^5 e^{b_j\cdot x_j}\,
 e^{\beta[x_3\cdot O_3x_4+x_4\cdot O_4x_5]} .                \tag{9}
\]
Here \(b_j\) includes all fixed spatial plaquette staples
and the appropriate fixed temporal boundary staple at
each endpoint; \(O_j\) is determined by the pinned temporal
links. In the first design c27758dd6, three independent
single-site biased Haar proposals with fields \(b_j\) were
accepted jointly with probability
\[
 \exp\{\beta(x_3\cdot O_3 x_4+x_4\cdot O_4x_5-2)\}.           \tag{10}
\]
This ideal sampler has minimum acceptance \(e^{-4\beta}\),
about \(7.1\,10^{-5}\) at the benchmark. The following
prospective amendment selects a more efficient rejection
sampler for the same exact conditional law.

### 4a. Integrate the endpoints and absorb the affine chords

Put \(y=x_4\). Given \(y\), the two endpoint spins are
independent biased Haar with fields
\[
 f_3(y)=b_3+\beta O_3 y,\qquad
 f_5(y)=b_5+\beta O_4^\mathsf T y.
\]
Integration gives the middle marginal
\[
 p(y)\ \propto\ e^{b_4\cdot y}\,
                  Z(|f_3(y)|)\,Z(|f_5(y)|) .                    \tag{10a}
\]
The endpoint fields retain their actual fixed temporal
rotations. For \(j=3,5\) put \(D_j=|b_j|\) and, when
\(D_j>0\), let
\[
 a_3=O_3^\mathsf T b_3/D_3,\qquad
 a_5=O_4 b_5/D_5,\qquad t_j=a_j\cdot y .
\]
Define
\[
 h_j(t)=\log Z\!\left(\sqrt{D_j^2+\beta^2+2D_j\beta t}\right),
 \quad c_j=\frac{h_j(1)+h_j(-1)}2,\quad
 s_j=\frac{h_j(1)-h_j(-1)}2 .
\]
For \(D_j=0\), take \(c_j=\log Z(\beta)\) and the vector
\(s_j a_j=0\); the axis need not be chosen.

By the verified PAIR1b 179b550f1 §1 affine-chord defect,
at \(119/50\le\beta\le12/5\) each residual obeys
\[
 r_j(y)=h_j(t_j)-c_j-s_j t_j\ \in[0,21/50] .
\]
This is uniform in the two endpoint fields and their
possibly distinct rotated axes. Consequently the exact
middle marginal is a biased Haar tilt with effective field
\[
        B_*=b_4+s_3 a_3+s_5 a_5
\]
multiplied by the residual factor \(e^{r_3+r_5}\).
Draw \(y\) with tilt field \(B_*\) and accept with probability
\[
        \exp(r_3(y)+r_5(y)-21/25).                       \tag{10b}
\]
An accepted \(y\) has exactly the density (10a). Independently
draw the two endpoints with the fields \(f_3(y),f_5(y)\)
above. Their normalized conditional densities then recover
the joint law (9), including all correlations within that
column. In fact the two endpoint normalizers generated in
(10a) cancel those in the sampled endpoint conditionals.
Different columns may be processed independently; none of
these steps uses a discarded original free spin. The returned
full \(Z_1\) keeps the nonselected spatial links at time 3,
and its selected links come from these exact joint draws.

The exact acceptance probability of every middle proposal
is at least \(e^{-21/25}>0.43\); \(\exp(21/25)<58/25\)
follows by summing its positive exponential series through
degree five and bounding the remaining terms by the first
omitted term times \(1/(1-3/25)\). At \(\beta=0\) the
middle and both endpoints are Haar and the zero-envelope
proposal accepts immediately. No use of the benchmark
chord bound is necessary there.

### 4b. Numerical envelope, stable normalizers and acceptance

The ideal algorithm uses exact exponential tilts and an
exact comparison against an independent uniform variate.
The effective tilt generally has irrational components.
For an implementation with a representable field \(\widetilde
B\), require an outward error certificate
\[
          \|\widetilde B-B_*\|\le\epsilon,\qquad
                      \epsilon=2^{-30}.
\]
This may be proved using the sum of componentwise maximum
absolute errors, which bounds the Euclidean error. With
the exact tilt at \(\widetilde B\), use the corrected log
acceptance
\[
 \begin{split}
 \log p_{\rm mid}(y)
 &= b_4\cdot y+\log Z(|f_3(y)|)+\log Z(|f_5(y)|)
       -\widetilde B\cdot y-c_3-c_5-(21/25+\epsilon)\\
 &= r_3(y)+r_5(y)+(B_*-\widetilde B)\cdot y
       -(21/25+\epsilon).
 \end{split}                                                     \tag{10c}
\]
This is at most zero and at least \(-21/25-2\epsilon\).
The accepted density remains (10a), independent of the
choice of certified proposal field. Its uniform acceptance
bound still exceeds \(43/100\), since
\[
 \exp(21/25+2\epsilon)
 <\frac{58/25}{1-2\epsilon}<100/43 .
\]
If fields are evaluated exactly, use \(\epsilon=0\) in
(10b). A finite precision implementation uses (10c), with
a certified envelope and the represented proposal field
it actually samples. It must not silently approximate the
effective field and retain the uncorrected envelope.

The slope is well behaved at small \(D_j\). Since
\(|(\log Z)'|\le1\), \(0\le s_j\le \min(D_j,\beta)\).
If \(D_j\) is too small for reliable division by it, the
entire slope vector can be bounded by \(D_j\) and omitted
from the proposal field provided its full error is charged
to the \(\epsilon\) certificate. Use a fixed accounting
of all contributions to that certificate, including the
fixed-field extraction, rotations, slope evaluations and
representation of the summed field. The acceptance formula
(10c) evaluates actual endpoint squared radii directly
and needs no division by a small \(D_j\).

The same method corrects a represented endpoint proposal
field \(\widetilde f_j\) certified within \(\epsilon\) of
the exact conditional field \(f_j(y)\). Draw using
\(\widetilde f_j\) and accept with probability
\[
             \exp((f_j(y)-\widetilde f_j)\cdot x_j-\epsilon).
                                                                    \tag{10d}
\]
This yields exactly the endpoint tilt in the ideal
rejection law, with acceptance at least \(e^{-2\epsilon}\).
The two endpoint corrections use independent streams.
They require no evaluation of endpoint normalizers beyond
those already needed to draw the middle.

For a rigorous normalizer enclosure, probability Haar on
\(S^3\) gives
\[
 Z(r)=\frac{2I_1(r)}{r}
 =\sum_{k=0}^\infty\frac{(r^2/4)^k}{k!(k+1)!},\qquad Z(0)=1.
\]
The identity also follows by expanding the exponential and
using the even axial Haar moments
\((2k)!/[4^k k!(k+1)!]\). In the fixed three-column window,
endpoint fields \(b_3,b_5\) have at most five fixed
staples and the middle field has at most four. Thus
\(D_j\le5\beta\), and all arguments of \(Z\) are at most
\(6\beta\le72/5\). The exact effective field also has norm
at most \(6\beta\) by the slope bound. Use the positive
series in \(w=r^2/4\in[0,1296/25]\); this avoids a
division by \(r\) and is stable at \(r=0\).

If \(a_k=w^k/[k!(k+1)!]\) and the sum is retained through
\(K\), the exact omitted sum is between zero and
\[
       \frac{a_{K+1}}{1-\rho},\qquad
          \rho=\frac{w}{(K+2)(K+3)}<1 .
\]
With outward argument intervals use the lower sum at the
lower endpoint and the upper tail bound at the upper
endpoint. In particular \(K=64\) gives \(\rho<1/80\) over
the entire stated field range. An adaptive precision
evaluation can increase the truncation if required. For
\(\log Z\), reduce a positive argument by a power of two
to \([1,2]\). On this interval use
\(\log x=2\sum_{m\ge0} z^{2m+1}/(2m+1)\),
\(z=(x-1)/(x+1)\), and bound the tail after degree
\(2M+1\) by \(2|z|^{2M+3}/[(2M+3)(1-z^2)]\).
The same series at \(z=1/3\) encloses \(\log 2\).
Monotone outward operations on rational endpoints give
a stable \(\log Z\) enclosure including zero field,
nearly equal chord endpoints and cancellations. These
are prescribed arithmetic bounds, not a measured
implementation error.

For ideal rejection, use independent uniform bits and
refine both the variate interval and the directed log
acceptance enclosure until the comparison is separated.
This terminates almost surely with an ideal continuous
uniform, since equality has probability zero. A finite
precision or refinement cap in code must abort on an
unresolved comparison or carry a separately proved error
allowance; it cannot pick a side of an ambiguous interval,
clip a computed residual, or silently replace the acceptance
probability by its rounded midpoint. Verify the envelope for
the actual represented proposal, the input-quaternion and
rotation arithmetic, and both endpoint field corrections.
An exact rejection comparison alone does not make a
finite-precision Kennedy-Pendleton draw or a finite
pseudorandom stream an exact continuous tilted-Haar oracle.
The probability identity is exact for the ideal oracle;
the numerical implementation still requires its own
sampler, quaternion-normalization and random-bit audit.

Prospective arithmetic controls include \(D=0\),
\(D=\beta\) with a canceled field, very small nonzero
\(D\), the largest field range \(D=5\beta\), two distinct
and opposed axes, and noncommuting temporal rotations.
Independently enclose all chord endpoint normalizers and
the corrected acceptance logarithm by positive series
with exact tail bounds. Reconstruct the three-spin
joint weight on fixed exact quaternion inputs and check
the endpoint normalizer cancellation. Check zero-coupling
acceptance one, residual/envelope inequalities, field
certificate rejection on deliberately understated error,
and unresolved-comparison behavior. Source, rounding
procedure and test fixtures will freeze before any
calibration or terminal data.
## 5. Fixed prospective pilot contract

This is a design freeze only, requiring an independently reviewed
source and fresh actual dispatch before execution. The exact ideal
large-bridge sampling in section 2 is not supplied by current code.
The practical route uses the finite-chain brackets (4)-(8).

**Cells and starts.**

- Algebra gate: independently enumerate the exact rational fixture
  in section 6, including the conditional-independence mutations,
  before any Wilson data.
- Haar calibration \(\beta=0\), 64 independent outer Haar roots,
  one heat-bath sweep for each of the four \(C\) and six \(S\)
  paths. The conditional Wilson law is then independent Haar on
  free links, so the exact auxiliary expectations satisfy
  \(E=V=0\), \(L_Q=U_Q=W_Q=E[u^2]=1/4\).
  The individual signed products remain signed and random.
- Benchmark pilot \(\beta=11949/5000\), four independent outer
  streams, two identity starts and two Haar starts, 256 complete
  heat-bath sweeps of thermalization and 32 sweeps of separation,
  16 roots per stream (64 total). Use heat bath only. For each
  root run the four \(C\) and six \(S\) paths, checkpoints 16
  and 64 sweeps using the same independently seeded paths for
  both checkpoints. Keep one independently redrawn \(H\) window
  per root, shared across checkpoints. The thermalization and
  separation are fixed diagnostics, not proof of outer equilibrium.

The six \(S\) paths are two equilibrium-start backward forks at
the observed \(Z_0\), two reset-only predictions given \(C,Z_0\),
and two reset-only predictions given \(C,Z_1\). The four \(C\)
paths are two equilibrium-start forks and two reset-only
predictions given \(C\). Initial reset is identity on **all**
free links of the specified arc or ring, with the endpoint
spatial frames copied exactly. No partial reset, alignment,
flow, or dependence on the discarded interior.

Use distinct registered stream identifiers for outer draws,
each path role, root index, H column and proposal attempt;
e.g. reserve master namespace 7326123400 with disjoint cell
and role IDs fixed at source freeze. No paired common-seed
coupling is used for independent replicas. Use the same
native quaternion convention and exact pinned endpoint frames
for all backward calls. Audit counter range and collision
freedom before dispatch.

Per H column cap the selected middle proposal search at 128
attempts. Under the ideal law the uniform acceptance is greater
than \(43/100\) even with the certified proposal-field correction.
For 64 roots and 32 columns, the union failure bound for exhausted
middle proposals is
\[
             2048(57/100)^{128}.
\]
If the represented endpoint correction is used, cap its
rejection search separately at eight attempts per endpoint.
The corresponding union failure bound is at most
\[
             4096(1-e^{-2\epsilon})^8\le4096(2\epsilon)^8 .
\]
These are bounds for the outer rejection loops, using ideal
tilt proposals and exact acceptance comparisons. A cap inside
the underlying tilt sampler or on directed comparison refinement
requires its own accounting. Record middle and endpoint
attempt counts and every inner sampler/comparison cap status.
A cap hit, failed pin/invariance control, or resource failure
stops the entire cell, retaining partial data. Do not discard
that trajectory, substitute a conditional chain draw or add
a retry. Any conditioning on completion must be accounted for
using the total failure probability if claiming a rigorous
expectation enclosure. Floating heat-bath, field and random-bit
implementation error remains separately audited.
**Output and reduction.** Retain signed scalar observations
per outer root, chain, checkpoint, test and role:

    u; S_eq0,S_eq1; S_reset00,S_reset01,S_reset10,S_reset11;
    C_eq0,C_eq1; C_reset0,C_reset1

Also retain H attempt summaries and exact pinned link, mask,
and source/hash metadata. Store enough frame/seed information
to reproduce a root on the immutable implementation. For each
root form the five signed or nonnegative components
\(L_C,U_C,L_S,U_S,V_a\) by (4) and (6). Do not divide within
a root. Average each equally over outer roots, then use (5)
and (8) on these averaged quantities. Keep estimates and their
joint outer uncertainty, not clipped products. The products
share roots and some branches; error analysis must keep the
entire set of observations from each root together.

At the benchmark report 16 contiguous outer blocks of four
roots (four blocks per chain), with complete delete-block
reduction at each checkpoint and chain-specific means
including hot/cold split. Report signed components and
their errors, the directed-bound plug-in estimates if defined,
and the paired covariance. The uncertainty display can use
three outer block SE for each of the five components, forming
conservative interval arithmetic for the nonlinear bounds:
lower \(E\) uses a lower \(L_C\) and upper \(U_S\), upper \(E\)
uses upper \(U_C\) and lower \(L_S\), and the largest plausible
\(\delta\) uses upper \(U_S\) minus lower \(L_S\).
For \(V_a\), use lower/upper component estimates for the
square-root endpoints. Intersect the displayed intervals for V_a and delta with their
exact nonnegativity constraints before taking square roots.
A negative lower display alone can therefore give zero as a
lower bound. If an entire interval contradicts nonnegativity,
or any delete-block calculation is undefined, retain the
original components and report the affected display unresolved.
Never truncate individual sample products.

The three-SE display is descriptive, without a proved coverage
probability for the correlated outer chain. With truly IID
equilibrium roots an alternative simultaneous bounded-variable
concentration interval can be preregistered: the lower-bracket components
have range [0,2], the upper-bracket products [-4,4], and
the exposure product [-2,2]. For N IID roots and a total
error level alpha, the simultaneous union-bound Hoeffding
radius for a component with range width w is
w sqrt(log(10/alpha)/(2N)). No such independence assumption
is available for the finite benchmark outer chains.

Predictions and decision: exact Haar expectation has zero
auxiliary \(E,V\) and no ratio. Benchmark monotonic projection
bounds hold in exact expectation if outer equilibrium,
conditional invariance and independent redraw assumptions hold.
No benchmark exposure threshold is predicted. A positive lower
display of both \(E\) and \(V\) at the frozen 64-sweep checkpoint
would identify a promising auxiliary probe; if the display
does not separate them from zero the pilot remains unresolved.
Report both checkpoints, including any wide or failed bracket.
No additional roots, tuning length, color, test, or seed after
examining this pilot without a separate prospective amendment.
Even a positive display is an exploratory ordinary-Wilson
result; the CL score and actual-law exposure estimate remain open.

## 6. Exact finite probability controls

Let \(C,Z\) be independent fair signs, with \(u\in\{-1,+1\}\)
distributed so that \(g(C,Z)=(C+Z)/2\): if \(C=Z\), set \(u=C\);
if they differ, choose \(u\) a fair sign. Let \(H=(C,u)\).
It contains the early observed test. Then
\[
 A=1/2,\quad D=1/4,\quad E=1/4,\quad
 B=1/3,\quad V=1/6,\quad V/E=2/3.                       \tag{11}
\]
For example, conditional on \(C=1\), \(u=1\) has probability
3/4 and \(E[g\mid C=1,u=1]=2/3\); for \(u=-1\) the mean
is zero. The reflected \(C=-1\) case gives the same variance.
These values supply a complete finite enumeration for the
ideal products (2), symmetric product (3), and (1).

The wrong B product that reuses the original observed \(u\)
has expectation \(E[uP_Hg]=1/2\), and falsely produces
\(V=0\). Reusing \(Z_0\) as the second \(H\) slice instead of
redrawing also falsely produces zero exposure. Using a kernel
with no refresh and two observed-interior predictions for A
would give \(E[u^2]=1\) instead of \(A=1/2\).
All are separate conditional-independence mutation controls.

For a finite-chain control take \(K_Q=(I+\pi_Q)/2\) on \(u\),
where \(\pi_Q\) is the exact conditional-refresh kernel,
length one, and reset to \(u=1\). Thus \(a_Q=(1+m_Q)/2\).
The exact \(S\) values in (4) are
\[
 W_S=1/2,\quad L_S=3/8,\quad U_S=7/8,\quad
 \|a-g\|^2=3/8,\quad \delta=1/2,\quad V_a=1/24.
\]
For \(C\), \(W_C=3/4,\ L_C=9/16,\ U_C=17/16\).
The directed E bracket is \([0,11/16]\) and the
sqrt-residual exposure bound contains \(1/6\). The reset
predictor is allowed even in a conditional problem in which
the reset sign is outside the equilibrium support; the upper
identity depends only on independence. With complete refresh,
i.e. \(K_Q=\pi_Q\), the two fork brackets collapse to their
true values, \(\delta=0,\ V_a=1/6\), and (8) gives exactly
\(E=1/4,V=1/6\). These fixtures are prospective paper-derived
values; an independently written complete enumeration and
mutation run remains required before physical simulation.

## 7. Implementation and resource feasibility

Reuse, on a separate research prototype, the independent-role
fork extraction/reset and frozen phase structure from NA1rp
f0cbebf1c/123936840 (Rust/lattice-gauge/examples/na1_forks/mod.rs
and CUDA na1_window.cu), and its signed product/outer-root
reduction. Its current cube masks are hypercubes and do not
represent the rectangular temporal bridge. A new audited
geometry adapter must generate the explicit lists of free
links and their six staples for both endpoint-slice masks,
the outer torus, and the independent color windows. Validate
pin hashes before and after every sweep, all required temporal
links, both endpoint spatial slices, and no spatial or
temporal plaquette interaction within a simultaneous class.

GLUE6r 4b56583dc (with pinned GLUE3 quaternion and Philox
header) supplies a verified positive-link geometry and
single-quaternion tilt draw, including noncommuting native
orientation. Use independent single-link draws and disjoint
branch seeds; do not reuse its paired common-output coupling.
For H rejection derive the external staple fields by explicit
plaquette geometry, omitting the two internal temporal
couplings and retaining boundary staples. Add exact small
rational noncommuting field/rotation controls, the directed
normalizer and corrected-envelope audit of section 4b,
beta-zero Haar acceptance, fixed-frame pin tests, and complete
finite enumeration (section 6) before any benchmark data. Independently
verify the fork layout, both bridge mask cardinalities, source
hashes and the complete signed reducer, including the wrong
observed-u B and shared-seed mutations.

The proposed benchmark fixed update count, excluding the
variable H rejection search, is
\[
 \begin{split}
 {\rm outer}&=4(256+16\cdot32)\cdot2048=6{,}291{,}456,\\
 {\rm inner}&=64\cdot64(6\cdot576+4\cdot1856)=44{,}564{,}480.
 \end{split}
\]
Thus 50,855,936 single-link heat-bath updates. The beta-zero
one-sweep control uses 696,320 inner updates. The selected H
redraw processes \(64\cdot32=2048\) independent columns,
conditionally on the 64 root exteriors. Its expected number
of middle tilt proposals is at most \(2048e^{21/25}\)
(under 4752) with exact fields, or less than \(204800/43\)
(under 4763) with the certified proposal correction.
There are 4096 accepted endpoint draws, with total expected
endpoint proposals at most \(4096e^{2\epsilon}\) if correction
(10d) is used. Thus fewer than 8859 expected tilt proposals
in total under the corrected ideal algorithm, compared with
the original worst-case expected count \(6144e^{4\beta}\)
(about 87 million). At zero coupling exactly 6144 tilt
proposals suffice. The bounds count calls to the tilt oracle,
not its own internal rejection attempts.

There are four static chord endpoint arguments per column
(8192 normalizer evaluations) and two dynamic endpoint
arguments per middle proposal (fewer than 9526 expected with
correction), totaling under 17718 expected normalizer arguments.
Precision refinement may repeat evaluations. The stationary
field certificate and acceptance comparisons need independent
arithmetic calibration before authoritative runtime estimates.
The new 128-attempt middle cap and optional eight-attempt
endpoint cap correspond to at most \(2048(128+16)=294912\)
outer tilt calls before a cap failure. The per-column caps,
fresh streams and whole-cell failure rule handle the tail.
Device copies of 64
roots and 10 full 2048-link binary64 quaternion replicas per
root would occupy about 44 MiB together, before geometry and
scratch. The geometry is small and no dense transfer matrix
is required. Batching independent roles over roots can avoid
underfilled single-bridge launches.

Capacity reference only: the NA1rv confirmation 248f10466
at beta 2.3235 ran 231.88 seconds on the desktop RTX3060
with 1775 roots, 64 cubes, 80 inner heat-bath sweeps and
additional over-relaxation. Source n=2 means 64 updated
links per cube. Its 24^4 outer torus, 500 thermalizing sweeps,
five outer sweeps per root and four inner fork roles
correspond to approximately 14.77 billion heat-bath link
updates (plus the separately present over-relaxation updates),
an aggregate order of 64 million heat-bath updates per
second in that large batched binary. The GLUE6r T1 mixture
receipt 349059ec7 used 128 trials of either 24,771 or
30,471 paired events per trial, with 0.44-0.60 seconds per
cell on the desktop RTX3060, an aggregate order of
5-9 million paired events per second including other cell
work. These are distinct workloads and machine observations.
They support considering a modest batched implementation but
do not predict speed for many small pinned masks or
variable-length rejection, especially when the GPU is shared.

A later source registration should explicitly bound a single
synthetic calibration and benchmark cell (suggest 180 s
calibration, 600 s benchmark, 512 MiB explicit device cap,
one GPU only if the current scheduler and fresh ym-mon
permit). Record actual mask/batch counts, memory, every H
attempt count and completed root, wall time and all raw
outputs. Any timeout or failed independence, stationarity
control or exact geometry gate is retained as unresolved.
No hardware is allocated by the present paper design.

## 8. Remaining obstacles and provenance

Exact independent full \(C,Z\) and \(C\)-conditioned large-bridge
draws are the blocker for using (2) directly. Uniform product
Haar rejection on hundreds or thousands of free links has
an action-dependent acceptance budget exponential in the
number of touching plaquettes; there is no established
efficient exact whole-bridge sampler in NA1 or GLUE6r.
The directional bracket (4)-(8) addresses finite conditional
mixing bias in expectation with exact outer equilibrium,
while the small H color admits (10a)-(10d). It cannot certify a
finite outer Markov chain's equilibrium or the original CL
mixture score. A wide bracket can therefore remain unresolved
even after successful arithmetic and sampler controls.

The variance decomposition, conditional replicate products
and projection inequalities are classical. The NA1r
forked-energy note gives the prior program derivation
and records nested-simulation and pick-freeze provenance
(Sun, Apley and Staum, Operations Research 59 (2011),
998-1007; Goda arXiv:1605.05454). No novelty claim for
these probability identities is made. The proposed application
uses PAIR1b's exact Wilson color exterior and PAIR1e's
window geometry with an auxiliary test, and leaves the
actual-score exposure requirement of PAIR1b (10) unresolved.
