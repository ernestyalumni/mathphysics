# R552 Maxwell output-frame independent review and temporal loss calibration

## Result

**Accept with clarification** the exact Gaussian control at 1b23412ac.
The output-frame precision bound, entropy tensorization, and local
Markovized posterior contraction are valid on the stated noncompact
gauge bridge. Linear pinned data on earlier spatial slices are compatible
with the transverse Schur complement. The same assertion for an
arbitrary collection of temporal-connector pins reaching the current
slice would require separate justification.

For a long-wavelength transverse mode the relative temporal information
loss in the bulk of the periodic bridge is of order a/P per fine step,
where a is the mesh and P the physical temporal period. This occurs with
the same uniform entropy and local posterior constants. All nonzero
transverse modes on a physical cubic torus of side proportional to P
give a total opposite-end conditional mutual information of order
P^{-2} for each fixed positive probe delay. Thus the CJ memory premise
can hold in this massless model. Its additional CI sign remains a
separate requirement.

## Labels

**Independent same-family review; conjectured additions pending source
review.** Source claims from 1b23412ac Sections 1–3, CL Sections 1–3,
CJ Section 3, CN Section 6 and CS. The Gaussian Green function and
entropy dissipation identities below are directly derived.

## Evidence

### 1. Gauge normalization and conditional precision

For a temporal link let Delta A denote the consecutive spatial-link
difference. Decompose it into its transverse projection P Delta A
and its gradient part d_0 u, taking u mean zero. Since d_0^*d_0 is
strictly positive on the mean-zero scalar space,
\[
 \int_{\phi\perp1} e^{-\beta\|\Delta A-d_0\phi\|^2/2}\,d\phi
 = \frac{(2\pi/\beta)^{(\dim C^0-1)/2}}
         {\sqrt{\det'(d_0^*d_0)}}e^{-\beta\|P\Delta A\|^2/2}.
\]
The shift u is absorbed exactly. Removing the constant part of each
temporal connector is necessary for this finite integral; it carries
no dependence on the endpoint link variables. The preceding spatial
gradients disappear in the integrated action because d_1d_0=0.
Fix their arbitrary volume once, without removing the transverse
harmonic components. With two fixed endpoints, the temporal quadratic
on these harmonic components is a finite positive Dirichlet quadratic.
The other time arc has constant weight as a function of the current
slice once the two actual endpoint slices are fixed.

The earlier-arc precision on PX is its Schur complement B of a positive
Dirichlet quadratic form. Its upper bound I on the transverse space
follows equally by holding every earlier fluctuation at zero in the
minimum defining the Schur complement: only the last temporal face
touches the terminal fluctuation, and the current spatial term is
excluded. Earlier fixed spatial linear coordinates restrict the
earlier variables to an affine subspace. Integrating a decoupled
gradient space in the presence of such restrictions gives a constant
density on the compatible transverse affine constraints (by linear
decomposition of the constraint map), with a constant determinant on
its range. Restricting to these allowed earlier transverse
fluctuations preserves the same upper bound B<=I. This includes raw
earlier spatial coordinate pins with the last incoming mean-zero
connector still integrated. The transverse conclusion does not extend
by this argument to arbitrary fixed connectors adjoining X: fixing
the incoming connector itself, for example, restores a gradient
quadratic on X before the outgoing frame is selected. The reviewed
Gaussian history statement concerns earlier spatial slices.

In the frame where the outgoing connector is fixed, do not quotient
the current spatial gradients. They have finite conditional
fluctuations due to the outgoing temporal term. The result is
\[
 A=I+d_1^*d_1+PBP,\qquad I\preceq A,\qquad
 A_{ee}=5+\langle e,PBP e\rangle\in[5,6].
\]
Each spatial link belongs to exactly four spatial plaquettes on the
stated torus, each with incidence coefficient of modulus one. This
verifies the diagonal count. Three independent colors make the
one-link diagonal a scalar multiple of the color identity.

### 2. Entropy and posterior verification

Set G=beta A. In whitened coordinates, the orthogonal conditional
direction of one link block is the range of G^{1/2}E_e. Its projector
is the reviewed formula. For any vector v,
\[
 \sum_e \langle v,P_e v\rangle
 \ge \frac{\|G^{1/2}v\|^2}{\max_e\|E_e^*G E_e\|}
 \ge \|v\|^2/6.
\]
This uses a true partition of coordinate indices, including all
three colors per block if present. Integrate the OU gradient bound
for each orthogonal conditional expectation to obtain
\(\sum_e\operatorname{Ent}(K_e f)\le(m-1/6)\operatorname{Ent}(f)\)
for m blocks. Subtracting from m times the original entropy gives
precisely approximate tensorization with constant 6. For the
extension to general entropy-finite densities, truncate and
renormalize f, use convergence of the truncated entropy (positive
tail integrable and the negative part bounded), then condition and
use the corresponding entropy convergence for each conditional
density. For the latter, the unnormalized truncations and their
conditional expectations increase pointwise and their entropy
converges by monotone convergence on the positive part and bounded
convergence on the negative part. Smooth the bounded truncations
by OU before taking their limit. This avoids assuming ordinary
differential smoothness of the probe posterior. The inequality
applies to arbitrary probe posteriors dominated by the stated
Gaussian law, by integration over the probe, with the trivial
extended inequality when the right side is infinite.

Revealing the full past Gaussian fields and the incoming connector
changes the conditional local precision from beta Aee to 6 beta:
the outgoing and incoming temporal unit quadratics and the four
spatial unit quadratics all contribute independently. The joint
law before this reveal is Gaussian after the gauge-volume convention
above. For one color
\[
 \frac{\operatorname{Var}(X_e\mid{\rm past,base})}
      {\operatorname{Var}(X_e\mid{\rm base})}=\frac{A_{ee}}6.
\]
Canonical correlation follows from the conditional covariance
identity after whitening. The same eigenvalue applies for three
colors. The Gaussian channel factors through a standard Gaussian OU
channel with correlation at most sqrt(1/6); a remaining Gaussian
linear channel can only further contract relative entropy. For
completeness the OU entropy contraction follows by the Fisher
representation and
\(I(P_{t+s}f)\le e^{-2t} I(P_s f)\) from Gaussian gradient
commutation and conditional Cauchy–Schwarz, integrating over s.
The resulting information coefficient <=1/6 is therefore valid
even for a nonlinear Markovized probe. It is about the synthetic
probe conditionally independent of the past given the complete
current input, not the ordinary earlier probe after its same
history variables have been included in the context.

### 3. Exact scalar mode bridge

Take a single transverse real spatial Fourier coordinate of curl
eigenvalue lambda>0, with consecutive fine-time scalar fields x_j.
Observe the slice at time 0 and time N identified with the same
fixed slice C, so the conditional covariance of the intervening
mode has Dirichlet ends. Let r<i<N be the earlier probe time and
current time. Write omega>0 with cosh omega=1+lambda/2. The inverse
of the tridiagonal precision, by solving the homogeneous recurrence
away from its source and matching the unit jump, is
\[
 G_{ij}=\frac{\sinh(i\omega)\sinh((N-j)\omega)}
 {\beta\sinh(\omega)\sinh(N\omega)}\quad(i\le j).
\]
Pinned endpoint values only change the mean. The ratio of cross
covariance to marginal variances gives
\[
 q_i^2=\frac{\sinh(r\omega)\sinh((N-i)\omega)}
              {\sinh(i\omega)\sinh((N-r)\omega)},\qquad
 E_i=I(x_r;x_i\mid C)=-\tfrac12\log(1-q_i^2).             \tag{1}
\]
The exact one-step loss to the adjacent output is
\[
 L_i=\tfrac12\log\frac{1-q_{i+1}^2}{1-q_i^2},\qquad
 \frac{q_{i+1}^2}{q_i^2}
  =\frac{\sinh(i\omega)\sinh((N-i-1)\omega)}
         {\sinh((i+1)\omega)\sinh((N-i)\omega)}.           \tag{2}
\]
This is the bridge's actual one-sided memory, without resetting the
past or changing the periodic ensemble. The limit omega=0 is the
ordinary pinned Gaussian random walk, with the sinh ratios replaced
by ratios of their arguments.

Let a be the lattice spacing, P=aN the fixed physical period,
D=ar the fixed probe duration, t=ai and mu=omega/a.
Take cutoff first at fixed P and spatial physical size; e.g. mu
converges to the norm of the physical wave vector. At t in (D,P),
(1) remains exact with physical arguments mu D, mu t, mu P.
Fine-step physical loss has the limit
\[
 \frac{L_i}{aE_i}\longrightarrow
 \mu[\coth(\mu t)+\coth(\mu(P-t))]
 \frac{q^2(t)}{(1-q^2(t))[-\log(1-q^2(t))]}.             \tag{3}
\]
To prove this, differentiate log q^2(t) in (1), then E(t),
and use the mean value theorem for the fine step. No covariance
or entropy prefactor of beta remains.

In a cubic physical spatial torus of side ell(P) with
ell(P)/P -> alpha in (0,infinity), choose a nonzero fixed
integer momentum mode m. After the cutoff return,
mu P -> nu_m=2 pi |m|/alpha as P increases. For bulk
t/P -> theta in (0,1), with fixed D, one obtains
\[
 q^2(t)=\frac{D}{P}
    \frac{\nu_m\sinh((1-\theta)\nu_m)}
              {\sinh(\theta\nu_m)\sinh\nu_m}
           +o(P^{-1}),\qquad E(t)\asymp D/P.
\]
In (3) the last rational-log factor tends to one, so
\[
 \lim_{P\to\infty}P\lim_{a\to0}\frac{L_i}{aE_i}
       =\nu_m[\coth(\theta\nu_m)+\coth((1-\theta)\nu_m)].
                                                               \tag{4}
\]
Thus relative decay over a physical time in the bulk is of
order 1/P, not bounded below by a positive physical constant.
Here each cutoff limit is inside the corresponding period
limit. Equations (1)–(4) concern a fixed mode and require no
infinite-volume noncompact gauge probability.

### 4. The local Gaussian comparison can be exact in this slow mode

Let v be its real unit Fourier vector on the spatial links, choosing
one color. Conditional on C,current X, the probe x_r is
\(b_i v\cdot X+\zeta\) plus a fixed mean, where
\[
 b_i=\frac{\sinh(r\omega)}{\sinh(i\omega)},\quad
 \operatorname{Var}(\zeta)=\sigma_i^2
 =\frac{\sinh(r\omega)\sinh((i-r)\omega)}
          {\beta\sinh\omega\,\sinh(i\omega)}.
\]
This is the conditional earlier bridge with its endpoints fixed.
The independent noise \(\zeta\) remains independent of the adjacent
output by the Markov property. Given C,Y and the outgoing frame,
the current mode variance is
\(V_i=\sinh(i\omega)/[\beta\sinh((i+1)\omega)]\le1/\beta\).
Consequently the full conditional information and each local
one-link conditional information are
\[
 L_i=\tfrac12\log(1+b_i^2 V_i/\sigma_i^2),\qquad
 W_e^T=\tfrac12\log(1+b_i^2 v_e^2/(\beta A_{ee}\sigma_i^2)).
                                                               \tag{5}
\]
The first also follows from (2). Under the Markovized probe
extension, the information after revealing the earlier context is
the same second expression with Aee replaced by 6.
The logarithm concavity inequality
\(\log(1+c x)\ge c\log(1+x)\) for \(0\le c\le1\) proves the
local 5/6 bound again, directly in this probe example. For
C_i=b_i^2/(\beta\sigma_i^2), using \(\sum_e v_e^2=1\),
\[
 \frac{1}{6}L_i\le\frac12\log(1+C_i/6)
           \le\sum_e W_e^T\le C_i/10 .
\]
The lower bound of the sum uses
\(\prod_e(1+C_i v_e^2/6)\ge1+C_i/6\); the upper bound uses
Aee>=5 and log(1+x)<=x. Thus the local forms can account for
a fixed fraction of the whole temporal loss while that loss
has the small physical rate (4). In the indicated bulk scaling,
C_i is of order a D/P^2 after cutoff asymptotics. This follows
from b_i of order D/P and beta sigma_i^2 of order D/a.
For a real plane wave with normalized vector, each squared
link component is at most 2/n^3 on the n^3 spatial vertices,
so a single-link contribution is at most a volume fraction
of this scale as well. The uniform Gaussian entropy constant
does not generate larger loss.

### 5. Full transverse-slice memory in the ordered returns

Project the probe at D and terminal at P-D to all nonzero
transverse spatial coordinates (one real color), conditional
on the fixed earlier slice C. Each real degree of freedom
contributes (1) with
\(q_m^2=[\sinh(\mu_m D)/\sinh(\mu_m(P-D))]^2\).
On a cubic spatial torus of side ell(P) each nonzero
discrete momentum has two transverse polarizations. Summing
over the full discrete momentum grid counts the real
dimensions correctly: a conjugate pair represents two
real modes per polarization, and self-conjugate grid points
represent one.

Take a->0 at every fixed P. For m in the centered discrete
grid, its physical dispersion satisfies
\[
 c\,|m|/\ell(P)\le\mu_{a,m}\le 2\pi|m|/\ell(P)
\]
for an absolute c>0. The lower bound follows from
sin(pi |m_j|/n)>=2|m_j|/n and a linear lower bound for
asinh on [0,sqrt(3)], the upper from sin x<=x and asinh x<=x.
At fixed P>2D this gives a summable exponential tail in |m|
for q_m^2, since
\(\sinh(x)/\sinh(y)\le e^{-(y-x)}\) for \(0<x<y\).
It also bounds q_m^2 away from one on the nonzero grid,
so -log(1-q_m^2) is dominated by a constant times q_m^2.
Dominated convergence establishes the continuum sum at each
period, with frequencies mu_m=2 pi |m|/ell(P).

For the outer period return let ell(P)/P->alpha as above.
For all sufficiently large P, write nu_m=2 pi |m|/alpha.
Pointwise,
\[
 P^2 q_m^2\longrightarrow
        D^2\nu_m^2/\sinh^2\nu_m .
\]
There is a uniform summable majorant: use
sinh(mu_m D)<=mu_m D exp(mu_m D), the lower exponential
bound on sinh(mu_m(P-D)), and ell(P)/P bounded both above
and below. This yields
\(q_m^2\le C(D/P)^2 |m|^2e^{-c'|m|}\).
Hence
\[
 \lim_{P\to\infty}P^2\lim_{a\to0}J_D^{\rm transverse}
         =D^2\sum_{m\in\mathbb Z^3\setminus\{0\}}
                      \frac{\nu_m^2}{\sinh^2\nu_m}.      \tag{6}
\]
The factor of two polarizations cancels the 1/2 in the
per-mode information. If the three harmonic coordinates
are included in the fixed-endpoint bridge, their Brownian
bridge formula gives an additional 3D^2/2 in this limit.
This is a conditional statement with a finite pinned
harmonic law; an unpinned noncompact harmonic ensemble
would need independent normalization. Multiple colors
multiply the respective sums. The constant in (6) is
finite and strictly positive. Consequently this massless
control passes the o(1) memory condition of CJ for every
fixed delay, with polynomial rather than positive-rate
decay. In the analogous bulk of the bridge, each fixed
low mode shows (4). A positive physical decay rate of
the slow modes cannot follow solely from the local
posterior and entropy comparisons.

## Not done / not checked

Paper-only review and analytic calibration. No measurements or
hardware. The finite-dimensional Maxwell bridge is a different
model from compact Wilson; the calculation gives neither a Wilson
counterexample nor a Wilson running-coupling estimate. The CJ
memory reduction explicitly retains CI (2) or its paid two-layer
sign substitute, so (6) is consistent with this model's zero
infinite-volume spectral edge. No conclusion is drawn from the
memory condition alone. Reviewed pin 1b23412ac remains unchanged.
