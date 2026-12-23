# YM-K31B: exact finite-window response and stationary remainder

## Status and scope

**Rigorous finite-Markov-chain identities and counterexample; GLUE3 stationary influence remains
uncertified.**

This packet distinguishes initial-law perturbation from kernel perturbation, derives two-sided
finite-window bounds, and gives an exact reversible overshoot example. It does not repair or rerun
GLUE3. Its source was `YM-GLUE3-block-influence.md`; source-reported Monte Carlo values were not
independently recomputed. No numerical measurement was performed.

## 1. Two different response problems

Let `P` be a finite ergodic row-stochastic matrix with stationary row vector `mu`, and define

\[
 \Pi=\mathbf 1\mu,\qquad \mathcal Z_0=\{v:v\mathbf 1=0\}.
\]

Both `P` and `I-P` preserve `Z_0`, and `I-P` is invertible there. The fundamental matrix is
`H=(I-P+Pi)^{-1}`; on `Z_0`, `H=(I-P)^{-1}`.

### 1.1 Fixed kernel, perturbed initial law

If

\[
 \mu_\theta=\mu_0+\theta\nu+o(\theta),\qquad \nu=\mu'_0,\qquad \nu\mathbf1=0,
\]

and `P` is fixed, then the instantaneous response at time `t` is simply

\[
 \boxed{\left.\frac{d}{d\theta}\mu_\theta P^t\right|_{\theta=0}=\mu'_0P^t.}
\]

The expression `mu'_0(I-P^t)` belongs to a different cumulative/Poisson convention. If `mu f=0`
and `(I-P)g=f`, then

\[
 \sum_{s=0}^{t-1}P^sf=(I-P^t)g,
\]

so the derivative of the additive functional `sum_{s=0}^{t-1} mu_theta P^s f` is
`mu'_0(I-P^t)g`. It is not the instantaneous response law at time `t`.

### 1.2 Perturbed kernel, started at the old stationary law

Now let

\[
 P_\theta=P+\theta Q+o(\theta),\qquad P_\theta\mathbf1=\mathbf1,
\]

so `Q 1=0`. Starting from the old stationary `mu`, the product rule and `mu P^r=mu` give

\[
 \boxed{D_t:=\left.\frac{d}{d\theta}\mu P_\theta^t\right|_0
 =\mu Q\sum_{m=0}^{t-1}P^m.}
\]

Let `mu_theta` be the stationary law of `P_theta`, with derivative `b=mu'_infinity`. Stationarity
and normalization give

\[
 \boxed{b(I-P)=\mu Q=:a,\qquad b=a(I-P)^{-1}=aH}
\]

on `Z_0`. Algebraically, `a,b` lie in `Z_0` and `b=a(I-P)^{-1}`, so

\[
 \boxed{D_t=a\sum_{m=0}^{t-1}P^m=b(I-P)\sum_{m=0}^{t-1}P^m=b(I-P^t),}
\]

and

\[
 \boxed{b-D_t=bP^t=aP^t(I-P)^{-1}.}
\]

If `sum_{m>=0}P^m` converges on `Z_0`, as it does for a finite irreducible aperiodic chain, then
also `b=a sum_{m>=0}P^m`; this series representation is not needed for the identities above.
These are derivative identities at `theta=0` and fixed `t`. The separate Taylor remainder in
`theta`, and uniformity in time, volume, or lattice spacing, still require their own bounds.

## 2. Certified two-sided remainder bounds

Choose a norm on `Z_0`, with operator and dual norms. Suppose certified constants satisfy

\[
 \|a\|\le A,\qquad \|(I-P)^{-1}\|_{\mathcal Z_0}\le B,
 \qquad \|P^t\|_{\mathcal Z_0}\le\kappa_t.
\]

Then

\[
 \boxed{\|b-D_t\|\le AB\kappa_t,}
\]

and, for every observable `f`,

\[
 \boxed{D_tf-AB\kappa_t\|f\|_*
 \le bf\le D_tf+AB\kappa_t\|f\|_*.}
\]

For influence measured as a norm,

\[
 \max\{0,\|D_t\|-AB\kappa_t\}\le\|b\|\le\|D_t\|+AB\kappa_t.
\]

If `||P^m||<=C rho^m` on `Z_0` with `rho<1`, direct tail summation instead gives

\[
 \|b-D_t\|\le \frac{AC\rho^t}{1-\rho}.
\]

There is also a noncircular single-window version. If `kappa_t<1`, then

\[
 b=D_t(I-P^t)^{-1},\qquad b-D_t=D_t\sum_{k=1}^{\infty}P^{kt},
\]

and therefore

\[
 \boxed{\|b-D_t\|\le\frac{\kappa_t}{1-\kappa_t}\|D_t\|.}
\]

A resolvent estimate alone bounds `b`; a finite-window approximation also requires decay of
`P^t` or an equivalent tail certificate.

## 3. Reversibility does not exclude overshoot

The increment is `D_{t+1}-D_t=aP^t`. Reversibility makes the spectrum real but neither excludes
negative eigenvalues nor forces mode coefficients to have favorable signs.

Take the exact reversible chain

\[
 P=\begin{pmatrix}1/4&3/4\\3/4&1/4\end{pmatrix},\qquad
 Q=\begin{pmatrix}0&0\\2&-2\end{pmatrix},\qquad
 \mu=(1/2,1/2).
\]

For sufficiently small positive `theta`, `P_theta=P+theta Q` is stochastic and ergodic. Here

\[
 a=\mu Q=(1,-1)=:u,\qquad uP=-\frac12u,
\]

so

\[
 b=\frac23u,\qquad D_t=\frac23\left(1-(-1/2)^t\right)u.
\]

For `f=(1,-1)^T`,

\[
 \boxed{bf=\frac43,\qquad D_tf=\frac43(1-(-1/2)^t).}
\]

Thus

\[
 D_1f=2>\frac43,\qquad D_2f=1<\frac43,\qquad D_3f=\frac32>\frac43.
\]

The finite-window response overshoots, undershoots, and is nonmonotone despite reversibility.
At `t=1`, dropping the remainder overestimates the stationary value by 50 percent. As an
independent algebraic check, direct stationarity gives

\[
 \mu_\theta=\left(\frac{3/4+2\theta}{3/2+2\theta},
 \frac{3/4}{3/2+2\theta}\right),
\]

whose derivative at zero is exactly `(2/3,-2/3)`.

## 4. Consequence for GLUE3

The old GLUE3 note supplies no `A,B,kappa_t`, geometric `(C,rho)`, or equivalent certificate for
its actual coupled process. Consequently:

* observed stabilization or growth over a few windows is not a stationary remainder bound;
* finite-window lower-estimator outcomes above one are not standalone two-sided stationary
  bounds;
* a finite-window `U` is not a stationary upper bound without a remainder estimate;
* the old GLUE3 note, as characterized here, contains no certified old-data-only repair to
  stationary influence.

The failed-control verdict also stands. The source reports that the preregistered deconfined
control required `L(12)/L(4)>.7` but gave `.46`; at the longer window the reported ratio was
`.49`. Continuing after the stop condition and narrowing the consequence post hoc does not turn
that run into a passed control. Falling `L` is not evidence of confinement or contraction, and
`L<1` would not by itself imply `R<1`.

Even a valid finite-chain certificate would not be volume-uniform or continuum without uniform
constants and subsequent limits.

## 5. Required design for any new numerical attempt

A valid design must be separately preregistered and must specify:

1. **Estimand:** initial-law response, cumulative Poisson response, finite-window kernel response
   `D_t f`, or stationary response `b f`, together with centering, norm, directions, and exterior
   average/supremum.
2. **Perturbation and errors:** `P,Q,a=mu Q`, first-order Taylor scope, statistical confidence,
   exterior-sampling error, and discretization/transport errors separately.
3. **Remainder certificate:** the norm on `Z_0` and certified `A,B,kappa_t`, or `(C,rho)`, with a
   window rule that makes the deterministic remainder at most a prespecified tolerance.
4. **Two-sided decision rule:** for an estimator with statistical error `s_t` and deterministic
   remainder `E_t`, report

   \[
   \widehat D_tf-E_t-s_t\le bf\le\widehat D_tf+E_t+s_t.
   \]

5. **Stopping and controls before production:** window grid, maximum window, contraction
   criterion, deconfined-control statistic and threshold, and mandatory stop-on-failure. A failed
   registered control cannot be replaced by a post hoc rule.
6. **Scope and reduction:** sampled-typical versus uniform-exterior claims, rare-event resolution,
   independent reduction, and finite-volume versus volume-uniform constants.

## Verdict and resume

For upgrading the reported finite-window responses to stationary responses, the obstruction
identified here is the absence of a zero-mean remainder certificate or a direct
stationary-response calculation; additional observed windows alone do not remove that
obstruction. Record old GLUE3 stationary influence as **uncertified** and retain its failed
control and invalid scaling verdict. Resume by either proving an explicit remainder certificate
for a newly registered process and observable, making a direct stationary calculation, or
restricting claims to finite windows; do not rerun the invalid inference.
