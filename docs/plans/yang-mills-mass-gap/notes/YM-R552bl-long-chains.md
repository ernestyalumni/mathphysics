# YM-R552bl. Long degree-two chains in a temporal observation

## Result

At the last ordinary SU(2) output step, the holonomy of a
length \(l\) chain approaches Haar uniformly in its predictors
at rate \(C\exp[-cl/(1+|\rho|)]\) for \(l\ge1+|\rho|\).
After gauge reduction one can thus discard exponentially many
sufficiently long chains in the two-ended prediction problem.
The mechanism is accumulated independent observation noise.
The same calculation rules out such a uniform replacement for
short chains as noise decreases.

## Labels

**Conjectured** for the paper proof pending review.
**Source-claims** for the history inputs cited in R552bk.
The channel bound below precedes returns. Its temporal
application uses R552bj–bk.

## Evidence

### 1. One chain, with the predictors fixed

Use R552bk `41a9b6b06` Section 3. Condition on all inputs,
frames and choices before the independent final noise.
For a chain of distinct underlying links, its ordered product
has the predicted product times central convolution noise
\(q^{*l}\), with Haar density
\[
                 q(g)=Z^{-1}e^{\rho\,{\rm ReTr}(g)/2}.
\]
This follows by commuting deterministic multipliers past
independent central variables, conjugating them, also when
a link is reversed since inversion preserves the noise.
Different disjoint edge sets have independent noises under
this conditioning. A negative parameter changes just a
deterministic central sign per link. Assume henceforth
\(\rho\ge0\) and put \(R=1+\rho\), \(u=R^{-1/2}\).
All constants \(c,C>0\) below are numerical, allowed
to decrease or increase respectively between estimates.

For \(l\ge1\) the following two regimes hold.
\[
 \|q^{*l}-1\|_\infty\le B_l=
 \begin{cases}
       C(R/l)^{3/2},&1\le l<R,\\
       C e^{-cl/R},&l\ge R .
 \end{cases}                                                     \tag{1}
\]
Here Haar has mass one. We give the argument to keep the
large-spin contribution uniform.

In radial angle \(t\in[0,\pi]\) put
\(\chi_d(t)=\sin(dt)/\sin t\), \(d=1,2,\ldots\), with
continuous endpoint values. These form an orthonormal
basis of radial functions by multiplication by \(\sin t\)
and the ordinary sine basis with normalization \(2/\pi\).
For two independent uniform axes at fixed angles \(s,t\)
the new scalar coordinate is
\(\cos s\cos t-x\sin s\sin t\), \(x\) uniform on \([-1,1]\)
by spherical area. Integrating \(\chi_d\) with this
coordinate gives
\[
  \frac{\cos(d(s-t))-\cos(d(s+t))}{2d\sin s\sin t}
                       =\chi_d(s)\chi_d(t)/d .
\]
This uses integer \(d\) also for \(s+t>\pi\), by the
cosine identity. Thus with \(\lambda_d=\int q\chi_d/d\)
the coefficient at convolution length \(l\) is
\(d\lambda_d^l\). We have \(\lambda_1=1\) and
\[
  \sum_{d\ge1} d^2|\lambda_d|^2=\|q\|_2^2
                         \le \|q\|_\infty\le C R^{3/2}           \tag{2}
\]
by R552bk (4).

The annulus \(u/2\le t\le u\) has probability at least
a numerical constant. Indeed with \(e^\rho\) divided
out, the numerator there is bounded below by \(cu^3\)
as in R552bk. The total integral is at most \(C u^3\)
by \(\sin t\le t\), \(1-\cos t\ge 2t^2/\pi^2\),
integrating the Gaussian for \(\rho\ge1\), and using
probability Haar for the remaining parameters.

For \(d\ge2\), on this annulus,
\[
   1-|\chi_d(t)/d|\ge c\min(d^2/R,1).
\]
If \(dt\ge2\), use \(1/(d\sin t)\le\pi/4\).
Otherwise \(\chi_d/d\) is nonnegative, the average of
\(\cos((d-1-2j)t)\), \(0\le j<d\).
Use \(1-\cos x\ge2x^2/\pi^2\) on those arguments
and the mean square frequency \((d^2-1)/3\).
Everywhere the absolute normalized value is at most one
by the same trigonometric sum. Hence
\[
       |\lambda_d|\le e^{-c\min(d^2/R,1)}\quad(d\ge2).           \tag{3}
\]

For \(l\ge2\) the radial series converges absolutely
uniformly by (2), so the deviation is bounded by
\(\sum_{d\ge2}d^2|\lambda_d|^l\), with pointwise equality
to the series for the density by continuity. The part
\(d^2>R\) costs at most \(CR^{3/2}e^{-c(l-2)}\).
This is bounded by the first line of (1) since
\(l^{3/2}e^{-cl}\) is bounded, and for \(l\ge R\)
by \(C e^{-cl/2}\) after changing constants.
For \(d^2\le R\) sum \(d^2 e^{-cld^2/R}\).
When \(l/R\le1\), bound the sum by the integral of
\((x+1)^2 e^{-clx^2/R}\) over the positive half-line.
Otherwise factor out \(e^{-cl/R}\) and sum the remaining
\(d^2 e^{-c(d^2-1)}\). This proves (1), including \(l=1\)
by (2)'s supremum bound.

For a control on the scale, \(\lambda_2=\int q\cos t
\ge1-C/R\) by the same integral bounds with one extra
factor \(t^2/2\) for the deficit. For \(l=o(R)\) as
\(R\to\infty\), the normalized fundamental trace relative
to the predicted product therefore has expectation tending
to one, while Haar gives zero. This tests a channel with
fixed predictors. It gives no necessary lower bound on
dependence after they have been integrated out.

### 2. The reduced graph and its cost

Use the unselected ordinary output \(Y_k\), \(N>k\).
In R552bk's temporal problem, first gauge average the
joint test on the past graph before auxiliary conditioning.
Remove leaves by the gauge at each leaf. Partition the
remaining graph into edge-disjoint chains with disjoint
degree-two interiors and retained endpoints. A pure cycle
has one retained root and gives a self-loop. Use successive
gauges **only** at the interior vertices of each chain.
They reduce it to its ordered product. No arbitrary
rotation of the retained endpoints is needed in this step.

Now take a spanning forest \(T\) of this reduced graph.
Use its gauges as in R552bk, conditioning on its products
as well as the predictors in the conditional mixture.
For every other edge \(e\) the transported holonomy has
density at most \(1+B_{l_e}\) by (1), independently given
these data. The last multiplication by the two tree
transports preserves Haar. Consequently the conditional
density of all reduced nontree variables given the two
past cuts has the same upper bound by the product of
these caps. A useful deterministic cost is
\[
     A=\min_T \sum_{e\notin T} \log(1+B_{l_e}).                   \tag{4}
\]
Choose \(T\) from lengths and fixed parameter bounds,
independently of the sample. One may take \(R\) replaced
by a uniform upper bound in (1), increasing constants at
the transition. Use \(R=O(1+s)\) from R552ba, where
\(s=\log(1/a_k)\). The geometry, two-sided data, time
difference \(w\), and order of the returns are precisely
those of R552bk Sections 1–2.

If \(A=o(D)\), where the separation is at least \(10D\)
as in that note, the returned \(L^2\) prediction of \(w\)
vanishes. Indeed (2) there now has zero tail with a
uniform \(a\ge A\) and zero replacement error.
For example, allow \(e^{C_0s}\) nontree chains of length
at least \(s^3\) and \(o(D/\log(2+s))\) other nontree
chains for fixed \(C_0\) and \(s,D\to\infty\).
The first group pays \(e^{C_0s}C e^{-c's^2}\to0\).
An array of spatially disjoint loops of fixed positive
physical perimeter on a past time slice can have
exponentially many members in \(s\). The same estimate
applies if the loops are connected by a forest without
adding cycles, provided the long nontree lengths remain.

There is also a direct replacement estimate. For any
selected subset of nontree variables one can replace
them by independent Haar in the averaged test, keeping
the other reduced variables, at a cost in the pairing
with \(w\) of at most \(2\sum_{e\ {\rm selected}} B_{l_e}\)
for tests bounded by one. Telescope given the predictors
and forest, using density \(L^1\) deviation at most
\(B_{l_e}\) and \(|w|\le2\). Future and central seeds are
separate by the geometry. This statement precedes any
use of reflection positivity.

### Checks

Local paper session, paths denote the corresponding notes.

```sh
git show 41a9b6b06:$FBK | sed -n '151,211p'
git show 41682e861:$FBF | sed -n '225,256p'
git show 2de472b3f:$FBA | sed -n '69,85p'
```

## Not done / not checked

**GAP:** no estimate for a filled face or even a strip
with short plaquettes at every longitudinal step. Interior
branches can measure the individual links through short
cycles. No heat-bath, physical gap or continuum conclusion.
The estimate does not apply to renormalized Wilson loops
with arbitrarily growing multipliers. No measurements.

## Resume here

For a thin strip test just the change under a center flip
on a transverse cut. Gauge rotations that interpolate
between the two central elements could spread that change
across many steps when the local connection is nearly flat.
The ordinary short-cycle data must be retained in this test.
