# YM-R98b. A necessary time-column influence on the compact Wilson lattice

## Result

In the temporal-gauge auxiliary variables of YM-R96, a whole-column update of one spatial link history has a large response to a single change in a frozen exterior. For the coordinatewise total-variation comparison of YM-R98, twelve distinct neighboring spatial links and all time offsets give, for every $\varepsilon>0$, each bulk row a lower bound of $J(\beta_s,\beta_t)-\varepsilon$ on sufficiently long strips, uniformly in the endpoint pins. The isotropic example crosses one at a coupling in $[0.179808108,0.179808110]$ and increases strictly afterwards. At $\beta=3$ its row exceeds 40.48. A uniform strict row contraction of this type therefore already fails in the strong bare-coupling region near 0.18 and at every larger isotropic coupling independently of the chosen temporal block length. The obstruction concerns single-column updates with coordinatewise total-variation mismatches, worst-case exterior influences and a contraction criterion requiring spectral radius below one. A single gauge-invariant spatial plaquette can read out each component response when the other links are conditioned. For the geodesic or chordal $W_1$ row the analogous explicit lower bound crosses one in $[0.288612859,0.288612860]$.

In the continuous-time scaling $\beta_s=bh,\ \beta_t=B/h$, this same example has limiting row $64bB/(3\pi)$. The sufficient strong-coupling criterion $bB<1/384$ in YM-R98 and this necessary inequality leave $1/384\le bB<3\pi/64\approx0.14726$ open, a factor of about 56.55.

## Labels

**Conjectured** under the project convention for the deductions on the conditional Wilson strip, including the $W_1$ row bound. **Verified** for the $W_1$ crossing bracket by the exact arithmetic in YM-R98br. **Reproduced** for the integer interval arithmetic and the independent local plaquette and compact-chain integration checks. The consequence concerns a worst-case mixing criterion.

[YM-R98br](YM-R98br-review.md) — accept with changes, 2026-12-09 UTC.

## Evidence

### A legal conditional column

Use the temporal-gauge auxiliary transfer of YM-R96 and the fixed-endpoint strip conditional laws in YM-R98. The spatial torus has side $L\ge4$. Fix a target spatial link $e$. The four spatial plaquettes containing it use twelve distinct other links, in groups of three. After orienting each face with $e$ forward, the spatial potential at a time site is $\exp[\beta_s\sum_{i=1}^4\tau(UV_i)]$, where $V_i$ is the oriented product of the other three factors. They can be set independently by selecting one ordinary spatial link from each group. Here $\tau$ is half the fundamental trace, the real quaternion coordinate.

To test a specific neighbor at time zero, let its own face have staple $+1$ or $-1$, changing only the chosen link. Set the remaining three staples to $1,\exp(2\pi\mathbf i/3),\exp(-2\pi\mathbf i/3)$. Their quaternion sum vanishes. At every other interior time choose two staples $+1$ and two $-1$, keeping the staple of the observable face $+1$. Terms involving only fixed neighboring links cancel in the normalized column law. Thus the only longitudinal field on the otherwise free SU(2) chain is $\exp[\pm\beta_s\tau(U_0)]$. The half-trace of an unedited spatial plaquette at the observed time equals $\tau(U_n)$ in both settings. In particular the sign test below is gauge invariant on that conditional experiment.

Use the same endpoint pins for both laws, first on a long finite strip. The free temporal increment density is $k_t(u)=\exp(t\tau u)/Z(t)$, $Z(t)=2I_1(t)/t$. Its $d$-dimensional irreducible coefficient is $\alpha_d(t)=I_d(t)/I_1(t)$. YM-R98 derives these identities and the geometric bound on $\alpha_d$. For each finite $t$ the long convolution powers converge uniformly to one. Hence the fixed-endpoint laws on any fixed set of interior times converge to the infinite stationary chain tilted only at zero. Values arbitrarily close to each specified finite-strip exterior have positive Wilson probability and the conditional densities are continuous. These exterior choices are therefore admissible also for essential suprema.

### Exact component response

With $n$ replaced by $|n|$, write $K_t^n$ for propagation by $n$ independent temporal increments. The two bulk time-$n$ marginal densities differ by $2K_t^n[\sinh(\beta_s\tau)/Z(\beta_s)]$. The difference has the sign of the real coordinate. Indeed, reflecting both spins across the hyperplane $\tau=0$ preserves their scalar product. For $x,y$ in the positive hemisphere,
$e^{t x\cdot y}-e^{t x\cdot Ry}\ge0$. The symmetric kernel therefore preserves the cone of odd functions nonnegative on this hemisphere. Its optimal event is the positive hemisphere, which the plaquette readout detects.

Let $c_n$ denote this total variation. Central convolution and normalized characters give the absolutely convergent expression
$$
 c_n=\frac4\pi\sum_{d=2,4,\ldots}(-1)^{d/2-1}
 \frac{d^2}{d^2-1}\,\alpha_d(\beta_s)\alpha_d(\beta_t)^{|n|}.
$$
In fact $\int\operatorname{sgn}(\cos\theta)\chi_d(\theta)\,dU
=4d(-1)^{d/2-1}/[\pi(d^2-1)]$ at even $d$, by the sine integral on the half-angle interval. The coefficient of $\chi_d$ in the one-site odd tilt is $d\alpha_d(\beta_s)$ for even $d$.

For each target time and each of the twelve neighboring spatial links, every change at offset $n$ admits this example. In the bulk limit, a row formed by summing the separate worst-case marginal mismatch probabilities is bounded below by
$$
 J=12\sum_{n\in\mathbb Z}c_n
 =\frac{48}{\pi}\sum_{d=2,4,\ldots}(-1)^{d/2-1}
 \frac{d^2}{d^2-1}\,\alpha_d(\beta_s)
 \frac{1+\alpha_d(\beta_t)}{1-\alpha_d(\beta_t)}.
$$
Here $J$ is the explicit **lower** bound, not the supremum over all legal exteriors. First take a finite offset range, place the pins sufficiently far away to realize all its separate coefficient lower bounds, then increase the offset range. No common worst exterior is required by a matrix whose entries are defined by separate suprema. For $J>1$, the symmetric bulk lower matrix on a window of $K$ times has uniform-vector Rayleigh quotient at least $12\sum_{|n|<K}(1-|n|/K)c_n$ up to a pin error tending to zero at fixed $K$. The sum tends to $J$ as $K\to\infty$. Entrywise domination therefore excludes strict contraction with any positive space–time weights on sufficiently long strips (YM-R98br, finding 3). These arguments cover the coordinatewise coupling of entire columns; other comparison criteria that retain cancellations or average over the actual exterior law can behave differently.

For monotonicity, a rotationally invariant kernel proportional to $\exp(t x\cdot y)$ sends any nondecreasing function of $\tau(y)$ to a nondecreasing function of $\tau(x)$. Reflect $y$ across the bisector of $x,x'$ with $\tau(x)\ge\tau(x')$. On the side closer to $x$, both the kernel difference and $f(y)-f(Ry)$ are nonnegative. Integrating proves the assertion. Now $c_n$ is the expectation of $\operatorname{sgn}\tau$ under the convolution of a single $k_{\beta_s}$ and $|n|$ copies of $k_{\beta_t}$. All factors are central and commute. For the product $Y$ of the other factors, conjugation invariance makes $w\mapsto\mathbb E\,\operatorname{sgn}\tau(wY)$ a class function on SU(2), hence a function of $\tau(w)$ alone. Holding the other factors fixed leaves a nondecreasing function tested against the remaining exponential tilt. Its derivative is the covariance with $\tau$, which is nonnegative. The $n=0$ term is strictly increasing in $\beta_s$. Continuity on bounded parameter intervals follows from local uniform convergence of the character and offset sums. In particular the isotropic crossing located by sign-bracketing is unique for this example.

### An anisotropic necessary condition

On $0\le x\le1$ one has $\beta_s x\le\sinh(\beta_s x)\le x\sinh\beta_s$. Apply the same cone comparison to the odd extensions and use $K_t^n\tau=\alpha_2(t)^{|n|}\tau$ and $\int|\tau|=4/(3\pi)$. This bounds $c_n$ below and above by
$$
 \frac{4}{3\pi}\,\alpha_2(\beta_t)^{|n|}
 \frac{\beta_s\ \text{or}\ \sinh\beta_s}{Z(\beta_s)} .
$$
In YM-R98's scaling $\alpha_2(B/h)=1-3h/(2B)+o(h)$, $Z(bh)\to1$. Summing these two positive geometric bounds gives the limit $64bB/(3\pi)$. Thus this choice of a coordinatewise sum cannot give a spatial-volume- and temporal-cutoff-uniform strict contraction when $bB\ge3\pi/64$. For $bB>3\pi/64$ the row exceeds one for all sufficiently small $h$ in the bulk limit. At equality the example rules out a margin bounded away from zero. Conversely, a row below one for this constructed example is no sufficient contraction test.

### Reproduction

From the YM-R98b evidence directory run the following.

~~~sh
python3 column_susceptibility.py
OPENBLAS_NUM_THREADS=1 python3 column_direct.py
~~~

The first program encloses the Bessel series by positive rational tails, $\pi$ by Machin's formula, and $J$ between consecutive alternating partial sums. Their magnitudes decrease because each of the three positive factors decreases in $d$. Integer comparisons decide the claimed crossing. The second program constructs every edited oriented plaquette on an actual periodic spatial lattice of side four in three dimensions (the coordinate set is $(\mathbb Z/4)^3$), and checks all twelve possible edits. It independently integrates the compact chain by resolving $x=\tau(U)$ and integrating the relative direction on the two-sphere. The kernel relative to scalar Haar measure is $e^{txy}\sinh(v)/(vZ(t))$ where $v=t\sqrt{(1-x^2)(1-y^2)}$. It checks 24 offsets at each of three anisotropies and compares short- and long-strip responses with the same pins. The recorded discrepancy is below $10^{-15}$ for the bulk integrals. These floating-point checks are separate from the rational crossing certificate.

### Distance-sensitive obstruction
Equip the input and output copy of the unit quaternion sphere with the same geodesic distance or the same ambient chordal distance. For $W_1$ output distance divided by the input neighbor displacement, use four staples summing to zero at every time (two positive and two negative identities). At time zero perturb the edited positive staple to $\exp(t\mathbf i)$ by rotating just one of its three links. The input distance is $|t|+o(|t|)$ in either metric. At first order the field is $t\beta_s$ times a unit real linear coordinate on $S^3$, with its sign chosen by orientation. Test the output with that coordinate, also 1-Lipschitz for both metrics. Its Haar second moment is $1/4$ and its transfer eigenvalue is $r=I_2(\beta_t)/I_1(\beta_t)$. Duality for $W_1$ gives an entry at least $\beta_s r^{|n|}/4$. The same finite-pin limiting argument applies to each difference quotient, taking the bulk limit at fixed nonzero edit first. Twelve neighbors and both time directions yield the row lower bound $3\beta_s(1+r)/(1-r)$. It tends to $4bB$ in continuous time. In the isotropic case this explicit lower bound increases strictly, since $r=\mathbb E_\beta\tau$ with derivative $\operatorname{Var}_\beta\tau>0$. The evidence gives a rational crossing bracket. This addresses these specific metrics and frozen-exterior coordinate rows. No averaged, gauge-projected, or more general metric estimate follows from this example.

At zero magnetic coupling the auxiliary single-link excitation costs $3/(2B)$ while a physical spin network has at least four active links and costs at least $6/B$; an elementary square attains equality. The individual conditional readout propagates the former rate. The separate YM-R103 paper argument studies the positive magnetic coupling perturbation in the physical subspace.

## Not done / not checked

The conditioning in the examples fixes exterior histories in the auxiliary temporal gauge. No frequency-of-occurrence estimate for those histories under the tuned Wilson measure is supplied. The averaged seam response, a uniform physical contour estimate, and a four-dimensional continuum mass gap remain open. R98b does not change the sufficient theorem in its stated strong-coupling range.
