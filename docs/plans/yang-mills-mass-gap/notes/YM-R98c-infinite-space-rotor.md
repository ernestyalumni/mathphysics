# YM-R98c. Infinite-space continuous-time SU(2) Wilson rotors at fixed spatial mesh

## Result

On the cubic spatial lattice with its mesh fixed, let the electric rotor Hamiltonian be $-\sum_e\Delta_{S^3,e}/(2B)$ and the magnetic potential $-b\sum_p\tau(U_p)$, where $B>0$ and $b\ge0$. For **$bB<1/256$**, the finite physical periodic theories have a unique local Euclidean thermodynamic limit as the spatial side $L$ and thermal period $T$ tend jointly to infinity in any manner. The corresponding continuous-path local Gibbs specification is unique among probability laws with these specifications. Its reconstructed gauge-invariant Hilbert space has a simple vacuum, contains non-vacuum states, and has no energy in $(0,\log(2)/(4B))$. Both Euclidean time and spatial distance admit exponential boundary comparisons independent of volume. For each $\kappa<3/(2B)$ the same argument gives an energy gap at least $\kappa$ for all sufficiently small $bB$, with the smallness threshold depending only on $\kappa B$.

Two gap statements distinguish the Hilbert spaces and volumes.

1. In the infinite lattice reconstruction the comparison applies to all bounded continuous words. The physical gap is at least the unprojected gap, which is at least $\log(2)/(4B)$.
2. At finite volume, uniformly on periodic cubes of side $L\ge4$ and for $0\le bB\le1/256$, the physical excitation gap $E_1-E_0$ is at least $\log(2)/(4B)$.

Here $\tau=\tfrac12\operatorname{Re}\operatorname{tr}$. The anisotropic Wilson couplings $\beta_t=B/h$, $\beta_s=bh$ give $B=\beta a$, $b=\beta/a$ and $bB=\beta^2=16/g^4$ in the tree-level Kogut–Susskind convention at spatial mesh $a$ and time step $h$. Thus $\xi=a/h\to\infty$ and the gap bound in physical units is $\log(2)/(4\beta a)$.

The limiting law and reconstruction here are for the continuous-time lattice rotor theory. Their uniqueness holds in that setting. This result does not remove the spatial cutoff or identify the limiting theory of a different sequence of bare couplings.

## Labels

**Conjectured** under the program convention for the extension of YM-R98. The result has no Lean formalization here. **Verified** for the quantitative constants by the exact enclosures in YM-R98cr. **Reproduced** for the finite-strip comparison tests, free compact plaquette correlation and independent gauge-projected control. The fixed-spatial-mesh Hamiltonian was obtained from the actual Wilson transfer in YM-R98, including its physical site-gauge projection. The use of its exact heat semigroup here improves the finite-volume estimate as well.

[YM-R98cr](YM-R98cr-review.md) — accept with changes, 2026-12-09 UTC.

## Evidence

### Exact heat steps and boundary comparison in both directions

Let $h$ be an auxiliary time mesh. Use the exact product heat step of the electric operator in the symmetric magnetic product $e^{hbV/2}K_he^{hbV/2}$ with $V=\sum_p\tau(U_p)$. The coefficient of its one-edge heat kernel in dimension $d$ is $\exp[-h(d^2-1)/(2B)]$. At fixed finite spatial volume the continuum path measure is a product of independent compact Brownian bridges weighted by $\exp[b\int V\,dt]$; the corresponding cylinder moments are those of the displayed Hamiltonian. One way to see the identification is to condition each free heat path on its endpoints. The time-grid magnetic factors are Riemann sums on continuous paths with an integrable bounded majorant on every finite box and interval. The bounded-potential semigroup therefore has the same integral kernel, also with ordinary site gauge projection at the closing time. YM-R98 separately identifies this particular Hamiltonian as the limit of the physical Wilson transfer.

Set $\ell=\lceil4B/h\rceil$. The free $\ell$-bond kernel differs uniformly from one by at most $\epsilon=S(e^{-6})$, where $S(x)=(1+x)/(1-x)^3-1$. Indeed $d^2-1\ge3(d-1)$ for $d\ge2$ and the character is bounded by $d$. Choose $h>0$ with $b(4B+h)\le1/64$; such steps exist since $bB<1/256$, and $bh\ell\le1/64$. The per-unit-time contraction in this discretization is $2^{-1/(h\ell)}$. Its limit as $h$ decreases to zero is $e^{-\log(2)/(4B)}$. Four spatial plaquettes meet an edge at each time. Given every other history, the potential along one interior edge has magnitude at most $4b$ per unit time. The positivity ratio argument of YM-R98 therefore bounds the disagreement of successive complete endpoints of a coupled column by
$$
\delta\le\tanh(\operatorname{artanh}\epsilon+4bh\ell)
      \le\epsilon+4bh\ell<3/40 .
$$
For a single neighbor edit at one time, the initial-site disagreement probability is at most $a=\tanh(bh)$. Propagation to an offset $n$ costs $D(n)=\delta^{\lfloor|n|/\ell\rfloor}$. With a changed temporal pin the same bound starts from probability one. The forward and backward bridge constructions couple all observed sites simultaneously. For several edits, gluing the successive couplings gives their sum as a sitewise mismatch upper bound. For the finite-volume gap at the endpoint $bB=1/256$, take $h=4B/q$ with $q$ a positive integer. Then $\ell=q$ and $bh\ell=4bB=1/64$ exactly. The fixed-volume heat-product limit along these steps gives the same time exponent.

Choose $\theta=2^{1/\ell}$ and spatial tilt $\zeta=17/16$. Each of the twelve neighboring spatial edge bases is within max-norm distance one, including diagonally offset base sites. The time-weighted spatial row therefore satisfies
$$
R=12a\sum_{n\in\mathbb Z}D(n)\theta^{|n|}
   \le 48bh\ell/(1-2\delta)\le15/17,\qquad \zeta R\le15/16.
$$
Work on any finite box of spatial edge bases $\Lambda$ and times $j=0,\dots,M$. Fix arbitrary exterior histories and both endpoint slices, possibly different on the two copies. Let $d_i$ be the max-norm distance from the base of edge $i$ to $\Lambda^c$, zero outside. Put
$$
B_i(j)=32\bigl[\theta^{-j}+\theta^{-(M-j)}+\zeta^{-d_i}\bigr].
$$
It majorizes all differences outside and on the temporal ends. For an interior column the two direct temporal pins cost at most $2[\theta^{-j}+\theta^{-(M-j)}]$. For the other differences use the convolution above, including the prescribed spatial exterior. Shifting the target coordinate in time by $n$ costs at most $\theta^{|n|}$ in either temporal term; a spatial neighbor changes $\zeta^{-d_i}$ by at most the factor $\zeta$. Thus the neighbor contribution is at most $(15/16)B_i(j)$, and the direct cost supplies at most the remaining $B_i(j)/16$. If the whole spatial torus is used there is no spatial boundary term. If just one boundary varies the corresponding other direct terms may be omitted.

For a simultaneous coupling bound, initialize each finite law with its correct marginal and update uniformly random columns as in YM-R98. The maximum positive excess over this supersolution contracts by at least $(1-R)/N$ per random update when the strip contains $N$ edge columns. The time sum without weights is also at most $R$. The sizes of the two spaces outside the comparison box need not agree: condition on their respective exterior data and compare Gibbs laws only inside the common box. For a bounded function of a finite list of $k$ sampled link-times, its conditional expectations thus differ by at most $2\|F\|_\infty\sum_{(i,j)}\min(1,B_i(j))$. This estimate is independent of the remaining lattice size, endpoint values and exterior paths.

### Continuous time and the Euclidean thermodynamic limit

In the continuum use a box of edge bases $\Lambda$ and time interval $[a,c]$. Given exterior paths and endpoint slices, take the product of independent one-edge compact heat bridges and weight by the magnetic space-time integral of all plaquettes involving at least one interior edge. The boundary paths in this specification are continuous. A fixed interval and finite spatial box have bounded magnetic exponent. Taking $h=(c-a)/M$ and evaluating test times at nearby grid points identifies these finite bridge limits by Brownian path continuity and dominated convergence. The estimate passes to finite-time marginals: first take bounded continuous tests on their compact configuration space, then total variation by regularity. The resulting bound per queried edge at time $t$ uses
$$
32\bigl[e^{-\gamma(t-a)}+e^{-\gamma(c-t)}+\zeta^{-d_i}\bigr],
\qquad \gamma=\log(2)/(4B).
$$
The same absolute bound holds for mixtures over any boundary laws. If a physical trace closes with a site-gauge transform, the transform changes only the relation between its endpoint slices on the closing seam. Place that seam outside the comparison strip. The normalized positive mixture over seam holonomies and slices is admitted by the same estimate. One may instead take the finite spatial ground-state path measure first. Its endpoints-and-exterior conditional distribution in a finite interior strip is the same bounded-potential bridge. The finite volume ground state is unique and positive by the strictly positive heat kernel and is gauge invariant.

For completeness, local tightness on path space follows without a bound on the global number of edges. Condition a single edge on other paths and on its endpoints in a fixed padded interval. The one-edge bridge weight relative to its free bridge is bounded above by $\exp(8b(c-a))$ after normalization. On an interior subinterval a fixed positive distance from both pins, the free bridge has bounded density relative to stationary free Brownian path law: its two outside heat factors are bounded above and the full-span heat density bounded below on the compact group. These bounds are uniform in pins and other paths. Thus each finite set of restricted paths is tight. A diagonal subsequence gives a law on continuous paths on every edge. The comparison above makes its finite-time marginals independent of the exhaustion and of all external choices; finite-time evaluations determine continuous path laws.

The limiting law has the stated conditional specifications. For a fixed inner window integrate a bounded continuous cylinder function against its finite family of Brownian bridges. That integral is continuous in the finitely many exterior paths (uniform topology) and the endpoint spins: the potential is bounded and continuous, and compact heat bridges depend weakly continuously on their pins over a positive fixed span. The latter follows by finite-dimensional heat kernel densities, with interior tightness as above and the usual small-time continuity at each pin; equivalently use separate initial and final half-bridges bounded relative to free Brownian motion started at the given endpoint. Pass the finite-box conditional integration identity to the limit against bounded continuous exterior cylinder tests, then extend by a monotone class. Conversely any law satisfying these specifications is a mixture over boundary conditions on each interior window. The boundary estimate, as both ends and the spatial boundary recede, fixes all its finite-time distributions. This proves uniqueness for that class. It also proves spatial and temporal clustering of bounded local cylinder observations: enclose one support in a window whose exterior contains the other and bound the oscillation of its conditional mean. For separation in time alone take spatial boundaries to infinity first and let the opposite time endpoint recede; for spatial separation let both temporal endpoints recede. The multiplicative constants can depend on the finite list of observed links and times.

### Physical vacuum and reconstructed gap

Restrict to bounded continuous gauge-invariant local future-time cylinder words and their complex span. Reflection positivity and time translation hold by the finite-volume ground-state semigroup representation and pass to the limit. Completing the reflection form gives the physical Euclidean reconstruction for this word algebra. The positive-time translation operators are self-adjoint contractions, by passage of the finite-volume semigroup inner-product and norm inequalities. Their strong continuity follows first on the continuous cylinder words by path continuity and the bound $\|[F]\|_{\rm OS}\le\|F\|_{L^2}$, then on their completion. They therefore equal $e^{-tH}$ with $H\ge0$.

For a centered word $F$, its reflection and its translate by $s>0$ have temporal separation at least $s$. The time boundary comparison gives $0\le\langle[F],e^{-sH}[F]\rangle\le C_F e^{-\gamma s}$. For any $0\le r<\gamma$ this implies $\|1_{[0,r]}(H)[F]\|^2\le C_F e^{-(\gamma-r)s}$, hence zero. Centered words are dense in the vacuum orthogonal complement. This excludes every extra zero-energy vector and the full open band. Nontriviality follows already from a centered time-zero fundamental spatial plaquette. Conditional on a fixed finite window enclosing its four edges at an interior time, the tilted bridge density is strictly positive relative to product heat bridges. The four-link marginal at that time has full support; the plaquette trace has positive variance. Its reflected norm is this variance. Time-zero evaluation is the norm limit of positive-time evaluations. This gives actual positive-energy physical states.

### Small magnetic coupling

More generally take a positive physical block time $T_0$ with $\ell=\lceil T_0/h\rceil$ and desired time weight $\theta=e^{\kappa h}$, $z=\theta^\ell$. The endpoint bound becomes $\delta\le S(e^{-3T_0/(2B)})+4bh\ell$ whenever the kernel deviation is below one. If $z\delta<1$, the geometric block sum gives $12a\sum_n D(n)\theta^{|n|}\le24bh\ell z/(1-z\delta)$. Whenever this number is strictly below one uniformly as $h\to0$, some spatial tilt $\zeta>1$ and a finite pin constant yield the preceding proof with temporal rate $\kappa$. For $0<bB\to0$, set $T_0=B\sqrt{\log(1/(bB))}$. For each fixed $0<\kappa B<3/2$, $z S(e^{-3T_0/(2B)})\to0$ and $bT_0z\to0$ after sending $h\to0$ at each coupling. Thus the stated lower bound approaches the free **single-edge** rate in this sense. At $b=0$ the compact gauge-invariant free plaquette itself has correlation $e^{-6t/B}/4$. The inequalities do not assert that the interacting gap equals either free rate.

### Physical and unprojected rates

The cylinder coupling bounds all bounded temporal-gauge observables. Applying the same reflection argument to the unprojected local path law bounds its vacuum generator as well. At zero magnetic coupling a single-edge fundamental matrix coefficient in this larger space has energy $3/(2B)$; this limits what an all-observables comparison can yield. On the infinite cubic lattice the minimum **gauge-invariant** free excitation has energy $6/B$. Indeed every active edge costs at least $3/(2B)$ and any nonconstant finite spin network has a cycle with at least four edges. A fundamental elementary plaquette attains that cost; the spin-network basis and closure extend the lower bound. For the finite-volume improvement use periodic spatial side at least four under the YM-R98 geometric hypotheses. At fixed spatial size apply its transfer-eigenfunction argument to the eigenfunction divided by the strictly positive ground state, first taking the long thermal period and then the long separation. The uniform temporal exponent survives this order of limits.

### Reproduction

In the YM-R98c evidence directory run the following.

~~~sh
python3 bulk_window.py
OPENBLAS_NUM_THREADS=1 python3 bulk_rotor.py
~~~

The rational checker tests signed spatial displacements and the boundary supersolution in finite strips with both pins and spatial edges at the smaller weight $\theta=1+1/(2\ell)$. [YM-R98cr, part D](../ledger/evidence/YM-R98cr/check.txt) encloses the strip check at the theorem’s weight $\theta=2^{1/\ell}$. The compact check integrates the actual SU(2) heat kernel against its fundamental character. A separate four-edge binary Wilson square is projected on its two gauge orbits before comparing time discretizations with its continuous-time Hamiltonian. These controls test the constants and constructions. The infinite-volume conclusion uses the mathematical comparisons above.

## Not done / not checked

The result constructs the positive Euclidean Gibbs path law and the vacuum sector generated by the indicated gauge-invariant words at a fixed spatial lattice spacing in the stated coupling range. It supplies no classification of all representations of a larger observable algebra, no uniform lattice-to-continuum identification at weak spatial coupling, and no solution of the four-dimensional continuum Yang–Mills mass-gap problem.
