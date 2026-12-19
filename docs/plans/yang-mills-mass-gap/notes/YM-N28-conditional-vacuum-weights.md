# YM-N28 — A conditional finite-period spectral exclusion test

## Result (paper, pending review)

A small candidate purity cost itself bounds every excited thermal contribution at the longer period. This gives a directly testable lower exclusion of a proposed finite-box seed by bounded finite-period correlators, without assuming that measured effective masses exceed vacuum excitation energies. The procedure below uses the N25 instrument (including N26 and N27) and a vacuum forward/backward cosh ratio. It does not use the withdrawn one-sided interpretation of M0. The result is deterministic conditional on valid absolute correlator enclosures; Monte Carlo estimates of those enclosures produce a statistical, conditional exclusion, not a rigorous proof. No mass-gap claim follows.

## 1. Consequences of a candidate seed

Normalize the positive transfer's unique finite-volume vacuum eigenvalue to 1. On a fixed spatial slice write
```
g(n)=sum_{i>0} exp(-n E_i),     κ_n=2 log(1+g(n))-log(1+g(2n)).
```
Let x_i=exp(-n E_i) in [0,1], including multiplicities. Since sum x_i²<=sum x_i, κ_n>=log(1+g(n)). Also sum x_i²<=g(n)² gives κ_n>=2 log(1+g(n))-log(1+g(n)²). If κ_n<=d for either d=1/45 or d=1/80, then g(n)<1, and the second function is strictly increasing at g in [0,1). In particular
```
κ_n<=1/45 implies g(n)<113/10000,
κ_n<=1/80 implies g(n)<63/10000.
```
For either rational g_* the ratio (1+g_*)²/(1+g_*²) exceeds the rigorous exponential upper U_d=1+d+d²/[2(1-d/3)]>exp(d). This follows by comparing the Taylor tail from the quadratic term to a geometric series. All comparisons are rational.

Under that hypothesis, for r>=n we have g(r)<=g_*^(r/n), since every x_i<=g(n) and sum x_i=g(n). In particular g(4n)<=g_*^4. The first proposed seed gives g_*^4≈1.6305e-8, the nested one about 1.5753e-9.

## 2. Bound excited-to-excited transitions without a vacuum-overlap hypothesis

Take a bounded multiplication observable O on a spatial slice (a momentum-projected smeared loop or a real combination of the four measured smearing levels). Let ||O||<=M. Use period T=4n and 0<=t<=T/2. For a complex momentum observable average its correlator with that of its adjoint (opposite momentum); the cubic momentum classes of N25 average both, or they are identical at self-inverse momentum. For real observables this is automatic.

With vacuum energy zero, its exact periodic correlator decomposes into
```
(1+g(T)) C_T(t) = |O_00|² + B_t + R_t,
B_t = sum_{i>0} a_i (exp(-t E_i)+exp(-(T-t) E_i)),  a_i>=0 ,
R_t >= 0 .
```
The symmetric coefficient a_i is the average of |O_0i|² and |O_i0|². The vacuum-sector term in B_t has the indicated symmetry after the adjoint average. If the observable is in a nontrivial momentum, electric-flux, or cubic irreducible sector, O_00=0. For the rest 0++ channel subtract the exact thermal mean m_T and apply the decomposition to O'=O-m_T I. Its norm is <=2M; if m_0 is the vacuum mean,
```
|O'_00|=|m_0-m_T| <= 2M g(T)/(1+g(T)) <= 2M g_*^4.
```

For each excited i, sum over excited j of exp(-t E_j)|O_ij|² <= M² g_*^(t/n) since every j is excited, and sum_j |O_ij|²<=M². The total excited-to-excited contribution is at most M² g_*^(t/n) g(T-t) <= M² g_*^4, since T-t>=n. The same bound applies after adjoint averaging. Thus if κ_n<=d the nuisance term |O_00|²+R_t is in [0,Δ] for all selected times, with
```
Δ=M² g_*^4             (nontrivial sector),
Δ=4M²(g_*^4+g_*^8)     (thermal-mean-subtracted rest scalar, M for original O).
```
This is an absolute bound; it needs no lower bound on vacuum overlap or assumption that a small thermal trace weight by itself controls relative error in the correlator. It follows from a proposed small κ, so is used only in a contradiction argument.

If L_{t+1} and U_t are valid lower and upper bounds on C_T(t+1) and C_T(t), with L_{t+1}>Δ and U_t>0, then
```
B_{t+1}/B_t >= (L_{t+1}-Δ)/U_t .
```
Indeed B_{t+1} >= (1+g(T)) L_{t+1}-Δ>0 and B_t<= (1+g(T)) U_t. This also ensures a nonzero vacuum-excitation signal. For t+1<=T/2 the positive vacuum weights imply
```
B_{t+1}/B_t <= r_t(x_max),
r_t(x)=(x+x^(T-2t-1))/(1+x^(T-2t)),
x_max=exp(-E_min),
```
where E_min is the smallest energy above vacuum reached in the sector. Monotonicity of r_t on [0,1] follows from the cosh representation cosh((T/2-t-1)E)/cosh((T/2-t)E): its log derivative is negative for E>0 because a*tanh(aE) increases in a>=0. Hence any rational x in [0,1] with r_t(x)<=(L_{t+1}-Δ)/U_t is a lower bound for exp(-E_min), conditional on κ_n<=d and the correlator intervals. The weight y=x^n is an actual lower bound on one excitation weight in that channel. Use the exact periodic ratio; omitting the backward term would require an image allowance.

## 3. Distinct states and exact contradiction

For each N25 G class use one state per momentum in the sign-permutation orbit. The vacuum is invariant and momentum sectors are orthogonal. The rest scalar class is A1, while the rest E channel has the two-dimensional cubic irrep. The three single-flux P directions are distinct Z2 charges; each direction has L² transverse momenta and zero momentum along its winding axis. Opposite SU(2) winding orientation does not double this count. Symmetry equates the lowest actual vacuum excitation energy of the indicated sectors across a momentum orbit and equivalent directions. The minimum reached by the specific based-plaquette operator need not be identical across signed spatial reflections, because they shift a plaquette base by orientation-dependent translations and hence give different Fourier phases. The class-averaged positive vacuum signal still has energy at least the common sector minimum, which suffices for one state in every symmetry-equivalent sector. All these state counts are valid for a nonzero vacuum-excitation signal in each tested family. Only one lower weight is taken per class, even if multiple smearing vectors/delays give a signal. The G0 and E0 counts are disjoint by their exact irreps. No assumptions about excited strings, multiparticle model, or unmeasured levels enter.

Let y_i repeat the lower weights by these multiplicities and y_i=0 for all others. Under the candidate seed, sum y_i<=g(n)<g_*. If the certified sum exceeds g_*, this is a contradiction. Another sufficient comparison uses the small-g monotonicity of κ: on the segment of all coordinatewise intermediate vectors z with sum z_i<1,
```
∂κ/∂z_i=2(B_z-z_i A_z)/(A_z B_z) >= 0 ,
B_z-z_i A_z >= 1-z_i-z_i(sum z-z_i)>=(1-z_i)^2 .
```
Here A_z=1+sum z, B_z=1+sum z². Thus κ_y<=κ_n under the seed. If (1+sum y_i)^2/(1+sum y_i²)>U_d, also a contradiction. Both inequalities use rational arithmetic. The test is always conditional on simultaneous correlator enclosures and correct gauge-symmetry observables. A failure to exclude supplies no upper seed bound.

## 4. Registration

See ledger/evidence/YM-N28/registration.md for the predeclared archived-data comparison. Absolute amplitudes have not been examined by the author. The earlier N25/N26/N27 spectral estimates and energies are known; this new reduction is a retrospective analysis with frozen procedure, not a blind new Monte Carlo acquisition. The exact counterexample of YM-N25r is an important null control (no vacuum signal). Independent model-family reducer and proof review are required before any program reliance. 
