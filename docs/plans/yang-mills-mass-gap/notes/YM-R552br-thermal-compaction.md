# YM-R552br. One short thermal bound and weak irreducibility at a pinned slice

## Result

At each fixed physical period assume one uniformly bounded
ground-normalized trace at a fixed duration shorter than
half the slice spacing. Then bounded functions of finitely
many full slices with vanishing single-slice resampling
energy become functions of any one retained slice, in
mean square. The constants can depend arbitrarily on the
period. The returned kernels can split into disconnected
pieces. One pin identifies the piece. This is a qualitative
input for the slab test, without a rate or uniqueness claim.

## Labels

**Conjectured** for the proof pending review. **Source-claims**
for the finite transfer conventions in R193 and R552bp.
The thermal bound is an additional hypothesis.

## Evidence

### 1. Fixed-period statement

Use the actual Wilson transfer of R552bp `f970b8e86`
Section 3. Divide each one-step transfer by its top
eigenvalue, with coupling, spatial geometry and cutoff
unchanged on taking powers. This multiplies the cyclic
product and its normalizer by identical scalars. The transfer
is real symmetric positive semidefinite, with strictly
positive kernel at positive integer steps. As recalled
in R193, before gauge projection the temporal factors
are exponentials of positive multiples of quaternion
inner products, positive semidefinite by their tensor
series. Spatial half weights multiply on both sides.
The common gauge projection commutes and integration
over temporal links implements it. Use nonzero eigenvalues
\(e^{-a_N E_{N,i}}\) with \(E_{N,i}\) nondecreasing,
\(E_{N,0}=0\), including multiplicities. The mesh is
\(a_N\downarrow0\). Denote the normalized kernel power
at aligned duration \(t\) by \(K_{N,t}\), and the trace
by \(S_N(t)\). The one-step kernel is continuous on
compact slices, and for powers of at least two steps
the spectral formula follows also by pairing rows of
positive powers in \(L^2\).

Fix a cycle of \(m\ge2\) sample slices with successive
aligned durations \(t_{N,j}\to t_j\ge h>0\) summing to
the issued period, held fixed through the cutoff limit.
Assume for one aligned \(\tau_N\to\tau\), \(0<2\tau<h\),
\[
                   S_N(\tau_N)\le C<\infty .                     \tag{1}
\]
Only an eventual bound is needed. This may be a very
large number. For example a bound on the log purity
cost \(2\log S_N(\tau_N)-\log S_N(2\tau_N)\) suffices
since \(S_N(2\tau_N)\le S_N(\tau_N)\).
No new physical family is chosen for the slice law.

Call its actual marginal \(\nu_N\). Pin a nonempty
fixed subset \(I\) of the sampled slices. Use \(P_i\)
for conditional expectation given all sampled slices
except \(i\), and \(P_I^{\rm pin}\) for expectation given
just the pins. For every sequence of measurable functions
on these slices, possibly varying with cutoff, the claim is
\[
  |u_N|\le1,\quad
  \sum_{i\notin I}\|(1-P_i)u_N\|_2^2\to0
       \quad\Longrightarrow\quad
        \|(1-P_I^{\rm pin})u_N\|_2^2\to0 .                        \tag{2}
\]
This includes all subsequences. No invariance of the tests
is required. Equivalently for any fixed tolerance \(b>0\)
there is a finite \(C_b\) giving the eventual bound
\[
        \|(1-P_I^{\rm pin})u\|_2^2
            \le b+C_b\sum_{i\notin I}\|(1-P_i)u\|_2^2 .
\]
Indeed otherwise use diverging trial constants and the
variance bound one, as in R552bg `2e48ace1c` (7).
These are bounded-test estimates. They need no positive
lower bound for a finite-regulator spectral gap.

### 2. Compact coordinates

Write \(dx\) for slice probability Haar, \(\psi_{N,i}\)
for real orthonormal eigenfunctions and \(s_N=S_N(\tau_N)\).
Use the new probability reference and feature coordinates
\[
 d\mu_N(x)=D_N(x)dx,\qquad D_N(x)=K_{N,\tau_N}(x,x)/s_N,
 \qquad z_i(x)=\frac{e^{-\tau_N E_{N,i}/2}\psi_{N,i}(x)}
                         {\sqrt{K_{N,\tau_N}(x,x)}} .
\]
The diagonal is positive and \(\sum_i z_i^2=1\). For
finite rank pad by zero coordinates and infinite energies.
Let \(\sigma_N\) be their law under \(\mu_N\), in the
compact metrizable space \(Z=\{\sum_i z_i^2\le1\}\)
with coordinatewise topology. Orthogonality gives
\[
             \int z_i z_j\,d\sigma_N
                  ={\bf1}_{i=j}e^{-\tau_N E_{N,i}}/s_N .
\]
For \(t>\tau_N\) put
\[
            k_{N,t}(z,z')=s_N\sum_i
                     e^{-(t-\tau_N)E_{N,i}} z_i z'_i .           \tag{3}
\]
At aligned times this is the original \(K_{N,t}\)
divided by \(\sqrt{D_N(x)D_N(y)}\). It is bounded by
\(C\) on all \(Z^2\). The cyclic product thus changes
the entire reference to \(\mu_N^{\otimes m}\) exactly.
At nonaligned times (3) is used only for interpolation.

On any subsequence take a further one with
\(s_N\to s_*\), \(E_{N,i}\to E_i\in[0,\infty]\)
for every \(i\), and \(\sigma_N\Rightarrow\sigma\).
Since \((i+1)e^{-\tau_N E_{N,i}}\le C\), the energies
tend uniformly to infinity with \(i\). Cauchy–Schwarz
on the two coordinate vectors bounds the tail after
index \(J\) by \(C e^{-(t-\tau_N)E_{N,J+1}}\).
Hence the kernels converge uniformly on \(Z^2\) at
any \(t_N\to t>\tau\) to the continuous kernel \(k_t\)
of (3) with the limiting parameters. The same summation
gives analyticity in time on \({\rm Re}\,t>\tau\)
by uniform convergence on compact sets there.

On \(Z_0={\rm supp}\,\sigma\) these kernels are nonnegative.
Approximate each pair of support points by points in
the images of the finite slice maps, and each duration
by aligned times. Weak convergence gives such approximants
in every open neighborhood eventually. Positivity holds
before each limit. Passing the coordinate orthogonality
to the limit gives for \(s,t>\tau\)
\[
                  k_{s+t}(x,y)
                 =\int k_s(x,z)k_t(z,y)\,d\sigma(z) .            \tag{4}
\]
One can multiply finite sums and pass uniformly.
There is no need for a complete limiting eigenbasis
or for a heat bound down to time zero.

### 3. Strict positivity on components

For points of \(Z_0\) call a pair related if \(k_t(x,y)\)
is positive for some real \(t>\tau\). A related pair has
strictly positive kernel for **every** \(T>2\tau\).
To prove this, analyticity and nonnegativity first give
some \(T'>2\tau\) with positive value. Split \(T'\)
in half in (4). A set of positive measure of \(z\) is
then related to both endpoints. For each such \(z\),
\(k_s(x,z)k_{T-s}(z,y)>0\) for almost every
\(s\in(\tau,T-\tau)\), since each factor is nonzero
analytic apart from isolated zeros. Integrate in both
variables, using (4) for each split of \(T\).
This proves the assertion.

The relation is symmetric. If \(x,z\) and \(z,y\) are
related, take any two durations greater than \(2\tau\).
The integrand in (4) is positive at this \(z\), hence
throughout a relative neighborhood of positive measure
by continuity and support. Thus \(x,y\) are related.
Consequently on points related to at least one other
point or themselves this is an equivalence relation.
Points with all kernels zero cause no difficulty.
In particular whenever two positive-density cycles share
one slice, **every** cycle made by picking at each position
one of those two configurations has positive density.
The spacings here exceed \(2\tau\). This statement does
not require a uniform infimum inside a component.

### 4. Hybrid paths on moving spaces

Write \(F_N\) for the product of the \(m\) kernels (3)
around the cycle divided by \(S_N(\sum_j t_{N,j})\).
It is the density relative to \(\mu_N^{\otimes m}\)
evaluated at the coordinates, bounded above by \(C^m\)
since the denominator is at least one. As functions of
the coordinates these normalized products converge uniformly
to a continuous \(F\) on \(Z^m\). Indeed the denominator
is the integral of the numerator against \(\sigma_N^{\otimes m}\),
so also converges, with positive limit. On the image of
the actual configurations \(F_N>0\).

Take two independent samples conditional on their common
pins, the pins themselves sampled from the actual law.
On the product of independent reference variables for
the pins \(b\) and the two unpinned lists \(x,y\), this
law has density
\[
       \frac{F_N(b,x)F_N(b,y)}{p_N(b)},\qquad
       p_N(b)=\int F_N(b,x)\,d\sigma_N^{\otimes(m-|I|)}(x).
\]
Here and below displayed density arguments are coordinates,
but tests can read the original configurations. At cost
at most \(\gamma>0\) in probability omit \(p_N<\gamma\).
Form a path from \((b,x)\) to \((b,y)\) by replacing the
unpinned entries once each in a fixed order. Except on a
further event of probability tending to zero as
\(\delta\downarrow0\) after the cutoff limit, every hybrid
on the path has \(F_N\ge\delta\).

For the last assertion bound the exceptional probability
at a hybrid \(H\) by \(\gamma^{-1}\) times the reference
integral of \(F_N(b,x)F_N(b,y)1_{F_N(H)<\delta}\).
The measures weighted by the two numerators converge
weakly by uniform convergence and product weak convergence.
For positive \(\delta\) the event lies eventually inside
the closed set \(F(H)\le2\delta\). Its limiting weighted
mass tends to zero by Section 3 as \(\delta\downarrow0\).
Sum over finitely many hybrids. All these arguments are
independent of the functions being tested.

On the remaining event the projected law of any consecutive
pair of hybrids has density at most \(C^{2m}/\gamma\)
relative to the reference with common entries sampled once
and the changed entry twice. The exact conditional resampling
pair for index \(i\) has density in the same reference
\[
                 \frac{F_N(H)F_N(H')}{p_{N,-i}(H_{-i})}
                       \ \ge\ \delta^2/C^m
\]
where these two hybrids are good, since the common marginal
density is at most \(C^m\). This proves domination on that
event by \(C^{3m}/(\gamma\delta^2)\) times the actual
resampling pair. The bound holds on raw configurations
because all unused variables in the reference integrate
to mass one.

The square of the telescoped difference is at most \(m\)
times the sum of squared differences. Each pair integral
under actual resampling is twice its projection residual
squared. On the omitted event the original difference
costs at most four. Divide by two for conditional variance,
send the energy to zero, then \(\delta\downarrow0\) and
\(\gamma\downarrow0\). This proves (2) on the extracted
subsequence. Any violating subsequence would admit the
same extraction. If all entries were pinned the statement
was immediate.

### 5. Why one pin matters

On two states with uniform reference probabilities, take
the symmetric stochastic one-step matrix with diagonal
\(1-a_N^2\) and off-diagonal \(a_N^2\), at mesh
\(a_N\to0\). This is a positive transfer at small mesh
with normalized traces bounded by two. In every fixed
positive duration the transition tends to identity, by
its eigenvalue \(1-2a_N^2\). On a cycle of at least two
slices, a centered sign on the first slice has unit variance
and vanishing resampling energy, since the second slice
predicts it with vanishing error. Its variance conditional
on that second slice does vanish. This meets the conclusion
and rules out deleting the nonempty pin condition.

### Checks

Local paper session with `F...` the matching program
note paths and `N` the notes directory.

```sh
git show f970b8e86:$FBP | sed -n '111,126p'
git show 2e48ace1c:$FBG | sed -n '209,229p'
git show master:$N/YM-R193-transfer-decay.md | sed -n '91,94p'
git show master:$N/YM-R235-ring-correlation.md | head -23
```

## Not done / not checked

**GAP:** no proof of (1) at fixed physical period through
the Wilson cutoff. The proof gives no rate uniform over
periods, no control of unbounded tests and no ergodicity
between components. No spectral gap conclusion from (1)
alone. No measurements.

## Resume here

Use (2) at each issued period to remove persistent variance
in a conditional two-ended update estimate on the sampled
cycle. Require only a short temporal slab angle and keep the
transverse size and the fixed-period error order explicit.
