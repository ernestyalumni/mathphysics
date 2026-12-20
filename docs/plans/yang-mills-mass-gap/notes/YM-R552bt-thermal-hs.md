# YM-R552bt. The Hilbert–Schmidt threshold for the thermal input

## Result

In R552br and the three-step criterion R552bs the trace
duration can be any fixed \(\tau<2h\), where \(h\) is
a lower bound on the limiting sample spacings at the
given period. In particular a single normalized heat
bound at the stride itself suffices. The proof uses
positive limiting operators even at times for which
there is no limiting density estimate. No new Wilson
trace or angle bound is asserted.

## Labels

**Conjectured** for this argument pending review. Assume
the finite positive transfer inputs of R552br. Applications
to native marks keep R552bs's other premises.

## Evidence

### 1. Operator convergence on a common space

Use R552br `56c18be0c` Sections 1–2, except replace
\(2\tau<h\) by
\[
                          0<\tau<2h.                             \tag{1}
\]
Retain \(S_N(\tau_N)\le C\) at each sufficiently late
cutoff and the same subsequence extraction. The argument
there at times **greater than** \(2\tau\) still gives
strict positivity on components for those times. Now
the sample times need not be that long.

Use a single probability space \((\Omega,\mathbb P)\)
supporting raw slice variables \(x_N\) with laws \(\mu_N\)
and a limiting feature \(z\) of law \(\sigma\), so their
coordinate features \(z_N(x_N)\to z\) in probability.
For example partition the compact metric feature space
into finitely many sets of diameter at most \(1/j\) with
\(\sigma\)-null boundaries using finite ball covers with
continuity radii and taking successive differences. Couple
the cell indices maximally. For each fixed partition the
mismatch probability tends to zero. Let \(j\) increase
sufficiently slowly, drawing the raw slice conditionally
on its coupled cell and sharing the same limiting feature
across all \(N\). This construction uses only standard
Borel spaces and allows independent copies of \(\Omega\)
for different sample positions.

Let \(b_{N,i}\) be the lifted eigenfunction
\(\psi_{N,i}(x_N)/\sqrt{D_N(x_N)}\) in that space, with
\(D_N=K_{N,\tau_N}(x,x)/S_N(\tau_N)\).
They are orthonormal for nonzero eigenvalues. For each
finite limit energy \(E_i\), the identity
\[
          b_{N,i}=\sqrt{s_N}\, e^{\tau_N E_{N,i}/2}z_{N,i}
\]
gives strong \(L^2\) convergence to the corresponding
\(b_i\), by boundedness at each such index. They remain
orthonormal in the limit. For any aligned \(t_N\to t>0\),
the operator
\[
   T_{N,t_N}=\sum_i e^{-t_N E_{N,i}}\,|b_{N,i}\rangle
                                       \langle b_{N,i}|
\]
converges in operator norm to the analogous \(T_t\)
using just finite limit energies. Indeed truncate the
series, use convergence on finite indices, and bound
the remaining norm by \(e^{-t_NE_{N,J+1}}\) after index
\(J\). The uniform energy bound comes from R552br (1).
Indices escaping to infinity in any finite prefix
contribute vanishing norm. No identity resolution on
the full enlarged space is needed.

These operators preserve nonnegativity by the aligned
positive kernel on the raw variables and passage to the
limit in the closed cone. They are also positive semidefinite.
The limiting operators form an analytic semigroup at
positive times on the closed span of the \(b_i\), extended
by zero on its complement. This follows from the spectral
series in operator norm on compact subsets of the right
half-plane. No assertion of strong continuity at zero on
the entire enlarged space is made.

When \(2t>\tau\) convergence holds even in Hilbert–Schmidt
norm by the tail estimate
\[
       \sum_{i>J} e^{-2t_N E_{N,i}}
          \le C e^{-(2t_N-\tau_N)E_{N,J+1}} .                    \tag{2}
\]
In this range write \(k_t\) for the \(L^2\) kernel on
\(\Omega^2\), a nonnegative version by convergence.
For \(t>\tau\) it is also the lifted continuous kernel
of R552br (3).

### 2. Strict positivity below the old threshold

By R552br Section 3 the relation of positivity of a
fixed kernel at duration \(T>2\tau\) partitions its
active feature points. Each class is relatively open in
the support by continuity of that kernel with one point
fixed. Thus there are at most countably many classes.
Lift them to measurable sets \(C_j\) in \(\Omega\).
The rest of \(\Omega\) is inactive up to null sets.
All kernels at times above \(2\tau\) are strictly positive
within a class and zero between classes or off the active set.

For any nonnegative \(f,g\in L^2\) the scalar
\(\langle f,T_tg\rangle\) is either identically zero
or strictly positive at **every** \(t>0\).
Indeed a positive value at \(s>0\) gives
\(v=\min(f,T_s g)\ge0\) with \(\langle v,T_sg\rangle>0\).
Thus \(v\) has nonzero projection on the active spectral
span, and for \(d>0\)
\[
       \langle f,T_{s+d}g\rangle
          \ge\langle v,T_d v\rangle>0 .
\]
A nonzero analytic function has a nonzero value before
any prescribed positive time. This proves the dichotomy.
In particular every \(T_t\) preserves the classes,
annihilates inputs on the inactive complement and maps
a nonzero nonnegative input on one class to a function
strictly positive almost everywhere there. For the last
assertion test against the indicator of any proposed
positive-measure zero set and use the large-time kernel.

For a desired \(t>\tau/2\), take \(\tau/2<s<t\).
The \(L^2\) kernel \(k_s\) is supported on the class
squares, and for almost every \(x\in C_j\) its row
there is nonnegative and nonzero, by applying \(T_s\)
to \(1_{C_j}\). Now
\[
              k_t(x,\cdot)=T_{t-s}\big(k_s(x,\cdot)\big)
\]
for almost every \(x\), by composition with a bounded
self-adjoint operator on the second variable in the
Hilbert–Schmidt representation. This makes \(k_t\)
strictly positive almost everywhere on every class
square. A positivity-improving operator alone would
not have justified a pointwise strict kernel assertion
without the extra row step.

### 3. The full cycle and moving bounded functions

On \(\Omega^m\) with independent reference variables,
multiply the lifted kernels at the successive sample
spacings. These products converge in \(L^1\) to the
product of the limiting kernels. In fact the integral
of the product of absolute values around a cycle is at
most the product of the \(L^2\) norms. For two edges
this is Cauchy–Schwarz. To reduce a longer cycle,
integrate a degree-two vertex first and bound the
\(L^2\) norm of the resulting kernel by the product
of the two previous norms by Cauchy–Schwarz. Apply
this bound to the telescoping differences and (2).
The normalizing integrals are at least one, hence
the normalized laws converge in TV. Write \(F\)
for the limiting density against the product reference.

For each finite \(N\) the lifted law pushes down to
the actual sampled law. In testing the conditional
variance of any lifted raw function, knowing a list
of reference coordinates gives the same prediction
as knowing just their raw slice values. Indeed the
density depends only on the raw variables and the
reference is a product. Thus all resampling energies
and the pinned residual are preserved. They differ
from the values for the same bounded function under
the limit law by at most four times the TV distance,
uniformly for functions of modulus at most one.
Use the infimum of squared errors over predictors
bounded by one on the same enlarged coordinates, as
in R552bb Section 3. This avoids any asserted
convergence of a conditional density at each pin.

Under \(F\) two independent copies given their common
nonempty pin list lie in a common class on all vertices,
almost surely, by Section 2. Their joint law is absolutely
continuous against the product reference with the common
coordinates taken once. Indeed its density is the product
of the two cycle densities divided by the marginal pin
density where positive. Every hybrid cycle of R552br
Section 4 therefore has strictly positive finite density
almost surely. Here each hybrid uses distinct reference
coordinates at its different positions, so a null set
in a class square is harmless.

For each successive replacement in this finite path,
the projected joint law of the consecutive hybrids is
absolutely continuous relative to the exact single-site
resampling pair under \(F\). To see this, the projected
law has a density against the common-entry product
reference with the changed coordinate duplicated.
Both endpoint cycle densities are strictly positive
almost surely under this projection. The marginal
density at the common entries is finite almost everywhere
by integrability and positive almost surely since the
common entries come from a positive-density hybrid.
The exact resampling pair density, the product of the
two cycle densities divided by that common marginal,
is therefore positive there.

This suffices without any bounded ratios. If a sequence
of squared differences bounded by four tends to zero in
integral under the resampling pair, it does so under
the hybrid pair. Truncate the fixed Radon–Nikodym
derivative at a large constant and use its integrable
tail. Telescope the finitely many changes and divide
the expectation of the squared total difference by
two. This proves R552br (2) for the limit measure
with moving bounded functions. Transfer the implication
back by TV as above. Every violating subsequence admits
the same extraction.

### 4. Scope of the improvement

The proof changes only input 1 of R552bs `25757c353`
Section 1, replacing \(2\tau<h_P\) by \(\tau<2h_P\).
Input 2 and the ordering of cutoff, heat time and period
are unchanged. In particular the length of the cyclic
product is fixed throughout the TV argument. At equality
\(2t=\tau\) the spectral tail estimate (2) is no longer
uniformly small from the stated hypothesis. For instance
take an abstract spectrum with one zero energy and
\(\lfloor e^{\tau n}\rfloor\) entries at energy \(n\).
It has bounded trace at \(\tau\) and escaping trace mass
at that time. It can be realized by the continuous-time
reset semigroup on that many plus one equiprobable states,
with generator \(n(I-\Pi_{\rm const})\). This shows a
limit of the Hilbert–Schmidt proof, without asserting
that pin irreducibility itself fails at equality.

### Checks

Read in the local paper session with variables denoting
the matching program note paths.

```sh
git show 56c18be0c:$FBR | sed -n '104,171p'
git show 25757c353:$FBS | sed -n '27,50p'
git show 2db75644a:$FBB | sed -n '116,136p'
```

## Not done / not checked

**GAP:** no estimate on the Wilson heat trace through
cutoff, and no angle bound. The proof gives subsequential
compactness at fixed physical volume. The constants may
diverge as the physical period increases. No measurements.

## Resume here

Check whether the trace hypothesis can be paid by repeated
products at a fixed aspect ratio or by a local entropy
estimate in the actual issued geometry. Distinguish
control of a normalized trace from a free energy bound
before vacuum subtraction.
