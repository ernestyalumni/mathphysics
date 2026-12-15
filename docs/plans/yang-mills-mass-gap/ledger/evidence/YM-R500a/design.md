# YM-R500a. Preregister two exact folded-filter controls

This packet checks the finite sampled identity (1) and the positive
rational certificate (3)–(4) of R500. The two numerical fixtures use
synthetic spectra and different exact arithmetic representations.

## Folded modes

Use \(a=1\), \(N=8,16,32,64,128\), and \(q=e^{-a\omega}\) equal to
\(1/2,2/3,7/8,65535/65536,1/65536,1/1048576\).
For each \(N,q\) include all modes \(m=0,\ldots,N-1\), adding the same
constant \(17/19\) to each folded sample. Work in the prime fields
of sizes \(998244353\) and \(469762049\) and derive the exact Fourier
root of order \(N\) from base 3. Check primality by trial division
and check the root order and every required denominator modulo the prime.

The direct reducer evaluates the two sampled lattice orientations
\(q^j,q^{N-j}\) separately against
\((\zeta^{mj}+\zeta^{-mj})/2\), \(0\le j<N\).
The second reducer uses \(c=(\zeta^m+\zeta^{-m})/2\) and
\(D_m=1-2qc+q^2\) to evaluate
\[
 L_m=(1-q^N)(1-qc)/D_m,\qquad
 R_m=(1-q^N)(qc-q^2)/D_m.
\]
For the paired term, use the equivalent rationalized sinh form
\[
 (q^{-1}-q)(1-q^N)/
 [(q+q^{-1}-2)+(2-\zeta^m-\zeta^{-m})].
\]
Save left, right, paired, constant and total mode values.
Predict exact equality at every modular field. Also require
\(L_m-R_m=1-q^N\), constant-mode removal for \(m\ne0\), and
agreement of \(m\) and \(N-m\). Zero mode is a bookkeeping control,
with a nonzero constant contribution. The two high-energy fixtures
test the paired formula when \(q\) is very small without rounding
it to zero. Agreement in these fields is an exact fixture check,
while identity (1) has a separate algebraic proof.

## Positive rational filter

Use \(r=3/4,s=4/5,z_g=1/2,\eta=1/8\) and
\(n=2,4,8,16,32,64,128\). Let \(d=2n\) and use the anchor
\(t_0=0\) and \(d\) equally spaced nodes including both endpoints
\([1/16,1/8]\). These are rational transform nodes for the test of
(3)–(4). The ordinary Fourier mode test above checks the time-sum identity.

The base measure \(\mu\) has points \(1/8,1/3,1/2\) of respective
masses \(1/3,1/6,1/2\). Two separate fixtures add to this base
a shell point of mass \(2^{-20}\) at \(31/40\), or a high-energy
point of mass \(2^{-40}\) at \(2^{-40}\). The small positive node
corresponds to large absolute spectral energy. The base and the
high-energy fixture have zero shell mass.

For each fixture compare direct evaluation of
\(\int p(z)/Q(z)\,d\mu\) with the full residue expression
\(\sum_{i=0}^d c_i\int(1+t_i z)^{-1}d\mu\).
Check exact equality and compare the atom contributions separately.
Require a nonnegative bound on all fixtures and a bound of at least
its actual shell mass on the leaked fixture. Require the base integral
to be at most \(B_n=(1+\eta)^d/T_n(2r/z_g-1)^2\), and the high-energy
atom contribution to be at most \(2^{-40}B_n\).
Compute \(\sum|c_i|\), the absolute endpoint additions at common
error radii \(2^{-128},2^{-256},2^{-512}\), and the minimum
dyadic precision for an error addition at most \(10^{-3}\).
These error budgets are for the transformed readings. Converting
to a bound on the original shell mass would also divide by \(w_*\).

Predict seven exact comparisons of every common field, base bounds
below \(1/20\) at all degrees, and high-energy contributions below
the registered ceilings. Predict interval additions above one at
\(n=32,64,128\) for 128, 256, and 512 bits respectively.
Keep every failed prediction with the evidence.

Commit both exact reducers and the comparator before generating
outputs. Use one niced desktop CPU after a resource snapshot and
claim, then release it. Preserve data and hashes outside git.
The two reductions here are same-family controls. A cross-family
review is needed before program reliance.
