# YM-R428c L6f. Finishing the finite transfer after the electric mask

## Goal

The shared masks of L6e and L6h bound the cost of
discarding electric states. The retained operator
still contains full spatial Wilson weights. This
note gives one way to replace those weights by
finite polynomials while controlling the absolute
trace and ordered-level errors. It applies to both
time cuts. The procedure is analytic. It does not
evaluate the resulting contractions.

Use the shifted Wilson weights of L6a,
\(V=\prod_{f}e^{-\beta(1-X_f)}\) with
\(X_f=\mathrm{Tr}(U_f)/2\), and normalized
temporal convolution \(D_{\rm el}\). Write
\(S=V^{1/2}D_{\rm el}^{1/2}\),
\(T=SS^*, A=S^*S\). All operators act on
physical states unless explicitly extended. The
two operators have the same nonzero eigenvalues
\(\lambda_i\), including in each flux sector.

Let P be the selected finite spin mask in the
chosen representation, preserving gauges and
flux. It retains only twice-spins through J per
link, possibly subject to shared budgets.
Suppose its exact electric estimates are
\[
 1-\operatorname{Tr}(PXP)^t/Z_t\le t e,\qquad
 1-\mu_i/\lambda_i\le e,\qquad X=T\ \text{or}\ A ,
\]
for the selected times and window. Here \(Z_t\)
is the full physical trace, and \(\mu_i\) is the
corresponding ordered compressed level. Use
\(e=\epsilon/p\) as in L6e and L6h, or any
other justified bound, and \(0\le e<1\).
The trace and window tolerances can also be tracked
separately in the proof.

## 1. A one-sided polynomial

For a plaquette at parameter \(a>0\) replace
\(f_a(x)=e^{-a(1-x)}\) by
\[
 h_{a,K}(x)=e^{-2a}\sum_{j=0}^K\frac{[a(1+x)]^j}{j!}.
\]
For \(-1\le x\le1\), this is positive and
\[
 1-\delta\le h_{a,K}/f_a\le1,\qquad
 \delta=\Pr\{\operatorname{Pois}(2a)>K\}.
\]
Indeed the relative multiplier is a Poisson cumulative
probability at mean \(a(1+x)\). For \(n=K+1>2a\),
exponential Markov at parameter \(\log(n/(2a))\) gives
\[
 \delta\le\exp[-n\log(n/(2a))+n-2a].
\]
There are E spatial faces per slice. The ratio R of
the product of the approximating factors to the
original product obeys
\(1-d\le R\le1\), \(d=1-(1-\delta)^E\le E\delta\).
The multiplication operator preserves gauges and
center flux. This is a shifted positive Taylor bound.
For a different choice of finite character polynomials
see [H](YM-R428c-wilson-network.md).

## 2. Electric time cut

For A choose \(a=\beta\) and replace V by RV before
compressing. The resulting matrix lies between
\((1-d)PAP\) and PAP in form order. Thus, relative
to the exact infinite-dimensional A, ordered levels
cannot increase. In the selected window the loss
is at most \(e+d\). The full trace at time t loses
at most \(t(e+d)\), by the spectral theorem applied
to the ordered eigenvalues.

P commutes with \(D_{\rm el}\), so the temporal
labels in this formula need only run to J. Products
on spatial faces have twice-spin through K by the
tensor-product rule for the fundamental.
This gives an actual finite tensor prescription for
the electric masks of [L6h](YM-R428c-wilson-split-twist.md).

## 3. Spatial time cut

For T choose \(a=\beta/2\) and replace **both**
occurrences of \(\sqrt V\) by \(R\sqrt V\), forming
\(P R T R P\). In general R does not commute with P.
We use the two underlying estimates from L6d–e:
the single insertion has loss at most e on the
indicated thermal densities and
\(\|(1-P)v\|^2\le e\) on every unit superposition
in the uncut energy window.

The positive spectrum of \(P R T R P\) equals that
of \(T^{1/2}R P R T^{1/2}\le T\). Since
\(\|P-RPR\|\le2d\), the same trace tangent as in
L6d bounds the loss at time t by \(t(e+2d)\).
For an ordered level take a unit v from its leading
uncut span and \(w=Pv/\|Pv\|\). Then
\[
 |\langle v,Rw\rangle|\ge\|Pv\|-d\ge\sqrt{1-e}-d.
\]
The Rayleigh quotient at w is at least \(\lambda_i\)
times the square of the positive part of this
lower bound. Min–max gives loss at most \(e+2d\).
All these statements respect the sector decomposition,
with the trace claim made only for the full physical sum.

Each of the four incident half-weight polynomials
at one link introduces at most K additional units
of twice-spin. Applying the magnetic polynomial product
to the P space therefore lands in link labels through
\(J+4K\). This suffices inside \(D_{\rm el}\). No
truncation of its action on higher inputs is needed.

## 4. Finite coefficients and an explicit gap enclosure

In either cut let \(\eta=e+d\) for A and
\(\eta=e+2d\) for T. Extra downward coefficient
rounding can be incorporated. For example, on the
needed temporal labels replace the positive
one-link coefficients \(I_{n+1}(\beta)/I_1(\beta)\)
by lower rational endpoints each within a factor
\(1-\delta_D\). Then the retained temporal product
lies between \(1-d_D\) times its old value and
the old value, with \(d_D\le E\delta_D\).
For T this is form order between the half weights.
For A move the two diagonal square roots of the
relative product to the exterior, where they commute
with P. The same ordered eigenvalue factors follow
by cycling through the positive square root of the
old matrix, exactly as in §3. Use
\(\eta\leftarrow\eta+d_D\), and similarly charge
any downward rounding of a common positive scalar.

At rational beta the Bessel series
\[
 I_n(\beta)=\sum_{j=0}^{\infty}
 \frac{(\beta/2)^{2j+n}}{j!(j+n)!}
\]
admits rational enclosures. After the term of index j
the next ratio is \((\beta/2)^2/[(j+1)(j+n+1)]\).
Once this is below one the remaining terms are
bounded by a geometric sum. The scalar \(e^{-2a}\)
can likewise use the reciprocal of an upper series
bound for \(e^{2a}\). For the full spectrum a common
scalar cancels from eigenvalue ratios. All finite
spin operations can use algebraic numbers, for
instance the square roots in orthonormal representation
matrices and the usual Haar intertwiners. This observation
by itself gives no complexity bound.

Denote the resulting finite eigenvalues by \(\nu_i\).
For \(\eta<1\) write \(s_i=\nu_i/\nu_0\),
\(r_i=\lambda_i/\lambda_0\), and use the full vacuum
as denominator also when the numerator is in a
specified sector. The full vacuum is in the window.
Every ratio satisfies
\[
 (1-\eta)s_i\le r_i\le
 \min\{1,\max\{e^{-b},s_i/(1-\eta)\}\}.                          \tag{1}
\]
For the left side use \(\nu_i\le\lambda_i\) and the
vacuum lower bound. If the true level is in the window,
the right side follows from
\(\nu_i\ge(1-\eta)\lambda_i\) and \(\nu_0\le\lambda_0\).
If it lies outside, its ratio is below \(e^{-b}\).
Thus one need never assume that the first excitation
is inside the window. In particular an enclosure
\(s_1\in[l,h]\) for the *full ordered* finite spectrum
would give
\[
 \max\{0,\min(b,-\log h+\log(1-\eta))\}
 \le -\log r_1\le-\log l-\log(1-\eta),
\]
using \(-\log0=+\infty\). A variational estimate of
only one candidate sector does not give the needed
upper bound h. In particular a tiny positive Ritz
gap may be smaller than the error term.

For any selected t with \(t\eta<1\), the complete
trace ratio is in \([1-t\eta,1]\). At periods q and
\(2q\) the signed change in \(2\log Z_q-\log Z_{2q}\)
lies in
\([2\log(1-q\eta),-\log(1-2q\eta)]\).
These are deterministic regulator bounds. A separate
error from an actual contraction must enter l, h or
the two trace intervals before this can decide a seed.

## 5. Size along a logarithmic coupling sequence

Put \(y=\log(Ep/\epsilon)\) and take
\(\beta\asymp\log L,\ p=L/2\), at fixed or
inverse-polynomial tolerance \(\epsilon\).
Here \(y\asymp\beta\). Choosing \(K+1\ge c y\)
for a sufficiently large fixed c makes the magnetic
error \(O(\epsilon/p)\) by §1. A rectangular cap
\(J=O(y)\) suffices for the spatial time cut by L6d.
It suffices also for A by the direct column of L6h
at any fixed \(z>1\), since
\(a_n\ge z^n/4\) and \(A_0=O(\beta)\). One may
intersect these caps with shared budgets by splitting
the electric tolerance. The label ceilings are thus
\(O(\log L)\) for all factors in these constructions.
The dimension of one unreduced link before sharing
is \(O((\log L)^3)\). Neither polynomial-time contraction
nor uniform control of the continuum spectrum follows.
The finite powers in L6g/h already assign their stated
tolerance to the electric error. A further positive
magnetic tolerance must be added or the electric test
tightened before quoting a combined tolerance.
