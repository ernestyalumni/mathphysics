# YM-R540. A local curvature test for the soft determinant coefficient

Use the determinant Hessian of R531 and the local potentials of
R532. The soft Maxwell coefficient \(b\) is an exponentially
convergent sum of local Dirichlet determinant derivatives at
constant Abelian curvature.

At the flat field the first derivative of each local scalar
potential \(\psi_{e,r}\) vanishes by global color invariance.
Its Hessian \(B_{e,r}\) annihilates local gradients by
differentiated gauge invariance. On a contractible support a
constant vector potential is a gradient, since the site
gauge parameter can be chosen affine there. This argument does
not remove constant holonomy directions on a whole torus.

For distinct axes \(\mu,\nu\) and a unit color \(E\), insert a
transverse wave \(A_q(x,\sigma)=
{\boldsymbol1}_{\{\sigma=\nu\}}e^{iqx_\mu}E\) and its complex
conjugate in each local potential. Subtract their values at
the anchor \(x_e\) and divide by \(q\) in each argument.
Their \(q\to0\) limits are \(\pm i L_e\) with
\(L_e(x,\sigma)={\boldsymbol1}_{\{\sigma=\nu\}}(x_\mu-x_{e,\mu})E\).
The divided inputs have Euclidean norms at most
\(C(1+r)^{d/2+1}\) on the support. The exponential local
Hessian bounds from R532 allow passage to the limit under
the radius sum. Using the per-cell normalization and
\(4\sin^2(q/2)/q^2\to1\) in R531 gives
\[
             b=\sum_{e\ {\rm in\ one\ cell}}\sum_r
                                                  B_{e,r}(L_e,L_e).
\]

For each anchored patch set \(W_{x,\nu}(t)=
\exp(t(x_\mu-x_{e,\mu})E)\), with other coarse links identity.
All nonzero coarse plaquettes have angle \(|t|\). Let \(b_R\)
be the second derivative at zero of the sum over one cell's
anchors of the local trace
\(\frac12\operatorname{tr}_e[\log D_{Q_R(e)}(W(t))]_{ee}\).
The telescoping representation in R532 gives
\[
                   |b-b_R|\le C(1+R)^{d+2}e^{-cR}.
\]
For a certificate, \(C,c\) need explicit analytic or validated
bounds on the actual Dirichlet estimates.

Constant conjugations fixing \(E\) preserve the copied lift,
the Dirichlet exterior and the patch problem. Uniqueness makes
the small stationary solution Abelian in the copied log frame.
A conjugation sending \(E\) to \(-E\) shows these logs are odd
in \(t\). The first derivative uses one flat Dirichlet inverse
and the second derivative vanishes. Evaluate the resulting
action Hessian in the centered unit Haar tangent frames.
The two coordinate frames must not be identified.

At fixed radius the required quaternion jets and first
stationary jet are rational for a coordinate direction \(E\).
For rational \(M\) choose a certified \(q<1\) with
\(\|T_0\|\le q\) for \(T=I-D_{Q_R}/M\) at \(t=0\).
The log series \((\log M)I-\sum_{n\ge1}T^n/n\) gives a
second-derivative tail after power \(N\) bounded in norm by
\[
        \sum_{n>N}[q^{n-1}L_2+(n-1)q^{n-2}L_1^2],
\]
where \(L_j\) bound the first two derivative norms of \(T\).
The centered block trace costs its fixed dimension only.
Finite sparse jets, this log-series tail and the radius tail
are separate certification costs. This route avoids the
finite-period toron response when taking the soft derivative.
No sign or useful numerical constants are certified here.
Independent review is pending.
