# YM-R489. Mesoscopic Wilson fiber response after exact classical subtraction

Use R483, R483b and the local Hessian estimate of R487b at
b4285bc5. These estimates yield a limiting Maxwell-type
quadratic response of the actual flat-fiber conditional
Wilson free energy for smooth localized sources whose
support grows sufficiently slowly with beta. The exact
classical contribution must be subtracted first.

## 1. Leading classical symbol

Let coarse coordinates be \(n=x/2\) at the roots, and use
link-centered Fourier coordinates. For one fixed color,
consider the source \(w_\mu(n)=a_\mu
e^{ik\cdot(n+\hat\mu/2)}\) in the complexified Hessian.
A fine-link trial angle with exact coarse products at
the linearized level is
\[
 g_\mu(x)=\frac{a_\mu}{2\cos(k_\mu/4)}
          e^{ik\cdot(x/2+\hat\mu/4)} .
\]
The two successive fine links sum to the prescribed
coarse value. An ordinary gradient on the nonroot sites
sets its forest coordinates to zero, preserving the
curl and the prescribed coarse values. Near \(k=0\)
its fine curl in each parity cell has leading component
\(\frac i4(k_\mu a_\nu-k_\nu a_\mu)\) with the same
cell phase. Local divergence cancels this constant
first-order curvature on each free edge. The residual
\(C_f^* Cg\) is \(O(|k|^2|a|)\), since differences of
neighboring phases are \(O(|k|)\). By the uniform inverse
in R483b the harmonic correction has norm
\(O(|k|^2|a|)\) per cell. Squaring the leading curl,
with \(2^d\) fine plaquettes for each orientation in
the coarse cell, gives
\[
 A(k)=2^{d-4}(|k|^2I-kk^{\mathsf T})+O_d(|k|^4)
\]
for the classical response symbol. The order-four
remainder follows from analyticity and central inversion
in link-centered coordinates. Equivalently the leading
factor is the energy of the constant fine curvature
equal to one quarter of the coarse one. In \(d=4\)
the factor is one.

## 2. Growing source windows in the actual conditional law

Let \(v\) be a fixed real smooth compactly supported
one-form on \(\mathbb R^d\) with nonzero curl. Form
\(w_\mu(n)=v_\mu((n+\hat\mu/2)/\ell)\) and the
Abelian unit-color source \(W(s)=e^{swX}\) on the
periodic coarse graph. Place its support away from
the seam in a torus of coarse side at least a fixed
multiple of \(\ell\). Let \(A_L(w)\) be the **exact**
finite classical Hessian of R483 and \(B_L(w)\) its
one-loop coefficient. If \(\ell\to\infty\) and
\(\ell^{d+2}\beta^{-1/2}\to0\), then
\[
 \ell^{2-d}\left[
      F_\beta''(W)[w,w]-\beta A_L(w)\right]
 \longrightarrow b\int_{\mathbb R^d}
        \sum_{\mu<\nu}|\partial_\mu v_\nu-\partial_\nu v_\mu|^2,
                                                        \tag{20}
\]
where \(b\) is the infinite coefficient of R483b (7).

Indeed every fixed pair of source edges has error at
most \(C_d\beta^{-1/2}\) by R487b with support size
two. Its constant is uniform over edge positions.
Summing it against \(w_Ew_F\) gives
\(C_d\beta^{-1/2}(\sum_E|w_E|)^2
 =O_v(\beta^{-1/2}\ell^{2d})\).
After dividing by \(\ell^{d-2}\) this tends to zero
under the stated growth condition. The finite kernel
comparison of R483b replaces \(B_L\) by its infinite
periodic symbol with an exponentially small error.
The \(O(|k|^4)\) term in R483b (7) contributes
\(O_v(\ell^{d-4})\) by Parseval and the discrete
second differences of \(w\). The leading term is
the squared coarse curl up to that same error,
and the normalized squared curl converges by a Riemann
sum. This proves (20).

In four dimensions the support scale may grow as
\(\beta^\alpha\) for any fixed \(\alpha<1/12\). It
is the exact \(A_L\) that occurs in (20), because the
error from using only its leading continuum symbol
would instead carry an extra factor beta. This result
does not determine the sign of \(b\) analytically.
The Fourier experiment R485 studies that coefficient.
The statement applies to one constrained fiber over
unit coarse data, with no assertion about repeated
renormalization or the physical transfer.
