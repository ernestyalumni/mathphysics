# YM-R521. Uniform one-step pressure coefficients

Keep the straight-path SU(2) fiber at any prescribed
\(W\) of sufficiently small coarse plaquette curvature.
Use the stationary branch and excess of R516 and
normalized conditional expansion of R520. Let \(N\)
be the number of free links, \(H_*(W)\) the constrained
minimum, \(D\) its real \(3N\)-dimensional free Hessian,
and \(G=D^{-1}\). Use the probability Haar normalization
\(c_H=j(0)=1/(2\pi^2)\) in principal unit-quaternion logs.
Write \(H_3,H_4\) for the third and fourth Taylor
terms of the centered action and
\(J_2(X)=\tfrac13\sum_e|X_e|^2\).
The one-step partition function satisfies
\[
\begin{split}
 \log Z_\beta(W)
  ={}&-\beta H_*+N\log c_H+
      \frac{3N}{2}\log(2\pi/\beta)-\frac12\log\det D\\
     &+\beta^{-1}\left\{\frac12\operatorname{Var}_G(H_3)
                           -\mathbb E_G(H_4+J_2)\right\}
      +O(N\beta^{-2}).                                  \tag{1}
\end{split}
\]
The Gaussian in (1) is centered with covariance \(G\).
This is an extensive error with uniform constants.
It does not require the coarse links to be near one
in any single gauge.

## 1. Pressure interpolation and singular Haar endpoint

Use \(t=\beta^{-1/2}\), \(X=t^{-1}y\), and remove the
common normalized Haar constant \(c_H^N\). In the
product principal balls put \(h(y)=-\log(j(y)/c_H)\)
per link and define \(Z_s\), \(0\le s\le1\), to
interpolate between the truncated Gaussian and the
exact shifted Wilson integral. The scaled exponent
is the negative of
\[
 Q(X)+s[t^{-2}(H(tX)-H_*-t^2 Q(X))+\textstyle\sum_e h(tX_e)],
                 \qquad Q(X)=X^TDX/2 .
\]
The classical parts of this interpolation have uniform
quadratic excess, and the product \(e^{-s h}\) has the
upper and small-ball lower bounds used in R518.
Thus the moments and R520 expansions are uniform in
\(s\).

To justify differentiating the log Haar factor even
at \(s=0\), fix the exterior of a single link. Its
interpolated classical energy has oscillation \(O(1)\)
on the principal ball by finite range and bounded
coordinates. The one-link denominator can use the
radius-one ball and \(e^{-s h}\) bounded below there,
whereas \(e^{-s h}\le1\) in the whole ball.
Since \(j(y)/c_H=(\sin |y|/|y|)^2\), the Lebesgue
volume of the set \(h>L\) is at most \(Ce^{-L/2}\)
for \(L\ge1\). It follows that
\(\Pr_s(h>L\mid\text{exterior})\le C e^{C\beta-L/2}\).
Split further at \(L=C'\beta\) with \(C'>2C\).
Below that threshold, on a bad link of any fixed
radius \(r_0\) the factor \(h^p\) is bounded by
\((C'\beta)^p\) and R518 supplies the exponential
probability. Above the threshold integrate the
conditional tail just displayed. Therefore
\[
       \mathbb E_s[h(y_e)^p1_{\{|y_e|>r_0\}}]
                       \le C_p e^{-c_p\beta}
\]
for fixed \(p\), uniformly in \(s,W\), after adjustment
on a bounded beta range. This permits Taylor expansion
of the Haar term in the pressure derivative on the
small radius and omission of the rare complement.

For the Gaussian base, the probability that all
coordinates belong to the principal balls is at least
the product of their one-link probabilities by the
Gaussian correlation inequality, applied to symmetric
convex coordinate cylinders. The stationary covariance
norm bounds their tail uniformly by \(Ce^{-c\beta}\).
Thus the log of that joint probability is \(O(N e^{-c\beta})\).
See [Latała and Matlak's account of Royen's proof](https://arxiv.org/abs/1512.08776).
This gives the unrestricted determinant normalization
in (1).

## 2. The first post-determinant term

Use \(H_5\) for the fifth action Taylor term.
With the Haar tail justified, differentiating \(Z_s\)
and Taylor expanding inside its exact expectation gives
\[
 \frac{d}{ds}\log Z_s=
 -t\,\mathbb E_s H_3-t^2\mathbb E_s(H_4+J_2)
 -t^3\mathbb E_s H_5+O(Nt^4).
\]
Taylor remainders of the local action are summed using
the uniform conditional sixth moments; the Haar
expansion has only even powers. R520 for the
interpolating law and the odd/even parities gives
\[
\begin{split}
 \mathbb E_s H_3&=-s t\,\operatorname{Var}_G(H_3)+O(Nt^3),\\
 \mathbb E_s(H_4+J_2)&=\mathbb E_G(H_4+J_2)+O(Nt^2),\\
 \mathbb E_s H_5&=O(Nt).
\end{split}
\]
All polynomial coefficient sums here are \(O(N)\).
The sign of the first line is R520's Gaussian
integration-by-parts coefficient. That formula
also bounds \(\operatorname{Var}_G(H_3)\) by \(CN\).
Integration over \(s\) proves (1), including its
parity-improved extensive error. It is unnecessary
to assume a uniform radius of convergence of the
pressure expansion in \(t\).

## 3. Local response on a general small-curvature field

For derivatives in a prescribed bounded, fixed finite
set of coarse link parameters, differentiate the
finite Wilson integral in the moving stationary frame.
Right translation on each free Haar variable leaves
the measure independent of the parameters. The first
and second derivatives of the centered energy have
zero constants and zero linear terms. The derivative
of the Hessian defines their quadratic part. The
remainder of order three or more is a sum with
uniformly bounded coefficient envelopes and local
volume-independent moments. To see the summability,
differentiate the stationary equation. The first
response solves the uniformly positive finite-range
Hessian equation with a bounded finite-support source.
The second uses its differentiated equation with
products of the first responses and another local source.
Both have summable envelopes from the inverse estimate
in R516, including the variation in the copied
reference. Plaquette differentiation has bounded
coefficients and finite incidence.

The derivative of \(F_\beta=-\log Z_\beta\) is the
mean of the action score, and its second derivative
is the mean of the differentiated score minus the
covariance of the two first scores, with the
classical derivatives included. After scaling,
each centered score is its quadratic polynomial
plus \(t\) times a cubic and an \(O(t^2)\) summable
remainder in every fixed \(L^p\).
R520 compares the even quadratics and their products
to their Gaussian values with \(O(t^2)\) error.
The cubic means and their cross terms with quadratics
are \(O(t)\) before their prefactor \(t\).
The Gaussian mean and covariance identity for
quadratics then gives
\[
 \partial^j F_\beta(W)=
       \beta\,\partial^j H_*(W)+
       \tfrac12\,\partial^j\log\det D(W)+O(\beta^{-1}),
              \qquad j=1,2,                            \tag{2}
\]
for bounded fixed-support derivatives within the
small-curvature domain. This follows by differentiating
the exact score identities. Differentiating the
extensive error in (1) is not used.

The post-determinant coefficient and local response
hold at one straight-path block in the indicated
domain. They leave the actual induced action outside
that domain, its iterated relative and local
control, and the ordinary physical infrared estimate
unresolved.
