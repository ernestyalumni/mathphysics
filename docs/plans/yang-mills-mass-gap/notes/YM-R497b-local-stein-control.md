# YM-R497b. A local cutoff for the Wilson Stein response

R497 uses a global log-chart cutoff in a fixed finite box.
For a source supported on a fixed set of coarse edges it
can be replaced by separate cutoffs per differentiated link.
Assume R483b, R487 and R487b, and use the definitions \(f\),
\(A,B,G\) and \(b_G\) of R497 with the chosen local Abelian
source and its corresponding normalization. Then for each
\(\beta\ge1\) there is an exact mean-zero Wilson control
\(\mathscr S_\beta^{\rm loc}\) with
\[
 \left\|B_\beta-\mathscr S_\beta^{\rm loc}-b_G\right\|_{L^2(\nu)}
                         \le C_S\beta^{-1/2}
\]
uniformly in the total periodic volume. This gives a
single-draw variance \(O_S(\beta^{-1})\) for the controlled
estimator. The bounded support size is a condition on the
source, not the ambient fine field.

## 1. Linkwise integration by parts

Write \(F=G\nabla f\) in scaled exponential coordinates
\(x_e=\sqrt\beta\,y_e\). Choose a smooth radial
\(\phi_e=\phi(|y_e|)\) equal to one near zero and vanishing
before radius \(\pi\). Take the vector field link component
\(V_e=\phi_e F_e\), with no product of cutoffs. Its
divergence is a sum of the divergence in each link's
three real coordinates. When integrating that summand all
other link coordinates are held fixed. Each component
vanishes near its own log-chart boundary, so Fubini and
integration by parts give the exact identity
\[
 \mathscr S_\beta^{\rm loc}
     =\sum_e(\operatorname{div}_{x_e}(\phi_e F_e)
                 +\phi_e F_e\cdot\nabla_{x_e}\log\rho_\beta),
 \qquad \mathbb E_\nu\mathscr S_\beta^{\rm loc}=0 .
\]
The definition does not require all log coordinates to
lie simultaneously in one small-field subregion.

## 2. Summability of the polynomial coefficients

For a fixed source support, the first two stationary
responses have summable and exponentially decaying spatial
envelopes by R483b. Thus \(A\) and \(B\) are finite-range
matrices with summable absolute entry bounds. The inverse
\(G\) has uniformly summable rows and columns.
\(C=BGB\) has the same type of bounds, and \(G\nabla f\)
is a polynomial of degree three with coefficient absolute
sum bounded independently of volume. In detail,
\(\nabla f=-Ax/2 + s(x)Bx/2 + Cx/2\); taking a
multiply by \(G\) and expanding \(s(x)\) leaves a product
of sums of absolute coefficients. The coefficient sums
in \(\operatorname{div}_{x_e}F_e\), summed over \(e\),
are controlled by the same estimate. The coefficients
of \(H_s'-Q_s'\) and \(H_s''-Q_s''\) in the local cubic
bounds also have this summability.

For each link the true energy part of the scaled force
differs from \(-(Dx)_e\) by
\(C\beta^{-1/2}\sum_{f\sim e}|x_f|^2\), using a
Taylor estimate for the local plaquette gradients on the
bounded log coordinates. The scaled Haar force on the
cutoff support is bounded by \(C|x_e|/\beta\).
Products of these local bounds with weighted terms of
\(F_e\) are summable even in \(L^2(\nu)\), by R487's
uniform finite-link moments and Hölder. Thus replacing
the Gaussian force in (31) by the actual force costs
\(O_S(\beta^{-1/2})\) in \(L^2\). The cutoff changes
only terms involving a specified large \(y_e\), or the
derivative of that link's own radial cutoff. By the
local exponential moment, Hölder and the polynomial
coefficient bounds, summing these restricted terms
costs \(O_S(e^{-c\beta})\) up to polynomial factors.
No volume factor enters.

Finally the sampled response differs from \(B_G\) by
\(O_S(\beta^{-1/2})\) in \(L^2\), using the local
Taylor remainders and uniform polynomial moments
as in R487a. Subtract (31) to obtain the stated
controlled variance. It offers no Markov-time
decorrelation bound and does not bound the
unconditioned physical transfer.
