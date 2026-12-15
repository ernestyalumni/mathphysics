# YM-R428c L6b. A common electric cutoff for a full periodic Wilson slice

## Proposed result

Use the ordinary Wilson vacuum and original link coordinates
of [L6a](YM-R428c-wilson-schmidt.md) at `734f42d0`.
Let \(E=3L^3\), spatial side L even and at least four,
\(\beta\ge1\). Let \(P_J\) keep **all** twice-spin labels
through J on every link. Write
\[
 F_J=\|P_J\Psi\|^2,\qquad
 J_f=\min\{J\ge0:F_J\ge f\},\qquad 0<f<1 .
\]
The projector commutes with the gauges. Thus \(F_J\) is
also the best squared overlap with a unit physical vector
in this rectangular cutoff. Put \(x=J+1\) and
\(H_\beta(x)=x\log(1+x/\beta)\).

For all the above parameters,
\[
 1-F_J\le4E\exp[-H_\beta(x)/24].                               \tag{1}
\]
For any fixed finite \(A>0\), throughout \(\log E\le A\beta\),
\[
 c_{A,f}\sqrt{\beta\log E}\le J_f+1
                    \le C_{A,f}\sqrt{\beta\log E}.             \tag{2}
\]
In particular when beta is comparable to log L the
cutoff has order beta, even though a single link at fixed
fidelity needs only order \(\sqrt\beta\). The unreduced
one-link dimension of this rectangular scheme has order
\((\beta\log E)^{3/2}\) in (2). No mass or mixing
hypothesis enters. This concerns optimal fidelity in
a specified basis, not the expense of gauge fixing or
the accuracy of an observable in a different norm.

For context on truncating gauge degrees of freedom see
[Tong et al.](https://arxiv.org/abs/2110.06942).
Here we use the vacuum equation of a finite Wilson
time step. The one-dimensional concentration argument
is a simple arc version of a Remez estimate. For
the sharp inequality see
[Tikhonov and Yuditskii](https://arxiv.org/abs/1809.09726).

## 1. A volume-independent electric tail

As in L6a, at fixed other links each section of \(\Psi\)
is a positive mixture of \(e^{a\cdot u}\) on \(S^3\)
with \(|a|\le3\beta\). Let \(R_t\) be left multiplication
by \(\cos t+\mathbf i\sin t\) for a fixed pure unit
quaternion \(\mathbf i\). At imaginary t the real part of
\(R_{i\tau}u\) is \(\cosh(\tau)u\). Positivity gives
\[
 |\Psi(R_{i\tau}u,y)|
 \le e^{3\beta(\cosh\tau-1)}\Psi(u,y).
\]
This also holds for the opposite imaginary shift.
The continuation is entire in t by the compact mixture.
Applying circle Parseval to t with the shift, followed by
Haar integration, gives an exponential moment of the
left magnetic weight. Let \(w_n\) be the probability
of twice-spin n at this link. Endpoint gauge invariance
makes the left weights \(j=-n,-n+2,\ldots,n\) uniform
given n. Thus for \(\tau>0\)
\[
 \sum_n\frac{w_n}{n+1}\sum_{j\in\{-n,-n+2,\ldots,n\}} e^{2\tau j}
 \le e^{6\beta(\cosh\tau-1)},                                  \tag{3}
\]
where the inner sum is in steps of two. This argument
does not require absolute convergence of a continued
Peter–Weyl series. One can shift each circle coefficient
by periodic contour translation and then use Parseval
on the shifted circle.

At least a quarter of these weights have \(j\ge n/2\).
Consequently \(\sum_{n\ge x}w_n\le4e^{-B_\beta(x)}\) with
\[
 B_\beta(x)=\sup_{\tau\ge0}\{x\tau-6\beta(\cosh\tau-1)\}
 =\int_0^x\operatorname{arsinh}(v/(6\beta))\,dv
 \ge \tfrac{x}{2}\log(1+x/(12\beta))
 \ge H_\beta(x)/24 .
\]
The last step uses concavity of the log. The link
projectors commute, so a union bound proves (1).
This proves the upper bound in (2) by taking x at least
a sufficiently large multiple of \(\sqrt{\beta\log E}\).
Indeed \(x=K\sqrt{\beta\log E}\) gives
\(H_\beta(x)\ge K^2\log E/(1+K\sqrt A)\).
The factor 4 and the fixed infidelity \(1-f\) can
be absorbed since \(E\ge192\).

## 2. A cap cannot contain a band-limited section

For any spherical cap D of angular radius \(0<r\le1\)
on \(S^3\), normalized Haar measure and any function g
in twice-spins \(0,\ldots,J\), we claim
\[
 \int_{D^c}|g|^2\ge c\exp[-C(J+1)r]\int|g|^2 .                 \tag{4}
\]
Every orbit of \(R_t\) is a great circle. Its intersection
with D lies in an arc of length at most \(2r\), because
the dot product with the cap center along the circle is
a cosine times an amplitude at most one. The restriction
of g is a trigonometric polynomial of degree at most J.
It suffices to prove the circle claim and integrate
over initial points, using Haar invariance.

Center the removed arc at zero. For the circle polynomial
h set \(Q(t)=|h(t)|^2+|h(-t)|^2=P(\cos t)\), with
P of degree at most \(n=2J\). Put
\(M=\sup_{[r,\pi]} Q\) and \(B=\sup_{[0,\pi]}Q\).
Chebyshev extrapolation from \([-1,\cos r]\) gives
\[
 B\le M T_n\left((3-\cos r)/(1+\cos r)\right)
 \le M e^{Cnr}.
\]
For the first inequality scale to \([-1,1]\). A
polynomial larger than the Chebyshev multiple beyond
one, after matching the exterior value by scaling,
would have n sign changes against \(T_n\) on the
interval plus an exterior zero. For the second,
the argument is \(1+2\tan^2(r/2)\).

The derivative is bounded by \(C(n+1)B\). For example,
\(z^n Q(t)\), \(z=e^{it}\), is a polynomial of degree
at most 2n bounded by B on the circle. The maximum
principle inside and on the reversed polynomial
outside bounds it by \(e^2 B\) at distance
\(1/(n+1)\) from any point of the circle.
Cauchy's estimate and differentiation of the monomial
give the derivative bound. Hence an interval of length
at least \(cM/[(n+1)B]\) inside \([r,\pi]\) carries
\(Q\ge M/2\), unless h vanishes identically. The
removed integral is at most rB. Its ratio to the
retained integral is at most
\(C(n+1)r e^{Cnr}\). This proves (4), including \(J=0\).

## 3. Many simultaneous caps

Take direction-1 links based at even second coordinate
and choose any m of the \(M_0=L^3/2\) candidates.
For each use the 12 plaquette running to the next
second coordinate. Its opposite direction-1 link is
unselected. Conditional on all other links y, requiring
the plaquette angle at each chosen face to be at most r
therefore specifies a product of m caps D(y). There is
no need for the plaquette events to be independent under
the Wilson measure.

The single-face argument before Hölder in L6a gives
\(\mathbb E_{\Psi^2}e^{\beta\phi_p/2}\le C_0\).
Since \(\phi_p\ge2\theta_p^2/\pi^2\),
\[
 \Pr_{\Psi^2}(D^c)\le C_0m e^{-\beta r^2/\pi^2}.
\]
For a unit trial vector in \(P_J\) the mass inside D
is at most \((1-ce^{-Cxr})^m\), by (4) and the
tensor product norm of the cap restrictions at fixed y.
This bound applies to arbitrary entanglement between
links. Split the overlap on D and its complement and
apply Cauchy–Schwarz. Taking the best trial yields
\[
 \sqrt{F_J}\le
 \exp[-cm e^{-Cxr}/2]+\sqrt{C_0m}\,e^{-\beta r^2/(2\pi^2)} .
                                                                    \tag{5}
\]

Choose \(m=\min\{M_0,\lfloor\exp[\beta/(2\pi^2)]\rfloor\}\).
For m large put \(r=\pi\sqrt{2\log m/\beta}\le1\).
The second term in (5) becomes \(\sqrt{C_0/m}\).
If \(F_J\ge f\), for sufficiently large m this forces
\(Cxr\ge\log m-O_f(1)\). In the regime of (2),
\(\log m\ge c_A\log E\) for E sufficiently large
depending on A. This proves the lower bound. For
bounded E depending on A and f, use the single-link
rank lower bound from L6a, \(x\ge c_f\sqrt\beta\).
No interchange of an infinite-volume limit and a
spin cutoff is required.

## 4. Interpretation for time iteration

On the physical intersection with \(P_J\), let \(\mu\)
be the top Ritz value, \(\lambda\) the true vacuum value
and \(r_1\) the true first eigenvalue ratio. Positivity
and the normalized projected vacuum give
\[
 F_J\le\mu/\lambda\le F_J+(1-F_J)r_1 .
\]
In particular (1) gives a sufficient rule for
\(1-(\mu/\lambda)^p\le\epsilon\) at time p,
\[
 H_\beta(J+1)\ge24\log(4Ep/\epsilon).
\]
This is a conservative vacuum control with exact
compression, before any numerical approximation.
It does not bound the complete excited trace. For the
lower bound on fidelity no claim of necessity for this
particular time-dependent rule follows.
