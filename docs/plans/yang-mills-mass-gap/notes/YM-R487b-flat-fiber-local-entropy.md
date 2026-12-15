# YM-R487b. Flat-fiber entropy and local Hessian error

## Result

On the flat coarse fiber of R487, the forward relative entropy
to the centered saddle Gaussian is \(O_d(N/\beta)\), where \(N\)
is the number of free fine links. A marginal on \(m\) free
links has entropy \(O_d(m/\beta)\), uniformly in the link
positions and the periodic volume. For the fixed finite source of R487a this
improves the absolute error in the local pressure Hessian to
\(O_{S,d}(\beta^{-1/2})\).

## Labels

**Conjectured.** Conditional paper proof in the program's truth
standard. The inputs are the uniform geometry of R483b, the
flat-fiber moments of R487 at `b631b144`, and the localized
source estimates of R487a at `7e230f7d`.

## Evidence

### 1. The odd term in the lower partition bound

Use the centered translated coordinates of R484 §1. Write
\[
 H(y)=H_W(e^y u^*)-H_*,\qquad
 Q(y)=\tfrac12 y^{\mathsf T}D_Wy
\]
on the product of the radius-\(\pi\) exponential balls. Let
\(j(y_e)=c_0(\sin |y_e|/|y_e|)^2\), with \(c_0=1/(2\pi^2)\),
be the probability-Haar density in one ball. Set
\[
 Z_H=\int e^{-\beta H(y)}\prod_e j(y_e)\,dy,\qquad
 Z_Q=c_0^N\int_{\mathbb R^{3N}}e^{-\beta Q(x)}\,dx
     =c_0^N(2\pi/\beta)^{3N/2}(\det D_W)^{-1/2}.
\]
The Gaussian \(\gamma_\beta\) has density
\(c_0^Ne^{-\beta Q}/Z_Q\) on \(\mathbb R^{3N}\).

Bounded local fourth derivatives and bounded face incidence give
\[
 H(y)=Q(y)+T_3(y)+R_4(y),\qquad
 |R_4(y)|\le C_d\sum_e |y_e|^4,
\]
where \(T_3\) is the sum of homogeneous cubic plaquette terms
with bounded coefficients. The constant and linear terms vanish
in the centered action.

Take the odd coordinate map
\(u_j(x)=a\tanh(x_j/a)\), with \(a>0\) fixed so that the image
of every link lies strictly inside its exponential ball. Restrict
\(Z_H\) to that image and change variables. The exact lower
comparison is
\[
 \frac{Z_H}{Z_Q}\ \ge\
 \mathbb E_{\gamma_\beta}
 \exp\!\left[-\beta\{H(u(x))-Q(x)\}
      +\sum_e\log\frac{j(u_e(x))}{c_0}
      +\log\det Du(x)\right].
\]
The full centered Gaussian is invariant under \(x\mapsto-x\),
so \(\mathbb E_{\gamma_\beta}T_3(u(x))=0\). This uses joint
inversion even when the Gaussian coordinates are correlated.
The fourth-order term has mean absolute value at most
\(CN/\beta^2\). The bounds \(|u_j(x)-x_j|\le C|x_j|^3\),
\(|u_j(x)|\le|x_j|\), and the uniform spectral bounds on \(D_W\)
give
\(\mathbb E_{\gamma_\beta}|Q(u(x))-Q(x)|\le CN/\beta^2\)
by Cauchy–Schwarz. On this image
\(\log(j(u_e)/c_0)\ge-C|u_e|^2\), and the coordinate Jacobian
satisfies \(\log\det Du(x)\ge-C\|x\|^2\). The two logarithms
therefore cost at most \(CN/\beta\) in expectation. Jensen yields
\[
                    \log Z_H\ge\log Z_Q-CN/\beta.           \tag{20}
\]
This part holds throughout the uniform small-boundary
neighborhood of R483b.

### 2. Forward entropy at flat coarse data

Let \(\nu_\beta=Z_H^{-1}e^{-\beta H}\prod_e j(y_e)\,dy\)
on the logarithm chart, and write
\(D_\beta=D(\nu_\beta\|\gamma_\beta)\). The relative density is
bounded above for every finite volume and beta, so the forward
entropy is finite. Its exact identity is
\[
 D_\beta=\log(Z_Q/Z_H)-\beta\mathbb E_{\nu_\beta}(H-Q)
       +\mathbb E_{\nu_\beta}\sum_e\log(j(y_e)/c_0).
\]
The Haar term is nonpositive. At flat data (18) of R487 gives
uniform moments of each \(\sqrt{\beta}\,y_e\), in particular
\(\beta\mathbb E_{\nu_\beta}|R_4|\le CN/\beta\).

Couple \(X=\sqrt{\beta}\,Y\) and \(Z=\sqrt{\beta}\,G\), with
\(Y\sim\nu_\beta\) and \(G\sim\gamma_\beta\). The Gaussian
quadratic transport inequality and the covariance bound give a
coupling with \(\sum_e\mathbb E|X_e-Z_e|^2\le C D_\beta\).
Entropy is invariant under this common rescaling. This is the
transport step of R484b applied before estimating the entropy.
[M. Talagrand, Transportation Cost for Gaussian and Other Product Measures, GAFA 6 (1996), 587–600](https://geodesic.mathdoc.fr/item/GFA_1996__6_1_58238/).

The expectation of \(T_3(Z)\) vanishes. In each local cubic
monomial, replace the three factors one at a time and apply
Cauchy–Schwarz to the difference and the product of the other
two factors. The uniform fourth moments bound that product in
\(L^2\). Bounded incidence and homogeneity give
\[
 \beta|\mathbb E_{\nu_\beta} T_3(Y)|
 \le C\beta^{-1/2}\sum_e\|X_e-Z_e\|_2
 \le C\beta^{-1/2}\sqrt{N D_\beta}.
\]
Combining this with (20) and absorbing the square-root term
proves
\[
                  D(\nu_\beta\|\gamma_\beta)\le C_d N/\beta. \tag{21}
\]

### 3. Entropy of overlapping translated marginals

Let \(\bar\nu,\bar\gamma\) be the laws of \(X,Z\), and put
\(\Sigma=D_W^{-1}\), the full covariance of \(\bar\gamma\).
Its spectrum belongs to a fixed positive interval. For a
nonempty set \(P\) of \(m\) distinct free links, let \(P_a\)
be coordinate restriction to \(P+a\), translated by an even
translation \(a\), with the same ordering at each translate.
Let \(\Sigma_a=P_a\Sigma P_a^{\mathsf T}\) and
\[
              B_a=\Sigma_a^{-1/2}P_a\Sigma^{1/2}.
\]
The matrices \(\Sigma_a\) have the same uniform spectral bounds,
since \(P_a^{\mathsf T}\) is an isometry. Thus
\(B_aB_a^{\mathsf T}=I\). Each link belongs to at most \(m\)
of the translates counted with multiplicity. Indeed, each
element of \(P\) can be translated to a fixed link by at most one
even translation. Consequently
\[
 \sum_a B_a^{\mathsf T}B_a
 \le C\,\Sigma^{1/2}\Big(\sum_a P_a^{\mathsf T}P_a\Big)\Sigma^{1/2}
 \le C_1 m I .
\]
This argument uses the full covariance and allows arbitrary
overlap of the translates.

For \(p=1/(C_1m)\), the Gaussian Brascamp–Lieb inequality
and entropy duality give
\[
        p\sum_a D(\bar\nu_{P+a}\|\bar\gamma_{P+a})
                             \le D(\bar\nu\|\bar\gamma).      \tag{22}
\]
Here is the semigroup argument in the form used. Let \(P_t\)
be the standard Ornstein–Uhlenbeck semigroup in each target
space, and set \(u_a(t)=\log P_t e^{f_a}\) for smooth bounded
\(f_a\), with \(w(t,z)=\sum_a p\,u_a(t,B_a z)\).
The generator \(L=\Delta-z\cdot\nabla\) intertwines with the
co-isometries. The chain rule gives
\[
 (\partial_t-L)w=\sum_a p|\nabla u_a|^2,\qquad
 |\nabla w|^2\le\sum_a p|\nabla u_a|^2,
\]
where the second inequality uses
\(\sum_a pB_a^{\mathsf T}B_a\le I\).
Thus \((\partial_t-L)e^w\ge0\). Integrating against the
standard Gaussian and sending \(t\) to infinity bounds the
log moment of \(\sum_a p f_a(B_a z)\) by the weighted sum of
the marginal log moments. Apply the variational formula for
relative entropy to this bound and take the individual
suprema. Whitening the full vector and each marginal gives
(22), since the corresponding linear maps are invertible
on their respective spaces. The bounded smooth tests give
the same variational suprema by approximation. See the
Gaussian semigroup and entropy arguments in the following
sources. [Barthe, Cordero-Erausquin, Ledoux and Maurey, §§2, 3.1 and 6](https://arxiv.org/abs/0907.2858). [Carlen and Cordero-Erausquin, §2](https://arxiv.org/abs/0710.0870).

At flat data both laws are invariant under the \(V_c\) even
translations. Since \(N=(d-1)(2^d-1)V_c\), (21)–(22) imply
\[
                  D(\bar\nu_P\|\bar\gamma_P)\le C_d m/\beta. \tag{23}
\]
For a monomial \(f\) of degree at most four on at most four
links, Cauchy–Schwarz applied to the difference of densities
factored into their square-root difference and sum gives
\[
 |\mathbb E_{\bar\nu}f-\mathbb E_{\bar\gamma}f|
 \le \sqrt{D(\bar\nu_P\|\bar\gamma_P)}
        \sqrt{2(\mathbb E_{\bar\nu}f^2+\mathbb E_{\bar\gamma}f^2)}
 \le C_d\beta^{-1/2}.
\]
The first inequality uses squared Hellinger distance bounded
by forward entropy, with the convention
\(\int(\sqrt{\rho}-\sqrt{\eta})^2\). The last uses uniform
eighth moments from (18) and the Gaussian covariance bound.

### 4. Local pressure Hessian

Use the source \(W(s)\) of R487a with first and second speeds
bounded at zero. Its centered energy \(H_s\) and reference
quadratic form \(Q_s\) use the same definitions as in §1.
The localized derivative estimates of R487a give a uniform
absolute coefficient sum for each \(\partial_s^jQ_s\)
and cubic remainders bounded by
\(C\sum_e\omega_e|y_e|^3\) for \(j=1,2\), where
\(\sum_e\omega_e\le C_{S,d}\). Thus
\(\beta(\partial_s^jH_s-\partial_s^jQ_s)\) is
\(O_{S,d}(\beta^{-1/2})\) in \(L^2(\nu_\beta)\) by the
sixth moment bound. All derivatives in the following
comparison are evaluated at zero.

The quadratic \(\beta Q_s^{(j)}(Y)\) is an absolutely
bounded coefficient sum of scaled degree-two monomials.
Its mean error is bounded using (23). In the square of
\(\beta Q_s'(Y)\), each product of two terms uses at most
four distinct links, including when the two plaquettes share
links. Its coefficients have uniformly bounded absolute sum.
The degree-four moment comparison therefore gives the same
\(O_{S,d}(\beta^{-1/2})\) variance error. The cubic remainder
changes the actual variance by that order by Cauchy–Schwarz
and the uniform quadratic \(L^2\) bounds.

The actual and Gaussian centered log partitions have second
derivatives of their negative logarithms given respectively by
\[
 \mathbb E_{\nu_\beta}[\beta H_s'']-
       \operatorname{Var}_{\nu_\beta}(\beta H_s'),\qquad
 \mathbb E_{\gamma_\beta}[\beta Q_s'']-
       \operatorname{Var}_{\gamma_\beta}(\beta Q_s').
\]
Haar in the left-translated chart is independent of \(s\).
The Gaussian negative log partition differs from
\(\tfrac12\log\det D_s\) by a constant along the source.
Consequently
\[
 \left|\left.\partial_s^2
     \left[F_\beta(W(s))-\beta H_*(s)
                    -\tfrac12\log\det D_s\right]\right|_{s=0}\right|
                      \le C_{S,d}\beta^{-1/2}.              \tag{24}
\]
Polarization gives the same fixed-entry bound for a pair of
coarse edges, uniformly in their positions.

## Not done / not checked

This proof gives no decay in the error as the two source
positions separate and no summable bound on the Hessian error
over macroscopic sources. It uses flat coarse data for the
entropy improvement and for the translation average. No
numerical experiments or Lean checks were run. Independent
review of this new deduction is pending.
