# YM-R193 | Wilson transfer decay from the four-dimensional Poincaré inequality

## Result

Take periodic fundamental \(SU(2)\) Wilson measure with positive coupling \(t\), even time period \(H\ge2\) and fixed even spatial periods at least four. Use the round unit three-sphere metric on every positive link, including the temporal links. Let \(C\) satisfy
\[
       {\rm Var}_{\mu_H} F\le C\,{\mathbb E}_{\mu_H}|dF|^2          \tag{1}
\]
on the whole four-dimensional field. For smooth observables whose derivative supports have circular time distance \(d\) between link midpoints, we obtain
\[
 |{\rm Cov}_{\mu_H}(F,G)|
    \le 2 C \|dF\|_2\|dG\|_2
             \exp\!\left[-\frac d2\,{\rm arcosh}
                   \left(1+\frac1{3tC}\right)\right].               \tag{2}
\]
This is a finite periodic assertion. Section 1 gives an optimized version and an option with a variance term.

If the same \(C\) works along an unbounded sequence of even time periods at this fixed spatial size and coupling, every positive excited eigenvalue of the projected one-step transfer satisfies
\[
       \boxed{\displaystyle
       \kappa_j=-\log(\lambda_j/\lambda_0)
          \ \ge\ {\rm arcosh}\left(1+\frac{\pi}{6\sqrt3\,t C}\right) .}    \tag{3}
\]
The constant in front of \(1/\sqrt{t C}\) as \(tC\to\infty\) is \(\sqrt{\pi/(3\sqrt3)}\). The proof of (3) uses the ordinary variance bound on sums of smooth observables of consecutive layers. It suffices there to have (1) for gauge-invariant functions of the whole field.

## Labels

**conjectured**. Paper derivations awaiting independent review. The two proofs use different operations. One propagates one-forms for the diffusion of the four-dimensional field. The other interpolates a single transfer crossing by a Gaussian observation and tests (1) on many consecutive crossings. The second uses the Gaussian idea of YM-R180 and the rotation estimate of YM-R190. Details are given below. No measurements or formal replay.

## Evidence

### 1. Finite periodic covariance by propagation of one-forms

Write \(U_p\) for the oriented plaquette product and \({\rm Re}\,U_p={\rm ReTr}(U_p)/2\). Count each elementary face once. The density relative to product probability Haar is proportional to \(e^\Phi\), where
\[
                  \Phi=t\sum_p({\rm Re}\,U_p-1).
\]
On the compact product let \(L=d_\mu^*d\) on functions and \(\mathcal A=dd_\mu^*+d_\mu^*d\) on one-forms, using the weighted adjoint at each degree. Both are nonnegative. The intertwining \(e^{-s\mathcal A}d=d e^{-sL}\) follows from \(d^2=0\) and the heat equation. The weighted Weitzenböck formula is
\[
             \mathcal A=\nabla_\mu^*\nabla+{\rm Ric}-{\rm Hess}\,\Phi .
\]
Indeed the change of adjoint from Haar subtracts contraction by \(\nabla\Phi\). Its anticommutator with \(d\) subtracts the Lie derivative, giving the drift in the rough Laplacian and the displayed negative Hessian on covectors. The product connection and Ricci term preserve the individual link cotangent bundles. All off-diagonal blocks between links therefore come from the Hessian. A mixed block has norm at most \(t\) per common plaquette, since differentiation once in each of two different unit quaternion factors gives a product bounded by the two tangent norms. Inverses preserve these norms.

Give spatial links time \(y_e\) equal to their layer and temporal links the time of their midpoint. A derivative support is any set of links containing all links with a nonzero partial derivative as a function of the field. For nonempty derivative supports \(S_F,S_G\), put
\[
 d=\min_{e\in S_F,f\in S_G}{\rm dist}_H(y_e,y_f),\qquad
 W_e=\exp\!\left[k\min_{f\in S_G}{\rm dist}_H(y_e,y_f)\right],
                         \qquad k>0 .
\]
Here \({\rm dist}_H\) is distance on the circle of length \(H\). Empty support gives a constant and zero covariance. The weights are constant in field space.

Let \(c_a=\cosh(ak)-1\). In the symmetric part of \(W\mathcal A W^{-1}\) the change to a mixed block multiplies the original block by \(\cosh(\log W_e-\log W_f)-1\). Spatial links have two incident temporal faces. Across those faces each sees two opposite spatial links at circular distance at most one, and four temporal links at distance \(1/2\), all counts with multiplicity. Temporal links see twelve spatial links at distance \(1/2\). The opposite temporal links are at the same midpoint time. The counts also hold for \(H=2\) when the opposite spatial link occurs twice. The two temporal layers have distinct positive temporal links. Purely spatial faces have no weight difference.

The spatial to spatial change thus has norm at most \(2tc_1\) by the row and column sums, the temporal to temporal change is zero and the rectangular change has norm at most \(t\sqrt{4\cdot12}\,c_{1/2}\). These bounds use the nonnegative matrix of block norms and Cauchy–Schwarz. Taking the larger eigenvalue of the resulting two by two matrix and using \(\mathcal A\ge0\) proves
\[
 {\rm Re}\langle v,W\mathcal A W^{-1}v\rangle\ge-\psi(k)\|v\|^2,
 \qquad
 \psi(k)=t\!\left(c_1+\sqrt{c_1^2+48 c_{1/2}^2}\right)
                    \le 3t c_1 .                                  \tag{4}
\]
The last inequality uses \(c_{1/2}\le c_1/4\). Differentiating the squared norm of a weighted heat solution gives \(\|W e^{-s\mathcal A}W^{-1}\|\le e^{s\psi(k)}\). No positive lower bound on the full one-form operator was used.

The scalar gap in (1) gives \(\|e^{-s\mathcal A} dG\|_2\le e^{-s/C}\|dG\|_2\) by intertwining. Indeed the squared norm on the left for scalar eigenvalues \(\nu_i>0\) and coefficients \(G_i\) is \(\sum_i\nu_i e^{-2s\nu_i}|G_i|^2\). Only the unweighted estimate here uses exact forms. Hence
\[
 \begin{split}
 {\rm Cov}(F,G)&=\int_0^\infty\langle dF,e^{-s\mathcal A}dG\rangle\,ds,\\
 |\langle dF,e^{-s\mathcal A}dG\rangle|
       &\le \|dF\|_2\|dG\|_2\min\{e^{-kd+s\psi(k)},e^{-s/C}\}.
 \end{split}
\]
The identity integrates the negative derivative of \(\langle F,e^{-sL}G\rangle\). With \(s_*=kd/(C^{-1}+\psi(k))\), bound the part after \(s_*\) directly as \({\rm Cov}(F,e^{-s_*L}G)\). This gives
\[
 |{\rm Cov}(F,G)|\le
 e^{-kd/(1+C\psi(k))}
 \left(\frac{\|dF\|_2\|dG\|_2}{\psi(k)}
                   +\sqrt{{\rm Var}F\,{\rm Var}G}\right).            \tag{5}
\]
One can use any \(k>0\), and either value \(\psi(k)\) or \(3t c_1\) throughout. Taking \(3t c_1=C^{-1}\) and using (1) gives (2).

### 2. Transfer, multiplicities and visibility

Write \(V\) for the spatial site count, \(X\) for the \(3V\) spatial links in a layer and \(dx\) for their probability Haar measure. Use the embedding \(x\in\mathbb R^{12V}\) so \(|x|^2=3V\). Define
\[
 a(x)=\exp\!\left[\tfrac t2\sum_{p\ {\rm spatial}}({\rm Re}\,U_p(x)-1)\right],
 \quad
 D(x,y)=a(x)e^{t(x\cdot y-3V)}a(y),
 \quad T(x,y)=\int D(x,h\cdot y)\,dh ,
\]
where \(h\) is a spatial site rotation with product Haar and
\((h\cdot y)_{v,i}=h_v y_{v,i}h_{v+i}^{-1}\). These are precisely the temporal links on a forward crossing, by the plaquette formula. Integration around the time circle gives the partition function \({\rm Tr}\,T^H\).

The operator \(D\) is positive semidefinite by the series for \(e^{t x\cdot y}\) as a sum of tensor inner products with positive coefficients. The series also gives trace class by summing the positive finite-rank traces on the diagonal. The projection onto site invariants commutes with \(D\) by simultaneous invariance, and \(T\) is their product. Both kernels are strictly positive, smooth and symmetric. The largest eigenvalue of each is simple with strictly positive eigenfunction. Indeed taking the absolute value increases the Rayleigh quotient for a function changing sign on positive-measure sets, and the positive kernel makes a nonnegative top eigenfunction strictly positive. Simplicity and simultaneous invariance make the top eigenfunction of \(D\) invariant, so the largest eigenvalue \(\lambda_0\) and its normalized eigenfunction \(\psi_0\) agree for the two operators.

List the positive eigenvalues of \(T\) repeatedly with multiplicity, with real orthonormal eigenfunctions \(\psi_j\), and put \(r_j=\lambda_j/\lambda_0\), \(S_h=\sum_j r_j^h\) for integers \(h\ge1\). The positive-eigenvalue eigenfunctions are smooth and invariant. The null space contributes nothing to positive powers. For a real bounded slice function \(f\) and \(1\le d<H\), put \(f_{ij}=\langle\psi_i,f\psi_j\rangle\). The trace expansion gives
\[
 \begin{split}
 {\rm Cov}_{\mu_H}(f(X_0),f(X_d))
  &=\frac{\sum_{i,j} r_i^{H-d}r_j^d |f_{ij}|^2}{S_H}
                   -\left(\frac{\sum_i r_i^H f_{ii}}{S_H}\right)^2\\
  &\ge\frac{\sum_{j\ge1}(r_j^d+r_j^{H-d})|f_{0j}|^2}{S_H}.
 \end{split}                                                        \tag{6}
\]
The diagonal terms after subtracting the squared mean form a nonnegative variance. Every other term is nonnegative.

For each excited \(j\) take \(f=\psi_j/\psi_0\). This is smooth with bounded derivatives at the fixed spatial volume because the strictly positive denominator has positive minimum. Then \(f_{0j}=1\). With \(d=H/2\), \(S_H\to1\) by trace summability. Hence (5) gives \(\kappa_j\ge k/(1+C\psi(k))\) whenever (1) is uniform along an unbounded sequence of time periods. No denominator bound uniform in spatial volume is required for the order of limits just used. Section 3 improves the simple rate in (2).

### 3. A sharper transfer estimate using a Gaussian crossing

**Stationary limit.** At fixed spatial volume let \(H\) tend to infinity first. A block of \(J\) crossings converges in law to the probability measure
\[
 \frac{\psi_0(x_0)\psi_0(x_J)}{\lambda_0^J}
 \prod_{i=0}^{J-1}D(x_i,h_i\cdot x_{i+1})
             \prod_{i=0}^{J} dx_i\prod_{i=0}^{J-1}dh_i .            \tag{7}
\]
Indeed the omitted periodic portion supplies \(T^{H-J}(x_J,x_0)\). After dividing by \(\lambda_0^{H-J}\) this tends to \(\psi_0(x_J)\psi_0(x_0)\) in Hilbert–Schmidt norm. The squared error \(\sum_{j\ge1} r_j^{2(H-J)}\) tends to zero by trace summability at fixed \(J\), and \(S_H\to1\). Bounded functions of the fixed block, including the squared gradients of smooth tests, pass to the limit. Thus (1) holds for such tests in (7) with the same \(C\). This passage does not require a Poincaré estimate for an arbitrarily pinned law.

The slice process has stationary density \(\pi=\psi_0^2\) against Haar and reversible transition operator \(Qf=T(\psi_0 f)/(\lambda_0\psi_0)\). Conditional on the slices the temporal layers are independent with the weights in (7). For a single crossing write \(X=X_i,\ Y=X_{i+1}\) and \(Y'=h_i\cdot Y\). Changing variables in (7) at \(J=1\) makes \(h_i\) independent of \((X,Y')\), and the pair has density
\[
              \psi_0(x)D(x,y')\psi_0(y')/\lambda_0 .                \tag{8}
\]
For the ratio eigenfunction \(f=\psi_j/\psi_0\), \(j\ge1\), write \(r=r_j\). Then \(\mathbb E_\pi f=0,\ \mathbb E_\pi f^2=1,\ Qf=rf\). By (8), the conditional density of \(X\) is \(\psi_0(x)D(x,Y')/(\lambda_0\psi_0(Y'))\). On these invariant eigenfunctions \(D\psi_j=T\psi_j\), so \(\mathbb E[f(X)\mid Y']=r f(Y')\).

**Interpolation.** For real \(s\) put
\[
 A=\sqrt t\, e^s,\qquad B=\sqrt t\, e^{-s},\qquad
 Z=A X+B Y'+G,\qquad G\sim N(0,I_{12V})
\]
with independent Gaussian noise. Write \(p_s\) for its observation density, \(w_s(z)=\mathbb E[f(X)\mid Z=z]\) and \(u(s)=\mathbb E\,w_s(Z)^2\). The conditional law of \(X,Y'\) at \(z\) factors. The term \(-AB x\cdot y'\) from the Gaussian cancels the term \(t x\cdot y'\) in (8), and both squared lengths are constant. In particular \(w_s\) is invariant under the simultaneous site action on quaternion blocks of \(z\).

We claim
\[
    u(-\infty)=r^2,\qquad u(+\infty)=1,\qquad
               u'(s)=2\mathbb E|\nabla w_s(Z)|^2 .                 \tag{9}
\]
At the negative end \(w_s(Z)=\mathbb E[f(X)\mid Z,Y']\) by conditional independence. Relative to \(X\mid Y'\) this conditional expectation uses the normalized tilt \(e^{A x\cdot(Z-BY')}\). Since \(Z-BY'=AX+G\), it tends to the untilted value \(r f(Y')\) by compactness and bounded convergence. At the positive end \(Z/A\to X\) almost surely. Estimating \(f(X)\) by \(f\) evaluated after normalizing each quaternion block of \(Z/A\) to unit length gives mean-square error tending to zero, so the conditional expectation has at most this error.

For the derivative let \(v(z)=\mathbb E[AX-BY'\mid Z=z]\). Differentiating the Gaussian densities gives
\[
 \partial_s p_s=-{\rm div}(p_s v),\qquad
 \partial_s(p_s w_s)=-{\rm div}\big(p_s(w_sv+\nabla w_s)\big).
\]
Indeed \(\nabla w_s={\rm Cov}(f(X),AX+BY'\mid Z)\), and the \(Y'\) covariance vanishes conditionally, so this is also the covariance with \(AX-BY'\). Differentiate \(\int p_sw_s^2\) using these equations and integrate by parts to get (9). On every bounded \(s\)-interval the Gaussian shifts are bounded, \(w_s\) and its spatial derivatives are bounded by conditional moment identities, and Gaussian tails justify the integrations.

**Testing the four-dimensional inequality.** For the crossing at \(i\) use the smooth field observable
\[
          g_i=\mathbb E_G w_s(A X_i+B h_i\cdot X_{i+1}+G)
\]
where only the auxiliary noise is averaged. It is invariant under the full site action, since the arguments before adding \(G\) rotate simultaneously and the noise is isotropic. In the stationary law its mean is zero. We have
\[
 \mathbb E[g_i\mid X_{i+1}]=r f(X_{i+1}),\qquad
                  \mathbb E[g_i f(X_i)]=u(s).                      \tag{10}
\]
For the first identity condition first on \(Y',h_i\) and use \(\mathbb E[f(X)\mid Z,Y']=w_s(Z)\), independence of \(h_i\) in (8), and \(f(Y')=f(Y)\). The second follows by conditioning on \(Z\).

Let \(G_J=\sum_{i=0}^{J-1} g_i\) and \(F_J=\sum_{i=0}^{J-1}f(X_i)\). For \(k\ge1\) the expectation of \(g_i f(X_{i+k})\) is \(r^k\) and that of \(g_i f(X_{i-k})\) is \(r^k u(s)\) whenever the indicated indices occur. This follows by (10), the forward and reversed Markov property at the corresponding endpoint, and \(Qf=rf\). Thus by summing geometric series
\[
 \lim_{J\to\infty}\frac{{\rm Cov}(G_J,F_J)}{J}
                =\frac{u+r}{1-r},\qquad
 \lim_{J\to\infty}\frac{{\rm Var}(F_J)}{J}=\frac{1+r}{1-r}.
\]
Cauchy–Schwarz gives \(\liminf {\rm Var}(G_J)/J\ge (u+r)^2/(1-r^2)\).

For the gradient cost put \(E_s=\mathbb E|\nabla w_s(Z)|^2\), and define
\[
        L(s)=(e^s+e^{-s})^2+12 e^{-2|s|} .
\]
At fixed \(h_i\), differentiation in \(X_i\) costs at most \(A^2 E_s\) in mean square, and in \(X_{i+1}\) at most \(B^2 E_s\), by orthogonality of the site action, tangent projection and Jensen. The vectors of old and new spatial derivatives separately have squared \(L^2\) norms at most \(JA^2 E_s\) and \(JB^2 E_s\) because within each list the layers are disjoint. Their sum costs at most \(J(A+B)^2 E_s\).

For temporal derivatives a unit infinitesimal rotation of \(h_{i,v}\) from the left acts on the six new links incident to \(v\), by maps of operator norm one from the site tangent space. Cauchy–Schwarz bounds the squared norm of this site's derivative by six times the sum of the corresponding squared gradients on \(Y'\). Summing counts each new link twice. Simultaneous invariance of the noise average makes the site derivative also the negative of the corresponding rotation derivative on the old field. Hence the temporal cost is at most \(12J\min(A^2,B^2) E_s\). Temporal layers in this sum are distinct. It follows that
\[
 \mathbb E|dG_J|^2\le Jt L(s) E_s,\qquad
        \frac{(u+r)^2}{1-r^2}\le \frac{Ct}{2} L(s) u'(s).            \tag{11}
\]
The second inequality uses (1) after the stationary limit at each fixed \(J\), followed by \(J\to\infty\).

Finally
\[
 I=\int_{\mathbb R}\frac{ds}{L(s)}
      =\int_1^\infty\frac{dx}{(x+1)^2+12}=\frac{\pi}{6\sqrt3}
\]
by symmetry and \(x=e^{2s}\) on the positive half. Integrating (11) after division by \(L(s)(u+r)^2\) gives
\[
 \frac{2I}{Ct}\le (1-r^2)\int_{r^2}^1\frac{du}{(u+r)^2}
              =\frac{(1-r)^2}{r}=2(\cosh\kappa_j-1),
\]
which is (3).

### 4. Fixed coupling, trace costs and limits

The logarithmic Sobolev convention of YM-R190 (1) implies (1) here with the same coefficient by taking \(1+\epsilon F\) and comparing second-order terms. The direct Hessian estimate in YM-R190 Section 2 also works on the original field with all links free since each occurs six times. It gives \(C=(2-24t)^{-1}\) at \(t<1/12\). For all even periods at least four, the matching calculation in YM-R190 Sections 3–5 and the refinement in YM-R192 Sections 1–4 give the following choices, subject to those paper arguments:
\[
 \begin{split}
 C&=\frac1{\rho_Y}+\frac{1+108t^2/\rho_Y^2}{\rho_X},\\
 (\rho_X,\rho_Y)&=(2-107t^2/5,\ 2-6t)
                         &&\text{for }0<t<\sqrt{10/107},\\
 (\rho_X,\rho_Y)&=(3-473t^2/20,\ 3-15t/2)
                         &&\text{for }0<t<\sqrt{60/473}.
 \end{split}                                                        \tag{12}
\]
To apply just the full-field estimates on a rectangle, the parity projection is well defined since all periods are even. At lengths at least four each face has four distinct links, the six three-edge routes around a selected edge have disjoint link sets, and each unordered pair of incident edges on distinct axes gives exactly one face. Thus the matching, the count of six occurrences per residual link and the corner sum are unchanged. The conditional entropy argument and the weighted one-sphere calculation use no aspect ratio. The large width restrictions for the strip heat estimate are separate. We use the coefficient before the four-slice factor seven in YM-R190 (10). For the separate variance estimate of YM-R196 (8), the empty prefix also works. It gives \(C\le27\) when \(t\le7/20\). For example \(t\le7/20\) gives \(C<1000\) from YM-R192 (6)–(8) and (12). At \(t=0\) the transfer is rank one.

For a bound \(\kappa_j\ge\gamma>0\) uniform in the excited index, one has at fixed spatial size
\[
 S_h-1\le e^{-(h-b)\gamma}(S_b-1)\quad(h\ge b\ge1),\qquad
 0\le 2\log S_h-\log S_{2h}\le 2\log S_h .
\]
For instance \({\rm Tr}\,T\le{\rm Tr}\,D\le1\), while the Rayleigh quotient of the constant function and Jensen give \(\lambda_0\ge e^{-6tV}\). Indeed the real plaquette average under product Haar is zero, and the two half spatial energies and one temporal energy count \(6V\) faces. Hence \(S_1\le e^{6tV}\). An alternative bound uses a trial function for \(D\) supported where every spatial link lies in the geodesic ball of radius \(\delta\le1\) about the identity. The single ball has Haar measure at least \(8\delta^3/(3\pi^3)\) by the radial density \((2/\pi)\sin^2\theta\). The spatial plaquette angles there are at most \(4\delta\), and the crossing angles at most \(2\delta\) when both fields are in the trial set. The normalized indicator and \(1-\cos\theta\le\theta^2/2\) give
\[
              S_1\le e^{30tV\delta^2}
                       \left(\frac{3\pi^3}{8\delta^3}\right)^{3V}.
\]
Taking \(\delta=(1+t)^{-1/2}\) still leaves an extensive logarithm. Neither estimate alone makes a strip trace small at spatial periods \(2h\) as \(h\) grows.

If along a physical mesh sequence \(t\sim a\log M\) one had \(C\le D_0 M^2/t\) uniformly in the required long time periods, then (3) would imply
\[
            \liminf_{M\to\infty} M\inf_{j\ge1}\kappa_j
                              \ge\sqrt{\pi/(3\sqrt3 D_0)} .
\]
This concerns lattice transfer energies at the chosen spatial sizes. Uniformity in a family of spatial sizes requires the same hypothesis throughout that family.

### 5. Standard analytic inputs for source checking

The compact smooth weighted Hodge Laplacians on a closed manifold with smooth strictly positive density have self-adjoint nonnegative realizations, discrete spectra, and smooth heat flows on smooth data. We use the ordinary one-form Weitzenböck formula for the Levi-Civita connection and the adjoint change described in Section 1. The remaining spectral arguments use the compact self-adjoint spectral theorem, the Hilbert–Schmidt kernel norm and trace identities. The Gaussian differentiation and all numerical constants for (2) and (3) are included above.

## Not done / not checked

GAP: no coefficient of order \(M^2/t\) for the running four-dimensional Wilson law is established here. A transfer gap for each spatial torus does not by itself control the number of thermally occupied states, the thermodynamic limit, the existence or uniqueness of a continuum theory, or a physical mass gap. Equations (12) are conditional on the cited fixed-coupling paper bounds. No priority claim is made.

## Resume here

Use the crossing interpolation simultaneously on many orthogonal ratio eigenfunctions. Seek a counting estimate from the low eigenvalues of the Dirichlet form of (7), and retain the price of all higher modes in the thermal trace. In applying a bound for a finite periodic law, check the change to the stationary end weights in (7).
