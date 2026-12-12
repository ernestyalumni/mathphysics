# YM-R206 | One stationary crossing and an endpoint alternative

## Result

On a fixed spatial torus the positive projected Wilson transfer has normalized thermal trace \(S_m=\operatorname{Tr}(T/\lambda_0)^m\). Integrate out the temporal links by a rotation on a **single stationary crossing**, leaving two spatial configurations \(X,Y\). Their joint law \(\xi\) is given in (2). Let \(\mathcal L_\xi\) be the ordinary gradient operator on these two configurations. Retain only functions invariant under the **same** spatial gauge rotation of both. For \(t>0\), integer \(m\ge1\), and spatial site count \(V\), we obtain
\[
 \boxed{\displaystyle
           S_m\le (1-e^{-m})^{-12V}\,
             {\rm Tr}_{\rm inv}\exp[-m\mathcal L_\xi/(2t)].}        \tag{1}
\]
Both traces include the constant or ground mode. The auxiliary Gaussian factor tends to one for spatial sides \(2m\). There is a version with a larger heat time, and a separate estimate using only the spectrum of a Gaussian observation interpolating between the two slices. These estimates do not use the spectrum of an entire long block. Section 5 gives a second option with a weaker high-energy requirement and an endpoint quotient at low energies.

A useful input to (1) has gap of order \(t/M\) at \(m=LM\), together with a count, on the **single crossing**. A block gap of order \(t/M^2\) alone would not supply that estimate by restriction. The scalar control passes both the single-crossing and the endpoint alternatives. The corresponding physical Wilson inputs remain open.

## Labels

**conjectured**. Paper derivation from the Gaussian crossing identities of YM-R193, the determinant argument of YM-R187 and YM-R197, and an invariant trace comparison. We give the single-crossing argument, the noise charge and the quotient alternative explicitly. No measurement, physical seed or formal replay.

## Evidence

### 1. The rotated law

Use the periodic fundamental \(SU(2)\) spatial links with the unit round metric and probability Haar. Take spatial periods at least four. Write \(a(x)\) for the exponential of \(-t/2\) times the sum of spatial plaquette prices \(1-\operatorname{ReTr}U_p/2\). If \(x,y\) are embedded in \(\mathbb R^{p}\), \(p=12V\), then \(|x|^2=|y|^2=3V\). Put
\[
 D(x,y)=a(x)e^{t(x\cdot y-3V)}a(y),\qquad
 T=D\Pi=\Pi D,\qquad
 d\xi(x,y)=\lambda_0^{-1}\psi_0(x)D(x,y)\psi_0(y)\,dx\,dy .          \tag{2}
\]
Here \(\Pi\) averages the spatial site gauge group, which acts by linkwise orthogonal transformations. The equality uses simultaneous invariance of \(D\). The symmetric compact kernel \(D\) is nonnegative as an operator by the power series of the exponential of the inner product. Its top eigenvalue is positive and simple, with a strictly positive normalized eigenfunction \(\psi_0\), by strict positivity of the kernel. Thus \(\psi_0\) is invariant. The projected transfer \(T\) has the same top eigenpair. Positive eigenvalues below the top are \(\lambda_0 r_j\) in decreasing order, with \(\kappa_j=-\log r_j>0\). Every eigenfunction of \(T\) with positive eigenvalue is invariant. The kernels are trace class, for example by the rank-one power series for \(D\) with finite integrated diagonal. The normalized trace counts only positive eigenvalues.

Both marginals of (2) are \(\pi(dx)=\psi_0^2(x)\,dx\). To obtain (2) from the stationary step with temporal link field \(h\), change the new configuration to \(Y=h\cdot Y_{\rm old}\) before discarding \(h\). The norm and energy in (1) are those of functions of the two **rotated-frame variables** \(x,y\) directly, with no temporal derivative. This form is distinct from the form on three fields in YM-R197. In the new frame the transition is the ground transform of \(D\). For real normalized transfer eigenfunctions \(\psi_j\), the functions \(f_j=\psi_j/\psi_0\) are orthonormal in \(\pi\), centered and satisfy \(\mathbb E[f_j(X)\mid Y]=r_j f_j(Y)\).

### 2. Determinant comparison on one step

Let \(s\in\mathbb R\), \(A=\sqrt t e^s,\ B=\sqrt t e^{-s}\), and observe
\[
         Z=A X+B Y+G
\]
with \(G\) independent standard Gaussian in \(\mathbb R^p\). Put \(w_j(z)=\mathbb E[f_j(X)\mid Z=z]\), depending also on \(s\). Take any finite list of the \(f_j\) and let \(U(s)\) be the Gram matrix of the \(w_j(Z)\)'s. Then
\[
    U(-\infty)=\operatorname{diag}(r_j^2),\qquad U(+\infty)=I,\qquad
    U'_{ij}=2\mathbb E\,\nabla w_i(Z)\cdot\nabla w_j(Z).             \tag{3}
\]
Indeed, the factor \(e^{t x\cdot y}\) cancels the cross term of the Gaussian likelihood, so \(X,Y\) are conditionally independent given \(Z\). In particular \(\mathbb E[w_j(Z)\mid Y]=r_j f_j(Y)\). As \(s\to+\infty\) prediction of \(X\) from \(Z/A\) has vanishing mean square error, hence the same holds for the bounded continuous \(f_j\) by continuous bounded extension from the compact slice. At the negative end \(Y\) can be recovered in this sense from \(Z/B\). The posterior of \(X\) at \(z\) has density proportional to \(\psi_0(x)a(x)e^{A z\cdot x}\), since its squared norm is constant. As \(s\to-\infty\), \(AZ\to tY\) in probability. The posterior mean of \(f_j\) therefore tends in mean square to \(r_j f_j(Y)\).

For the differential identity use a linear combination \(f\) and its mean \(w\), and write \(p_s\) for the observation density. Differentiation against a smooth compactly supported test gives the continuity equations for \(p_s\) and \(p_s w\) with fluxes \(p_s \mathbb E[AX-BY\mid Z]\) and \(p_s \mathbb E[f(X)(AX-BY)\mid Z]\). Differentiating the squared norm and integrating by parts gives twice the integral of \(\nabla w\) paired against the conditional covariance of \(f\) with \(AX-BY\). Conditional independence removes the \(Y\) term. The remaining \(A\operatorname{Cov}(f,X\mid Z)\) is exactly \(\nabla w\) by the displayed posterior. Gaussian tails at fixed bounded \(s\)-intervals justify differentiation and the integrations by parts for these bounded functions and their bounded gradients. Polarization proves (3). In particular \(U(s)\) is positive definite. All observed functions are invariant under the simultaneous site action on the \(p\) coordinates.

Let \(\nu_j(s)\) be the ordered positive spectrum of the Euclidean gradient operator of the law of \(Z\) on invariant functions. This Gaussian mixture with bounded signal has compact resolvent at each \(s\). Indeed conjugation by its square-root density gives potential \(|\nabla\log p_s|^2/4+\Delta\log p_s/2\ge |z|^2/8-C_s\), since the score is minus \(z\) plus the bounded conditional signal and \(\Delta\log p_s\ge-p\). This controls the tails of the form unit ball and local compactness controls bounded regions. The min-max formula on a countable core of smooth compactly supported functions averaged over rotations gives measurability, as for YM-R187 Section 1.

Choose the first \(n\) positive excited transfer modes. Orthonormalize their observations by \(U^{-1/2}\) and apply the min-max principle for sums to obtain
\[
   \sum_{j\le n}\nu_j(s)
       \le\tfrac12\,\operatorname{Tr}(U^{-1}U')
       =\tfrac12\,\frac d{ds}\log\det U,\qquad
        \sum_{j\le n}\int_{\mathbb R}\nu_j(s)\,ds
                  \le\sum_{j\le n}\kappa_j .                        \tag{4}
\]
The sum principle follows by expanding the orthonormal functions in eigenvectors, with total weight \(n\) and weight at most one per eigenvector. In the variable \(z=e^{2s}/(1+e^{2s})\), the normalized observation \(Z/(A+B)\) has law that of
\[
      zX+(1-z)Y+\sqrt{z(1-z)/t}\,G .
\]
If its corresponding eigenvalues are \(\widetilde\nu_j(z)\), scaling gives \(\int\nu_j(s)ds=(2t)^{-1}\int_0^1\widetilde\nu_j(z)dz\). This normalization describes a Euclidean Brownian bridge between the adjacent slices.

### 3. A compact comparison with an exact charge for invariance

Give the independent Gaussian a gradient coefficient \(\zeta t\) for any fixed \(\zeta>0\). Let \(\sigma_j\) denote the ordered positive spectrum on **simultaneous invariants** of
\[
  \mathcal L_\xi\otimes I+\zeta t I\otimes\mathcal O,\qquad
  \mathcal O=-\Delta_G+G\cdot\nabla_G .
\]
The action rotates \(X,Y,G\) together. Lifting a function of \(Z\) to this space preserves its \(L^2\) norm. The two sphere derivatives have energy at most \(A^2+B^2\) times the Euclidean energy by orthogonal tangent projection. The noise derivative adds \(\zeta t\) times that energy. The min-max comparison, which also applies by closure, gives
\[
 \sigma_j\le t(2\cosh(2s)+\zeta)\nu_j(s),\qquad
 I_\zeta=\int_{\mathbb R}\frac{ds}{2\cosh(2s)+\zeta}
          =\tfrac12\int_0^\infty\frac{dv}{v^2+\zeta v+1}.
\]
The change of variables is \(v=e^{2s}\). In particular \(I_2=1/2\) and \(I_\zeta\uparrow\pi/4\) as \(\zeta\downarrow0\). Equation (4) implies
\[
 S_m-1\le\sum_j\exp[-m\textstyle\int_{\mathbb R}\nu_j(s)\,ds]
                      \le\sum_j e^{-m I_\zeta\sigma_j/t}.            \tag{5}
\]
Indeed if one ordered increasing list has smaller prefix sums, it has larger sums of \((x-u)_+\) over its entries \(u\), by maximizing \(nx\) minus the prefix sum over \(n\ge0\). Integrate against \(m^2 e^{-mx}dx\) and use nonnegativity. This proof permits any available number of transfer modes, and the sum over the product operator is finite by compact heat and the Gaussian Hermite spectrum.

Although the product has invariant vectors built from two noninvariant factors, we have for \(a,b>0\)
\[
 {\rm Tr}_{\rm inv}(e^{-a\mathcal L_\xi}\otimes e^{-b\mathcal O})
           \le (1-e^{-b})^{-p}{\rm Tr}_{\rm inv} e^{-a\mathcal L_\xi}.
                                                                         \tag{6}
\]
For a spatial gauge transformation \(g\), write \(U_g\) and \(V_g\) for the two unitary actions. Invariance of the measures and metrics implies commutation with the corresponding heat flows. The invariant projector is \(\int U_g\otimes V_g\,dg\) for probability Haar on the compact site group. The trace of \(U_g e^{-a\mathcal L_\xi}\) is nonnegative since it is the integral of the scalar heat kernel evaluated between rotated and original points. This diagonal formula also follows by splitting the heat time into halves and using the product of two Hilbert–Schmidt operators. Meanwhile \(|{\rm Tr}(V_g e^{-b\mathcal O})|\le{\rm Tr}(e^{-b\mathcal O})=(1-e^{-b})^{-p}\) by the Hermite basis. Multiply the traces and integrate. The unrotated traces give integrable bounds. This proves (6) without deleting any paired noninvariant components.

With the ground mode restored, (5) and (6) give the family
\[
    S_m\le(1-e^{-m\zeta I_\zeta})^{-p}
                    {\rm Tr}_{\rm inv}e^{-(m I_\zeta/t)\mathcal L_\xi}.
                                                                         \tag{7}
\]
Equation (1) is the case \(\zeta=2\). If \(V=(2m)^3\), choosing \(\zeta=m^{-1/2}\) gives a prefactor tending to one and a limiting heat-time coefficient \(\pi/4\). One cannot simply put \(\zeta=0\) in (7).

### 4. A finite spectral requirement

Take \(m=LM\) even, \(L\ge1\) an integer, \(V=(2m)^3\), \(t\sim a_0\log M\), \(a_0>0\). Here and below the estimates are needed at the same sizes and coupling. Let \(N(x)\) count the invariant eigenvalues of \(\mathcal L_\xi\) at most \(tx/M\), including the constant. For example suppose
\[
 \begin{split}
 N(x)&=1 &&(0\le x<d),\\
 \log N(x)&\le A(1+(Lx)^\alpha)&& (x\ge d)
 \end{split}                                                         \tag{8}
\]
with \(d>0,A<\infty,0<\alpha<1\) independent of sizes and \(t\). With \(L\) sufficiently large, the right side in the second line is at most \(Lx/4\). Integration of the counting function gives
\[
 {\rm Tr}_{{\rm inv},0}e^{-m\mathcal L_\xi/(2t)}
   =\frac L2\int_d^\infty e^{-Lx/2}(N(x)-1)\,dx
   \le 2e^{-Ld/4}.
\]
Here the subscript zero deletes the constant. Thus arbitrarily fine meshes at each of arbitrarily large fixed \(L\) satisfying (8) suffice for one fixed multiplier at which \(S_m\le41/40\) on arbitrarily fine meshes. Indeed the noise factor tends to one. Then \(K_m=2\log S_m-\log S_{2m}\le2\log(41/40)<\log(53/50)\) since \(S_{2m}\ge1\).

One need only require (8) up to a finite threshold. Put
\[
 N_0=6V,\quad v=(1+t)^{-1},\quad
 Y_*=N_0(10+\tfrac32\log(1+t)),\quad
 a_*=m/(2t),\qquad x_*=\frac{M(2Y_*+m)}{t(a_*-v)}
\]
when \(a_*>v\). Then the centered invariant heat trace with all eigenvalues above \(t x_*/M\) contributes at most \(e^{-Y_*-m}\) at time \(a_*\). Below this cutoff the preceding integral upper bound remains valid by counting just the retained eigenvalues, keeping their count constant past the threshold.

In fact the full heat trace at time \(v\) is at most \(e^{Y_*}\). Write \(w\) for the density of \(\xi\). For each link \(\Delta_i\log w\ge-18t\) in the round metric with nonpositive Laplacian. To see this, \(\log a\) has four spatial plaquette contributions per link at coefficient \(t/2\), each real plaquette coordinate having spherical Laplacian minus three times itself. This gives \(-6t\) as a lower bound. Also \(\log\psi_0\) is \(\log a\) plus a constant and the log integral of \(e^{t x\cdot y}a(y)\psi_0(y)\,dy\). This adds a lower bound \(-3t\) to \(-6t\), since the differentiated log integral also has nonnegative gradient variance. The remaining kinetic factor in (2) costs at most another \(3t\). Conjugation by \(\sqrt w\) adds the potential \(\Delta\log w/2+|\nabla\log w|^2/4\ge-9t N_0\) to the nonnegative product Haar operator. Use min-max and the one-sphere estimate \({\rm Tr}\, e^{v\Delta_i}\le\sqrt{2\pi}v^{-3/2}\) of YM-R187 (10) for \(0<v\le1\). Since \(9tv\le9\) and \(\log\sqrt{2\pi}<1\), the claimed trace bound follows. Paying the rest of the time at the threshold gives the stated tail. This is a finite reduction and the threshold can still be very large.

### 5. An endpoint alternative for the low energies

Let \(\eta_\ell\) be the stationary block law of YM-R197 (2), retaining its temporal links. Let \(L_\ell\) denote its ordinary gradient generator on centered functions. Include centered invariant functions of the **last slice** by the isometry \(J\). Its adjoint takes conditional expectation and projects onto invariants. Set
\[
       R=J^*L_\ell^{-1}J,\qquad Q=R^{-1}.
\]
The compact product and smooth positive density give positive gap and compact inverse on centered functions. Thus \(R\) is compact, positive and injective. If \(R e_j=\rho_j e_j\) in a complete orthonormal basis, the form of \(Q\) is
\[
    \langle f,Q f\rangle_{\rm form}
       =\sum_j\frac{|\langle f,e_j\rangle|^2}{\rho_j}
       =\inf\{\mathbb E_{\eta_\ell}|dF|^2:J^*F=f\}.                 \tag{9}
\]
Use the form domain and centered \(F\). Indeed \(u_j=L_\ell^{-1/2}J e_j/\sqrt{\rho_j}\) are orthonormal. The constraint fixes the coefficients of \(L_\ell^{1/2}F\) against these vectors. Use the vector with precisely those coefficients and zero orthogonal complement to attain equality when the sum is finite. Gauge averaging on the block preserves the constraint, contracts the energy by isometry and makes the actual conditional mean invariant. Thus for these \(f\) one gets the same infimum by requiring the actual conditional mean to equal \(f\).

List the eigenvalues of \(Q\) as \(\eta_j\) in increasing order. Define \(B_\ell\) and \(b=B_\ell^{-1}\) as in YM-R197 (3), so for \(0\le k\le1\),
\[
   B_\ell(k)=t A_0(k^2+k/(2\ell)),\qquad
     A_0=2\sinh^2(1)/I,\quad I=\pi/(6\sqrt3),
\]
extended by the tangent line above one. For \(0<\Omega\le1\) and integer \(1\le h<m\),
\[
 \begin{split}
 S_m-1\le\ &\sum_{\eta_j<B_\ell(\Omega)}
                  (e^{-m b(\eta_j)}-e^{-m\Omega})\\
          &+ e^{-(m-h)\Omega}
          \left[(1-e^{-h})^{-12V}{\rm Tr}_{\rm inv}
                         e^{-h\mathcal L_\xi/(2t)}-1\right].         \tag{10}
 \end{split}
\]
In particular this operation avoids the overcount in YM-R204 from first taking a nonlinear function of the **entire** block generator and then projecting its output.

To verify (10), for every \(j\) take the extension \(H_{j,s}\) of YM-R197 Section 2. Its conditional expectation on the last slice is \(f_j\). Thus its energy bounds \(\langle f_j,Q f_j\rangle_{\rm form}\) at every \(s\). The integration with weight \(1/[I((e^s+e^{-s})^2+12e^{-2|s|})]\) in that calculation gives
\[
       \langle f_j,Q f_j\rangle_{\rm form}
          \le \frac{2t}{I}\frac{\sinh^2\kappa_j}{1-e^{-2\ell\kappa_j}}
          \le B_\ell(\kappa_j)\quad(\kappa_j\le1).
\]
For the second inequality use \(\sinh k\le k\sinh 1\) and \(1/(1-e^{-v})\le1+1/v\) for \(v>0\). Summing against the orthonormal \(f_j\)'s and applying the min-max sum principle gives
\(\sum_{j\le n}\eta_j\le\sum_{j\le n}B_\ell(\kappa_j)\)
for each prefix ending at \(\kappa_n\le1\). The nonnegative decreasing convex function \((e^{-m b(y)}-e^{-m\Omega})_+\) is supported up to \(B_\ell(\Omega)\). It is a positive integral of \((x-y)_+\) for \(x\le B_\ell(\Omega)\) by integrating its second derivative measure twice from the right. Therefore the indicated prefixes suffice for the first term of (10), as in (5). The discarded part per transfer mode is at most \(e^{-(m-h)\Omega-h\kappa_j}\). Apply (1) at the **same spatial size** and power \(h\).

For instance one can take \(\Omega=1,\ h=m/2\), \(m\) even. At fixed \(L\), \(\log{\rm Tr}_{\rm inv}e^{-m\mathcal L_\xi/(4t)}=o(m)\) suffices for the second term to vanish. The first term must still be small, for example at most \(1/100\). This permits a different price on many low modes in the auxiliary crossing. It needs the separate estimate of \(Q\) up to the cutoff. An ordinary block gap controls only its lowest eigenvalue by (9).

### 6. Scalar calibration and limits

In the free real scalar model of YM-R204, \(t(\Delta+\mu^2 I)\) is the precision, \(\mu=c/M,\ c>0\), no gauge action is present, and \(p=V\). The same argument for (1) uses the two stationary scalar slices, their Gaussian noise and the scalar transfer. The conditional independence follows from cancellation of the cross term, allowing the additional single-variable quadratic terms in the posterior. Alternatively the trace inequality in this example follows directly from the spectrum below.

For each spatial frequency the adjacent pair has covariance
\[
        \frac1{2t\sinh\omega}
         \begin{pmatrix}1&e^{-\omega}\\e^{-\omega}&1\end{pmatrix},
       \qquad 2\cosh\omega=2+\mu^2+\lambda_{\rm sp}.
\]
Thus the two ordinary gradient prices are \(t(e^\omega-1)\) and \(t(e^\omega+1)\). All Hermite products add these prices and the smaller is at least \(t\omega\). In particular (1) passes as a sufficient test at sufficiently large fixed \(L\), since even the two copies of the upper thermal sum \(S_{m/2}\) in YM-R204 (3) tend to one uniformly as \(L\) grows. More precisely the invariant count here is the whole count and satisfies (8) with \(\alpha=3/4\) by \(m\omega_k\gtrsim_c c L+|k|\) and the occupation-list bound in YM-R204 Section 2, applied to two copies in dimension three and budget \(Lx\). The quotient alternative passes by YM-R205 (9) for the first term and the crossing trace at \(m/(4t)\) for the second.

The direct bridge comparison has a further check. In the coordinate at frequency \(k\), the unscaled \(Z\) has variance \((\cosh(2s)+\cosh\omega_k)/\sinh\omega_k\). Its reciprocal integrates in \(s\) to \(\omega_k\), by \(v=e^{2s}\) and the factors \(v+e^{\pm\omega_k}\) in the denominator. This equality is for the **fixed frequency**. Sorted Hermite prices at different \(s\) need not correspond to the same occupation list. Equation (4) uses prefix sums and makes no such identification.

In the Wilson setting, (2) is a stationary law defined directly by \(\psi_0\) at each fixed spatial size. To replace it by a periodic pair, rotate the temporal link on the selected crossing. With period \(H\ge3\), the density relative to \(\xi\) becomes \(k_{H-1}(y,x)/S_H\) in the notation of YM-R197 Section 5, since the other \(H-1\) projected steps are invariant separately at the ends. Thus the pointwise comparison there gives the factor \((1-\delta)/(1+\delta)\) on the periodic marginal operator whenever the sufficient condition there holds with \(\ell=1\). The comparison preserves the simultaneous-invariant subspace by the shared symmetry and min-max on that subspace including the constant. It can require a very long period. No bound on \(\psi_0\) at growing spatial sizes has been inferred from a fixed-length periodic measurement.

## Not done / not checked

GAP: the required invariant spectrum in (8), or the pair of bounds after (10), is unknown for the physical Wilson sequence. Neither the transfer gap on one torus nor a small scalar control provides a multiplicity estimate on that sequence. There is no conclusion about a continuum limit, uniqueness or the physical mass gap.

## Resume here

Study the invariant spectrum of the bridge law directly, since the lift to the compact product can introduce modes absent from the observation. For the quotient test, study small eigenvalues of \(Q\) through the large eigenvalues of the compressed inverse \(R\), before applying any nonlinear thermal weight.
