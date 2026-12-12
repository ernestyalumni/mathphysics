# YM-R197 | Comparing Wilson transfer multiplicity with stationary block energies

## Result

Use the periodic fundamental \(SU(2)\) Wilson transfer at \(t>0\) on a fixed spatial torus with even periods at least four. Write \(V\) for its site count and \(\kappa_j=-\log(\lambda_j/\lambda_0)>0\) for every positive excited transfer eigenvalue, listed with multiplicity. For an integer \(\ell\ge1\) we compare these energies with the ordinary gradient spectrum on a stationary block of \(\ell\) crossings. We keep the temporal links as variables.

The comparison accounts for the full thermal trace. It uses the union of two centered spectra, one on the block and one on a single crossing with an independent Gaussian vector. List this union as \(\nu_1\le\nu_2\le\cdots\), as specified in Section 1. There is an explicit increasing convex function \(B_\ell\), quadratic with a small linear term up to transfer energy one and linear above one, such that for every integer \(m\ge1\)
\[
 \boxed{\displaystyle
  \sum_{j\ge1} e^{-m\kappa_j}\le
                     \sum_{j\ge1} e^{-m B_\ell^{-1}(\nu_j)} .}        \tag{1}
\]
The sum on the right is finite at fixed lattice size. We give a version in terms of ordinary periodic laws with explicit period cost in Section 5.

At \(m=\ell=LM\), spatial sides \(2m\), \(t\sim a\log M\), (1) gives a sufficient criterion at one fixed large \(L\). It permits a Poincaré coefficient \(D M^2/t\) on the block. It also needs a count of low block eigenvalues and a bound on the higher ones. Section 6 gives a sufficient small-support energy estimate yielding both. The input at physical running is open.

## Labels

**conjectured**. Paper calculation from a parallel Codex investigation awaiting independent review. We use the transfer formula and Gaussian crossing identities of YM-R193 Sections 2–3 and give the spectral argument below. The optional short-time estimate uses the compact heat comparison of YM-R190. No measurements or formal replay.

## Evidence

### 1. The ordinary block spectrum and the comparison function

Use the notation \(a(x),D(x,y),T(x,y),\psi_0,\lambda_0\) of YM-R193 Section 2. In particular
\[
 D(x,y)=a(x)\exp[t(x\cdot y-3V)]a(y),\qquad
 T(x,y)=\int D(x,h\cdot y)\,dh .
\]
Here \(a\) is the half spatial weight, \(x\) consists of \(3V\) unit quaternions, \(h\) consists of \(V\) temporal links, and \((h\cdot y)_{v,k}=h_v y_{v,k}h_{v+k}^{-1}\). The positive normalized ground eigenfunction \(\psi_0\) is invariant. Write \(\pi(dx)=\psi_0^2(x)\,dx\) for the stationary slice law. All reference group measures are probability Haar. The stationary block law is
\[
 d\eta_\ell=\frac{\psi_0(x_0)\psi_0(x_\ell)}{\lambda_0^\ell}
       \prod_{i=0}^{\ell-1}D(x_i,h_i\cdot x_{i+1})
         \prod_{i=0}^\ell dx_i\prod_{i=0}^{\ell-1}dh_i .             \tag{2}
\]
It is normalized by the eigenfunction equation. Its shorter consecutive blocks have the corresponding laws. Use the self-adjoint nonnegative scalar operator \(\mathcal L_\ell\) for the form \(\mathcal E_\ell(F)=\mathbb E_{\eta_\ell}|dF|^2\) in the unit round metrics on all links. Take **all** field functions. The smooth positive density on a compact connected product gives discrete spectrum with just one constant mode.

Write \(p=12V\), and let \(\mathcal O=-\Delta_z+z\cdot\nabla_z\) on standard Gaussian probability in \(\mathbb R^p\). On the product of one crossing and this Gaussian the form is \(\mathcal E_1+t\mathbb E|\nabla_z F|^2\), with the field energy averaged over the noise. Use the spectra of
\[
 \mathcal L_\ell,\qquad
         \mathcal L_1\otimes I+t I\otimes\mathcal O ,
\]
removing the constant from **each** before taking their multiset union. This defines \(\nu_j\). The Gaussian spectrum consists of \(|\alpha|\) for multi-indices \(\alpha\in\mathbb Z_{\ge0}^p\), by the tensor Hermite basis. We never impose a boundary value at the ends of (2).

Set
\[
 \begin{split}
 L(s)&=(e^s+e^{-s})^2+12e^{-2|s|},\\
 I&=\int_{\mathbb R}\frac{ds}{L(s)}=\frac{\pi}{6\sqrt3},\qquad
 I_+=\int_{\mathbb R}\frac{ds}{L(s)+1}\ge\frac45 I,\\
 A_0&=\frac{2\sinh^2(1)}{I},\qquad \epsilon=\frac1{2\ell},\\
 B_\ell(k)&=t A_0\,q_\ell(k),\qquad
 q_\ell(k)=
 \begin{cases}
       k^2+\epsilon k,&0\le k\le1,\\
       (2+\epsilon)k-1,&k\ge1 .
 \end{cases}
 \end{split}                                                        \tag{3}
\]
The inequality uses \(L(s)\ge4\). The second piece of \(q_\ell\) is the tangent to the first at one. For the sharper prefix estimate (4), list the excited transfer modes by increasing \(\kappa_j\) and choose any available number \(N\) of them starting from the first.
\[
 \sum_{j=1}^N\nu_j
   \ \le\ \sum_{j=1}^N
       \min\left\{
         \frac{2t}{I}\frac{\sinh^2\kappa_j}{1-e^{-2\ell\kappa_j}},
         \frac{t}{I_+}\kappa_j
       \right\}
   \ \le\ \sum_{j=1}^N B_\ell(\kappa_j).                             \tag{4}
\]

### 2. Regression on the last slice for the lower energies

Put \(r_j=e^{-\kappa_j}\) and \(f_j=\psi_j/\psi_0\) for real orthonormal transfer eigenfunctions. The \(f_j\) are orthonormal and centered in \(\pi\), with eigenvalues \(r_j\) for the reversible stationary slice transition. Fix \(s\in\mathbb R\), put \(A=\sqrt t e^s,\ B=\sqrt t e^{-s}\), and let \(G\) be standard independent Gaussian noise. On a crossing \((X,h,Y)\) of (2) write
\[
 Z=A X+B h\cdot Y+G,\qquad
 w_{j,s}(z)=\mathbb E[f_j(X)\mid Z=z],\qquad
 g_{j,s}(X,h,Y)=\mathbb E_G w_{j,s}(Z).
\]
For any finite set of indices define the Gram matrix
\[
      U_{ij}(s)=\mathbb E[w_{i,s}(Z)w_{j,s}(Z)].
\]
The interpolation gives
\[
 \begin{split}
 U(-\infty)&={\rm diag}(r_j^2),\qquad U(+\infty)=I_{\rm mat},\\
 U'_{ij}(s)&=2\mathbb E\,\nabla w_{i,s}(Z)\cdot\nabla w_{j,s}(Z),\\
 \mathbb E[g_{j,s}\mid Y]&=r_j f_j(Y).
 \end{split}                                                        \tag{5}
\]
These are YM-R193 (9)–(10) and polarization. To recall the mechanism, after rotating to \(Y'=h\cdot Y\) the factor \(e^{t X\cdot Y'}\) in the pair law cancels the cross term of the Gaussian likelihood. Conditional on \(Z\), \(X\) and \(Y'\) are independent. At the negative end the conditional mean tends to \(r_j f_j(Y')\), and at the positive end to \(f_j(X)\) in mean square. Differentiation of the Gaussian density for a general linear combination of the \(f_j\)'s gives the middle identity. In particular \(U(s)\ge{\rm diag}(r_j^2)>0\) for each finite set.

For the crossing from slice \(i\) to \(i+1\) write \(g_{j,s,i}\) for \(g_{j,s}\) evaluated there. By the Markov property and (5),
\[
          \mathbb E[g_{j,s,i}\mid X_\ell]
                               =r_j^{\ell-i} f_j(X_\ell).
\]
For each mode choose
\[
       H_{j,s}=\sum_{k=1}^\ell c_{j,k}g_{j,s,\ell-k},\qquad
       c_{j,k}=\frac{r_j^k}{\sum_{u=1}^\ell r_j^{2u}} .
\]
Their conditional expectations at the last slice are precisely \(f_j(X_\ell)\). Therefore these centered columns have Gram matrix at least the identity, by contraction of conditional expectation for every linear combination. This fact applies to any finite selection of the columns.

Write \(E_j(s)=\mathbb E|\nabla w_{j,s}(Z)|^2\). The spatial derivatives through the old fields in the sum defining \(H_{j,s}\) are on distinct layers and cost at most \(A^2 E_j(s)\sum c_{j,k}^2\). The corresponding new derivatives cost at most \(B^2 E_j(s)\sum c_{j,k}^2\), by tangent projection, orthogonality and Jensen. The two lists may overlap, so use the triangle inequality in the gradient Hilbert space. Temporal derivatives at a site act on six incident spatial links and each spatial link is counted twice. Simultaneous invariance of the noise average permits either the old or new field for this derivative, giving temporal cost at most \(12\min(A^2,B^2) E_j(s)\sum c_{j,k}^2\), as in YM-R193 Section 3. Altogether
\[
       \mathcal E_\ell(H_{j,s})
       \le \frac{t L(s)}{2}\frac{U'_{jj}(s)}
                                        {\sum_{u=1}^\ell r_j^{2u}} .   \tag{6}
\]

For \(n\) columns with Gram matrix \(R\ge I_{\rm mat}\) and energy matrix \(P\ge0\), orthonormalizing by \(R^{-1/2}\) gives total energy \({\rm tr}(P R^{-1})\le{\rm tr}\,P\). The sum of the first \(n\) centered eigenvalues is at most this energy, by the min-max trace principle. Indeed expanding any orthonormal family in an eigenbasis places mass at most one on each eigenvector with total mass \(n\). Thus the sum of the first \(n\) centered eigenvalues of \(\mathcal L_\ell\) is bounded by the sum of (6) over any \(n\) chosen modes. Integrate with probability weight \(ds/(I L(s))\). Each chosen mode costs at most
\[
           \frac{t}{2I}\frac{1-r_j^2}{\sum_{u=1}^\ell r_j^{2u}}
           =\frac{2t}{I}\frac{\sinh^2\kappa_j}{1-e^{-2\ell\kappa_j}}.
                                                                         \tag{7}
\]
For \(\ell\) of order \(M\) the cost at \(\kappa_j=O(1/M)\) is \(O(t/M^2)\).

### 3. A logarithmic determinant for the higher energies

Here the noise is part of the test space, with the product law in Section 1. For each selected mode take the centered column
\[
 W_{j,s}=
 \begin{cases}
    w_{j,s}(A X+B h\cdot Y+G),&s\ge0,\\
    w_{j,s}(A h^{-1}\cdot X+B Y+G),&s<0 .
 \end{cases}                                                        \tag{8}
\]
The functions \(w_{j,s}\) are invariant under simultaneous site rotation of their quaternion argument. This follows from the pair density and the invariant \(f_j\)'s. At \(s<0\) rotate the entire argument in (8) by \(h\). Conditional on \(X,h,Y\), the rotated \(G\) still has standard Gaussian law. Thus the Gram matrix in either frame is \(U(s)\). The same argument preserves the inner products of the Euclidean gradients, since the rotation is orthogonal. The change of frame at zero involves no differentiation of the columns in \(s\). The matrix we differentiate is the single smooth Gram matrix from (5).

For every linear combination of the chosen columns, spatial differentiation costs at most \(A^2+B^2\) times the mean squared Euclidean gradient of the corresponding combination of \(w_{j,s}\)'s. Temporal differentiation in (8) acts only on the smaller amplitude. Its coefficient is bounded by \(12\min(A^2,B^2)\), using the six incident links twice as before, with inversion of \(h\) an isometry. This frame choice matters because at fixed Gaussian vector simultaneous rotation of \(X,h\cdot Y\) alone need not preserve a column. The Gaussian part of the form contributes \(t\) times the same mean squared gradient. By (5) the energy matrix is therefore bounded above in quadratic form by
\[
                         \tfrac t2(L(s)+1) U'(s).
\]
The Gram identity in the derivative formula gives \(U'(s)\succeq0\), so \(U(s)\succeq{\rm diag}(r_j^2)\succ0\) on the chosen finite positive modes. Orthonormalize by \(U(s)^{-1/2}\) and use the min-max trace principle. The sum of the first \(n\) centered eigenvalues of the product operator is at most
\[
             \frac t2(L(s)+1){\rm tr}(U^{-1}U')
                  = \frac t2(L(s)+1)\frac{d}{ds}\log\det U(s).
\]
Integrate with probability weight \(ds/(I_+(L(s)+1))\). For any \(n\) chosen modes the result is at most
\[
                  -\frac{t}{2I_+}\sum_j\log r_j^2
                          =\frac{t}{I_+}\sum_j \kappa_j .             \tag{9}
\]
This step converts the large value of (7) at high energy into a cost linear in \(\kappa_j\), while retaining the Gaussian spectrum in the count.

### 4. Summing all modes, including the tail

Split the first \(N\) indices into the two sets where the respective costs in (4) are smaller, breaking ties arbitrarily. Apply (7) and (9) to these two sets separately. The sum of the first \(N\) in the union of the two centered spectra is no larger than the two selected prefix sums together. For \(k\le1\), use \(\sinh k\le k\sinh 1\) and \(1/(1-e^{-2\ell k})\le 1+1/(2\ell k)\) in (7). For \(k\ge1\), \(A_0 q_\ell(k)\ge A_0 k\ge k/I_+\). This proves (4).

To pass from prefix sums to (1), for each \(x\ge0\) use
\[
 \sum_j (x-B_\ell(\kappa_j))_+\le\sum_j(x-\nu_j)_+ .
\]
Indeed each side is the maximum over prefix lengths \(n\) of \(nx\) minus the corresponding prefix sum, including zero length. This also handles a finite transfer list. Write \(b=B_\ell^{-1}\). It is increasing and concave. The function \(y\mapsto e^{-m b(y)}\) is decreasing and convex with value and derivative tending to zero at infinity. It is an integral of \((x-y)_+\) against its nonnegative second derivative measure in \(x\), by integration twice from infinity. Integrating the preceding inequality gives (1). Both sides are finite since \(b\) is linear at sufficiently high energies and the compact heat trace and finite-dimensional Gaussian heat trace are finite at positive times.

**Only one compact spectrum is required.** Define
\[
 P_{\ell,m}={\rm Tr}_{0}\exp[-m b(\mathcal L_\ell)],\qquad
 R_{\ell,m}=\left(1-\exp\left[-\frac{m}{A_0(2+\epsilon)}\right]\right)^{-12V}.
\]
The subscript \(0\) removes the constant. Since \(B_\ell'\le tA_0(2+\epsilon)\),
\[
          b(x+t n)\ge b(x)+\frac{n}{A_0(2+\epsilon)}
                         \quad(x\ge0,\ n\ge0).
\]
The spectrum of \(\mathcal L_1\) is termwise at least that of \(\mathcal L_\ell\), since a function of the first crossing embeds isometrically for both norm and energy. The min-max principle gives this ordering including the constant. Therefore the second trace in (1) is at most \(R_{\ell,m}(1+P_{\ell,m})-1\), by summing all Gaussian multi-indices and removing one constant. Writing \(S_h={\rm Tr}(T/\lambda_0)^h\), we have
\[
 \begin{split}
 S_m-1&\le(1+R_{\ell,m})P_{\ell,m}+R_{\ell,m}-1,\\
 0\le K_m&=2\log S_m-\log S_{2m}\le2\log S_m .
 \end{split}                                                        \tag{10}
\]
For spatial sides \(2m\), \(R_{\ell,m}=1+o(1)\) as \(m\to\infty\), uniformly in \(\ell\). In particular \(S_m-1\le1/40\) implies \(K_m<\log(53/50)\), since \((41/40)^2<53/50\).

**Optional finite cutoff.** For any \(\Omega>0\) and integer \(1\le h<m\), put \(K(h)=2\log S_h-\log S_{2h}\) at the same coupling and spatial sizes. Then
\[
 S_m-1\le \sum_{\nu_j<B_\ell(\Omega)}
       \big(e^{-m b(\nu_j)}-e^{-m\Omega}\big)
                  +e^{-(m-h)\Omega}\big(e^{K(h)}-1\big).            \tag{11}
\]
Indeed use the decreasing convex function \((e^{-m b(y)}-e^{-m\Omega})_+\) in the prefix argument. The discarded part per transfer mode is \(\min(e^{-m\kappa_j},e^{-m\Omega})\le e^{-(m-h)\Omega-h\kappa_j}\). Sum and use \(S_h\le e^{K(h)}\) from \(S_{2h}\le S_h\). For spatial periods \(2m\), YM-R165 (1) gives \(K(h)\le (2m/h-1)^3 K_h(t)\), with \(K_h(t)\) now on spatial sides \(2h\). Even the small density estimate in YM-R165 (2), subject to its additional paper inputs, leaves an extensive logarithm here. Formula (11) debits that cost explicitly.

### 5. Replacing the stationary block by an ordinary periodic marginal

Choose an even time period \(H\ge\ell+2\). Denote by \(\eta_{\ell,H}\) the ordinary marginal on the \(\ell+1\) spatial layers and \(\ell\) intervening temporal layers, and let \(\mathcal L_{\ell,H}\) be its gradient operator on those coordinates. No links are pinned. Its density relative to (2) is
\[
 \frac{k_{H-\ell}(x_\ell,x_0)}{S_H},
 \qquad
 k_n(x,y)=\frac{T^n(x,y)}{\lambda_0^n\psi_0(x)\psi_0(y)} ,
\]
where \(k_n\) is the \(n\)-step stationary transition density against \(\pi\).

There is a fully explicit sufficient period. For \(0<\delta<1\), require
\[
                 e^{12tV}(1-e^{-6tV})^{H-\ell-1}\le\delta .        \tag{12}
\]
To verify this, write the one-step transition at \(x\) as the law proportional to
\[
        a(y)\psi_0(y)\int e^{t x\cdot(h\cdot y)}\,dh\,dy .
\]
Relative to the probability proportional to \(a(y)\psi_0(y)\,dy\), its density lies between \(e^{-6tV}\) and \(e^{6tV}\), since the exponent ranges from \(-3tV\) to \(3tV\). The same bounds hold for the stationary mixture \(\pi\). Thus \(k_1\le e^{12tV}\), and all transition rows share a common probability component of mass \(e^{-6tV}\). The one-step operator contracts the oscillation of any bounded scalar function by at least this fraction of its initial oscillation. Apply the resulting factor \(1-e^{-6tV}\) repeatedly to \(k_1(\cdot,y)\), whose stationary mean is one. Condition (12) gives \(1-\delta\le k_{H-\ell}\le1+\delta\).

If a uniform transfer gap \(\gamma\) is already available, an alternative sufficient bound is \(e^{12tV} e^{-(H-\ell-2)\gamma}\le\delta\). Indeed the squared \(L^2(\pi)\) norm of \(k_1(x,\cdot)-1\) is at most \(e^{12tV}-1\). Pair two such centered rows across \(H-\ell-2\) transition steps, using reversibility and the gap. The unconditional choice (12) can be extremely long.

By min-max comparison of the full Rayleigh quotients, including the constants in the indexing, the eigenvalues of \(\mathcal L_\ell\) are at least those of
\[
                         c_\delta\mathcal L_{\ell,H},
            \qquad c_\delta=\frac{1-\delta}{1+\delta}.               \tag{13}
\]
The density normalization \(S_H\) cancels between energy and squared norm. Consequently replacing \(\mathcal L_\ell\) by (13) in \(P_{\ell,m}\) is safe in (10). The eigenvalues of this marginal operator are also bounded below by the corresponding whole periodic eigenvalues before the common factor \(c_\delta\), by restriction to functions of this block. A bound for the block alone avoids counting unrelated modes elsewhere on the long ring. One may instead take arbitrarily large even \(H\) with common quantitative estimates for the marginal, since (13) then holds with \(c_\delta\to1\). These versions need no bound on the wavefunction from outside the argument.

### 6. A sufficient physical-scale profile

Take \(\ell=m=LM\), with integer \(L\ge1\), even \(m\) and spatial sides \(2m\). In this section let \(\mathcal L\) denote either the ordinary stationary block operator or the scaled marginal (13), and \(\mathcal E\) its form in its own probability measure \(\mu\). The following are **hypotheses**. Suppose \(D_0\ge1\), \(\beta>0\) are fixed independently of the sizes. Let \(H_0\ge0\). Require the two estimates
\[
 \begin{split}
  {\rm Var}_\mu f &\le \frac{D_0 M^2}{t}\mathcal E(f),\\
  \mathcal E(f)&\ge\frac{t}{D_0}
             F\!\left(\frac{(\log(1/r)-H_0)_+}{M}\right)
                            \|f\|_2^2
           \qquad\text{if }\mu(f\ne0)\le r,\quad 0<r\le1 .
 \end{split}                                                        \tag{14}
\]
The second estimate is for form-domain functions and asks for the energy of functions supported on small sets. Use a continuous nondecreasing \(F\) with \(F(u)=u^2\) for \(0\le u\le1\) and
\(\int_1^\infty du/F(u)\le\beta\). Examples above one are \(u^{1+\alpha}\) or \(u(1+\log u)^{1+\alpha}\) for any fixed \(\alpha>0\), with \(\beta=1/\alpha\). Section 7 gives a finite range variant.

Write \(N(x)\) for the number of eigenvalues of \(\mathcal L\) at most \(x\), **including** its constant. We claim
\[
        \log N(x)\le H_0+\log4+4D_0\beta M x/t
                                     +4\sqrt{D_0}\, M\sqrt{x/t}.
                                                                         \tag{15}
\]
To see this, fix a starting point, take its heat density \(p_s\) against \(\mu\) at time \(s>0\), and let \(y=\log\|p_s\|_2^2,\ g=p_s/\|p_s\|_2\). Then \(y'=-2\mathcal E(g)\), \(\int g\,d\mu=e^{-y/2}\), and \(\|g\|_2=1\). Put \(H_*=H_0+\log4\). When \(y>H_*\) the function \(v=(g-e^{y/2}/4)_+\) satisfies
\[
 \mu(v\ne0)\le4e^{-y},\qquad
 \|g-v\|_2^2\le(e^{y/2}/4)\int g\,d\mu=1/4,\qquad
 \mathcal E(v)\le\mathcal E(g).
\]
Thus \(\|v\|_2\ge1/2\) and the second estimate of (14) gives
\[
         y'\le-\frac{t}{2D_0}
                     F\!\left(\frac{(y-H_*)_+}{M}\right).
\]
Starting at arbitrary positive time and letting that time decrease to zero, integration down to \(y=H_*+M\) takes at most \(s_* =2D_0\beta M/t\). The remaining square law gives, for every \(s>s_*\),
\[
          y(s)\le H_*+\frac{2D_0 M^2}{t(s-s_*)}.
\]
Integrate the squared heat row norms over starting points to bound \({\rm Tr}\,e^{-2s\mathcal L}\) by the exponential of this upper bound. Now \(N(x)\le e^{2sx}{\rm Tr}\,e^{-2s\mathcal L}\). Optimize over \(s-s_*>0\) to get (15), including \(x=0\) by a limit.

Alternatively one can assume (15) and the first estimate in (14) directly. Put
\[
              J_*=10 A_0 D_0\beta+4\sqrt{A_0D_0}.
\]
For \(L>J_*\), the hypotheses yield
\[
 P_{\ell,m}\le
 \frac{L}{L-J_*}
 \exp\left[
      H_0+\log4+\frac{\sqrt{A_0D_0}}{L}
             -(L-J_*)\left(\frac1{\sqrt{A_0D_0}}-\frac1{4L}\right)
       \right].                                                     \tag{16}
\]
Indeed it suffices to bound the centered trace with \(\mathcal L\) by (13). In (15) take \(x=B_\ell(k)\). We have \(q_\ell(k)\le(5/2)k\) and \(\sqrt{q_\ell(k)}\le k+1/(4\ell)\), by (3) and the tangent bound. Hence
\[
             \log N(B_\ell(k))
                     \le H_*+\sqrt{A_0D_0}/L+J_* M k .
\]
There are no positive eigenvalues below \(t/(D_0 M^2)\). The second bound on \(\sqrt{q_\ell}\) shows \(N(B_\ell(k))-1=0\) for
\[
                   k<\frac1M\left(\frac1{\sqrt{A_0D_0}}
                                                   -\frac1{4L}\right).
\]
Integrating \(m e^{-mk}(N(B_\ell(k))-1)\) from zero to infinity proves (16).

For example, suppose \(H_0\le b_0+b_1\log(1+L)\) with fixed nonnegative \(b_0,b_1\). For sufficiently large fixed \(L\), (16) is at most \(1/100\). If the hypotheses hold at such an \(L\) on arbitrarily fine applicable meshes, then (10) gives \(S_m-1\le1/40\) and the desired strip bound on sufficiently fine meshes of that sequence. The same conclusion holds for any one \(L>J_*\) satisfying the numerical condition in (16). There is no need to increase \(L\) with \(M\).

### 7. Finite range of the support assumption at logarithmic tuning

Here assume \(t\sim a\log M\) with \(a>0\). In (13) fix \(\delta\in(0,1)\) independently of \(M\). Put \(c=1\) for the stationary block and \(c=c_\delta\) for the scaled marginal. For \(M\) sufficiently large at fixed \(L\), (15)–(16) hold with \(\beta=6\) if the support estimate in (14) is required only for
\[
           u=\frac{(\log(1/r)-H_0)_+}{M}\le M^4,\qquad
                    F(u)=\min\{u^2,u\log M\}.                       \tag{17}
\]

For the short initial heat time, let \(n=(4\ell+3)V\) be the block link count and let \(w\) be its probability density against product Haar. For a periodic marginal \(\min w\ge e^{-12tn}\) and \(\Delta\log w\ge-18tn\) by the same argument as YM-R190 Section 1. Varying the block changes at most \(6n\) faces at cost at most \(2t\) each. A link occurs linearly in each face, its spherical Laplacian acts by minus three, and the second derivative after integration over the other links adds a nonnegative gradient variance. Here \(\Delta\) is the ordinary divergence of the gradient. These bounds pass to the stationary block by convergence in \(C^2\) at fixed sizes. For the omitted factor \(T^{H-\ell}/\lambda_0^{H-\ell}\), keep one kernel at each end and let the intervening power converge to the ground projection in operator norm. The end kernels and up to two derivatives have uniformly bounded row \(L^2\) norms at these fixed spatial sizes, which proves the asserted convergence.

Put \(v_0=(1+t)^{-1}\). The compact heat comparison yields
\[
 y(v_0/(2c))\le
       Y=n\big(10+12t+\tfrac32\log(1+t)\big).
\]
In detail, conjugation by \(\sqrt w\) gives the Haar nonnegative Laplacian plus the potential \(\Delta\log w/2+|\nabla\log w|^2/4\ge-9tn\), before scaling by \(c\). Scalar heat comparison, the Haar diagonal at time \(v_0\) bounded by \((\sqrt{2\pi}\,v_0^{-3/2})^n\) as in YM-R187 (10), and the diagonal density factor \(1/w\) give this bound. The squared norm of a heat row equals the diagonal at twice its time. These arguments use only the smooth positive compact density.

Now \(Y/M=O_L(M^3\log M)\le M^4\) eventually. The heat row norm decreases thereafter, so (17) covers every required truncation. For \(\log M\ge1\),
\[
 \int_1^{M^4}\frac{du}{\min\{u^2,u\log M\}}
    \le \int_1^{\log M}\frac{du}{u^2}
            +\int_{\log M}^{M^4}\frac{du}{u\log M}\le5 .
\]
The initial time \(v_0/(2c)\le2D_0 M/t\) for sufficiently large \(M\). Thus Section 6 applies with total time \(s_*=2D_0\cdot6 M/t\). This proves the finite range version.

### 8. Relation to the partly pinned estimate

YM-R196 Section 4 obtains a sufficient coefficient of order \(m^2/(t\log^2 m)\) for a family of partly pinned laws with an explicit price for exceptions. At \(m=LM\) the coefficient allowed in (14) is of order \(M^2/t\) on an ordinary block, with the separate support or counting condition. The coefficient alone supplies the first positive eigenvalue estimate. The support assumption is what limits the multiplicity in (15). Neither set of assumptions has been derived from the other. The stationary version requires the long-time order of limits in YM-R193. The finite periodic option uses (12) or a separate bound on return to stationarity. Its time period may be much larger than the period in the target partition function. The separate criterion of YM-R199 uses averaged observations of one link after a prefix has been fixed. It controls a different set of energies.

The analytic inputs used here are the compact weighted heat kernel and min-max principles for smooth positive weights on closed connected products, the Hermite basis for standard Gaussian probability, and the transfer and Gaussian identities indicated above. The trace min-max argument, interpolation of the determinant, support truncation and count estimates are included for checking.

## Not done / not checked

GAP: no estimate here proves the physical block gap, (15), or (14) at \(t\sim a\log M\). The reduction accounts for all multiplicities under the stated hypotheses. It does not establish the physical seed, a thermodynamic or continuum limit, uniqueness, or a mass gap. The long-period comparison may cost exponentially many time layers. No priority claim is made.

## Resume here

Test the support profile in the intermediate range \(1\le(\log(1/r)-H_0)/M\le\log M\), where (17) asks for quadratic growth. One can also try to control only the spectral count up to \(B_\ell(\Omega)\) and use (11) beyond it. In either case the useful estimate must persist when the spatial volume grows like \(M^3\).
