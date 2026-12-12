# YM-R254 | A temporal spectral filter for the opposite covariance

## Result

Take the unconditioned fundamental \(SU(2)\) Wilson field, spatial sides \(2m\), even time period \(m=2r\ge4\), and bare coupling \(t>0\). Denote its transfer by \(T\), put \(Z_j={\rm Tr}\,T^j,\ S_j=Z_j/\lambda_0^j\) with top eigenvalue \(\lambda_0\), and let \(K_j=2\log S_j-\log S_{2j}\). Use the unit Hilbert vectors \(h(y)\) with inner products
\[
                \langle h(y),h(v)\rangle=
             \frac{T^r(y,v)}{\sqrt{T^r(y,y)T^r(v,v)}} .
\]
For the spatial slices \(Y_j\) let \(f_j=h(Y_j)-\mathbb E h(Y_j)\). Use the nonnegative generator of the full-field gradient energy with the unit round metrics. Denote by \(P_{<\Lambda}\) its spectral projection on \((0,\Lambda)\). Set \(\ell_\Lambda=\max(1,\sqrt{t/\Lambda})\). Then
\[
 \boxed{\displaystyle
 (1-S_m^{-1/2})^2
       \le\frac{S_{m/2}}{S_m}\left[
       \left\|P_{<\Lambda}\frac1m\sum_j f_j\right\|_2^2
                         +C_1(\ell_\Lambda/m)^3\right].}            \tag{1}
\]
The norm squares and adds the coordinate norms. The finite absolute constant \(C_1\) is defined by the series in (7). Only the time-translation-invariant sector enters the low-energy term. A right side at most \(1/128\) suffices for \(K_m<1/20\) by the additional linear comparison in Section 1.

The power three comes from weighting short separations quadratically. Within the argument using only Fourier positivity at all other momenta and absolute bounds on the short-separation errors, the cubic order is sharp even if one uses block averages. Higher powers and an exponential variant are available by retaining more temporal momenta. Each asks for a specified projection of the actual feature, with all spatial center sectors included. The relative pressure and the low-energy projection at physical running are open.

## Labels

**conjectured**. Paper argument for independent review. The ingredients include the finite transfer estimates of YM-R243, YM-R247 and YM-R251, the weighted Hodge calculation of YM-R198, and elementary Fourier and spectral approximation. The gradient generator and the spatial transfer act on different spaces. No numerical measurement, formal replay or continuum claim.

## Evidence

### 1. The diagonal weight and the trace

Use the physical projected transfer of YM-R215 Section 1 with probability Haar \(dy\) on the slice. It is symmetric, continuous, strictly positive pointwise and positive semidefinite, with independent site-gauge invariance at the endpoints. The two-point statements below use the operator with its full multiplicities. The laws of one slice at period \(j\ge2\) and the two opposite slices at period \(m\) are
\[
       d\mathbb P_j(y)=T^j(y,y)\,dy/Z_j,\qquad
              C(dy,dv)=T^r(y,v)^2\,dy\,dv/Z_m .
\]
Write \(d\mu=d\mathbb P_m=a^2dy\) with \(a>0\), and
\[
 \begin{split}
  A(y,v)&=\frac{T^r(y,v)}{\sqrt{Z_m}a(y)a(v)},\qquad
  d(y)=A(y,y),\qquad \tau=\int d\,d\mu=Z_r/\sqrt{Z_m},\\
  F(y,v)&=\frac{A(y,v)}{\sqrt{d(y)d(v)}}=\langle h(y),h(v)\rangle,\qquad
  R(y,v)=A(y,v)^2-1 .
 \end{split}
\]
Pointwise squares give the density of \(C\) against \(\mu\otimes\mu\) and then its covariance kernel \(R\). For the integral operators on \(L^2(\mu)\), \(A\) is unitarily equivalent to \(T^r/\sqrt{Z_m}\) and has top eigenvalue \(\lambda=S_m^{-1/2}\). The pointwise square of \(A\) is a Gram kernel by tensor products. It is symmetric, nonnegative and has unit row sums, so it contracts the second norm by Jensen. Subtracting the orthogonal projection onto the constants leaves the positive semidefinite operator \(R\). All later operator powers are explicitly distinguished from pointwise squares. The continuous Gram representation of \(F\) is obtained by applying positivity of \(T^r\) to approximations of point masses, then completing the span of the resulting normalized vectors. This span is separable by compactness and continuity. Inputs on the same site gauge orbit give identical vectors.

To allow for localization, take any invariant measurable set \(E\) of slices. Use
\[
 f_j=\mathbf1_E(Y_j)h(Y_j)-\mathbb E[\mathbf1_E(Y_j)h(Y_j)],\qquad
       M_E=\mathbb E\langle f_0,f_r\rangle,\qquad
       Q_E=\frac{S_r}{S_m}\mathbb P_r(E) .
\]
The full set recovers the notation of (1). In all cases \(\|f_0\|_2^2\le\mu(E)\le1\). We have
\[
        M_E=\iint_{E\times E} R(y,v)F(y,v)d\mu(y)d\mu(v)\ge0.
\]
Let \(b=d/\tau=d\mathbb P_r/d\mu\), \(w=\mathbf1_E/\sqrt b\). The weighted trace \(N={\rm Tr}(M_w R M_w A)\), with \(M_w\) multiplication by \(w\), is **exactly** \(\tau M_E\). This follows by cancellation of the square roots of \(d\) in the kernel product. In particular \(\lambda\tau=S_r/S_m\).

Here are the two comparisons we will use. In the unmarked integrals take product measure \(\mu\otimes\mu\). Subtracting \(\langle w,Rw\rangle\ge0\) from \(N\) yields
\[
 N\ge\iint_{E\times E}(A-1)^2(A+1)/\sqrt{b(y)b(v)}.
\]
Since \(\iint_{E\times E}A\sqrt{b(y)b(v)}\le\lambda\mathbb P_r(E)\), Cauchy–Schwarz gives
\[
 \sqrt{Q_E M_E}\ge \iint_{E\times E}|A-1|\sqrt{A(A+1)}
        \ge C(E\times E)-\lambda\mu(E)
        \ge\mu(E)(\mu(E)-\lambda).                                 \tag{2}
\]
The second step uses \(|A-1|\sqrt{A(A+1)}\ge A(A-1)\) and the operator norm bound on the integral of \(A\) over \(E\times E\). The last inequality follows from nonnegative covariance. For \(E\) the full space this proves \((1-\lambda)^2\le\lambda\tau M_E\), with neither a square nor an extra normalization on \(M_E\).

For clarity, let \(p=1-\lambda^2\) and \(\varepsilon=\mu(E^c)\). The weighted linear comparison of YM-R247 (4) gives, for \(\lambda^2>\varepsilon\),
\[
         p\le\frac{1+2\lambda^2}{2(\lambda^2-\varepsilon)^3}\,
                                                    Q_E M_E .        \tag{3}
\]
To verify it, suppose \(p>0\). For a normalized positive top eigenfunction \(v_0\) of \(A\), put \(u=\lambda v_0,\ L=A-u\otimes u/\lambda,\ s=1-u^2\). Then \(L\) is positive semidefinite and its pointwise square has row integrals \(s\) of mean \(p\), by the unit second moment of the rows of \(A\) and \(Lu=0\). The pointwise square dominates \(s\otimes s/p\) in operator order, by Cauchy–Schwarz against the constant function. Expanding \(R\) gives
\[
       R\succeq\frac{(s-p)\otimes(s-p)}{p\lambda^2}
                       +\frac2\lambda M_u L M_u .
\]
Put \(c=\int wu\,d\mu\), \(g=\int wsu\,d\mu\). In \(N\) pair the first term with the top part of \(A\) and the second with \(L\), discarding nonnegative pairings. The latter pairing uses the same bound on the pointwise square of \(L\). This gives
\[
        N\ge\frac{(g-pc)^2}{p\lambda^3}+
                    \frac{2g^2}{\lambda p}
           \ge\frac{2pc^2}{\lambda(1+2\lambda^2)} .
\]
Use \(c^2\mathbb P_r(E)\ge(\int_E u^{2/3}d\mu)^3\ge(\lambda^2-\varepsilon)^3\) by Hölder and \(0\le u\le1\). This proves (3). The case \(p=0\) is immediate.

If \(\mu(E)\ge127/128\) and \(Q_E M_E\le1/128\), (2) gives
\(\lambda\ge127/128-(128/127)/\sqrt{128}>9/10\). Hence \(\lambda^2-\varepsilon>4/5\), and (3) gives \(p\le375/16384<1/41\). Since \({\rm Tr}\,A^4=e^{-K_m}\ge\lambda^4\), this proves
\[
          \boxed{\quad \mu(E)\ge127/128,\quad Q_E M_E\le1/128
                                \quad\Longrightarrow\quad K_m<1/20.\quad}     \tag{4}
\]
Indeed \(K_m\le-2\log(1-p)\le2p/(1-p)\). The case \(E\) equal to the whole slice uses just the relative pressure in (1).

### 2. Fourier weights for the two different operators

Write \(\mathcal W\) for the full periodic field law and \(\mathcal L\ge0\) for the generator of \(\int|d\varphi|^2d\mathcal W\) in the product of unit round link metrics. Let \(U\) denote cyclic time translation on \(L^2(\mathcal W)\), oriented so \(f_j=U^j f_0\). All field operators act component by component on the feature. Use the complexification for Fourier coordinates. Time translations, as well as the site gauges, are isometries preserving the field law, and commute with its generator. In particular the individual time projections
\[
        \Pi_n=\frac1m\sum_{j=0}^{m-1}e^{-2\pi i n j/m}U^j
\]
are orthogonal projections onto the respective temporal momenta and commute with the spectral projections of \(\mathcal L\).

For \(j\) modulo \(m\) put \(C_j=\langle f_0,f_j\rangle_{L^2(\mathcal W)}\). Then \(C_j\ge C_r=M_E\). For each scalar centered component, with \(B\) multiplication by that slice function, the pairing is \({\rm Tr}(T^{m-j} B T^j B)/Z_m\). In a transfer eigenbasis each pair of terms with orders interchanged is minimized at \(j=r\) by the arithmetic-geometric mean inequality. At \(j=0\) the zero power is the identity also on the null space. The traces exist since at least one power has exponent at least two. Sum over coordinates by finite projection and convergence in second norm. This step uses the **transfer**, with its nonnegative spectrum.

Fix an integer \(s\ge1\) with \(2s<m\). Define
\[
    W_j=\frac{(2-2\cos(2\pi j/m))^s}{m\binom{2s}{s}},
    \qquad {\cal N}_s=\{n:|n|\le s,\ n\ {\rm even}\}.
\]
The weights are nonnegative and sum to one. Expanding the Laurent polynomial gives coefficients \((-1)^n\binom{2s}{s+n}/\binom{2s}{s}\) for \(|n|\le s\) in \(mW_j\). The condition on \(m\) makes these frequencies distinct. Let
\[
       P_s=P_{<\Lambda}\sum_{n\in{\cal N}_s}\Pi_n,\qquad
                        D_s=\|P_s f_0\|_2^2 .
\]
Only site-gauge-invariant inputs occur. There is no assumption of independent spatial center invariance at the two slices. For \(s=1\) this squared norm is exactly the projection in (1).

Let \(0\le B_*\le I\) be a spectral function of \(\mathcal L\) vanishing on energies at least \(\Lambda\). Then
\[
      M_E\le\sum_j W_j C_j
       \le D_s+
      \sum_j W_j
           \left|\langle f_0,(I-B_*) f_j\rangle_{L^2(\mathcal W)}\right| .
                                                                    \tag{5}
\]
Indeed the contribution of \(B_*\) to the weighted sum is the Fourier coefficient sum against \(\|B_*^{1/2}\Pi_n f_0\|_2^2\). The odd coefficients are negative and each positive coefficient is at most one. The constant field mode is absent by centering. The closed gradient form under the positive smooth law on the connected compact product has only constants at zero energy. Here only \(f_0\in L^2\) is required for the spectral calculus. If the filter is merely bounded by \(\eta\) on energies at least \(\Lambda\), the same argument adds at most \(\eta\|f_0\|_2^2\). This step uses positivity of the **field filter**. In particular the full low subspace at all nonzero time frequencies does not enter (1).

### 3. Propagation without a field gap

We use the first, finite-time term of YM-R198 (4). For centered real \(F,G\) depending on two spatial slices at circular separation \(d>0\), for \(\kappa>0,\ a\ge0\), let \(b=3t(\cosh\kappa-1)\). Then
\[
  \big|\langle F,(I-e^{-a\mathcal L})G\rangle\big|
      \le\min\left(1,\frac{e^{ba}}{2\sinh(\kappa d)}\right)
                                        \|F\|_2\|G\|_2 .            \tag{6}
\]
At zero separation use the bound by one. No Poincaré coefficient is assumed.

Here is the energy calculation for (6). Use density proportional to \(\exp(t\sum_p\operatorname{ReTr} U_p/2)\) on probability Haar with three spatial directions. Tangent translations of unit imaginary quaternions are unit round vectors. First take smooth scalar inputs. Give spatial links their time coordinate and temporal links their midpoint coordinate. With \(v_i=\kappa\) times the distance of link \(i\) from the first slice, truncated at \(\kappa d\), put \(Q_i=\sinh v_i,\ R_i=\cosh v_i\). They multiply the blocks of a one-form. Write \(a_u=d e^{-u\mathcal L}F\), and \(h_u=Q a_u\). The weighted Hodge operator \(\mathcal H=dd^*+d^*d\) intertwines the scalar gradient and the scalar generator. In the weighted Bochner formula all terms commute with the block multiplier except the Hessian of the negative log density, denoted by \(V_{ij}\). The product metric gives blockwise rough Laplacian and Ricci terms. Pairing the two orders of the Hessian gives
\[
 \tfrac12(\|h_u\|_2^2)'=
      -\langle h_u,\mathcal H h_u\rangle
      -\tfrac12\sum_{i,j}(Q_i-Q_j)^2
                            \langle a_{u,i},V_{ij}a_{u,j}\rangle .
\]
In this calculation \(d\) in a differential or adjoint denotes the exterior derivative. We have
\((Q_i-Q_j)^2/2\le(\cosh(v_i-v_j)-1)R_iR_j\).
Each mixed derivative from a plaquette between distinct links has norm at most \(t\) by the unit quaternion factors. In a spatial row at most two mixed occurrences have time difference one and four have difference one half. In a temporal row at most twelve have difference one half. Terms at equal times make no contribution. Since \(\cosh(\kappa/2)-1\le(\cosh\kappa-1)/4\), the symmetric row bound is \(b\). Thus the last sum with its prefactor is bounded in absolute value by \(b(\|h_u\|_2^2+\|a_u\|_2^2)\). Use \(h_0=0\), \(\langle h,\mathcal H h\rangle\ge\|d^*h\|^2\) and the scalar energy identity to get
\[
        \int_0^a e^{-2bu}\|d^*h_u\|_2^2du
                       \le b\int_0^a\|a_u\|_2^2du
                       \le b\|F\|_2^2/2 .
\]
On the second slice \(Q=\sinh(\kappa d)\). The desired pairing equals
\(\int_0^a\langle d^*h_u,G\rangle du/\sinh(\kappa d)\).
Cauchy–Schwarz with \(\int_0^a e^{2bu}du\le e^{2ba}/(2b)\) gives the second bound of (6). The first follows from the spectral range of the heat operator. Smooth approximation in the respective slices gives the estimate for square-integrable tests. Summing by coordinate Cauchy–Schwarz proves the same bound for the Hilbert features. In particular the indicator of \(E\) need not be differentiable.

### 4. A spectral cutoff with summable propagation errors

Use \(H=e^{-\mathcal L/\Lambda}\), \(\ell=\ell_\Lambda\), \(\kappa=1/\ell\), so \(0<\kappa\le1\) and \(b\le3t\kappa^2\le3\Lambda\). Let
\[
     \Phi_s(x)=\left(\frac{(x-e^{-1})_+}{1-e^{-1}}\right)^{2s+5}
                  \quad (0\le x\le1),\qquad B_*=\Phi_s(H).
\]
This is a positive contraction equal to one at scalar energy zero and zero on field energies at least \(\Lambda\). Expand
\[
         \Phi_s(x)=c_0+\sum_{n\ge1}c_n T_n(2x-1)
\]
where \(T_n(\cos\theta)=\cos(n\theta)\) denotes the Chebyshev polynomial. These coefficients are the cosine coefficients of \(\Phi_s((1+\cos\theta)/2)\), with \(c_0\) its mean. This periodic function is \(C^{2s+4}\), so \(2s+4\) integrations by parts give \(c_n=O_s(n^{-2s-4})\). In particular the series converges absolutely and uniformly to the function, by Fourier uniqueness. The coefficient sum is one at \(x=1\).

Write \(T_n(2x-1)=\sum_{a=0}^n b_{n,a}x^a\). The coefficient sum is one and the sum of absolute values is at most \(7^n\), by the recurrence with multiplier \(2(2x-1)\) of absolute coefficient sum six, starting with sums one and three. Therefore \(I-T_n(2H-I)=\sum_a b_{n,a}(I-H^a)\). This difference has operator norm at most two by the spectral interval of \(H\). If \(d_j=\min(j,m-j)>12n\ell\), \(n\ge1\), apply (6) with heat times \(a/\Lambda\). This gives
\[
 \begin{split}
 \big|\langle f_0,(I-T_n(2H-I)) f_j\rangle\big|
 &\le\frac{7^n e^{3n}}{2\sinh(d_j/\ell)}\|f_0\|_2^2\\
 &\le 2 e^{-d_j/(2\ell)}\|f_0\|_2^2 .
 \end{split}
\]
Indeed \(3+\log7<5\). For \(d_j\le12n\ell\) use the norm bound two instead. The exponential growth of the absolute polynomial coefficients is thus paid only at large separations.

For \(d_j\ge1\), \(W_j\le (2\pi)^{2s}d_j^{2s}/(\binom{2s}{s}m^{2s+1})\), and \(W_0=0\). There are at most two sites per positive distance. Use
\[
 \sum_{1\le d\le12n\ell} d^{2s}\le(12n\ell)^{2s+1},\qquad
 \sum_{d\ge1} d^{2s} e^{-d/(2\ell)}
                      \le e^{1/2}(2s)!(2\ell)^{2s+1}.
\]
The second bound follows by integrating on \([d,d+1]\) and using \(\ell\ge1\). Summing the series in (5) proves
\[
 \boxed{\quad M_E\le D_s+C_s(\ell_\Lambda/m)^{2s+1},\qquad
 C_s=\frac{4(2\pi)^{2s}}{\binom{2s}{s}}
      \sum_{n\ge1}|c_n|
          \left((12n)^{2s+1}+e^{1/2}(2s)!\,2^{2s+1}\right).\quad}    \tag{7}
\]
The sum is finite by the coefficient estimate. The factor \(\|f_0\|_2^2\le1\) was dropped only from the error term. Taking \(s=1\) and using (2) for the whole slice proves (1). The cutoff leaves no mesh logarithm in this bound.

### 5. A growing set of harmonics

There is also an explicit estimate when one controls more temporal frequencies. Write \(x=m/\ell_\Lambda\ge 32\). Choose \(s=\lfloor x/16\rfloor\) and \(B_*=\exp[-x\mathcal L/(64\Lambda)]\). Then \(2s<m\). The high-energy contribution in (5) is at most \(e^{-x/64}\). At distances \(d_j\ge m/4\), (6) gives \(2e^{-13x/64}\), since \(ba\le3x/64\) and \(\kappa d_j\ge x/4\). At shorter distances use the bound one. There \(2-2\cos(2\pi j/m)\le 2\) and \(\binom{2s}{s}\ge4^s/(2s+1)\). Their total weight is at most \((2s+1)2^{-s}\). Hence
\[
              M_E\le D_s+e^{-x/64}+2e^{-13x/64}
                                      +(2s+1)2^{-s}.                \tag{8}
\]
The cutoff in \(D_s\) is unchanged. If a low projection estimate is available in the whole gauge-invariant sector, one can also use (6) directly at \(d=r\), together with that projection and the high-energy norm bound. Inequality (8) needs only the indicated even temporal frequencies.

### 6. How far one can go using just the zero harmonic

The following obstruction concerns a method of combining bounds. Let real effective weights \(w_j\) on the cyclic group have \(\sum_j w_j=1\). Suppose that in pairing against an arbitrary positive definite real even sequence only the zero Fourier mode can contribute positively. This is equivalent to
\[
          \operatorname{Re}\widehat w_l\le0\quad(l\ne0),
          \qquad\widehat w_l=\sum_j w_j e^{-2\pi i jl/m}.
\]
Necessity follows by testing the cosine at frequency \(l\), and sufficiency follows by Fourier inversion. These weights may have either sign. For every integer \(1\le R_*<m/2\), using representatives centered at zero, we claim
\[
                 \sum_{|j|\le R_*}|w_j|
                                \ge \frac{R_*^3}{7m^3}.             \tag{9}
\]
For an upper estimate on \(C_r\) one would additionally need \(C_r\le\sum_j w_j C_j\) on the transfer covariances, automatic for nonnegative weights. The necessary restriction (9) applies even without that extra condition. In particular no such choice can bound an arbitrary absolute error on these separations at order \(o((R_*/m)^3)\).

Put \(n=\lfloor(R_*+1)/2\rfloor\), \(\theta_1=2\pi/m\), and use
\[
        P(\theta)=(\cos\theta-\cos\theta_1)
                   \left|\sum_{a=0}^{n-1}e^{ia\theta}\right|^4
                          =\sum_j p_j e^{ij\theta}.
\]
Its degree is \(2n-1\le R_*\), it is nonpositive on every nonzero grid frequency, and \(P(0)\ge8n^4/m^2\) by \(\sin(\pi/m)\ge2/m\). To bound its coefficients write \(q_j=(n-|j|)_+\). The fourth power has coefficients \(b=q*q\) by ordinary convolution on the integers. We have \(\|b\|_\infty\le n^3\) and
\[
        p_j=(1-\cos\theta_1)b_j+(b_{j+1}-2b_j+b_{j-1})/2 .
\]
The second difference of \(q\) has absolute sum four, giving a bound \(2n\) for the last term. Since \(n\le m/2\) and \(1-\cos\theta_1\le2\pi^2/m^2\), \(|p_j|\le(2+\pi^2/2)n<7n\). Pairing \(P\) on the grid with \(\widehat w\) now gives
\[
    7n\sum_{|j|\le R_*}|w_j|
      \ge \sum_j p_j w_j
      = \frac1m\sum_{l=0}^{m-1}P(2\pi l/m)\operatorname{Re}\widehat w_l
      \ge \frac{8n^4}{m^3}.
\]
Use \(n\ge R_*/2\) for (9). When \(R_*=1\), \(n=1\) and \(P=\cos\theta-\cos\theta_1\), with three coefficients bounded by one. The same argument gives the stronger \(8/m^3\).

Replacing the feature by a time block \(\sum_i a_i f_{j+i}\) with real weights of sum one convolves any subsequent correlation weights with the cyclic autocorrelation of \(a\). It multiplies the Fourier coefficients by the nonnegative factors \(|\widehat a_l|^2\). Even if these factors annihilate some positive coefficients, the **effective** weights still obey (9) whenever only the zero mode can be charged using positivity. The same restriction applies to a linear combination of block comparisons once expressed as one such normalized effective sequence. This argument does not exclude cancellations supplied by additional properties of the actual generator.

### 7. An abstract check with positive correlation sequences

One can realize the same order with both a positive transfer covariance and a positive contraction accounting for the filtered part. This checks the limitation of using just such positivity and the last error envelope. The construction does not identify this contraction with a local gradient heat filter.

For integers \(1\le n\le m/4\) use the polynomial of Section 6 with this \(n\), of degree \(2n-1<m/2\), and identify its coefficients \(p_j\) with their cyclic extension. For \(v\in(0,1)\) use the even periodic sequence
\[
        B_j(v)=\sum_{a\in\mathbb Z}v^{|j+am|}
              =\frac{v^j+v^{m-j}}{1-v^m}\qquad(0\le j<m).
\]
At angle \(\theta=2\pi l/m\), its discrete Fourier transform is
\[
        \widehat B_l(v)=\frac{1-v^2}{(1-v)^2+4v\sin^2(\theta/2)}.
\]
This follows by summing two geometric series. Take \(v=e^{-1/n},\ v'=e^{-1/m}\), \(\zeta=1/64\), and set
\[
    \gamma=\frac{\zeta P(0)}{n\widehat B_0(v')},\qquad
    C_j^*=B_j(v)+\gamma B_j(v'),\qquad
    E_j^*=B_j(v)+\frac{\zeta}{n}p_j .
\]
Then \(C^*\) is the covariance sequence of a scalar test on the product of two independent two-state chains on the ring. Indeed the uniform reversible two-state transfer with eigenvalues \(1,v\) has a strictly positive kernel and normalized sign covariance \((v^j+v^{m-j})/(1+v^m)\), by multiplying its two powers on the arcs. The sign has mean zero. Rescale each sign by the square root of its positive coefficient, including the ratio \((1+v^m)/(1-v^m)\) or its counterpart for \(v'\), and add the signs.

We have \(0\le\widehat E_l^*\le\widehat C_l^*\) with equality on the right at \(l=0\). For the lower bound put \(u=n|\sin(\theta/2)|\). Since \(1-v^2\ge1/(2n)\) and \(1-v\le1/n\),
\[
           \widehat B_l(v)\ge\frac{n}{8(1+u^2)} .
\]
At a nonzero grid point,
\[
       \frac{|P(\theta)|}{n}\le
               2n\min(u^2,u^{-2})\le\frac{4n}{1+u^2}.
\]
This uses \(0\le\cos\theta_1-\cos\theta\le2\sin^2(\theta/2)\) and the geometric sum bound by \(\min(n,1/|\sin(\theta/2)|)\). The choice of \(\zeta\) proves the lower bound. The upper one follows from the sign of \(P\) on this grid and the definition of \(\gamma\).

The positive contraction acting by \(1-\widehat E_l^*/\widehat C_l^*\) on each momentum of the cyclic span of the scalar test, and zero on its orthogonal complement, commutes with time shifts. Its filtered covariance is \(C^*-E^*\), with zero constant harmonic. Indeed the squared norm of the test projected on that momentum is \(\widehat C_l^*/m\). Yet
\[
            |E_j^*|\le C e^{-d_j/n},\qquad
                  C_r^*\ge c(n/m)^3
\]
for numerical \(C,c>0\). The error bound uses \(|p_j|\le7n\), vanishing for \(d_j>2n-1\), and \(m/n\ge4\). For the lower bound, \(P(0)\ge 8n^4/m^2,\ \widehat B_0(v')\le4m\) and \(B_r(v')\ge1\). All variances are bounded by an absolute constant since \(\widehat B_0(v')\ge m\), \(P(0)\le2\pi^2 n^4/m^2\), \(v^m\le e^{-4}\) and \((v')^m=e^{-1}\). A common scalar rescaling thus makes the variance at most one and preserves the orders. This is an example for a general contraction with just the zero harmonic removed. It does not suppress every positive harmonic of (8). It leaves open improvements that use the semigroup structure or a special identity for the Wilson feature.

### 8. Cutoff size, localization and the physical target

One way of testing the projection in (7)–(8) uses the indicated real symmetry sector. Restrict the range of \(P_s\) to site-gauge-invariant functions and write
\[
        \alpha_s=\sup\{\|\varphi\|_1:\varphi\text{ in this range},
                                              \ \|\varphi\|_2=1\}
\]
with value zero on the zero subspace. The selected frequencies are closed under conjugation. The projection acts on the real subspace, and the norms are under the original periodic field. We have \(D_s\le\pi\alpha_s^2/2\). In fact \(P_s f_0=P_s(\mathbf1_E(Y_0)h(Y_0))\) and the uncentered feature has pointwise norm at most one. The positive low-energy subspace has finite rank at each fixed box by compactness and ellipticity. Thus the projected vector takes values in a finite-dimensional span in the feature space. Pair it with a standard Gaussian vector in that span. The first absolute Gaussian moment and the definition of \(\alpha_s\) give
\[
       \sqrt{2/\pi}\,\mathbb E\|P_s f_0\|
                            \le\alpha_s\sqrt{D_s} .
\]
The second norm squared \(D_s\) is the pairing with the uncentered feature, bounded by the first norm on the left before the Gaussian factor. This proves the estimate as in YM-R251. A common set \(B\) of field probability \(\sigma\) with \(\|\mathbf1_{B^c}\varphi\|_2\le\delta\) for every unit vector of the indicated range gives \(\alpha_s\le\sqrt\sigma+\delta\). Concentration of individual eigenvectors alone need not have this implication for their span.

Take \(m=LM\) even, \(t\sim a_0\log M\), \(a_0>0\), and \(\Lambda=c t/M^2\) with \(c>0\) fixed. Then \(x=m/\ell_\Lambda=\sqrt c L\) for sufficiently large \(M\). For any one fixed \(L\), a common set of meshes with \(\mu(E)\ge127/128\) and
\[
      Q_E\left[D_s+\frac{C_s}{(\sqrt c L)^{2s+1}}\right]\le1/128    \tag{10}
\]
suffices for \(K_m<1/20<\log(53/50)\) on those meshes. Use arbitrarily fine simultaneous hits for the physical sequence. One may replace the error term by the three errors in (8) with its specified \(s\) and \(x\ge32\). The projection is then over a fixed finite list of temporal frequencies at each \(L\), although its dimension in the full field space need not be bounded as the mesh is refined.

For example, let \(E\) be the whole space and suppose \(\log S_{m/2}-\log S_m\le D(L)\) along arbitrarily fine simultaneous meshes at each of arbitrarily large fixed multipliers. Suppose also \(e^{D(L)}\limsup_M D_s\to0\) along these multipliers, with the inner limit superior along the same meshes. For fixed \(s\), (10) follows at some fixed sufficiently large multiplier if \(e^{D(L)}=o(L^{2s+1})\). In particular a bound \(D(L)\le(3-\eta)\log L\) with \(\eta>0\) suffices on the reference side for \(s=1\). One can also allow \(3\log L-C\) when \(C\) is sufficiently large that \(C_1 e^{-C}c^{-3/2}<1/128\), still assuming the scaled low projection tends to zero. With \(s=\lfloor\sqrt c L/16\rfloor\) the errors in (8) even permit \(D(L)=o(L)\) on the reference side. The low projection hypothesis must then cover those additional even harmonics. These implications do not allow the projection and the reference bounds to be supplied on unrelated subsequences.

For any integer \(v\ge2\) the relative pressure has the finite upper comparison
\[
   \log S_{m/2}-\log S_m
       \le\log Z_{m/2}-\log Z_m+\frac{m}{2v}\log Z_v .
\]
The excess is \(m\log S_v/(2v)\), as in YM-R251 Section 6, at the same spatial size and coupling. If using a restricted \(E\), the other factor of \(Q_E\) is its ordinary one-slice probability at period \(m/2\). The high-mass requirement on \(E\) is instead under period \(m\). One must distinguish the relative growth assumptions above from the cubic-in-\(L\) upper bound on the log cost obtained by applying only the spatial comparison of YM-R165 to a bounded smaller reference.

## Not done / not checked

GAP: The physical relative pressure and the selected low-energy projection or subspace estimate remain unproved. A projection onto only the spatially center-invariant part could lose relevant sectors. The contact obstruction applies to the specified Fourier and absolute-error argument. The auxiliary binary-chain example does not establish a limitation for the Wilson heat generator. The results give no continuum construction or physical mass gap.

## Resume here

Try to control the low projection of the specific time average in (1) on the same field as the relative pressure comparison. If using higher time powers, retain the even frequencies and account for how the reference grows in the multiplier. A proposed cancellation beyond cubic order with just the zero harmonic needs some input beyond the positivity and error-envelope tests in Sections 6–7.
