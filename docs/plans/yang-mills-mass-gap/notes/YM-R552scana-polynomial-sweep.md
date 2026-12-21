# R552scana. Polynomial spin cutoffs for the actual pinned block sweep

**Status.** Paper follow-up to R552scan (6cfa339d8). No physical contraction or numerical result. This gives a polynomial-degree certificate as an alternative to the Haar-cell table. All local operators act in the true Wilson Hilbert space conjugated to Haar. There is no full-volume density ratio in the error estimate.

## 1. Positive numerator approximants with local spin degree

Use the notation of R552scan. For a block \(B\), \(d_B\) counts plaquettes touching the updated links. Denote by \(t_B\) the number of these plaquettes also touching a free exterior link. Write \(m_\partial(B)\) for the number of corresponding free exterior links, and \(d_*\) for the largest number of such plaquettes incident on any one exterior link. The outer pins are fixed SU(2) elements. The degree count for a link \(e\) uses \(d_{B,e}\), its total number of occurrences in the plaquettes of \(V_B\). For ordinary nondegenerate four-dimensional geometry \(d_*,d_{B,e}\le6\). Repeated link occurrences are counted in \(d_{B,e}\).

The conjugated exact block projection has fiber vector
\[
 v_B(u,z)=e^{V_B(u,z)/2}/\sqrt{Z_B(z)},\qquad
 Z_B(z)=\int_B e^{V_B(y,z)}d\lambda_B(y).
\]
Here \(u\) consists of updated links and \(z\) of the adjacent exterior links. For a unit-quaternion plaquette trace \(\chi_p\in[-1,1]\), define the polynomial of degree \(D_B\)
\[
 T(\chi_p)=e^{-\beta/2}\sum_{k=0}^{D_B}
                \frac{(\beta(1+\chi_p)/2)^k}{k!}.
\]
Assume \(0<\tau\le1/16\) and \(d_B>0\). Choose the integer \(D_B+1\) at least
\(\max(1,2e\beta,\log_2(d_B/\tau))\).
The relative missing Taylor mass at \(u=\beta(1+\chi_p)/2\in[0,\beta]\) is the upper tail of a Poisson random variable. For \(D_B+1\ge2e\beta\) the exponential Markov bound is at most
\((e\beta/(D_B+1))^{D_B+1}\le2^{-(D_B+1)}\).
Thus the polynomial numerator \(N_B=\prod_p T(\chi_p)\) satisfies
\[
 (1-\tau)e^{V_B/2}\le N_B\le e^{V_B/2}. \tag{1}
\]
Unit quaternion multiplication is polynomial in the coordinates, with inverses represented by the linear quaternion adjoint. The degree of \(N_B\) in each link's four real coordinates is at most \(D_B d_{B,e}\). For zero coupling or no touching plaquettes the appropriate factor is exactly one. Equation (1) gives a logarithmic tolerance cost per plaquette and only a logarithmic dependence on the number of plaquettes of a block through \(D_B\).

Exact normalization of \(N_B\) as a fiber vector would retain its polynomial degree in updated variables. But its normalizer is a function of the exterior variables and the normalized vector need not be polynomial there. Repeated overlapping updates therefore cannot have a finite exterior spin cap justified by (1) alone.

## 2. Boundary normalizer with polynomial approximation in its own variables

It suffices to approximate the normalizer on the \(s=4m_\partial(B)\) scalar coordinates of the free exterior quaternions. Extend the real exterior domain to the cube \([-1,1]^s\). This polynomial extension uses the same linear quaternion adjoints and plaquette trace polynomial, while the integrated variables and the pinned exterior stay on SU(2). Write \(z_0\) for any fixed exterior group configuration, and
\[
 R(z)=\sqrt{Z_B(z_0)/Z_B(z)}.
\]
For all real \(z\) in the cube, every extended real quaternion has Euclidean norm at most 2. The scalar part of a product of four such quaternions has absolute value at most 16. The interior plaquettes that do not touch free exterior links are unchanged. Since the reference \(z_0\) lies on the group,
\[
 |V_B(y,z)-V_B(y,z_0)|\le17\beta t_B,\qquad
 e^{-17\beta t_B/2}\le R(z)\le e^{17\beta t_B/2}. \tag{2}
\]
The comparison involves boundary plaquettes only, irrespective of the size of the internal free-link integral.

For approximation it is enough to extend **one scalar exterior coordinate at a time** into a complex Bernstein ellipse \(\mathcal E_\rho\), with every other coordinate real in the cube. Set
\[
 h=\min(1/4,(192\beta d_*)^{-1}),\qquad \rho=1+h,\qquad a=\log\rho,
\]
when \(t_B,\beta,d_*>0\). The zero boundary or zero coupling case has \(R=1\). Every point of the closed ellipse lies within distance \(h\) of a real point in \([-1,1]\), using \((w+w^{-1})/2\), \(1\le|w|\le\rho\). Represent complex quaternions by \(2\times2\) complex matrices in the identity and the three imaginary Pauli basis matrices. The matrix norm of a real quaternion equals its Euclidean norm. Perturbing one scalar coordinate by at most \(h\) changes the quaternion matrix norm by at most \(h\), also for the linear adjoint. Both unperturbed and perturbed matrices have norm at most \(2+h\le9/4\). Telescoping a plaquette product through at most four affected occurrences therefore changes its half trace by at most \(4h(9/4)^3<48h\). Only the \(d_*\) incident plaquettes can contribute. Hence
\[
 |V_B(y,z^{\rm complex})-V_B(y,z^{\rm real})|\le1/4.
\]
As the real integrand is positive, the real part of the complex normalizer is at least \(e^{-1/4}\cos(1/4)Z_B(z^{\rm real})>\tfrac12 Z_B(z^{\rm real})\). The reciprocal square root with its positive real branch is analytic in the ellipse and bounded there by
\[
 M=\sqrt2\,e^{17\beta t_B/2}. \tag{3}
\]
The strict half-plane bound supplies the analytic branch on a neighborhood of the closed ellipse. This argument does not assert holomorphy in a product of all these individual ellipses. It requires only the separate estimates with all other coordinates real, and the rate depends on the local \(d_*\).

Let \(\mathcal T_{L,j}\) truncate the real Chebyshev series in scalar coordinate \(j\) at degree \(L\). By the Laurent expansion of \(R((w+w^{-1})/2)\), its coefficients of degree \(l>0\), holding other coordinates real, are bounded by \(2M\rho^{-l}\). This gives
\[
 \|R-\mathcal T_{L,j}R\|_\infty
       \le \frac{2M\rho^{-(L+1)}}{1-\rho^{-1}}.
\]
The truncation operator on real continuous functions has norm at most \(2L+1\), from coefficient integrals against \(\cos(l\theta)\).
These operators commute on distinct coordinates, and a telescoping product uses only their real-cube norms. For the real tensor polynomial \(R_L=\prod_{j=1}^s\mathcal T_{L,j}R\), dividing the resulting uniform error by the real lower bound in (2) gives
\[
 \left|\frac{R_L}{R}-1\right|
 \le A_0(2L+1)^{s-1} e^{-a(L+1)},\qquad
 A_0=\frac{2\sqrt2\,s\,e^{17\beta t_B}}{1-\rho^{-1}}. \tag{4}
\]
For an explicit sufficient integer \(L\), require
\[
 L+1\ \ge\ \frac{2}{a}
 \left[17\beta t_B+
       \log\!\frac{2\sqrt2 s}{\tau(1-\rho^{-1})}
       +s\log(4s/a)\right]. \tag{5}
\]
Indeed \(\log(2v)\le av/(2s)+\log(4s/a)\) for \(v>0\), by maximizing the difference. Taking \(v=L+1\) in (4) proves relative error at most \(\tau\). The bound uses no global complex zero-free domain with width shrinking in the total number of boundary plaquettes. The dependence in (5) is
\[
 O\!\left((1+\beta d_*)[
   \beta t_B+s\log(2+s(1+\beta d_*))+\log(1/\tau)]\right)
\]
for ordinary nonzero boundary sizes. This is polynomial in the boundary count and coupling, and linear in \(\log(1/\tau)\) at fixed block geometry. The degree in the four coordinates of any single exterior link is at most \(4L\).

## 3. Newton-normalized polynomial fibers and the color estimate

Define
\[
 v^{(0)}_B=N_B R_L/\sqrt{Z_B(z_0)}.
\]
Equations (1) and (4)--(5) imply
\[
 (1-\tau)^2\le v_B^{(0)}/v_B\le1+\tau. \tag{6}
\]
It is a real positive polynomial on the physical group variables. The associated rank-one fiber operator is positive, but it is not an orthogonal projection because the vector is not exactly normalized. In particular its norm can be as large as \((1+\tau)^2\), and a naive product requires these norm factors when telescoping. Exact division by its fiber norm would generally reintroduce a nonpolynomial exterior function.

Instead let \(A_B(z)=\int (v_B^{(0)})^2d\lambda_B\), a polynomial in the exterior variables, and perform a single Newton normalization
\[
 w_B(u,z)=\frac{3-A_B(z)}2\,v_B^{(0)}(u,z).
\]
Write \(d=A_B-1\). By (6), \(|d|\le4\tau\le1/4\). In particular the Newton factor is positive. Its fiber norm satisfies the exact identity
\[
 b_B^2=\|w_B(\cdot,z)\|^2=A_B(3-A_B)^2/4
                 =1-\frac{d^2(3-d)}4,
 \qquad 1-13\tau^2\le b_B^2\le1. \tag{7}
\]
The normalized direction \(\bar v_B=v_B^{(0)}/\sqrt{A_B}=w_B/b_B\) is nonnegative and differs from \(v_B\) by at most \(4\tau\) in fiber norm. Indeed dividing the bounds (6) by the same bounds for \(\sqrt{A_B}\) gives pointwise ratio between \(1-3\tau\) and \(1+4\tau\). The distance of their unit-vector rank-one projections is at most this norm. The actual polynomial operator \(\widehat P^{\rm poly}_B=|w_B\rangle\langle w_B|\) is a contraction, with scalar norm defect of order \(\tau^2\), and still need not be a projection.

Group mutually disjoint noncoplaquette blocks by color as in R552scan. Because their conditional vectors and their normalization polynomials depend on the same complementary fixed data, the true color vector is their tensor product, and the polynomial color operator is the tensor product of the individual rank-one operators. For tolerances \(\tau_B\) the squared affinity between the normalized true and approximate color directions is the product of the individual squared affinities. This bounds the operator difference of the normalized direction projectors by \(4(\sum_{B\in{\rm color}}\tau_B^2)^{1/2}\). The norm defect of the tensor product is at most \(13\sum_{B\in{\rm color}}\tau_B^2\), by (7) and \(1-\prod b_B^2\le\sum(1-b_B^2)\). Therefore every color has the error bound
\[
 \Delta_{\rm color}\le
       4\sqrt{\sum_{B\in{\rm color}}\tau_B^2}
       +13\sum_{B\in{\rm color}}\tau_B^2.
\]
All approximate colors are contractions. Telescoping the sweep through the colors proves
\[
 \|\widehat S-S_{\rm poly}\|
 \le \Delta=\sum_{\rm colors}\Delta_{\rm color}. \tag{8}
\]
This justifies the square-root color scaling in the presence of approximate normalization. The proof would fail to justify that scaling by ignoring the norm defects of the raw vectors (6).

If \(M_B\) blocks are arranged in \(C\) colors and \(0<\varepsilon\le1\), the common tolerance
\(\tau\le\min(1/16,\varepsilon/(8\sqrt{C M_B}))\)
gives \(\Delta\le\varepsilon\) by Cauchy--Schwarz and \(13M_B\tau^2\le13\varepsilon^2/(64C)\).
Hence \(\varepsilon=1/100\) suffices for the same finite-table target \(\sigma_2(S_{\rm poly})\le3/8\) used in R552scan.

## 4. Finite rank for overlapping sweeps and degree cost

Let \(j_{B,e}\) bound the degree of \(w_B\) in link \(e\), using total degree in its four real coordinates. One may take
\[
 j_{B,e}=
 \begin{cases}
 D_Bd_{B,e}, & e\in B,\\
 3(D_Bd_{B,e}+4L), & e\text{ an adjacent free exterior link},\\
 0,&\text{otherwise}.
 \end{cases} \tag{9}
\]
The factor three charges the polynomial \(A_B\), whose degree on exterior links is at most twice that of \(v_B^{(0)}\). The operator on the updated fiber integrates against the same real polynomial vector. Thus it maps arbitrary input dependence on an updated link into the degree-\(j_{B,e}\) polynomial space. On an external link on which the input already has degree \(J\), it multiplies by at most two polynomial factors, so the output has degree at most \(J+2j_{B,e}\). Integration over other coordinates preserves that bound.

Suppose all free links are updated in the sweep. After the last update of a link its output dependence is polynomial, and later block steps only multiply by polynomial coefficients until the end. The same argument applies to the reverse sweep \(S_{\rm poly}^*\). Both its range and the range of its adjoint lie in a common product of per-link polynomial spaces of degree
\[
                     J_e=2\sum_B j_{B,e}. \tag{10}
\]
This proves finite rank even for overlapping blocks. The argument accounts for later exterior couplings rather than assuming that a block's polynomial cutoff is unchanged throughout a sweep. On the unit sphere \(S^3\), restrictions of polynomials in four coordinates of total degree at most \(J\) have dimension at most
\(\binom{J+4}{4}-\binom{J+2}{4}=(J+1)(J+2)(2J+3)/6\), with the usual zero interpretation of the second binomial for \(J<2\). Multiplication by \(|x|^2-1\) accounts for the subtracted dimension. Equivalently these are the SU(2) Peter--Weyl spaces through twice-spin \(J\): matrix coefficients of the symmetric tensor powers of the fundamental representation give the independent homogeneous coefficients whose total dimension equals this bound. Thus a finite tensor local rank for each link is \(O((J_e+1)^3)\).

At fixed geometry and coupling the cap is polynomial in \(\log(1/\varepsilon)\) per link. For a mesh-refined four-dimensional block of fixed physical size, \(d_B\) can grow as the fourth power of its lattice side, while \(t_B\) and \(s\) grow as the third power. For regular overlap geometry the number of blocks charging a given link is bounded by a geometry-dependent constant. In (5) the boundary cap still grows at least with a bound of order the boundary size times logarithms and coupling factors. It is not a uniform finite spin basis. Compared with the Haar-cell approach in R552scan, the tolerance dependence has improved from a negative power of \(\varepsilon\) to a positive power of its logarithm. The needed tensor across a large block can still have enormous size. In particular the tensor Chebyshev coefficient array can have \((L+1)^s\) entries, irrespective of its one-link degree.

## 5. Directed coefficients and the spectral decision

The finite polynomial is constructive with interval arithmetic. One way to enclose \(Z_B(z)\) for real extended exterior coordinates is to shift each exponential \(e^{\beta\chi_p}\) by its bound \(16\beta\) on that cube. The same positive Taylor argument as (1), now with argument in \([0,32\beta]\), bounds its integral to arbitrary relative accuracy. The integral of the Taylor product is an exactly computable polynomial Haar moment sum. For example a unit-quaternion monomial with powers \(2a_0,\ldots,2a_3\) has moment
\[
 \frac{\Gamma(2)}{\Gamma(2+\sum a_i)}
      \prod_{i=0}^3\frac{\Gamma(a_i+1/2)}{\Gamma(1/2)},
\]
and every monomial with at least one odd power has zero moment. The even moments are rational, by the uniform unit sphere law. Exponentials of constants and other transcendental input values can be enclosed separately. Signed coefficient cancellations require directed precision throughout, but the positivity of the integrand and its relative Taylor enclosure give the direction of the integrated bound. The procedure requires a block-size contraction to evaluate the integral. It does not rely on a bound on the full pinned-box partition function.

To enclose the Chebyshev coefficients, regard \(R(\cos\theta_1,\ldots,\cos\theta_s)\) as an even periodic function. It has one-coordinate periodic strip bound (3) with width \(a\), giving Fourier tails \(M e^{-a|n|}\). An equally spaced shifted-free DFT of length \(N_q>2L\) has one-coordinate alias error in each Fourier coefficient \(|n|\le L\) at most
\[
 2M e^{-a(N_q-L)}/(1-e^{-aN_q}).
\]
Telescoping the quadrature errors over the \(s\) coordinates is allowed because each normalized Fourier integral or equally weighted sum has norm at most one on real variables. The analytic bound applies to each single error holding all other variables real. Thus every tensor Fourier coefficient has error at most \(s\) times the above bound, plus the certified evaluation error. Multiplying by \((2L+1)^s\) bounds the total uniform error of the bounded-frequency tensor. Evenness in each angle ensures this is a scalar-coordinate Chebyshev polynomial. For a production certificate allocate, for example, half the relative tolerance to (5) and half to the directed coefficient errors using the real lower bound (2). The same resulting relative tolerance in (6) is then valid. No favorable coefficient contraction complexity is asserted.

All entries of the finite matrix of \(S_{\rm poly}\) can be computed from these finite polynomials, Newton integrals, and Haar matrix elements. Its first singular value is close to one by (8) and the true vacuum of R552scan. It need not equal one. The perturbation inequality
\[
 \sigma_2(\widehat S)\le\sigma_2(S_{\rm poly})+\Delta
\]
is applicable because both operators are compact. In a directed trace test the rigorous subtraction is only
\[
 \sigma_2(S_{\rm poly})^{2r}\le
 \operatorname{Tr}((S_{\rm poly}^*S_{\rm poly})^r)
                     -(1-\Delta)^{2r},
\]
for \(0\le\Delta<1\) and integer \(r\ge1\). Subtracting one as if the polynomial vacuum were exact can give a false positive. This trace estimate can require \(\Delta\) very small at large \(r\), so a certified singular-value bound with an operator rounding enclosure is a distinct option. The true norm comparison then pays (8) in addition to numerical rounding. Positivity of \(w_B\) on the group also permits direct path-kernel relative comparisons from (6)--(7), though their errors accumulate over all block occurrences instead of through the improved color bound.

A small verification should first use a single link with fixed staple, then two disjoint independent links in one color, and then two overlapping multi-link blocks with at least one overwritten link and one link coupled through a shared plaquette. Compare directed spectral enclosures and all fiber norm and color-error bounds against an independently frozen Haar-cell reader from R552scan. Register fixed pinned configurations, couplings, tolerance and degree choices, the exact Gram comparison and failure handling before a run. This is a design recommendation, not an executed experiment.

## 6. Gate scope

The Gaussian obstruction of R552scan Section 5 still applies to systematic sweeps of fine-site conditional projections at fixed physical mass and shrinking mesh. Their normalized slow linear test has the one-sweep failure bounded by four times an energy quotient of order \(a_{\rm mesh}^2\). Polynomial approximation of the sweep does not remove that slow mode. The target requires full physical-block heat-bath projections counted once each. Under that premise, a certified \(\sigma_2(S_{\rm poly})\le3/8\) with total error at most \(1/100\) gives the same \(q\le0.385\) and the sufficient side-16 physical variance gate. The actual Wilson sign of this singular-value bound, its averaged-pin weak version through cutoff, and the separate persistence input remain open. This proof controls a regulator for a finite-box operator, not an infrared mass gap.
