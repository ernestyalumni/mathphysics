# YM-R70. Magnetic susceptibility of the ordinary periodic cover ratio

## Result

On a spatial three-torus of even side \(2t\ge4\), consider the four-dimensional SU(2) Wilson action with temporal coupling \(\beta>0\) and common spatial coupling \(\lambda\). Double periodic time from \(t\) to \(2t\), keeping all couplings fixed. Write
\[
  \kappa(\lambda)=2\log Z_t(\lambda)-\log Z_{2t}(\lambda).
\]
This cost is even in \(\lambda\). Its second derivative at the electric point \(\lambda=0\) has an explicit single-plaquette contribution and a trace remainder over **every** excited state. Both tend to zero as \(t\to\infty\) if \(\beta=O(\log t)\). A center-sign estimate extends vanishing cost to spatial couplings of order \(\sqrt{\log t}/(t\sqrt F)\) with a sufficiently small constant, where \(F=3(2t)^3\). For finite \(\lambda\), the difference of the two connected spatial-action variances integrates to the exact change in the cost. The signed integral up to the isotropic coupling remains to be estimated.

## Labels

**Conjectured** under the program's independent-review rule. The paper derivation and the SU(2) asymptotic have not received independent cross-family review. **Reproduced.** The two curvature signs in the finite transfer control agree by exact matrix differentiation, a spectral sum and direct enumeration of all periodic paths.

## Evidence

### Projected transfer and the response at zero

Use the positive rectangular Wilson transfer of YM-G02 (the cyclic gluing construction in the note on C23). At zero spatial coupling divide the electric transfer by its one-step vacuum eigenvalue. All such per-step scalars cancel in \(\kappa\). On gauge-invariant square-integrable functions of the spatial links the resulting \(K\) is the product of commuting, normalized SU(2) convolution operators, restricted to the gauge-invariant subspace. The constant function \(\Omega=1\) has unit norm and eigenvalue one. Set \(P=|\Omega\rangle\langle\Omega|\), \(Q=1-P\), \(K_Q=QKQ|_{Q}\), \(E_n=\operatorname{Tr}_Q K_Q^n\). The trace is finite for \(n\ge1\) by the single-link estimate below.

Let \(F=3(2t)^3\), the number of elementary spatial squares, also the number of spatial links. For positively oriented spatial squares set
\[
 A(U)=\sum_p \tfrac12\operatorname{tr}(U_p),\qquad K_\lambda=e^{\lambda A/2} K e^{\lambda A/2}.
\]
The partition trace of \(K_\lambda^n\) agrees with the Wilson integral up to per-step scalar factors. We use the unshifted action throughout, so the only removed scalar is independent of \(\lambda\). Subtracting the customary constant from each plaquette action gives identical cost and second derivatives. Unshifted partition functions at the two signs of \(\lambda\) coincide. In fact, multiply every spatial link in direction \(j=1,2,3\) by the central sign
\[
 \eta_j(x)=(-1)^{\sum_{i<j}x_i},
\]
at every time slice. The field is periodic on the even spatial torus, its product around every spatial square is \(-1\), and its product around every temporal plaquette is \(+1\). Haar measure is invariant. In particular the first derivative of each unshifted log partition function vanishes at zero.

The following data are exact:
\[
 \|A\|\le F,\qquad \langle\Omega,A\Omega\rangle=0,\qquad
 C=\|A\Omega\|^2=F/4,\qquad K A\Omega=h A\Omega,\qquad
 h=\bigl(I_2(\beta)/I_1(\beta)\bigr)^4 .
\]
Two unequal square loops have an exclusive link, so their Haar inner product vanishes by its central sign. Each square product has Haar distribution and the fundamental character has squared Haar norm one. Each of the four distinct links of a square carries one fundamental matrix or its dual, with the same convolution eigenvalue \(I_2/I_1\). The loop is gauge invariant. These statements use the side-length assumption to exclude identified edges or identical boundaries.

Cyclic differentiation of \(\operatorname{Tr}[(e^{\lambda A}K)^n]\) gives a factor \(n\) times the sum of the time separations \(k=0,\ldots,n-1\). At \(k=0\) both derivatives hit the same factor and give \(A^2\). Write \(A_Q=QAQ|_Q\). Resolving the two times into \(P,Q\) gives the log susceptibility
\[
 \begin{split}
 D_n&=\left.\frac{d^2}{d\lambda^2}\log Z_n(\lambda)\right|_0
    =\frac{n}{1+E_n}\left[C H_n+\sum_{k=0}^{n-1}R_{n,k}\right],\\
 H_n&=\sum_{k=0}^{n-1}(h^k+h^{n-k})
      =\frac{(1+h)(1-h^n)}{1-h},\\
 R_{n,k}&=\operatorname{Tr}_Q(K_Q^{n-k}A_Q K_Q^k A_Q).
 \end{split}                                                    \tag{1}
\]
At zero separation \(K_Q^0=I_Q\). Both cross terms \(C\) and \(Ch^n\) occur even at this endpoint. In a \(K_Q\)-eigenbasis with eigenvalues \(q_i\), the summands in \(R\) are \(q_i^{n-k}q_j^k |(A_Q)_{ij}|^2\). Weighted arithmetic-geometric mean and summing each row or column of \(|(A_Q)_{ij}|^2\) give \(0\le R_{n,k}\le F^2 E_n\), with the same conclusion directly at \(k=0\). Bounded multiplication and the trace bound justify the cyclic derivatives and sums.

With \(H_\infty=(1+h)/(1-h)\) this yields
\[
 \kappa''(0)=-2t C H_\infty h^t(1-h^t)+\mathcal E_t,\quad
 |\mathcal E_t|\le
 2t\frac{E_t}{1+E_t}(C H_\infty+tF^2)
 +2t\frac{E_{2t}}{1+E_{2t}}(C H_\infty+2tF^2).
 \tag{2}
\]
The explicit term comes from \(2tC(H_t-H_{2t})\). The full sign can depend on the remaining traces.

### Full electric trace at logarithmic coupling

For representation label \(m=0,1,\ldots\) (dimension \(m+1\)), single-link convolution has eigenvalue \(\rho_m=I_{m+1}(\beta)/I_1(\beta)\) of multiplicity \((m+1)^2\). This follows by character orthogonality applied to \(e^{\beta\operatorname{tr}(g)/2}\) with normalized Haar measure. The integration-by-parts bound of YM-R16, *Sheet seed*, gives \(I_{k+1}/I_k<e^{-\alpha}\) for all integer \(k\ge1\), \(\alpha=\operatorname{asinh}(3/(2\beta))\). Consequently \(\rho_m\le e^{-m\alpha}\). Gauge projection commutes with the electric convolution. Including every product state before projection bounds the excited trace by
\[
 E_n\le(1+u_n)^F-1,\qquad
 u_n=\sum_{m\ge1}(m+1)^2 e^{-mn\alpha}
     =\frac{1+e^{-n\alpha}}{(1-e^{-n\alpha})^3}-1 .
 \tag{3}
\]
For \(0<\beta\le c\log t\) and fixed \(c>0\), \(e^{-t\alpha}\) decays faster than any inverse power of \(t\). Hence \(F u_t\to0\), \(E_t,E_{2t}\) decay faster than any inverse power, \(h^t\le e^{-4t\alpha}\), and \(H_\infty\le 2/(1-e^{-4\alpha})=O(1+\beta)\). Inserting these bounds in (2) proves \(\kappa''(0)\to0\). Also \(0\le\kappa(0)\le2\log(1+E_t)\to0\) by the same trace. The estimate takes the full growing spatial torus and imposes no restriction to center-charged states.

### Exact finite control of the sign

On \((\mathbb Z/2)^2\), let the convolution kernel have Fourier eigenvalues \(1,a,b,b\), where \(a=1/4\), \(b=1/16\) or \(1/2\). Its entries are \([1+a\chi_1(x-y)+b\chi_2(x-y)+b\chi_3(x-y)]/4>0\). Multiplication by \(A=\chi_1\) interchanges Fourier modes \(0,1\) and \(2,3\). Here \(C=1,h=a\). Formula (1) reduces to \(D_n=n(H_n+2nb^n)/(1+a^n+2b^n)\). At \(t=4\) the two curvatures are, respectively,
\[
   -108378480992/1054430560747\quad\text{and}\quad 30202624/19088161 .
\]
These positive transfer operators share \(h,C\), even field dependence and the same vacuum. The sign of the second derivative of the cover cost does not follow from those properties alone. A sign determination for the Wilson model would require further structure.

The Rust program in `ledger/evidence/YM-R70/response.rs` differentiates the matrix product with exact integer arithmetic and checks against an independent spectral formula for five periods. The script `ledger/evidence/YM-R70/paths.py` enumerates all \(4^4\) and \(4^8\) periodic paths at \(t=4\), without diagonalizing or multiplying matrices. Run `rustc -C overflow-checks=yes response.rs -o /tmp/ym-r70-response` from the evidence directory, then run the binary. Run `python3 paths.py` for the enumeration. Recorded results are in `response.txt` and `paths.txt`.

### Interpolation to the physical action

Let \(S_n=\sum_{s=0}^{n-1} A(U_s)\). At finite volume bounded differentiation in the Wilson integral yields \((\log Z_n)''(\lambda)=\operatorname{Var}_{n,\beta,\lambda}(S_n)\) for every real \(\lambda\). Thus
\[
 \kappa(\beta)=\kappa(0)+\int_0^\beta(\beta-\lambda)
 \left[2\operatorname{Var}_{t,\beta,\lambda}(S_t)
             -\operatorname{Var}_{2t,\beta,\lambda}(S_{2t})\right]\,d\lambda .
 \tag{4}
\]
A sufficient test for the seed is that this **signed** integral be at most \(1/45-\kappa(0)\) on the regulator pairs required by the frequent-period criterion. Volume-extensive contributions common to the two boxes have to be subtracted with their correct multiplicities. Controlling the variance of one box by itself at finite positive coupling would discard this cancellation.

### A uniform real-coupling estimate from independent center signs

For each spatial edge \(e\) choose an independent uniform sign \(s_e\) and multiply that link by \(s_e\) at every time. The electric measure is invariant under this action. With that measure held at \(\lambda=0\), put \(c_p=\sum_{j=0}^{n-1}\operatorname{tr}(U_p(j))/2\). Thus \(|c_p|\le n\). Conditional on the underlying configuration, the magnetically reweighted partition ratio is averaged over signs via
\[
 M_n(\lambda)=Z_n(\lambda)/Z_n(0)
   =\mathbb E_0\,\mathbb E_s \prod_p
    \exp\!\left(\lambda c_p\prod_{e\in\partial p}s_e\right).
\]
Every sign belongs to four square factors. The product-space Hölder inequality with exponent four gives, for fixed coefficients \(c_p\),
\[
  1\le\mathbb E_s e^{\lambda\sum_p c_p\prod_{\partial p}s_e}
       \le \prod_p \cosh(4\lambda c_p)^{1/4}
       \le \exp(2\lambda^2 F n^2).                                      \tag{5}
\]
The lower bound uses zero sign mean and Jensen's inequality. For the middle step integrate one sign at a time, applying exponent four to the factors that involve it, padding with factors of one if needed. Each factor successively becomes the fourth root of its fourth moment over the signs already integrated. The last inequality uses \(\log\cosh u\le u^2/2\). In particular \(\kappa(\lambda)\le\kappa(0)+4\lambda^2 Ft^2\) for all real couplings.

The small variance in (1) improves this window. Set \(X=S_t/(t\sqrt F)\) and \(\delta=D_t/(t^2F)=\mathbb E_0 X^2\). Equations (1) and (3) give \(\delta\le H_\infty/(4t)+FE_t=O((1+\beta)/t)+FE_t\). For real \(s\), (5), Cauchy–Schwarz and \(|e^u-1|\le|u|e^{|u|}\) yield
\[
 0\le\mathbb E_0e^{sX}-1\le\sqrt{2}\,|s|\sqrt\delta\,e^{4s^2}.
\]
Here \(\mathbb E_0e^{2|sX|}\le\mathbb E_0(e^{2sX}+e^{-2sX})\le2e^{8s^2}\). Take \(\beta=O(\log t)\) and \(|\lambda|t\sqrt F\le c\sqrt{\log t}\), where \(c<1/\sqrt8\). The last display tends to zero. Since \(M_{2t}\ge1\), \(0\le\kappa(\lambda)\le\kappa(0)+2\log M_t\to0\). Nonnegativity follows by comparing the square of the positive transfer trace to the trace at twice the period. Thus this calculation proves the seed on a growing sequence with three temporal and three nonzero, vanishing spatial couplings in this window. Equations (4) and (5) compare different aspects of the departure from the electric endpoint.



## Not done / not checked

Equations (1)–(3) evaluate or bound only the electric endpoint. They impose no upper bound on the integral (4) up to \(\lambda=\beta\). The paper argument is for SU(2). It does not establish the isotropic seed, a continuum mass gap, or agreement across tuned limits. The finite sign control is an abstract four-state model.

## Resume here

In (4), write each variance as an integral over two marked plaquettes, retaining the contact terms. Pair placements on the short torus with their lifts on its time double. Quantify the connected contribution that survives throughout the interval of spatial couplings at the actual tuning. Near the electric endpoint, (1) supplies the marked two-point normalization and both temporal orientations.
