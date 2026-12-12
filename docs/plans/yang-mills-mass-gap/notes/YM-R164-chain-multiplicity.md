# YM-R164 | The same bulk heat and leading rate with opposite width decisions

## Result

Two fixed local actions on periodic four-dimensional boxes have symmetric positive transfers on every axis, no finite-coupling transition, and the same leading action and heat per site as the estimate in YM-R161b. Their cut projection loses the bulk heat even pointwise. For both, every positive excited level has the same leading relative rate \(1/a\) for fixed \(a>0\). At \(t=a\log M\) one family fails every fixed width \(LM\). Its first successful width is asymptotic to \((3/2)M\log M\). The other family passes for every integer \(L\ge2\). The difference in the common rate accumulates along the coupling interval. The same spatial multiplicity then turns a factor of \(\log M\) in the excitation energy into opposite width decisions.

## Labels

**conjectured** for an analytic stress test. These are product spin systems with local auxiliary variables. They are not examples of ordinary Wilson link integrals. A parallel Codex calculation proposed the first chain and projected pairing. We add a second chain, match the leading bulk coefficients and locate both transition scales. No measurement, formal replay or physical inference.

## Evidence

### 1. Two local actions independent of the box and coupling

Fix \(a>0\). Put an independent uniform sign \(\sigma_i(x)\) at each site for each of the four coordinate directions. On a positive bond in direction \(i\) the two signs compared are \(\sigma_i(x)\) and \(\sigma_i(x+i)\). Use the following bond prices \(J_\ell\).

* In family A, a match costs zero and a mismatch costs \(1/a\).
* In family B, sample an independent uniform \(v_\ell\) on \([0,1]\). A match costs \(v_\ell/a\) and a mismatch costs \(1/a\).

Also put an independent variable \(y_p\) on every face with reference density \(\alpha y^{\alpha-1}\) on \(0<y<1\). Choose \(\alpha=3/4\) in A and \(\alpha=1/12\) in B. Use the total action
\[
 S=\sum_p y_p+\sum_\ell J_\ell
   =\sum_p\left(y_p+\tfrac16\sum_{\ell\subset\partial p} J_\ell\right).
\]
All periods are at least two and the four-dimensional lattice has six incident faces per bond. The face prices are bounded by \(1+2/(3a)\). The reference law and the price prescription have the full coordinate permutation symmetry with simultaneous permutation of species. The deformation is only the usual factor \(e^{-tS}\) for \(t\ge0\). The \(y_p\) tune the bulk normalization and have no effect on a cover ratio.

After integrating the independent auxiliary variables the sign models are independent chains, one species along each direction. Put \(z=t/a\). The single-chain transfer with the sign probability absorbed into the matrix, its eigenvalue ratio, and its off-diagonal relative weight are
\[
  T=\frac d2\begin{pmatrix}1&q\\q&1\end{pmatrix},\qquad
  \eta=\frac{1-q}{1+q},\qquad
  (d,q)=
  \begin{cases}
     (1,e^{-z})&\text{in A},\\
     ((1-e^{-z})/z,\ z/(e^z-1))&\text{in B}.
  \end{cases}                                                       \tag{1}
\]
Use continuity at zero. Both \(q\)'s lie in \((0,1]\), hence the transfers are positive semidefinite and have strictly positive entries. For an arbitrary choice of time axis, the species parallel to it gives the tensor power of this matrix over the spatial sites. The other species give a rank-one kernel from the square roots of the single-slice weights. Scalar factors per slice account for the face variables. This also proves the assertion on the other axes, and rank one at zero coupling. The pressure per site on the infinite lattice is the sum of six log face integrals and four log top eigenvalues, by taking all periods to infinity. These functions are analytic at every finite \(t\ge0\) since \(0\le\eta<1\) and the top eigenvalue is positive.

### 2. Matching the bulk tests

Let \(W\) count sites. Uniformly in the side lengths,
\[
 \frac{t}{W}\mathbb E S\longrightarrow\frac92,\qquad
 \frac{t^2}{W}\operatorname{Var}S\longrightarrow\frac92
          \qquad(t\to\infty).                                        \tag{2}
\]
For a face variable, \(t y_p\) has density proportional to \(u^{\alpha-1}e^{-u}\) on \((0,t)\), so its mean and variance tend to \(\alpha\) by the gamma integrals. For a chain of length \(n\) the log partition equals
\[
             n\log(d/2)+n\log(1+q)+\log(1+\eta^n).
\]
Mean bond action per site and variance of the sum per site come from the negative first and positive second \(t\)-derivative divided by \(n\). In the first term \(\log d\) contributes zero in A, and \(1,1\) in B after the indicated scalings, since \(\log d=-\log z+\log(1-e^{-z})\). The last two terms have per-site first and second derivatives \(O_a(q)\) for \(z\) large. Indeed the first two derivatives of \(q,\eta\) are \(O_a(q)\), \(\eta\ge1/2\) eventually and \(\eta^n\le e^{-2nq}\). The quadratic terms cost at most \(C_a n q^2 e^{-2nq}\le C_a' q\) per site. Thus the total limits are \(6(3/4)\) and \(6(1/12)+4\), respectively, with exponentially small errors up to fixed powers of \(t\).

For even short time \(b\), take the cut data to be all signs at times \(0,b/2\). The projected variance \(\operatorname{Var}(\mathbb E[S\mid\text{cut data}])\) divided by \(W/t^2\) tends to zero for both families, even **before** a parameter average. To verify it, condition first on every sign. The face variables are independent of these. In A the conditional mean bond action is the mismatch count times \(1/a\). In B, if the mean matched price is \(m_t\), the conditional mean is
\(4Wm_t+(1/a-m_t)\,\#\{\text{mismatches}\}\).
The count has variance \(O(Wq)\) for both. For each chain this follows by applying \((q\partial_q)^2\) to \(n\log(1+q)+\log(1+\eta^n)\) with the other factors held constant, using the same bounds as in (2). Projecting further to the two cuts only reduces variance.

### 3. Full cost and the powers of the mesh

Take spatial sides \(2b\) and double time from \(b\) to \(2b\). The transverse chain factors and all scalar factors cancel. With \(N=(2b)^3,\ r=\eta^b\),
\[
       K_b(t)=N k(r),\qquad k(r)=2\log(1+r)-\log(1+r^2).             \tag{3}
\]
In particular \(k\) increases from zero to \(\log2\), \(k(r)\sim2r\) at zero and \(k(r)\ge r/2\) on \([0,1]\). The latter follows from \(k=\log(1+2r/(1+r^2))\ge\log(1+r)\). The spatial multiplicity is the same for both models.

At \(t=a\log M\), \(q_A=1/M,\ q_B=\log M/(M-1)\). Use \(-\log\eta=2q+O(q^3)\). In A at \(b=LM\) for fixed positive integer \(L\), \(r\to e^{-2L}\), hence \(K_b\to\infty\). In B, \(r=M^{-2L}(1+o(1))\), giving
\[
                        K_{LM}\sim16L^3 M^{3-2L}.                    \tag{4}
\]
Thus B passes the six-percent cost cap for each \(L\ge2\). This comparison uses the same native endpoint \(a\log M\) throughout.

There is an additive refinement of the first successful width. For fixed \(0<x\le1/17\) let \(b_x\) be the first integer \(b\ge512\) with \(K_b(t)\le x\). The six-percent choice is \(x=\log(53/50)<1/17\). As \(q\to0\) put \(u=\log(1/q)\). Both families obey
\[
          q b_x=\tfrac32(u+\log u)+\tfrac12\log(54/x)+o(1).          \tag{5}
\]
Indeed at \(qb=(3/2)(u+\log u)+c+o(1)\) one has \(b q^3=o(1)\) and \(K_b\to54e^{-2c}\). For \(512\le b\le1/q\) one has \(r\ge e^{-3}\) for small \(q\). For \(1/q\le b\le3/q\) one has \(r\ge e^{-9}\) and \(N\to\infty\) uniformly there. Both ranges fail the cap. Beyond \(3/q\) the continuous interpolation of (3) is strictly decreasing. In fact \(r\le e^{-6}\) and
\(r k'(r)/k(r)\ge(1-r)/((1+r)(1+r^2))>1/2\),
using \(k\le2r\). Thus the derivative with respect to \(\log b\) of \(\log K_b\) is \(3+b\log\eta\; r k'/k<0\). Bracket the crossing by \(c=\tfrac12\log(54/x)\pm\delta\) and round, then let \(\delta\downarrow0\). This proves (5), also with even widths. It gives \(b_x\sim(3/2)M\log M\) in A and \(b_x\sim(3/2)M\) in B. For A the finer location includes \(+(3/2)M\log\log M\).

### 4. A rate at the edge of the sufficient inequality

With spatial size fixed the positive normalized levels are \(\eta^j\) for \(0\le j\le N\), with multiplicity \(\binom Nj\). Their nonconstant relative scores and rates from YM-R163 (1) are
\[
 U_j=\frac{j\eta^{j-1}\eta'}{1-\eta^j}
            \le\frac{\eta'}{1-\eta}\le\frac1a,\qquad
 h_j=\frac{\eta'}{\eta(-\log\eta)},\qquad j>0,\ t>0.                  \tag{6}
\]
To see the last upper bound, \(\eta'/(1-\eta)=-(\log q)'/(1+q)\) and \(0<-(\log q)'\le1/a\). In B this uses \(1/(e^z-1)<1/z\) and \(z>1-e^{-z}\). The first inequality uses \(1+\eta+\cdots+\eta^{j-1}\ge j\eta^{j-1}\). The diagonal derivative here agrees with differentiating the power even in a repeated level. For example the common transverse rank-one projection has zero diagonal derivative on its range, and the two time-chain eigenvectors are constant.

Every excited \(h_j\) is equal. For \(-\log\eta=2\operatorname{arctanh}q\), its logarithmic decay rate is
\[
 \mathcal H=h_j=-(\log q)'\frac{q}{(1-q^2)\operatorname{arctanh}q}
       =
       \begin{cases}
        a^{-1}(1+O(e^{-2z}))&\text{in A},\\
        a^{-1}(1-1/z+O(e^{-z}+z^2e^{-2z}))&\text{in B}.
       \end{cases}
\]
The formula for the weighted rate holds where (4) of YM-R163 is defined. In A, \(a\mathcal H>1\) for \(t>0\), by integrating \(1/(1-r^2)\) from zero to \(q\). The linear log-width path has \(s\tau'=a\) and thus fails (5) of YM-R163 wherever the band is entered. In B the difference from this leading rate is only of order \(1/t\), and yet (4) has the opposite fixed-width decision.

At fixed active cost \(K_b=x\in(0,1/17]\) and \(b\to\infty\), one has \(N r\to x/2\). Differentiating (3) with \(b\) fixed gives
\[
 \frac{K_b'}{K_b}
   =\frac{r k'(r)}{k(r)}\,\frac{b\eta'}{\eta}\sim\frac3a\log b
\]
in both families. Indeed \(t\to\infty\) along such a sequence, since bounded coupling would give a uniformly exponentially small \(r\) and vanishing cost. Thus \(h_j\to1/a\), and \(b(-\log\eta)=-\log r=3\log b+O(1)\). Thus a uniform bound on \(U_j\), even together with a common leading rate for \(h_j\), does not give a bounded total response there.

For a concrete test take the linear schedule \(\tau(s)=a\log(s/L)\) of YM-R163 with \(L\ge512\) and \(x=1/50\). On \(m<s<m+1\) the transverse multiplicity is \(N=(2m+2)^3\). The ordinary endpoint formula (3) still holds with this \(N\) and with spectral time \(s\) in place of \(b\). A spatial jump multiplies the cost by \((1+1/m)^3\). In B,
\[
   2s q=2L z/(1-e^{-z})\ge 2L\max(1,z),\qquad z=\log(s/L).
\]
Using \(K\le2N e^{-2s q}\), the whole path lies below
\(2(2eL+2)^3 e^{-2L}<x\) by splitting at \(z=1\). Hence the thin-band condition holds vacuously. In A the endpoint eventually exceeds \(x\). By the same single-jump bound and continuity within each interval, the path spends an open interval in the band before it can exit upwards. There (6) of this note gives \(a\mathcal H>1\), so the test fails. This comparison is at one fixed cap. The test in YM-R163 distinguishes these paths and is stronger than retaining only the leading rates. The zero-coupling endpoint uses the transfer itself and no spectral rate.

### 5. The signed projection is almost sharp on the band

For an additional check use even \(b\) and the two sign cuts. Denote the two-slice law by \(p\) and its normalized amplitude by \(A\), with \(p=A^2\) pointwise and \(\operatorname{Tr} A^4=e^{-K_b}\). In the temporal species each opposite pair of signs \(u,v\) has law \((1+cuv)/4\) with
\[
     c=\frac{2\sqrt r}{1+r},\qquad
     c_2=\frac{\sqrt r+r^{3/2}}{1+r^2}.
\]
The law sampled a distance \(b/2\) apart on the doubled period instead has parameter \(c_2\). Indeed the half-step product is the product of the kernels at powers \(b/2,b/2\) in the first case and \(b/2,3b/2\) in the second. Diagonalizing (1) gives these formulas. The transverse species remain independent between slices with the same marginals in both cases. The one-slice correction \(k\) in YM-R160b section 1 therefore vanishes. This use of \(k\) for a marginal difference is distinct from the scalar function in (3).

Under \(p\) the \(N\) products \(W_i=u_i v_i\) are independent with mean \(c\). With zero trial transport, the two endpoint projections of YM-R160b give
\[
  L=L_0=\prod_{i=1}^N\frac{1+c_2 W_i}{1+cW_i}-1,\quad
  R=\frac{c'}{1-c^2}\sum_{i=1}^N(W_i-c).
\]
For \(L\), divide the doubled two-end density \(A(x,y)(A^3)(x,y)/\operatorname{Tr}A^4\) by \(p\) and subtract one. For \(R\), the temporal score already vanishes in conditional mean at each end, and the transverse score is entirely additive. Direct multiplication gives for \(z_*=(c_2-c)^2/(1-c^2)\),
\[
 \mathbb E_p L^2=(1+z_*)^N-1,\quad
 \mathbb E_p R^2=\frac{N(c')^2}{1-c^2},\quad
 \mathbb E_p LR=\frac{Nc'(c_2-c)}{1-c^2}.
\]
The last line times \(-2\) agrees with the direct derivative of (3). Since \(z_*=r(1-r)^2/(1+r^2)^2\), at fixed \(K_b=x\) along these widths
\[
 \operatorname{Corr}_p(L,R)^2=\frac{N z_*}{(1+z_*)^N-1}
                 \ \longrightarrow\ \frac{x/2}{e^{x/2}-1}.            \tag{7}
\]
The limiting ratio exceeds \(0.994\) for \(0<x\le e^{-1}/16.99\), the smaller interval suggested by the calibrated scale. This numerical lower bound is restricted to that interval. Indeed \(u=x/2<0.011\) and \((e^u-1)/u\le1+u/[2(1-u)]\) by the series. Moreover \(1+L\) has bounded moments of each fixed positive integer order along such a sequence. Each independent factor is \(1+O(\sqrt r)\), has expectation one and thus has that integer moment \(1+O_j(r)\) by the binomial expansion. Use bounded \(N r\). Rare unbounded second moments of the likelihood ratio cannot explain the loss here.

## Not done / not checked

GAP: the actions have independent species and deliberately chosen auxiliary prices. The heat coefficient is a control on the logical inference. There is no claim of the same field content, ultraviolet law, geometry of link gauge orbits or continuum theory as four-dimensional Yang–Mills. The example refutes using the listed generic hypotheses alone. It does not refute the Wilson estimate in YM-R163.

## Resume here

An upper argument needs to distinguish an \(e^{-t/a}\) excitation scale from \(t e^{-t/a}\) when the transverse multiplicity grows like a power of the width. Compare the number of states at a given energy against their signed changes, and keep subleading terms in any proposed running law.
