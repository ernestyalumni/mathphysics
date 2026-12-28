# YM-SEED30b. A spatial filter for the alternating Wilson test

## Result

On each selected skin, apply a positive inverse to the gradient in SEED30. Its coefficients use only that skin. The operator charges the positive part of each tangential plaquette Hessian separately. The price of differentiating the inverse is bounded independently of the size of the skin. This gives the finite test (6), whose spatial input is a fraction of the actual endpoint force energy in a low spectral band. High frequencies can have a large mean energy cost and still pass that test.

For example, at growing \(\beta\), it suffices for nine tenths of the squared endpoint response to be at spectral values at most \(1/2\), with the gradient lower bound and Hessian upper bound in (8). These are sufficient conditions on the actual posterior. We also give a finite bound on the predictor Hessian in terms of just the endpoints. None of the required large-distance inequalities has been established for the issued family.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED28–30 and their inputs. A same-family collaborator contributed the endpoint Hessian calculation. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED28-bochner SEED29-parallel SEED30-alternating
do
    git show 5777e0eb2:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A matrix on a single skin

Use exactly the Wilson law, initial history, noisy observations and complete skins of SEED30, through \(R_{D-1}\). Fix one i. All derivatives are restricted to the tangential core of \(R_i\). Write \(F=F_i,\ A=A_i=[|\nabla_i F|^2],\ H_*=H_i=[|\nabla_i^2 F|^2]\). A is a gradient energy, with both data pins \(B_Y,C(Y)\) retained. Write \(N=N_i\) for the change in the posterior mean of the raw core force from \((R_i,\bar Y)\) to \((R_i,\bar Y,Z_T)\), or to \((R_i,Y)\) at infinity.

For each parallel face p touching the core let \(L_p\) be the symmetric matrix of the Hessian of \(1-\operatorname{Re}U_p\) on just its core entries. Embed by zero elsewhere. Use the positive spectral part on that face and define
\[
        B=\sum_p (L_p)_+,\qquad M=(4I+B)^{-1},\qquad
        v_i=M\nabla_i F                                               \tag{1}
\]
row by row, viewing each gradient as a column. The constant 4 comes from the normal faces in SEED30 (4). The matrix B is a spatial operator distinct from the scalar divergence cost of that equation. A face with velocities \(w_e\) has absolute second derivative at most \((\sum_{e\in p}|w_e|)^2\), by the product geodesic formula. Thus \(\|L_p\|\le4\) and each core edge is in four parallel faces. It follows that
\[
        L_i=\sum_p L_p\preceq B,\qquad
        0\preceq B\preceq16I,\qquad I/20\preceq M\preceq I/4 .
\]
These bounds include mixed faces with velocities zero on the other entries. On a flat face \(L_p\) is the squared covariant curl matrix by SEED28 (5). In general the definition (1) includes the actual holonomy. Gauge changes act by isometric conjugation on the matrices. No eigenbasis has to be chosen smoothly.

### 2. The derivative price

Use an orthonormal frame of the three tail generators on each active positive link. A derivative index a specifies both a link and a generator. In these coordinates the ordinary derivative of each entry of \(L_p\) has absolute value at most one along a unit coordinate path. Indeed take two derivatives along a product geodesic with fixed tail generators. For distinct links the mixed coefficient differentiates each indicated group factor once. For the same link the bilinear coefficient uses the inner product of the two increments, since the squared imaginary quaternion equals minus its squared norm. An inverse link has the increments on the other side. In all cases each original group factor occurs exactly once in each matrix entry up to insertions of fixed unit increments or a scalar of magnitude at most one. Varying one original factor at unit speed proves the entry bound. There are at most twelve rows, so the ordinary derivative has Hilbert–Schmidt norm at most twelve.

The positive part is the nearest point projection onto the positive cone in the Hilbert space of symmetric matrices with this norm. Diagonalization gives the projection and the two minimizing variational inequalities give nonexpansiveness. Thus the ordinary derivative of \((L_p)_+\) has Hilbert–Schmidt norm at most twelve almost everywhere. For the covariant derivative add the commutator with the frame connection. In the invariant frame its norm as a connection matrix in any such direction is at most one, since the Levi-Civita connection is half the signed Lie bracket and quaternion commutators have norm at most twice the product of the lengths. The commutator has operator norm at most eight. Consequently
\[
       \| \nabla_a (L_p)_+ \|_{\rm op}\le20
\]
on the face in almost every configuration, and the derivative vanishes if the differentiating link lies outside it. Here and below matrices are extended by zero on other links before summing. The Lipschitz fields may be used in SEED30 (2)–(4) by smooth approximation in the first-order square norm. For instance, mollify the finite matrix entries in charts with a partition of unity, with uniformly bounded first derivatives at fixed lattice. Pass with the square-integrable prediction derivatives of SEED28 §2. The Wilson conditional weights are absolutely continuous in the active links.

At most four faces read a given derivative link, each face has at most twelve derivative indices, and a velocity entry belongs to four faces. Thus, writing \(w_p\) for the restriction to a face,
\[
 \sum_a |(\nabla_a B)w|^2
 \le4\cdot12\cdot20^2\sum_p |w_p|^2
 \le4\cdot12\cdot20^2\cdot4\,|w|^2 .
\]
By \(\nabla_a M=-M(\nabla_a B)M\), the resulting bound is
\[
            \sum_a |(\nabla_a M)w|^2\le4800\,|Mw|^2.               \tag{2}
\]
The constants are coarse. The absence of a factor counting all links is useful when \(i\) and the facet side grow together.

### 3. The finite spectral test

For this i the pairing and square norm are
\[
 C_i=[\langle\nabla_i F,M\nabla_i F\rangle]
       =\tfrac12 E\langle N,MN\rangle,\qquad
 E_i=[|v_i|^2]=\tfrac12 E|MN|^2\le C_i/4.                           \tag{3}
\]
The endpoint equalities use SEED29 (1) at the initial history \((R_i,\bar Y)\). The signed action contribution in SEED30 (4) is bounded above by \(\beta C_i\) because \(M(4I+L_i)M\preceq M\). Applying (2) to the derivative of (1) and using the triangle inequality in square norm gives the following upper bound on the scalar cost there,
\[
    B_i^{\rm up}=\beta C_i+2E_i+
           \left(\sqrt{4800 E_i}+\tfrac14\sqrt{H_i}\right)^2 .       \tag{4}
\]
For a positive A put
\[
 \zeta_i=\frac{4 C_i}{A_i}
    =\frac{E\langle N,4(4I+B)^{-1}N\rangle}{E|N|^2},\qquad
 x_i=\frac{H_i}{\beta A_i}.
\]
The spectral measure here weights the actual vector in its own realized matrix. In particular, at \(0\le\lambda\le16\) set
\[
       p_i(\lambda)=\frac{E|\mathbf1_{[0,\lambda]}(B)N|^2}{E|N|^2}.
\]
Then
\[
        1\ge\zeta_i\ge
          \frac4{4+\lambda}p_i(\lambda)+\frac{1-p_i(\lambda)}5.     \tag{5}
\]
As a comparison, Jensen on the same measure gives
\(\zeta_i\ge4/(4+E\langle N,BN\rangle/E|N|^2)\).
At fixed retained fraction, (5) can be sharper if the complementary modes have large eigenvalues.

With \(b_i=w_i+w_{i-1}\) from SEED30 (7) and zero summand if \(A_i=0\), a valid lower bound for the weighted total loss is
\[
 \boxed{\displaystyle
  \mathcal J_{\rm filt}
    =\sum_{i=H}^{D-1} b_i^2\frac{A_i}{\beta}
        \frac{(\zeta_i/4)^2}
        {\zeta_i/4+\zeta_i/(8\beta)+
                \big(\sqrt{300\zeta_i/\beta}+\sqrt{x_i}/4\big)^2}.} \tag{6}
\]
In fact \(E_i\le\zeta_i A_i/16\), so (6) follows from (4) and SEED30 (8). With \(\mathcal R=\sum_{j=H}^{D-2}w_j^2(1-(j/(j+1))^3) W_j\), the sufficient budget is
\[
                       (\mathcal R-\mathcal J_{\rm filt})_+=o(1).   \tag{7}
\]
The fraction in (6) increases in \(\zeta_i\) and decreases in \(x_i\), by dividing numerator and denominator by \(\zeta_i^2\). For example suppose throughout the interior \(H<i\le D-2\) with \(W_i>0\),
\[
            A_i/\beta\ge4 W_i/i,\qquad
            p_i(1/2)\ge9/10,\qquad x_i\le1/4.                      \tag{8}
\]
Then \(\zeta_i\ge41/50\) by (5). The worst limiting fraction at growing \(\beta\) with these bounds is at least
\[
                   \frac{(41/200)^2}{41/200+1/64}>\frac{3}{16}.
\]
Therefore for sufficiently large \(\beta\), the contribution before \(b_i^2\) in (6) pays \(3W_i/(4i)\). SEED30 (11) and the same starting conditions give (7). This comparison uses only an eventual bound. The derivative constant in (2) may require a very large coupling to exploit this particular margin.

In the linear open Gaussian tile of SEED29 §6 the spatial matrix is the core restriction of \(d_1^*d_1\). Consequently \(1-p_i(1/2)\) is at most twice the mean squared curl divided by the restricted energy. It is \(O_b(i^{-2})\) in the comparison range there. The predictor Hessian vanishes and the gradient ratio in units \(W_i/i\) tends to four. This is a check of the spectral window and limiting fraction. It does not imply the first inequality of (8) without a lower error sign. A small two-sided error there is harmless in the comparison because of the strict final margin.

### 4. A Hessian bound using just the endpoints

Use the observation coupling \(O_t=tU+W_t^0\) with independent standard Brownian motion \(W^0\). Take the filtration \(\mathcal E_t=(R_i,\bar Y,O_{[0,t]})\), the posterior mean \(m_t=E[U\mid\mathcal E_t]\), its core derivative \(J_t=\nabla_i m_t\) mapping from the core tangent space to the output, and innovation \(dI_t=dO_t-m_t\,dt\). Write
\[
   \ell_t=\log \frac{p(R_i\mid\bar Y,O_{[0,t]})}{p(R_i\mid\bar Y)},\qquad
   N_t=\nabla_i\ell_t,\qquad
   L_t^0=\nabla_i^2\ell_t,\qquad
   Q_t=\int_0^t J_v^*J_v\,dv .
\]
Here p denotes density against product Haar. The derivatives act on the argument \(R_i\) with observations fixed. The matrix \(L_t^0\) is a log density Hessian, distinct from the spatial action in (1). The terminal score \(N_T=N\) is the vector of (3).

The likelihood of the observed path at a fixed value of \(R_i\) relative to independent Brownian motion is the conditional integral of \(\exp(U\cdot O_t-t|U|^2/2)\) given \(R_i,\bar Y\). By Itô its log differential is \(m_t\cdot dO_t-|m_t|^2dt/2\). The marginal log likelihood subtracted in \(\ell_t\) has zero derivative in the argument. Differentiate at fixed path, then evaluate at the actual \(R_i\). The derivatives can also be obtained by the quotient rule applied to these same integrals in normal coordinates. Smoothness follows at each fixed lattice by differentiating only Wilson weights. Thus
\[
    dN_t=J_t^*dI_t,\qquad
    dL_t^0=\sum_r \nabla_i^2 m_{t,r}\,dI_{t,r}-dQ_t,\qquad
                   2H_i=E\|L_T^0+Q_T\|_{\rm HS}^2.                \tag{9}
\]
For the last equality use the square isometry, \(\nabla_i^2 m_t=\sigma\nabla_i^2 F_i\), and the bracket convention. The drift has a minus sign because the second derivative of the squared mean contributes the product of its first derivatives. At infinity use the bounded posterior score and Hessian at fixed volume, their limits by conditional convergence of raw force moments and derivatives, and \(E(\operatorname{tr} Q_T)^2\le4E|N_T|^4\) from the stopped product argument of SEED29 §3.

Set \(M_t^0=N_tN_t^*-Q_t\), a matrix martingale starting at zero. Its squared terminal norm has expectation
\[
  E\int_0^T\big(2|N_t|^2\operatorname{tr} dQ_t
                         +2 N_t^*dQ_t N_t\big)\le E|N_T|^4
\]
because Itô for \(|N_t|^4\) has the same first term and coefficient four in the second. Taking the triangle inequality in (9) gives a bound with no observation integral,
\[
 \boxed{\displaystyle
        \sqrt{2H_i}\le
        \|L_T^0+NN^*\|_{L^2({\rm HS})}+\|N\|_{L^4}^2 .}           \tag{10}
\]
Every term on the right is determined by the terminal and initial posterior. In particular
\(\nabla_i^2\log p\) is the posterior average of the derivative of the raw force plus its posterior covariance at the respective reading. Formula (10) can pay a large fourth moment of the **whole** selected vector. No uniform control of that moment is presumed.

### 5. Retaining the cancellation for an almost linear score

Here is a second endpoint comparison for \(0<T<\infty\). It gives zero Hessian cost on an affine Gaussian location experiment with fixed covariance. Work conditionally at \(\mathcal E_0\) and center the signal by subtracting its initial mean and the path by the corresponding linear drift. Use \(U,O_t,m_t\) for centered quantities in this paragraph and below. The actual innovation and the already defined \(J_t,Q_t,L_t^0,N_t\) are unchanged. No derivatives of the centering or of the following comparison matrices are taken.

Write \(\Sigma=E[UU^*\mid\mathcal E_0]\), let B here denote any initial-history linear map from the output to the core tangent space, and set
\[
 \Gamma_t=(I+T\Sigma)(I+t\Sigma)^{-1},\quad
 K_t=B\Gamma_t/\sqrt T,\quad G_*=B(I+T\Sigma)B^*,\quad
 \widehat m_t=\Sigma(I+t\Sigma)^{-1}O_t,\quad s_t=m_t-\widehat m_t .
\]
The identities
\[
 \int_0^T K_tK_t^*\,dt=G_*,\qquad
 \int_0^T K_t(dO_t-\widehat m_t\,dt)=B O_T/\sqrt T
\]
follow by diagonalization including zero eigenvalues and by differentiating \(K_t O_t\), respectively. From \(E[O_T\mid\mathcal E_t]=O_t+(T-t)m_t\) it follows that \(s_t=\Gamma_t E[s_T\mid\mathcal E_t]\). Let all norms in the next two displays be conditional on \(\mathcal E_0\). Define
\[
    d=\|N-B O_T/\sqrt T\|_4+
                   T^{-1/2}\int_0^T\|B\Gamma_t^2 s_T\|_4\,dt .
\]
This is a deterministic integral of conditional endpoint norms. Since \(N=\int J_t^*dI_t\), conditional Jensen and Minkowski give
\(\|\int (J_t^*-K_t)dI_t\|_4\le d\).
The stopped product estimate gives
\(\|\int\|J_t^*-K_t\|_{\rm HS}^2dt\|_2\le2d^2\).
For this last application one may stop also on the martingale norm. The stopped fourth moment is at most the terminal one by conditional Jensen since the martingale is square integrable. Factor the cross products through the Hilbert space of time-dependent output vectors. The map with kernel \(K_t\) has operator norm \(\sqrt{\|G_*\|_{\rm op}}\) and the difference kernel has Hilbert–Schmidt norm squared \(\int\|J_t^*-K_t\|_{\rm HS}^2dt\). Expanding \(Q_T-G_*\) gives
\[
 \|L_T^0+Q_T\|_{L^2({\rm HS})}
 \le \|L_T^0+G_*\|_{L^2({\rm HS})}
                   +2\sqrt{2\|G_*\|_{\rm op}}\,d+2d^2.              \tag{11}
\]
Square the right side and take its expectation over the initial history to bound \(2H_i\) via (9). In a Gaussian location experiment with mean affine in Euclidean base coordinates and constant covariance, \(s_T=0\). The score is linear in \(O_T\) and the log Hessian is minus the score covariance. Choosing B to represent that linear score gives \(d=0,\ L_T^0=-G_*\). For Wilson data this cancellation requires estimates on the indicated endpoint residuals. No nonsingular density assumption on the raw U occurs in (11).

### 6. A test using five steps on a skin

A polynomial of degree five suffices to replace the spectral fraction by a spatial moment with a known error. Set
\[
   r(x)=T_3(1-x/8)/9,\qquad
   P_5(x)=\frac{4(1-r(x)^2)}{4+x},\qquad T_3(t)=4t^3-3t .
\]
The numerator vanishes at \(-4\) since \(T_3(3/2)=9\). For \(0\le x\le16\) one has \(|r(x)|\le1/9\) by the triple-angle identity. Consequently
\[
 \frac{80}{81}\zeta_i\le
       z_i=\frac{E\langle N,P_5(B)N\rangle}{E|N|^2}
                         \le\zeta_i.                               \tag{12}
\]
In particular \(z_i\ge328/405\) can replace the spectral condition in (8). Indeed (8) itself implies that lower bound by (5) and (12), and
\((82/405)^2>(3/16)(82/405+1/64)\)
still gives a strict margin. Only the **comparison of the pairing** uses the polynomial. The trial remains (1), whose derivative was paid in (2). Each matrix factor B connects core links on a single common face. The moment uses at most five such moves, with the other links of each face read on the same skin.

One exact representation avoids evaluating the conditional means explicitly. Take the original core force K. Given the original experiment draw \(K'\) independently from its conditional law at \((R_i,\bar Y,Z_T)\) and \(K''\) independently from its conditional law at just \((R_i,\bar Y)\). At infinity use Y for the final observation. For \(P=P_5(B)\) or \(P=I\),
\[
       E\langle N,PN\rangle=E\langle K,P(K'-K'')\rangle .           \tag{13}
\]
In fact at the terminal history the right side pairs the terminal mean with P times the difference of means. Its initial-mean component vanishes on conditioning down once more. Both P and its spatial coefficients are held fixed under both redraws. Thus the local support of the matrix polynomial does not shorten the conditional sampling domain. The numerator and denominator in (12) are separate expectations. No relative sampling precision follows from (13).

## Not done / not checked

**GAP:** No bound here controls the spectral fraction, gradient energy or Hessian ratio at the running coupling. In particular, dimension-independent coefficients in (2) or (10) do not bound the growing-dimensional expectations on their right. Use SEED30 (10) with the original starting and terminal errors. At fixed physical width \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take the issued cutoff first at fixed outer index and then the same outer returns. Only the middle term of SEED16 (15) is being tested. The separate Poisson route still has the incoming cost from SEED27. There is no claim about a continuum gap.

## Resume here

Seek a bound for the actual signed, conditional products in (13) before normalizing. Compare the two redraws in the same core direction and keep both conditional laws. For the Hessian, (9) shows why estimating a raw fourth moment can lose a cancellation that is exact in a linear model.
