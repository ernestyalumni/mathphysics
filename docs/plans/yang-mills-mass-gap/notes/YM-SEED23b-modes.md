# YM-SEED23b. Finite harmonic tests for the signed Wilson response

## Result

In SEED23 the signed responses on opposite sides of the slab still need to be estimated. At a fixed pair of actual prefixes there is a finite-dimensional test of the exact directional prediction, with a uniform two-sided error. This uses harmonics of just the single fresh output link. There is also a two-output test of the exchange upper bound itself. The tests use the original force direction. They allow a force concentrated on arbitrarily rare input histories.

For either test the omitted squared norm can be made at most \(\epsilon\) times the incoming square by taking degree \(O((1+\beta)\log(2/\epsilon))\) in each output with the true marginal density in the tests. A version using ordinary polynomial moments and their Gram matrix costs degree \(O((1+\beta)(1+\beta+\log(1/\epsilon)))\). Both versions pay the sum over surface links and the incoming cost in (13)–(15). This reduces the directional criterion to a bound on retained signed moments. Their conditioning still includes the two growing prefixes.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19–23. A same-family collaborator suggested the three quaternion circles for analytic bounds on single-link mixtures. Here the functions being approximated are conditional predictions of the actual force or of a binary assignment. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED19-field SEED20b-swaps SEED22-information SEED23-coincidence
do
    git show cd28bcdeb:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The price of using the exchange statistic

Assume \(d\ge2\) for (2) and (9), so there is room for at least one intermediate separator. At \(d=1\) the two finite tests (10) and (11) still apply using (7) directly. Use the full raw lists \(J=(u_j)_{j=1}^m,\ S=(z_e)_{e=1}^n\), the actual \(C_0=(R,u_{<j},z_{<e})\), and \(\mathcal C=(\mathcal D,C_0)\) of SEED22 §1. All previous observations, rounded labels, the field \(v_0\), and the bracket \([f]=\tfrac12\int E[\sigma^2 f]dt\) are unchanged. Let \(A=A(u)\) be the actual centered force increment of SEED23 §7 at \(u=u_j\). Write
\[
 z=z_e,\qquad T(z)=E[A\mid\mathcal C,z],\qquad
 a=E[|A|^2\mid\mathcal C],\qquad a_{je}=[a].
\]
T here denotes a prediction. Each crossing uses two independent endpoint pairs \((u,z),(u',z')\) given \(\mathcal C\). Write \(\theta\) for their signed exchange contrast of SEED20b (9) and \(\delta A=A(u)-A(u')\), \(\delta T=T(z)-T(z')\). There are two choices for the squared entry in SEED20b (3),
\[
 r_{\rm dir}^2=\frac{[|T|^2]}{a_{je}},\qquad
 r_{\rm ex}^2=\frac{[\theta^2|\delta A|^2]}{2a_{je}},\qquad
 r_{\rm ex}^2-r_{\rm dir}^2
       =\frac{[|\theta\delta A-\delta T|^2]}{2a_{je}}.             \tag{1}
\]
They are zero for zero \(a_{je}\). The last equality follows from
\([\,\theta\delta A\cdot\delta T\,]=[|\delta T|^2]=2[|T|^2]\), by swapping the two outputs in the pair integral. Thus there is a further nonnegative loss after the projection loss \(L_{je}\) of SEED22. In particular, for an active entry, height \(K\ge1\) and force excess \(E_{je}(K)\) of SEED22 (12),
\[
 r_{\rm dir}^2\le K(D_{je}-L_{je})+E_{je}(K)
                     -[|\theta\delta A-\delta T|^2]/(2a_{je}).      \tag{2}
\]
The two harmonic constructions below can instead carry the full weight without clipping.

### 2. A one- or two-output prediction estimate

Consider a probability space bearing a real vector B with \(E|B|^2=b<\infty\) and an output of k unit quaternions \(x=(x_1,\ldots,x_k)\). Conditional on the latent variables including B the output density against product probability Haar is
\[
   q(x)=\prod_{i=1}^k\frac{\exp(h_i\cdot x_i)}{Z(|h_i|)},\qquad
       |h_i|\le6\beta,\qquad Z(t)=\int_{S^3} e^{t x_1^{\rm real}}dx_1 .
\]
Here k is one or two, \(h_i\) are latent real four-vectors, and \(x_1^{\rm real}\) denotes the scalar component. All mixing uses the normalized conditional densities. Put
\[
       p=E q,\quad N=E[Bq],\quad t=N/p,\quad f=N/\sqrt p .
\]
Thus \(\|t\|_{L^2(p)}^2=\|f\|_{L^2(dx)}^2\le b\). Let \(\Pi_n\) be Haar orthogonal projection on degrees \(0,\ldots,n\) of real spherical harmonics in **each** coordinate. This subspace has dimension \(d_n^k\), with \(d_n=\sum_{\ell=0}^n(\ell+1)^2\). We reuse n locally for the degree. Define
\[
 \begin{split}
 y&=(1+12\beta)^{-1},\qquad
 \alpha_n=2y\sqrt{(n+1)(n+3)/3},\\
 \varepsilon_{\rm w}(n,k)&=4k/\cosh\alpha_n,\qquad
 \varepsilon_{\rm p}(n,k)= e^{12k\beta}\varepsilon_{\rm w}(n,k).
 \end{split}                                                        \tag{3}
\]
Then
\[
 \boxed{\begin{aligned}
  \|f-\Pi_n f\|_{L^2(dx)}^2&\le b\,\varepsilon_{\rm w}(n,k),\\
  \inf_{P\in{\rm ran}\,\Pi_n}\|t-P\|_{L^2(p)}^2
                            &\le b\,\varepsilon_{\rm p}(n,k).
 \end{aligned}}                                                       \tag{4}
\]
Use componentwise polynomials for a vector prediction. Either error factor may be capped at one. The bounds are uniform over all latent laws.

**Complex shifts.** Hold all but one coordinate fixed and left multiply that coordinate by \(\exp(\theta e_j)\), with \(e_j\) one of the three imaginary quaternion units. At a shift by \(iv,\ |v|\le y\), the moving vector is \(x_i(\theta)\cosh v+i e_j x_i(\theta)\sinh v\). For every latent sample the phase of q in absolute value, measured by the imaginary part of its exponent, is at most \(6\beta\sinh y\le3/5\). The modulus is at most \(e^{6\beta(\cosh y-1)}q(x(\theta))\). Indeed \(\sinh y\le (6/5)y,\ \cosh y-1\le y^2\) for \(0\le y\le1\) by the positive series, and \(6\beta y^2\le1/8\). The cosine of the phase is at least \(4/5\). Thus p has positive real part in the strip, its principal square root is analytic, and at the shifted arguments, denoted by a tilde,
\[
 |\widetilde f|^2\le
 \frac{E[|B|^2|\widetilde q|]E|\widetilde q|}{\operatorname{Re}\widetilde p}
       \le \tfrac54 e^{1/8} E[|B|^2 q(x(\theta))].
\]
The first inequality is Cauchy over the latent sample. Also
\(\operatorname{Re}\widetilde p\ge\tfrac45 e^{-1/8}p(x(\theta))\).
All continuations commute with integration by bounded fields and finite second moment. With \(p_{\min}=(e^{-6\beta}/Z(6\beta))^k\) and \(p_{\max}=(e^{6\beta}/Z(6\beta))^k\) the real density lies in this interval by SEED22 §3. Consequently at either boundary of the strip,
\[
   \int|\widetilde f|^2 dx\le 4b,\qquad
   \int|\widetilde t|^2 dx\le4b/p_{\min}.                         \tag{5}
\]
The second estimate uses \((5/4)^2 e^{1/4}<4\).

**Circle frequencies.** For either function g on the product, project onto integer frequencies a under one of these real circle actions. By Fourier expansion on the shifted circle, averaging the two boundary squared norms gives
\(\sum_a\cosh(2ya)\|g_a\|_2^2\).
This follows by shifting the Fourier integral and applying Parseval in the angle, then Haar invariance. The circle action preserves the degree \(\ell\) in the moving coordinate. For the degree-\(\ell\) component \(g^{(\ell)}\), the mean of \(a^2\) with weights the squared frequency norms, averaged over the three axes and divided by \(\|g^{(\ell)}\|_2^2\) when nonzero, equals \(\ell(\ell+2)/3\). Indeed the three generators are an orthonormal tangent frame with divergence zero for the unit sphere, and the negative sum of their squares is the positive spherical Laplacian. Its eigenvalue follows by applying the Euclidean Laplacian to a homogeneous harmonic polynomial in four variables. The dimension \((\ell+1)^2\) follows by subtracting the dimension of homogeneous polynomials of degree \(\ell-2\) from that at \(\ell\).

By convexity of \(x\mapsto\cosh(2y\sqrt x)\) for \(x\ge0\) from its positive series, the mean boundary square is at least
\[
    \sum_\ell \cosh\left(2y\sqrt{\ell(\ell+2)/3}\right)
                                      \|g^{(\ell)}\|_2^2 .          \tag{6}
\]
Sum the resulting tail bound over the k coordinates, whose degree projections commute. Use (5), and for t use the Haar projection as a trial polynomial and \(p_{\max}/p_{\min}=e^{12k\beta}\). This proves (4).

### 3. Coefficients on the actual slab

Return to n output links and use degree r. For the prediction experiment of §2 take a real Haar-orthonormal column Y spanning \({\rm ran}\,\Pi_r\) and define
\[
 \begin{array}{lll}
 \text{density weighted}& W(x)=Y(x)/\sqrt{p(x)},& G=I,\\
 \text{polynomial}& W(x)=Y(x),&G=E[WW^\top].
 \end{array}
 \qquad
 D=E[B W^\top],\qquad M_r=\operatorname{tr}(D G^{-1}D^\top).         \tag{7}
\]
Here W denotes a column of tests, distinct from the force weight of SEED22. Both G are exact Gram matrices under the output law. In the polynomial case \(p_{\min} I\le G\le p_{\max} I\). The entries of G then need moments only through degree \(2r\) per variable. The first version requires the true marginal density at the integrated output. Orthogonal projection in output probability and (4) give
\[
        0\le E|t(x)|^2-M_r\le b\,\varepsilon(r,k),                  \tag{8}
\]
with the corresponding factor from (3). In the first version multiplication by \(\sqrt p\) identifies the test space with the Haar harmonic space.

**Direction.** At each \(\mathcal C\) take \(B=A(u),\ x=z,\ k=1,\ b=a\). Reveal all links other than z as latent data. The score increment is known because it is a function of the prefix, history and u. The law of z given the complement is the six-staple density with \(|h|\le6\beta\). All observed Y links and labels are disjoint from z, including at the raw terminal. The force is evaluated before any terminal projection. Thus (8) applies to \(T(z)\) even for an arbitrary square-integrable such A, with no smoothness of A in u required.

To make the retained sign explicit, condition as in SEED23 on the two full intervening skins \(T_1,T_2\). At that fixed prefix and history put
\[
 D=E\!\left[E[A\mid\mathcal C,T_1]\,
      \left(E[W(z)\mid\mathcal C,T_2]-E[W(z)\mid\mathcal C]\right)^\top
                                             \,\middle|\,\mathcal C\right].
                                                                    \tag{9}
\]
This is exactly (7), by separation and \(E[A\mid\mathcal C]=0\). Thus the finite output tests use signed transfers of the actual single direction and the finite family W. Their means on the intermediate skins still require the true posterior law. Define \(\underline r_{\rm dir}^2=[M_r]/a_{je}\). By (8)
\[
          0\le r_{\rm dir}^2-\underline r_{\rm dir}^2
                                             \le\varepsilon(r,1).  \tag{10}
\]
Use zero for inactive entries. The pointwise error was proportional to a, so its integrated bound also holds at infinite observation time whenever \(a_{je}\) is finite.

**Exchange.** At fixed \(\mathcal C,u,u'\) let \(q,q'\) be the respective conditional output laws. Draw a fair sign B, using \(q\otimes q'\) for \(B=1\) and \(q'\otimes q\) for \(B=-1\) on \(x=(z,z')\). Each output law separately is a mixture of the six-staple densities. Draw the two latent complements independently in the indicated order, so this is §2 with \(k=2,\ b=1\). The output density p is the symmetric mixture and \(t(x)=\theta\). In (7) the moment D is half the difference of the two output expectations of \(W^\top\). One may use only the antisymmetric subspace under \(z\leftrightarrow z'\) since both the Gram inner product and the degree space are invariant under exchange. For instance the polynomial tests are the antisymmetrized products of one-link harmonics. The output average of \(\theta^2\) is the same under either assignment. Thus
\[
 \underline r_{\rm ex}^2=\frac{[|\delta A|^2 M_r]}{2a_{je}},\qquad
          0\le r_{\rm ex}^2-\underline r_{\rm ex}^2
                                             \le\varepsilon(r,2).  \tag{11}
\]
The bracket here includes the true independent conditional u inputs at the given prefix. In particular \([|\delta A|^2]=2a_{je}\). The weighting is exact, including the excess above any chosen clipping threshold.

**Check.** For a single tilted spin with a latent fair sign \(B=\pm1\) and \(h=\lambda B e\) for a fixed unit four-vector e, \(t(x)=\tanh(\lambda e\cdot x)\). The ordinary constant projection is zero. The degree-one polynomial result is
\[
       M_1=\frac{(Z'(\lambda)/Z(\lambda))^2}
                    {Z''(\lambda)/Z(\lambda)} .
\]
Only the component along e contributes by symmetry. As \(\lambda\to0\), \(Z''(0)=1/4\), so both this result and \(E t^2\) have leading term \(\lambda^2/4\). In the two-output experiment comparing the opposite tilts the sign prediction is \(\tanh(\lambda e\cdot (z-z'))\). It has leading squared norm \(\lambda^2/2\), seen in the antisymmetric linear difference. At \(\lambda=0\) both exact and retained costs vanish. This is a normalization control.

### 4. The physical error budget

Use either matrix of nonnegative square roots in (10),(11). Let \(\mathsf R\) denote the exact one and \(\mathsf R_r\) the corresponding retained one. Put
\[
     \delta_r=\sqrt{mn\,\varepsilon(r,k)},\qquad
     Z_r=\min(1,\|\mathsf R_r\|_{2\to2}^2),\qquad
     Z_{\rm exact}=\min(1,\|\mathsf R\|_{2\to2}^2).
\]
The exact entries dominate the retained ones, and the difference has Frobenius norm at most \(\delta_r\) by the square-root inequality. Therefore
\[
 0\le Z_{\rm exact}-Z_r\le 2\delta_r,\qquad
              B_{h,l}\le Y_*\le V Z_{\rm exact} .                  \tag{12}
\]
Indeed \(x\mapsto\min(1,x^2)\) on nonnegative arguments is 2-Lipschitz. The last estimate uses SEED20b (3)–(5) and the same raw-to-projected convention as SEED23. A large lower test \(Z_r\) can obstruct this sufficient matrix bound. It gives no lower bound on the physical survivor.

For step q choose any upper bound \(V_q^+\ge V_q\) and take
\[
 \begin{split}
 \eta_q&=\big[4m_q n_q s^2(1+V_q^+)^2\big]^{-1},\\
 r_q+1 &\ \ge\ \frac{\sqrt3}{2y}
          \left(\log(8k/\eta_q)+
                   \begin{cases}0&\text{density weighted},\\
                                 12k\beta&\text{polynomial}.
                   \end{cases}\right)                               \tag{13}
 \end{split}
\]
Here \(m_q,n_q\) are the two list lengths. Equation (3) and \(\cosh x\ge e^x/2\) give \(\varepsilon(r_q,k)\le\eta_q\), hence \(2V_q\delta_{r_q}\le 1/s\). One explicit choice, with \(N_R\) the number of links on the earlier skin, is
\[
  V_q^+=(12\beta)^2 N_R \,\frac{e^{12\beta N_R}}{3}
                                              \,(12\beta N_R).      \tag{14}
\]
Indeed each component link of the inward force has norm at most \(6\beta\), before subtracting its mean. SEED19 §1 bounds \([\,\|v_0\|_{\rm HS}^2\,]\) by \(e^{12\beta N_R}W_h/3\). Finally \(W_h\le I(R;Y\mid\bar Y)\le I(R;Y)\le12\beta N_R\), with Y here the original outer reading. Its conditional density for R relative to normalized Haar has log oscillation at most \(12\beta N_R\), by varying the R links and integrating the others at fixed Y. The mean conditional relative entropy to Haar bounds the information. This rough cost shows existence of an a priori degree, with no feasibility assertion. A polynomial upper estimate on \(1+V_q\) in s would reduce the density-weighted degree to \(O((1+\beta)\log(2s))\) for the actual list sizes.

Consequently the following two sums differ by at most \(2/s\),
\[
 \sum_q (h_{q+1}/s)^3(V_q Z_{{\rm exact},q}-W_{h_q}/7)_+,\qquad
 \sum_q (h_{q+1}/s)^3(V_q Z_{r_q,q}-W_{h_q}/7)_+ .                   \tag{15}
\]
Use the dyadic widths of SEED19 (19), whose cubed weights sum to less than two. Thus for this sufficient matrix criterion the retained condition is equivalent in the ordered limits. No repeated surface scale or additional information cost enters the truncation. For an upper bound one may also take the smaller of the paid directional estimate, the paid exchange estimate and SEED23 (22), at each step.

## Not done / not checked

**GAP:** At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) the right sum of (15) still needs to tend to zero on the same issued fits, cutoff first at fixed outer index and then the same outer returns. In particular the retained signed coefficients in (9) and the incoming \(V_q/W_{h_q}\) are uncontrolled. Each retained matrix entry integrates over the full histories, including growing prefixes. Finite degree in one or two output links does not discretize those histories. The starting and observation conditions of SEED19, the other terms of SEED16 (15) and the other masks remain separate. There is no continuum gap conclusion.

## Resume here

Test the signed projection (9) with a short list of low harmonics. Compare the covariance carried by those modes with the *actual* incoming increment on the same prefixes. A subtraction of the retained prediction before estimating the tail may sharpen (4) when the signed response is already small.
