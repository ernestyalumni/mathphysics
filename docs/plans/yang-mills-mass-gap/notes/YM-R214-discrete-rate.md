# YM-R214 | A discrete strip estimate for separated Wilson correlations

## Result

Use the finite periodic fundamental \(SU(2)\) Wilson field of YM-R198 Section 1. The coupling is \(t>0\), all periods are at least four, link metrics are the unit round three-sphere metrics, and any specified links can be fixed at arbitrary values. The result also allows smooth positive density factors each involving only coordinates at a single time. Use the midpoint time of a temporal link. Let centered square-integrable tests \(F,G\) depend on two coordinate lists at circular time distance at least \(D>0\). Suppose the scalar weighted Laplacian \(L\) on the free product has gap at least \(g>0\). In fact it suffices that the spectral measure of \(F\) be supported in \([g,\infty)\).

Put \(h=g/t\). For \(3/2\le a\le5/3\), define
\[
 \begin{split}
 p_a(z)&=(a+a^{-1})(\cosh z-1)+\frac6a R(z),\\
 R(z)&=\frac{2z}{\pi}\tanh z+\frac1{\cosh z}-1,\qquad
 p_a(\kappa_a)=h,\qquad \kappa_a>0 .
 \end{split}                                                        \tag{1}
\]
Then
\[
       |\langle G,F\rangle|\le
          \min\{1,\,50000\,e^{-D\kappa_a}\}\,\|F\|_2\|G\|_2 .         \tag{2}
\]
The prefactor is conservative. The rate concerns ordinary correlation, before squaring for a variance estimate. In particular
\[
 \begin{split}
 \max_a\kappa_a
        &\ge {\rm arcosh}\!\left(1+\frac{h}{2\sqrt{24/\pi-5}}\right)
                   > {\rm arcosh}(1+4h/13)\qquad (h>0),\\
 \kappa_{3/2}&\ge {\rm arcosh}(1+h/3)\qquad(h\ge5).
 \end{split}                                                        \tag{3}
\]
For the full Wilson mixture of time steps one and one half, this leaves open the exact target \({\rm arcosh}(1+h/3)\) at general smaller positive ratios. The first bound in (3) attains more than \(\sqrt{12/13}\) times that target at every ratio by concavity of \({\rm arsinh}\) on the positive axis. YM-R213 separately reaches any prescribed relative accuracy in the small-ratio limit. Section 5 gives the exact limiting exponent for a homogeneous single jump length, and Section 6 gives discrete Gaussian checks.

## Labels

**conjectured**. Paper argument. The strip uses the scalar spectral gap and the nonnegative full one-form energy. Its main additional input is a signed bound on each temporal plaquette, including its two paths through half times. No measurements or formal replay. No physical Wilson gap is assumed as a conclusion.

## Evidence

### 1. Resolvent bound with an imaginary weight cost

Use the notation of YM-R213 Section 2. The density is proportional to \(e^{-W}\) against product probability Haar. Use complex inner products linear in the second variable. The scalar operator \(L=d^*d\) and the one-form operator \(\mathcal H=dd^*+d^*d\) use the weighted adjoints. In particular
\[
       \mathcal H=\nabla^*\nabla+{\rm Ric}+\nabla^2 W,\qquad
              \langle u,\mathcal H u\rangle\ge\|d^*u\|^2 .
\]
The weighted Weitzenböck identity follows from the ordinary one by adding contraction by \(\nabla W\) to the adjoint. The resulting Lie derivative contributes the drift in the rough Laplacian and the Hessian term. The first two terms preserve each link summand. Only the mixed Hessian contributes to the change under the link weights below.

For \(w\) nonreal put
\[
       \Psi(w)=\langle G,L(L+w)^{-1}F\rangle .
\]
For \(k\ge0\) give component \(i\) the log weight \(v_i=k\min\{D,{\rm dist}({\rm time}(i),A)\}\), where \(A\) is the set of times of the first list. For smooth tests let \(u=e^v d(L+w)^{-1}F\), a one-form, and put \(E=e^v\mathcal H e^{-v}-\mathcal H\). Intertwining follows from \(d^2=0\), and
\[
             (\mathcal H+w+E)u=dF,\qquad
             |\Psi(w)|=e^{-kD}|\langle G,d^*u\rangle| .
\]
Indeed the multiplier equals one on the support of \(dF\) and \(e^{kD}\) on that of \(dG\). These identities first use smooth data on a compact product with smooth positive density. We use the usual scalar elliptic resolvent regularity there.

The Hermitian part of \(E\) has off-diagonal block \((\cosh(v_i-v_j)-1)W_{ij}\). The skew part divided by \(i=\sqrt{-1}\) has block \(-i\sinh(v_i-v_j) W_{ij}\). Here \(W_{ij}\) is the mixed Hessian block of \(W\), and the imaginary unit in the formula is distinct from a link index. The first part has norm at most \(t b_R(k)\), with \(b_R(k)=3(\cosh k-1)\). A spatial row has at most two time-one and four time-half occurrences. A temporal row has at most twelve time-half occurrences. Each contribution has norm at most \(t\) by differentiating the real part of a unit quaternion product. Use \(\cosh(k/2)-1\le(\cosh k-1)/4\) and the symmetric row bound. Values fixed by conditioning remove free directions. Same-time factors contribute zero. For the imaginary part we prove in Section 2 that the norm is at most \(t b_I(k)\), where
\[
         b_I(k)=\sqrt{4\sinh^2 k+48\sinh^2(k/2)}
                     =2\sinh k\sqrt{1+\frac6{1+\cosh k}} .          \tag{4}
\]
The quarter factor for the real part cannot be used on a single \(\sinh(k/2)\).

Pair the equation with \(u\), and use the imaginary and real parts in that order. If \(\Delta=|\operatorname{Im} w|/t-b_I(k)>0\), then
\[
 \begin{split}
   t\Delta \|u\|^2&\le\|d^*u\|\|F\|,\\
   \|d^*u\|^2&\le\|d^*u\|\|F\|+
                 \big((-\operatorname{Re} w)_++t b_R(k)\big)\|u\|^2 .
 \end{split}
\]
Substitution, including the immediate case \(d^*u=0\), gives
\[
  |\Psi(w)|\le e^{-kD}
       \left(1+\frac{(-\operatorname{Re} w/t)_++b_R(k)}{\Delta}\right)
                           \|G\|\|F\| .                             \tag{5}
\]
The full one-form energy was used on a generally nonexact \(u\), with no gap assumption on that operator. By \(L^2\) approximation in the two coordinate lists, (5) holds at every fixed such \(w\) for the original tests. This approximation does not need to preserve a spectral cutoff since (5) used none.

### 2. Signed estimate on a temporal plaquette

Order the four directed factors around the plaquette starting with the lower spatial link. Thus the spatial slots are 0 and 2, and the two temporal slots 1 and 3 have the same midpoint time. Inverses are included in the directed factors. At a fixed configuration put each tangent in the initial frame of the product by left trivialization of the directed factor and conjugation by the preceding factors. These changes are orthogonal, including for an inversely traversed link. The moving plaquette product along geodesics becomes
\[
                      e^{s u_0}e^{s u_1}e^{s u_2}e^{s u_3}P
\]
with imaginary quaternion tangents \(u_j\) and the original product \(P\). For slots \(i<j\), the mixed derivative of the price divided by \(t\) is \(-{\rm Re}(u_i u_j P)\). Writing \(P=p_0+p\), this is
\[
           p_0\,u_i\cdot u_j+(u_i\times u_j)\cdot p
                   =u_i\cdot B u_j,\qquad Bv=p_0 v+v\times p .
\]
Thus all upper off-diagonal blocks use the same real normal contraction \(B\), and the lower blocks use its transpose. The complex eigenvalues are \(p_0,p_0\pm i|p|\). Diagonalize it simultaneously in these four frames, keeping one eigenvalue \(\eta\), \(|\eta|\le1\), at a time. This is a pointwise calculation for one face only.

Use \(v_1=v_3\) and abbreviate
\[
       r=\sinh(v_0-v_2),\qquad u=\sinh(v_0-v_1),\qquad
       v=\sinh(v_2-v_1).
\]
The Hermitian matrix for the imaginary part of the weighted change on this eigenline, divided by \(t\) and ordered by spatial then temporal slots, is
\[
 M=\begin{pmatrix}S&N\\N^*&0\end{pmatrix},
 \quad S=\begin{pmatrix}0&-i r\eta\\ i r\bar\eta&0\end{pmatrix},
 \quad N=-i\begin{pmatrix}u\eta&u\eta\\v\bar\eta&v\eta\end{pmatrix}.
\]
The diagonal entries of \(NN^*\) are \(2u^2|\eta|^2,2v^2|\eta|^2\). Its upper off-diagonal entry is \(uv(\eta^2+|\eta|^2)=2uv\eta\,{\rm Re}\eta\). This is a real multiple of \(\eta\), whereas the corresponding entry of \(S\) is an imaginary multiple. Both temporal paths are needed for this orthogonality.

Write \(r_*=\sinh k,\ d_*=\sinh(k/2)\), so \(|r|\le r_*\) and \(|u|,|v|\le d_*\), also when the distance has a corner or is clipped. Put \(b=b_I(k)\), first with \(k>0\). We claim
\[
         \pm M\ \le\ {\rm diag}\big((b/2)I_2,(b/6)I_2\big).
\]
Eliminate the temporal block on the right minus either sign of \(M\). The required upper bound on \(\pm S+(6/b)NN^*\) is \(b/2\). Its diagonal entries are at most \(12d_*^2/b\), and by the orthogonality its off-diagonal modulus is at most \(\sqrt{r_*^2+(12d_*^2/b)^2}\). The sum of these bounds is exactly \(b/2\) by \(b^2=4r_*^2+48d_*^2\). This proves the claim for both signs, with zero weight immediate.

A fixed link can be given zero tangent, so the argument survives arbitrary pinning. Each spatial link lies in two temporal faces and each temporal link in six. Summing the local estimates gives (4) as a norm bound on the entire imaginary part. The comparison has scalar diagonal blocks on each slot. Pulling back by the four orthogonal changes of frame therefore leaves its right side unchanged. No common diagonalization across faces is needed.

### 3. A strip adapted to the imaginary part

Normalize both tests to norm one, first taking them real. Use
\[
       z=x+i y,\quad x>0,\quad |y|\le\pi/2,\qquad
       q=\cosh z,\quad w=t p_a(z)-g,\qquad
       C=\cosh x,\quad S=\sinh x .
\]
The value \(p_a(0)=0\) and the strict increase of \(p_a\) to infinity on the positive real axis give the unique root in (1). Indeed
\[
             \pi\cosh^2 x\,R'(x)=2x+\sinh(2x)-\pi\sinh x>0
\]
by the power series coefficients. For \(0<y<\pi/2\),
\[
   (S^2+\cos^2 y)\operatorname{Im}R(z)=
          \frac2\pi\left(x\sin y\cos y+y S C\right)-S\sin y\ge0 .
\]
To see the sign, use
\[
   (x/S)\cos y+(y/\sin y) C\ \ge\
       \cos y+y/\sin y\ \ge\ \pi/2 .
\]
The first inequality follows from \(x/S\ge1/C\) and \(y/\sin y\ge\cos y\). Indeed \(x\ge\tanh x\), and after using \(x/S\ge1/C\), the difference of the first two expressions is bounded below by \((C-1)(y/\sin y-\cos y/C)\ge0\). For the second, the derivative of \(\cos y+y/\sin y\) equals
\(\cos y(\sin y\cos y-y)/\sin^2 y\le0\). In particular \(\operatorname{Im} w\) has the strict sign of \(y\) off the real axis, also on the horizontal edges. On the real axis \(w>-g\). This will allow scalar continuation even when the one-form resolvent need not exist.

For \(y=\pi/2\), we have \(q=i S\) and
\[
 \operatorname{Re}R=\frac{2x}{\pi}\coth x-1,\qquad
 \operatorname{Im}R=\tanh(x/2)=S/(1+C).
\]
Write \(\gamma=1+h\), \(\nu=\sqrt{1+6/(1+C)}\). With \(k=x\) in (5), the slack on either horizontal edge is
\[
 \begin{split}
 \Delta&=S\left(a+\nu^2/a-2\nu\right)=S(a-\nu)^2/a,\\
 (-\operatorname{Re}w/t)_++b_R(x)&\le h+a+7/a+3(C-1)\\
     &\le \gamma+3C+13/6\le7\sqrt{\gamma^2+S^2}.
 \end{split}                                                        \tag{6}
\]
The tangency at \(\nu=a\) is isolated. Define
\[
 C_*=\frac6{a^2-1}-1\in[19/8,19/5],\qquad S_*=\sqrt{C_*^2-1},\qquad
 m_a(z)=\frac{q}{q+\gamma}
            \left(\frac{q^2+S_*^2}{(q+S_*)^2}\right)^2 .
\]
Since \(\operatorname{Re}q\ge0\), this multiplier has modulus at most one. On the horizontal edges away from the tangency,
\[
 \frac{|m_a(z)|}{\Delta}
   = \frac{a(a+\nu)^2}{(a^2-1)^2}
      \frac{(C+C_*)^2(1+C)^2}{(S^2+S_*^2)^2}
      \frac1{\sqrt{\gamma^2+S^2}}
   \ \le\ \frac{48}{\sqrt{\gamma^2+S^2}}.                            \tag{7}
\]
Indeed \(a(a+2)^2/(a^2-1)^2\) is decreasing for \(a>1\) and is below 12 at \(3/2\). The second fraction is at most four because
\[
  2(C^2+C_*^2-2)-(C+C_*)(1+C)
     =\left(C-\frac{C_*+1}2\right)^2
                      +\frac{7C_*^2-6C_*-17}4\ge0 .
\]
Consequently (5) bounds \(|m_a(z)\Psi(w)e^{Dz}|\) by \(1+48\cdot7=337\) on the horizontal edges, including the tangencies by continuity.

For the other sides of a rectangle use a scalar analytic denominator. Let \(d\tau=\langle G,dE_\lambda F\rangle\) for the scalar spectral resolution. This is a real signed measure, supported in \([g,\infty)\) and of total variation at most one by Cauchy–Schwarz on spectral projections. With \(d\tau_\pm\) its two positive Jordan parts define
\[
 \sigma_\pm(z)=\int_{[g,\infty)}\frac{\lambda}{\lambda+w(z)}\,d\tau_\pm,
 \qquad B(z)=\left(1+\sqrt{\sigma_+(z)}+\sqrt{\sigma_-(z)}\right)^2 .
\]
These integrals are analytic inside the strip by local boundedness of the multipliers, and continuous up to the horizontal edges at positive \(x\). Each nonzero transform is positive on the real axis and has imaginary part of strict sign opposite to \(y\) off it. Thus its principal square root is analytic. For an identically zero part use zero. The two square roots have nonnegative real parts and their imaginary parts have the same weak sign. Hence
\[
 |B(z)|\ge 1+|\sigma_+|+|\sigma_-|
              \ge1+|\Psi(w)|,\qquad B(\kappa_a)\le(1+\sqrt2)^2<6 .
\]
Only \(x>0\) is used on the horizontal edges. The apparent singularities of \(R\) at the two corners \(z=\pm i\pi/2\) are also removable since \((2z/\pi)\sinh z+1\) vanishes there and \(\cosh z\) has simple zeros. Here the continuation of \(\Psi\) is \(\sigma_+-\sigma_-\), and at \(\kappa_a\) the sum of their values is at most one.

Apply maximum modulus to
\[
              \frac{m_a(z)\Psi(w)e^{Dz}}{B(z)}
                        \exp\big(-\epsilon\cosh(z/2)\big)
\]
on \(r\le x\le X,\ |y|\le\pi/2\). The horizontal bounds stay at most 337. The left bound is \(e^{Dr}\), and the right tends to zero as \(X\to\infty\) at fixed \(\epsilon>0\) since \(\operatorname{Re}\cosh(z/2)\ge\cosh(x/2)/\sqrt2\). Send \(X\) to infinity, \(r\) to zero and then \(\epsilon\) to zero. No boundary estimate at a scalar spectral pole is required.

At \(z=\kappa_a\) we have \(w=0,\ q=C\) and \(\gamma\le4C\) by the elementary bound in Section 4. Thus
\[
       m_a(\kappa_a)\ge\frac15\left(\frac12\right)^2=\frac1{20}.
\]
The multiplier at \(w=0\) on the spectral support of \(F\) is one. This proves (2) since \(337\cdot6\cdot20<50000\). For complex data rotate \(G\) by a phase to make the pairing real, split into real and imaginary parts and use Cauchy–Schwarz. The scalar spectral projections preserve real functions, so the same support condition holds for both parts of \(F\).

### 4. Rate comparisons and transfer consequence

For \(x>0\) put
\[
 U(x)=\frac{R(x)}{\cosh x-1}
      =\frac{(2/\pi)x\sinh x+1-\cosh x}{\cosh x(\cosh x-1)}
      =\frac2\pi(1+\operatorname{sech}x)\frac{x}{\sinh x}
                       -\operatorname{sech}x .
\]
The ratios of coefficients in the middle quotient, for \(x^{2n}\), \(n\ge1\), are
\[
                   \frac{4n/\pi-1}{2^{2n-1}-1}.
\]
They strictly decrease. From \(n=1\) to 2 the numerator grows by a factor less than seven and the denominator by seven. For \(n\ge2\) the respective growth factors are less than two and greater than four. Pairing the terms with interchanged indices in the differentiated quotient proves that \(U\) decreases. Therefore
\[
       0<U(x)\le 4/\pi-1<1/3,\qquad
       \frac{p_a(x)}{\cosh x-1}=a+\frac{1+6U(x)}a\le a+3/a<4 .
\]
Take \(a=\sqrt{24/\pi-5}\in[3/2,5/3]\) to obtain the first line of (3), using \(2\sqrt{24/\pi-5}<13/4\) from \(\pi>512/163\). For example \(3.1415<\pi<3.142\) follows from the tangent addition identity \(\pi=16\arctan(1/5)-4\arctan(1/239)\) and alternating series through the seventh powers. Use \({\rm arcosh}(1+s)=2\,{\rm arsinh}\sqrt{s/2}\) for the relative bound.

At \(a=3/2\) it suffices that \(U(x)\le5/24\) for \(p_a(x)\le3(\cosh x-1)\). At \(x_0={\rm arcosh}(8/3)=\log((8+\sqrt{55})/3)\),
\[
            U(x_0)=\frac{33x_0}{4\pi\sqrt{55}}-\frac38<\frac5{24}.
\]
Indeed \(99 x_0<7\pi\sqrt{55}\) follows from \(x_0<1.64,\ \pi>3.14,\ \sqrt{55}>7.4\). For the logarithm bound use the exponential series through degree seven and \(\sqrt{55}<7.42\). Now \(h\ge5\) gives \({\rm arcosh}(1+h/3)\ge x_0\), so at \(x_T={\rm arcosh}(1+h/3)\) we have \(p_{3/2}(x_T)\le3(\cosh x_T-1)=h=p_{3/2}(\kappa_{3/2})\). Strict increase proves the second line of (3).

The same argument works with a prefactor depending on \(a\) for any fixed \(1<a<3/2\). The value \(C_*\) increases, the first factor in (7) stays bounded at fixed \(a\), and the bounds in (6) and at evaluation change by fixed constants. Since \(U(x)\to0\), the coefficient \(p_a(x)/(\cosh x-1)\) then tends to \(a+1/a\), which can be made arbitrarily close to two.

For the original Wilson law without pins or additional factors, fix the spatial periods and coupling and suppose a scalar invariant gap at least \(g\) holds on an unbounded sequence of time periods. The heat flow preserves invariance. The stationary argument of YM-R213 Section 4 gives
\[
          -\log(\lambda_j/\lambda_0)\ge\max_{3/2\le a\le5/3}\kappa_a
\]
for each positive excited projected transfer ratio. In detail, take the normalized excited eigenfunction divided by the normalized strictly positive ground function, using slice Haar normalization. It is bounded at fixed size by continuity and compactness. Center and normalize this test under each periodic law. In the infinite-time limit at fixed \(D\) its mean and variance before normalization tend to zero and one respectively, and its correlation tends to \((\lambda_j/\lambda_0)^D\). This follows by retaining the simple ground projection in the long segment of the periodic trace. Now take \(D\)-th roots and then \(D\to\infty\). This separate consequence does not control multiplicities.

### 5. A single jump length

There is a simpler estimate with the sharp limiting exponent if the available hypothesis is a row sum at one maximal time length. In the same product setting suppose each mixed Hessian block between different times has time distance at most \(d_0>0\) whenever nonzero. Suppose the sum of the norms of such blocks in each row is at most \(J>0\), pointwise. Then
\[
 |\langle G,F\rangle|\le
     300(1+D/d_0)\exp\!\left(-\frac{D}{d_0}
            {\rm arcosh}(1+g/J)\right)\|F\|\|G\| .                 \tag{8}
\]
In particular when all temporal links are fixed in the Wilson law one can take \(J=2t,\ d_0=1\). For the unpinned law this argument by itself charges half times at full cost when \(d_0=1\).

Indeed the symmetric row bound gives (5) with \(t=J\), \(b_I(k)=\sinh(k d_0)\) and \(b_R(k)=\cosh(k d_0)-1\). Keep the strip and \(q=\cosh z\), now taking \(w=J(q-1)-g,\ \gamma=1+g/J,\ m=q/(q+\gamma)\). The real evaluation point is \(x={\rm arcosh}\,\gamma\) and \(m=1/2\) there. The analytic denominator \(B\) of Section 3 applies unchanged. Bound \(m\Psi e^{(D/d_0)z}/B\) on the horizontal edges. For \(0<x\le\delta\), \(0<\delta\le1\), the bound \(e^{\delta D/d_0}\) is immediate. For \(x>\delta\) choose \(k=(x-\delta)/d_0\), giving
\[
 \Delta=\sinh x-\sinh(x-\delta)
        \ge\delta e^{-\delta}\cosh x\ge(\delta/e)\cosh x .
\]
Since \(-\operatorname{Re}w/J=\gamma\) there,
\[
 |m|\frac{\gamma+\cosh x}{\Delta}
 \le \frac e\delta\,\frac{\tanh x\,(\gamma+\cosh x)}
                               {\sqrt{\gamma^2+\sinh^2 x}}
 \le\frac{2e}{\delta}.
\]
The horizontal bound is \((1+2e/\delta)e^{\delta D/d_0}\). Apply the same rectangle argument and choose \(\delta=(1+D/d_0)^{-1}\). The constant in (8) follows from \(2\cdot6\cdot e(1+2e)<300\).

The single-length Gaussian chain with scalar precision \(gI+u\Delta_{\rm ring}\), \(u>0\), has \(J=2u,\ d_0=1\). With normalized linear tests at distance \(j\) on a ring of length \(n\) the correlation is
\[
          \frac{e^{-\omega j}+e^{-\omega(n-j)}}{1+e^{-\omega n}},
          \qquad \cosh\omega=1+\frac{g}{2u}.
\]
The formula is the unique solution of the tridiagonal covariance recurrence off zero normalized to one at zero. Uniqueness follows from positivity of the Dirichlet restriction. First sending \(n\to\infty\) at fixed \(j\), then \(j\to\infty\), shows the limiting exponent cannot be increased in the hypothesis class allowing Euclidean Gaussian products. It does not settle optimality within the compact spin class.

### 6. Mixed Gaussian check

The following real Gaussian law tests the face comparison, without claiming it is a Wilson law. Give every positively oriented link of a four-dimensional periodic lattice one real coordinate, using the same midpoint times and periods as before. Each temporal plaquette contributes a complete graph on its four links, with multiplicity if an edge recurs. Let \(\Delta_{\rm faces}\) be the graph Laplacian, which contributes the sum of the six squared pair differences to the quadratic form for each face. Take precision
\[
                       gI+t\Delta_{\rm faces}.
\]
Its least eigenvalue is \(g\), attained on constants in the link index. The scalar weighted Laplacian of the Gaussian law thus has gap \(g\) by diagonalization and the Hermite basis. The same justification gives the gap in the chain example. The Hodge calculation for both examples holds first for polynomials, since the scalar resolvent preserves finite degree, then by polynomial density in the Gaussian coordinate marginals. The mixed block of each face is \(-t\) for every pair. The signed proof in Section 2 therefore applies with \(\eta=-1\).

Restrict the precision divided by \(t\) to amplitudes \(s_j\) constant over space and all three spatial directions at time \(j\), with temporal amplitude \(u_{j+1/2}\) constant in space. The output is again in this subspace, with the spatial and temporal rows
\[
 \begin{split}
   &(h+6)s_j-s_{j-1}-s_{j+1}-2(u_{j-1/2}+u_{j+1/2}),\\
   &(h+12)u_{j+1/2}-6(s_j+s_{j+1}).
 \end{split}
\]
In fact each spatial link meets two temporal faces, each with one other spatial and two temporal links. A temporal link meets six faces and the temporal differences vanish on these amplitudes. Elimination of the temporal amplitudes at zero temporal source gives spatial diagonal \(h+6-24/(h+12)\) and each neighbor coefficient \(-1-12/(h+12)\). The normalized correlation of sums of all spatial coordinates in two slices therefore has the same ring formula as in Section 5, now with
\[
          \cosh\omega=1+\frac{h(h+16)}{2(h+24)} .
\]
The coefficient in \(\cosh\omega=1+h/J_{\rm eff}\) tends to three as \(h\downarrow0\) and two as \(h\to\infty\). Thus a uniform coefficient strictly below three at small ratios or strictly below two at large ratios cannot work in this abstract face class. The example is consistent with the target exponent at every \(h>0\). It does not establish optimality for the Wilson law.

## Not done / not checked

GAP: the exact target for all positive ratios with mixed time lengths remains open. The imaginary estimate and its strip comparison do not give it for every \(0<h<5\). No scalar relaxation estimate on the physical Wilson line, absolute reference cost, multiplicity estimate, continuum construction or mass gap is proved here.

## Resume here

Try a simultaneous estimate of the rotated real and imaginary errors per plaquette. The horizontal comparison in Section 3 uses only the imaginary part for propagation. The real part enters its prefactor and may contain additional useful information when the two half-step paths interact with the direct spatial edge.
