# YM-R286 | A quantitative heat interval from the two endpoint laws

## Result

Use the fundamental \(SU(2)\) Wilson transfer \(T_t\) of YM-R281 with \(m=2r,\ n=2m=4r,\ V=n^3\). Take the unit round spatial link Hamiltonian \(H=-\sum_e\Delta_e\), and let
\[
 A_s=e^{-sH/2}T_t^r e^{-sH/2},\quad Z_q(s)={\rm Tr}\,A_s^q,\quad
 N(s)=Z_2(s)/\|A_s\|_{\rm op}^2,\quad
 C(s)=Z_2(s)Z_6(s)/Z_4(s)^2-1 .
\]
Write \(Q=D e^{-3s}\) with \(D,Q_*\) as in YM-R281 (3), and take \(s\ge s_0\), where \(D e^{-3s_0}=Q_*\). The separate boundary normalizer \(J_s\) is defined in Section 1. Put
\[
              \alpha_s=\frac{Ve^{-12s}}{t^2},\qquad
              \ell=\lfloor t^{1/12}\rfloor,\qquad
              \rho_\ell=(\log\ell/\ell)^{1/4}.
\]
For all sufficiently large \(t\), assume \(r\ge\ell^2\). Then for \(q=2,4,6\) there is an absolute constant \(C\) with
\[
 \boxed{\quad
   \left|\log Z_q(s)-q\log J_s-27q\alpha_s\right|
        \le C\left(\alpha_s(\rho_\ell+e^{-3s})+VQ^n\right) .
       \quad}                                                        \tag{1}
\]
In particular \(\log N(s)\) and \(\log(1+C(s))\) are bounded above by the right side with another absolute constant.

On a trajectory \(t\asymp\log M,\ m=LM\) at fixed positive multiplier \(L\) and the required integral periods, both quantities tend to zero uniformly on
\[
       \alpha_s\le t^c,\qquad 0<c<1/48 ,
       \qquad\text{equivalently}\qquad
       s\ge\tfrac1{12}\log(V/t^2)-\tfrac{c}{12}\log t.                \tag{2}
\]
Indeed \(\rho_\ell=O(t^{-1/48}(\log t)^{1/4})\) and \(e^{-3s}=(\alpha_s t^2/V)^{1/4}\). All these heat times eventually exceed \(s_0\). This moves the late endpoint by a growing amount. It does not give an upper bound at zero heat time.

The calculation compares the independent open law and the actual law with heat at every join. It only needs the mean of the same mixed log interaction in those two laws. Neither uniform integrability at growing \(\alpha_s\) nor bounds on intermediate tilted laws are assumed.

## Labels

**conjectured**. Paper argument for independent review. Uses the positive slab and connected-support comparisons of YM-R281. The trial lower and pinned upper are quantitative versions of the open-cylinder determinant calculation in YM-R285 Sections 2 and 3. The finite curl argument adapts the interior comparison in YM-R272 to one free time boundary. No numerical experiment, formal replay or assertion of the physical mass gap.

## Evidence

### 1. Two measures and the comparison by relative entropy

Use probability Haar and the unit quaternion convention. Write \(p(x)=1-\operatorname{ReTr}(U_p(x))/2=|U_p(x)-1|^2/2\) for a spatial face price and \(P(x)\) for the sum of the \(3V\) such prices. On an ordinary arm let
\[
      L_j=E_j+\tfrac12(P(x_j)+P(x_{j+1})),\qquad
      S_{0:k}=\sum_{j=0}^{k-1}L_j ,
\]
where \(E_j\) is the sum of temporal face prices between \(x_j\) and \(x_{j+1}\). The Wilson step is \(e^{-tL_j}\) integrated over the temporal links. It is symmetric and positive semidefinite by the exponential tensor series and commuting gauge projection as in YM-R281. There is no projection to one spatial center sector.

For the one-link heat kernel \(k_s\), put
\[
 \begin{split}
  B_s(x,y)&=\int\prod_{e=(i,j)} k_s(x_e,w_i y_e w_j^{-1})\,dw,\qquad
           F_s(x)=B_s(x,\mathbf1),\\
  c_s(x,y)&=\log\frac{B_s(x,y)B_s(\mathbf1,\mathbf1)}
                              {F_s(x)F_s(y)} .
 \end{split}                                                        \tag{3}
\]
Here \(\mathbf1\) is the identity field. The kernel \(B_s\) represents link heat composed with the commuting site projection. The projection can be inserted between ordinary arms without changing their traces. Let the separate open probability \(\nu_s\) have density proportional to
\(e^{-tS_{0:r}}F_s(x_0)F_s(x_r)\)
on all links of one arm, and let \(J_s\) be its partition integral divided by \(B_s(\mathbf1,\mathbf1)\).

On \(q\) arms let \(\mathbb P_0=\nu_s^{\otimes q}\), and let \(\mathbb P_1\) be the normalized joined law using the same ordinary steps with a factor \(B_s(y_i,x_{i+1})\) between successive arms. Here \(x_i,y_i\) denote the start and end of arm \(i\) in this cyclic notation. Then, with \(x_{q+1}=x_1\),
\[
     Y=\sum_{i=1}^q c_s(y_i,x_{i+1}),\quad
     \frac{Z_q(s)}{J_s^q}=\mathbb E_0 e^Y,\quad
     d\mathbb P_1=\frac{e^Y}{\mathbb E_0 e^Y}\,d\mathbb P_0 .
\]
All weights are strictly positive and smooth at these fixed positive heat times. Jensen under the first law and nonnegative relative entropy of the second law with respect to the first give
\[
             \mathbb E_0 Y\le\log Z_q(s)-q\log J_s\le\mathbb E_1 Y . \tag{4}
\]
Equivalently, the upper bound follows by Jensen applied to \(e^{-Y}\) under \(\mathbb P_1\).

In both laws each seam factor or separate end factor is between \(2^{-3V}\) and \(2^{3V}\). Its single-link log derivative is bounded by an absolute constant, from the one-link bounds of YM-R281 Section 3 by differentiation of one factor inside the integral. The same statements hold uniformly in \(s\ge s_0\). We shall prove that for each law and each matched pair of magnetic faces across a seam,
\[
            \mathbb E_i[t p(y_j)\,t p(x_{j+1})]
                          =9/4+O(\rho_\ell),\qquad i=0,1 .           \tag{5}
\]
In this display \(p\) on the two ends has identical spatial position and orientation. The independence in \(\mathbb P_0\) need not hold in \(\mathbb P_1\).

For separate checks, Sections 2–3 concern only untilted open transfer estimates. Section 4 derives moment and mean-action bounds for **both** measures by keeping their boundary spin representations. Sections 5–7 prove (5) by finite-dimensional projection. Section 8 needs just (5), the boundary moments and the centered seam expansion.

### 2. Long open integral with a uniform error

Let \(U_j(t)=\langle1,T_t^j1\rangle\), with the constant unit vector \(1\). On an open arm successive site rotations starting at the initial plane set all temporal links to identity. This preserves each spatial Haar measure for fixed temporal links and can keep the initial plane fixed. Then \(E_j=\sum_e |x_{j+1,e}-x_{j,e}|^2/2\). Write
\[
   j_0(t)=\int_{SU(2)}e^{-t(1-\operatorname{Re}u)}du
           =c_0 t^{-3/2}(1+O(1/t)),\qquad
              c_0=(2\pi)^{3/2}/(2\pi^2).
\]
For the last assertion integrate \((2/\pi)e^{-t(1-\cos\theta)}\sin^2\theta\) for \(0\le\theta\le\pi\). The bound \(1-\cos\theta\ge2\theta^2/\pi^2\), together with the errors \(O(\theta^4)\) in \(1-\cos\theta-\theta^2/2\) and \(\sin^2\theta-\theta^2\), gives the indicated relative error after integration of the Gaussian majorants.

Use normalized Fourier integrals over one temporal and three spatial frequencies. Put
\[
  w(\theta)=4\sin^2(\theta/2),\qquad
  \eta(\xi)=\sum_{i=1}^3 4\sin^2(\xi_i/2),\qquad
  \mathcal D=\tfrac32\int\big(\log w+2\log(w+\eta)\big).
\]
The singularities are integrable by comparison with \(\log w\). We need
\[
        \frac1{Vr}\log\frac{U_r(t)}{j_0(t)^{3Vr}}
                         \ge-\mathcal D-O(\log\ell/\ell).           \tag{6}
\]

For an open spatial link write
\[
    x=\left(\frac{1-|z|^2/4}{1+|z|^2/4},
                 \frac{z}{1+|z|^2/4}\right),\qquad z=a/\sqrt t .
\]
The metric factor of this parametrization is \((1+|z|^2/4)^{-2}\) times the Euclidean metric. The probability Haar density is
\((2\pi^2)^{-1}t^{-3/2}(1+|a|^2/(4t))^{-3}d^3a\).
The missing antipode is Haar-null. For the \(9V(r+1)\) real variables choose a centered Gaussian trial with precision
\[
        K_\mu=D_{\rm time}^*D_{\rm time}
                     +d_{\rm sp}^* W d_{\rm sp}+\mu^2 I,\qquad
                      \mu=\ell^{-1}.
\]
Here \(D_{\rm time}\) is the open temporal difference, \(d_{\rm sp}\) the spatial link-to-face incidence, and \(W\) multiplies magnetic faces by one except at the two end planes with weight \(1/2\). Colors are independent. The pointwise component variance is at most \(\mu^{-2}\).

For the link parametrization, \(|x-1|\le|z|\) and \(|x-1-(0,z)|\le C|z|^2\). Telescoping a product of four factors or inverses gives distance to identity at most \(\sum|z_i|\) and first-order error at most \(C(\sum|z_i|)^2\) from the oriented sum. Both the exact unscaled chord length and the length of its linear part are at most \(\sum |z_i|\). Factoring the difference of squares bounds the difference of \(t p\) and half the squared linear curl on any face by \(C t^{-1/2}(\sum|a_i|)^3\). This holds globally. For the electric faces the two arguments even give
\[
 t|x(a)-x(a')|^2=
 \frac{|a-a'|^2}{(1+|a|^2/(4t))(1+|a'|^2/(4t))},
\]
by the displayed chart. Thus the exact electric price is bounded above by its quadratic value in the long trial. In the pinned estimate below, replace \(t\) in the formula by \(\tau\). There the coordinate cutoff also bounds this ratio of exact to quadratic prices below by \(1-C_A\ell^5/\tau\) for unequal coordinates, and both prices vanish for equal coordinates. Apply Jensen to the log of the exact integral expressed in the Gaussian trial. The mass term \(\mu^2\sum|a|^2/2\) enters with positive sign and can be dropped. The magnetic and electric errors and the extra Haar log factors cost at most
\[
       C V(r+1)\left(\mu^{-3} t^{-1/2}+\mu^{-2}t^{-1}\right)
\]
in expectation, by the Gaussian moment bounds and \(\log(1+x)\le x\). Thus, dividing by \(Vr\) and subtracting \(3\log j_0(t)\), the lower bound is
\[
     -\frac1{2Vr}\log\det K_\mu
      -O\left(\frac{\log t}{r}+\frac{\ell^3}{\sqrt t}
                                      +\frac{\ell^2}{t}\right).
\]
The first error includes the extra open slice, since the Gaussian integral and Haar constants together supply \((c_0t^{-3/2})^{3V(r+1)}\).

For the determinant, passing to periodic time of length \(r+1\) and restoring full magnetic weights changes rank by \(O(V)\), with both spectra between \(\mu^2\) and an absolute constant. The log determinant changes by \(O(V\log\ell)\). We use throughout the finite-rank consequence of min-max, obtained by intersecting comparison subspaces with the kernel of the difference. A change of rank \(h\) offsets ordered eigenvalue bounds by at most \(h\) and hence changes the log sum by at most \(h\) times the width of the log spectral interval.

In spatial frequency the matrix of the curl square in one color is \(\eta I-vv^*\) with \(v_i=e^{i\xi_i}-1\) up to Fourier convention. The periodic symbol has factors \(w+\mu^2\) once and \(w+\eta+\mu^2\) twice in each of the three colors. The Riemann sum error for the normalized log integral is \(O(\ell/r)\) since all log gradients are bounded by \(C/\mu\) and \(n=4r\). The normalization \(r+1\) instead of \(r\) costs at most \(O((\log\ell)/r)\). The difference of the positive-mass and zero-mass integrals is \(O(\mu)\) by the bound \(\int\log(1+\mu^2/w(\theta))\,d\theta/(2\pi)\le C\mu\), using \(w\ge c|\theta|^2\) at centered frequencies and rescaling. Since \(\ell^{12}\le t<(\ell+1)^{12}\) and \(r\ge\ell^2\), all the errors prove (6).

### 3. Uniform pinned upper estimate at depth \(\ell\)

For \(\tau\in[t/2,t]\) we claim
\[
         \frac1{V\ell}\log
            \frac{\|T_\tau^\ell1\|_\infty}{j_0(\tau)^{3V\ell}}
                        \le-\mathcal D+O(\log\ell/\ell).             \tag{7}
\]
Fix the initial slice and use temporal gauge. After the normalization by \(j_0\), the electric factors are independent link walks with increments of density \(e^{-\tau(1-\operatorname{Re}u)}/j_0(\tau)\). Partition space into \(\lfloor n/\ell\rfloor^3\) disjoint cubes of \(\ell^3\) sites, keeping only magnetic faces entirely within a cube. This increases the integral, and the cube factors now use disjoint link walks. Bound each by its supremum over the initial links. The fraction of missed sites is \(O(\ell/n)\).

On one cube let \(E,M\) be the total internal electric and magnetic prices through the \(\ell\) steps, with endpoint magnetic half weights. There are \(h=3(\ell-1)\ell^3\) electric increments. For a fixed large constant \(A\), the normalized contribution from \(\tau(E+M)>A\ell^4\) is at most
\[
      e^{-A\ell^4/2}\mathbb E_{\rm walks}e^{\tau E/2}
        =e^{-A\ell^4/2}\big(j_0(\tau/2)/j_0(\tau)\big)^h .
\]
This follows from \(e^{-\tau M}\le e^{-A\ell^4/2} e^{\tau E/2}\) on that event. The right side is at most \(e^{-(A/2-C)\ell^4}\) uniformly on the stated range.

On the remaining event, put the initial slice at identity on the spatial tree of paths from the lower corner in increasing coordinate order. Use the same rotations throughout the arm, which preserves the temporal gauge. Each hatted initial link is obtained by commuting that link from the end of the ordered path to its correct position, across at most \(2\ell\) higher-direction steps. These swaps use distinct faces, since each higher step is crossed at a different directed edge of the monotone path. The quaternion distance to identity is at most the sum of the crossed face distances by bi-invariance. Cauchy–Schwarz and the initial half cost therefore bound it by \(C_A\ell^{5/2}/\sqrt{\tau}\). For each subsequent value of that link, sum at most \(\ell\) temporal differences, whose sum of squares is at most \(2E\). This gives the same bound on all internal links and times. The choice of tree rotations depends only on the prescribed start.

Use the coordinates of Section 2 now scaled by \(\sqrt{\tau}\), with that initial array \(a_0\) fixed. Every variable has norm at most \(C_A\ell^{5/2}\), since the links lie near identity. On all faces the scaled quaternion difference from identity differs from the linear array \((0,\mathrm{curl}\ a)\) by at most \(C_A\ell^5/\sqrt{\tau}\) per face. The exact scaled array has weighted Euclidean norm at most \(\sqrt{2A}\ell^2\), and the total error norm is at most \(C_A\ell^2\ell^5/\sqrt{\tau}\). Comparing squared norms therefore gives
\[
       \tau(E+M)\ge \tfrac12\|\mathrm{curl}\ a\|_W^2
                  - C_A\ell^4\left(\frac{\ell^5}{\sqrt\tau}
                                             +\frac{\ell^{10}}{\tau}\right).
                                                                    \tag{8}
\]
The two temporal endpoints keep their magnetic half weights. The error per \(\ell^4\) is \(O_A(1/\ell)\). This estimate benefits from the bound on the **total** action before linearization.

Bound the extra Haar Jacobians by one and enlarge the integral to all real unpinned arrays. The ratio of the constant Gaussian and Haar normalizations to \(j_0(\tau)^h\) costs at most \(\exp(C h/\tau)\) after the ordinary Gaussian normalization is extracted. The resulting Gaussian integral for the prescribed initial array is at most the integral at zero start. Indeed with the initial array fixed the exponent is \(-\|L a+b\|^2/2\) in the unpinned variables, including all weighted curls. Completing the square multiplies the zero-start integral by the exponential of minus half the nonnegative minimum. The time differences from the fixed start ensure injectivity in the unpinned variables.

The zero-start integral with standard Gaussian normalization is
\[
       (\det K_{\rm pin})^{-1/2},\qquad
       K_{\rm pin}=D_{\rm pin}^*D_{\rm pin}+d_\ell^* W_\ell d_\ell .
\]
Here \(d_\ell\) uses only spatial cube links and internal faces. Time arrays run from 1 through \(\ell\) with slice zero fixed to zero, \(D_{\rm pin}\) takes the corresponding \(\ell\) differences, and \(W_\ell\) is one except for the last half weight. The temporal difference alone has determinant one in absolute value. The dimension is \(3h\) and the operator norm is absolutely bounded by bounded incidence degree, so this integral is at least \(\exp(-C'\ell^4)\). Fix \(A\) so the earlier tail is at most this lower bound. Combining the two parts, the logarithm of the one-cube factor is at most
\[
                   -\tfrac12\log\det K_{\rm pin}+O(\ell^3).
\]

For the determinant, pad with temporal differences on all missing spatial wrap links, each of determinant one. Pass to periodic spatial curls on \(\ell\) sites per direction, and replace the pinned time difference by the antiperiodic one of length \(\ell\), restoring full terminal magnetic weight. The latter difference replaces \(|a_1|^2\) by \(|a_1+a_\ell|^2\) on each component, leaving the internal differences intact. All changes together have rank \(O(\ell^3)\). The spectra lie in \([c/\ell^2,C]\), by summing from the pinned start in the first matrix and by the antiperiodic temporal spectral minimum in the last. The log determinant change is \(O(\ell^3\log\ell)\).

The resulting \((2\ell^4)^{-1}\) log determinant is the Riemann sum for \(\mathcal D\), with temporal frequencies \((2j+1)\pi/\ell,\ 0\le j<\ell\). Its error is \(O((\log\ell)/\ell)\). For the spatial summation at a fixed temporal frequency the log gradients are bounded by \(C/\sqrt{w(\theta)}\), whose shifted temporal grid average is \(O(\log\ell)\) by the harmonic sum. For the temporal midpoint comparison away from zero the same bound applies to the temporal derivative, giving the same order after summation over cells. In cells adjacent to zero both the sample and the integral contributions of the singular logs are \(O((\log\ell)/\ell)\) in absolute value by comparison with \(\log w\). The missing spatial fraction costs at most \(O(\ell/n)\) in the normalized comparison since the per-site expressions are now bounded. This proves (7) with the same \(\mathcal D\) as in (6).

### 4. Endpoint moment and action bounds in the two laws

Choose either end of any arm under either \(\mathbb P_0\) or \(\mathbb P_1\), indexing depth inward from that end. If necessary reverse that arm, inverting its temporal links. The estimates at the two ends use exactly the same coefficients. Neither stationarity in ordinary time nor independence of the arm from its neighbors is assumed. We prove, uniformly in \(s\ge s_0\),
\[
 \begin{aligned}
     \frac1{V\ell}\mathbb E_i[t S_{0:\ell}]
               &\le 9/2+C\sqrt{\log\ell/\ell},\\
     \|t p\|_{L^a(\mathbb P_i)}&\le C_a\ell
                    &&\text{on the first }\ell\text{ layers},\\
     \|t p\|_{L^a(\mathbb P_i)}&\le C_a
                    &&\text{on the first layer},\qquad i=0,1 .
 \end{aligned}                                                      \tag{9}
\]
Here \(1\le a<\infty\) is fixed, and the first layer includes the magnetic faces at time zero.

For any \(0<\gamma\le1/2\), \(k=1\) or \(\ell\), comparison with the product of \(q\) ordinary untilted arms gives
\[
        \mathbb E_i e^{\gamma t S_{0:k}}
           \le e^{CV}\|T_{(1-\gamma)t}^{k}1\|_\infty\, U_r(t)^{-k/r}.
                                                                    \tag{10}
\]
Indeed each of at most \(2q\) boundary factors has the uniform exponential bounds of Section 1, and \(q\le6\). After removing these factors all unmodified arms cancel in the ratio. The selected numerator integral is \(\langle1,T_{(1-\gamma)t}^k T_t^{r-k}1\rangle\). Positivity bounds it by the indicated supremum times \(U_{r-k}(t)\), and the nonnegative spectral measure of the constant vector gives \(U_{r-k}(t)\le U_r(t)^{1-k/r}\). This comparison leaves \(s\) fixed when changing the first \(k\) ordinary steps.

For \(k=\ell\), take logs in (10) and divide by \(V\ell\). Using (6) and (7), the two occurrences of \(\mathcal D\) cancel. The upper bound becomes
\[
       \frac92\log\frac1{1-\gamma}+O(\log\ell/\ell)
\]
uniformly over the stated \(\gamma\). Jensen and the choice \(\gamma=\sqrt{\log\ell/\ell}\) prove the first part of (9). For either \(k\) at \(\gamma=1/2\), the elementary supremum bound \(j_0(t/2)^{3Vk}\) by dropping magnetic prices, together with (6), gives
\(\log\mathbb E_i e^{t S_{0:k}/2}\le CV k\).

We detail the spatial repetition used for the other bounds, since the upper law has genuine heat plaquettes between distinct arms. For each of the first \(k\) steps give every spatial cube \(c\) one quarter of the magnetic prices on its six faces at each of the two adjacent times and one quarter of the electric prices on its twelve edges. Let \(M_c\) sum these assignments. Then \(S_{0:k}=\sum_c M_c\) because every spatial face is in two cubes and every edge in four. The claim is
\[
              \mathbb E_i e^{t M_c/2}
                    \le(\mathbb E_i e^{t S_{0:k}/2})^{1/V}.         \tag{11}
\]

For an arbitrary spatial cube pattern of such softenings, all plaquette coefficients are nonnegative. Along any spatial slicing direction keep the transverse links of all arms, including their ordinary temporal links, in each plane. Include the independent boundary site spins for each \(F_s\) in the separate law. In the joined law instead keep the spin between each pair of endpoints in (3). At a crossing edge \(e=(i,j)\) of a joined seam use the identity
\[
             k_s(x_e,w_i y_e w_j^{-1})=k_s(w_i,x_e w_j y_e^{-1}) .
\]
This is bi-invariance and symmetry. At identity crossing links this gives the positive semidefinite kernel \(k_s(w_i,w_j)\). Restoring the crossing links uses the site action \(w\mapsto g w h^{-1}\) from the two incident ordinary endpoints. In the separate law the same reasoning uses only the left action, with identity on the other side.

The other crossing factors at identity are nonnegative exponential tensor kernels for transverse links. Their product together with the heat kernels commutes with simultaneous rotations of the two planes. Integrating the crossing links thus composes with the commuting site projection. Every internal term assigned to a cube in a spatial slab has an identical pattern on the slab's two ends, including electric faces inside a plane and the incident magnetic portions at depth \(k\). The transverse spin interactions can also be split identically at both ends. Conjugation by these internal weights gives positive semidefinite Hilbert–Schmidt slabs. Multiplication restores all the assigned terms on the cylinder or the joined ring respectively. Schatten Hölder on a spatial period bounds the trace by the geometric mean of the traces obtained by repeating each slab. Repetition in all three spatial directions fixes the three cube coordinates successively, as in YM-R281 (10). One softened cube therefore gives the fully softened pattern with exponent \(1/V\) and the original pattern with exponent \(1-1/V\). This proves (11).

Each requested face occurs in some \(M_c\) with weight at least \(1/4\). Thus \(\mathbb E_i e^{t p/8}\le e^{Ck}\). Integrating the tail bound \(\min(1,e^{Ck-x/8})\) for \(t p>x\) gives \(\|t p\|_{L^a}\le C_a k\), proving (9).

### 5. A finite curl space at a free boundary

Choose a matched pair of endpoint faces from (5) and take one patch in each of the two incident arms. The patches have \(\ell^3\) spatial sites arranged as a cube and \(\ell+1\) times \(0,\ldots,\ell\) inward from their respective free ends. Put the chosen spatial face near the spatial center in each patch. The assumptions on \(r,n\) allow both embeddings. The arms are distinct since \(q\ge2\), and their endpoint variables remain distinct at positive heat times. In each patch use all internal faces with weight \(w=1\) except for the magnetic faces at time zero and at depth \(\ell\), both weighted by \(1/2\). Use \(\langle\ ,\ \rangle_w\) and \(\|\ \|_w\) for the weighted sums over scalar face and color indices. All projections in this section use that metric. For two patches use the orthogonal direct sum, regardless of their statistical dependence.

Let \(d_B\) be the full link-to-face incidence on a patch, componentwise in color. A test link is allowed unless it lies tangent to a spatial side or tangent to the top plane at depth \(\ell\). In particular spatial links on the plane of depth zero are permitted away from the sides. Extend test fields by zero on all forbidden links and denote the restricted curl by \(d\). Every incident Wilson face of a test link is in the patch with the correct action coefficient. In particular top magnetic faces have zero restricted curl, so their half weight creates no integration-by-parts term. At the true endpoint only one ordinary arm is incident. Its extra seam interaction will be treated as a separate bounded derivative.

Let \(\Pi\) project onto \({\rm ran}\,d\), and \(P=I-\Pi\). In one patch with the three colors,
\[
  {\rm rank}\,\Pi=9\ell(\ell-1)(\ell-2)^2,\qquad
     d\mathcal R h=h,\quad \|\mathcal R h\|_2\le C\ell\|h\|_w
                        \quad (h\in{\rm ran}\,d) .                 \tag{12}
\]
To prove this, for a test link field \(u\) define the vertex potential
\(v(j,x)=-\sum_{a=j}^{\ell-1}u_0(a,x)\).
It vanishes on the top and the spatial sides. Subtract its gradient from \(u\), preserving the allowed links and making the time component zero. Then the mixed curl is the temporal difference of the remaining spatial component. Summing down from zero spatial field at the top determines these links uniquely and gives the norm bound by Cauchy–Schwarz. This defines a linear right inverse on the range. The curl is injective on the representatives with zero temporal component, whose number of free scalar entries is the displayed rank. Specifically each of three spatial directions has \(\ell-1\) link positions, \((\ell-2)^2\) transverse positions, and \(\ell\) allowed depths, with three color components.

Work in the actual link integral. In each patch transport to its lower corner by a monotone tree of ordered coordinate paths. Write \(g_v\) for the transport from the corner to \(v\), and
\[
 \widehat U_{vw}=g_v U_{vw}g_w^{-1},\qquad
 \widehat U_f=g_v U_f g_v^{-1},\qquad
 X_f=\sqrt t\,{\rm Im}\widehat U_f,\qquad a_e=\sqrt t\,{\rm Im}\widehat U_e .
\]
Choose independent frame conventions in the two patches. For every fixed finite moment order in either law the uniform face and link estimates are
\[
 \begin{split}
 \|\widehat U_f-1\|_{L^a}&\le C_a\ell^{1/2}/\sqrt t,\qquad
 \|\widehat U_e-1\|_{L^a}\le C_a\ell^{3/2}/\sqrt t,\\
 X&=d_B a+\xi,\qquad
       (\mathbb E\|\xi\|_w^2)^{1/2}\le C\ell^5/\sqrt t .             \tag{13}
 \end{split}
\]
Indeed (9) controls the face distances. Each link appended to the ordered path to its tail crosses at most \(C\ell\) higher steps, giving the second bound by the triangle inequality. Expanding the four hatted factors of a face to first order has imaginary part equal to the oriented sum. The scaled error has second norm at most \(C\ell^3/\sqrt t\) at each face by the fourth moments and bounded link distances. There are \(O(\ell^4)\) scalar entries, giving (13).

### 6. Projected moments and the unobserved remainder

Write \(G=\Pi X\). We need projected moments for the two-patch field together. For \(h,h'\in{\rm ran}\,d\) of weighted norm at most one define \(G(h)=\langle X,h\rangle_w\). Set
\[
                           e_\ell=\ell^5/\sqrt t\le1/\ell .
\]
We claim that every fixed finite moment of \(G(h)\) is bounded independently of all parameters, and the second and fourth joint moments obey
\[
 \begin{split}
 \mathbb E G(h)G(h')&=\langle h,h'\rangle_w+O(e_\ell),\\
 \mathbb E\prod_{i=1}^4G(h_i)
      &=\sum_{\text{three pairings}}
           \langle h_i,h_j\rangle_w\langle h_k,h_l\rangle_w
                                                       +O(e_\ell).  \tag{14}
 \end{split}
\]
The pairing expression uses the two pairs \(\{i,j\},\{k,l\}\) in the selected partition. For any fixed bound on the norms of the tests the constants change only by a fixed factor.

Use one input column for each allowed link and unit color \(b\). It infinitesimally left multiplies \(U_e\) by \(g_v^{-1}b g_v\) at \(e=(v,w)\). Denote the column derivative by \(\partial_{e,b}\). The path to the tail excludes \(e\), so the field is divergence-free in Haar. If the arm is read from its other end, use the reversed time links as the independent Haar coordinates. For \(z=\mathcal R h\) from (12) let \(\partial_z\) be the corresponding real linear combination. Under either law let \(w_{\rm law}\) denote its full positive density against the link Haar variables. For every fixed \(a\ge2\) we use
\[
 \begin{split}
  -t^{-1/2}\partial_z\log w_{\rm law}
            &=G(h)+R_h,\qquad \|R_h\|_{L^a}\le C_a e_\ell,\\
  t^{-1/2}\partial_z G(h')&=\langle h,h'\rangle_w+R_{hh'},\qquad
                          \|R_{hh'}\|_{L^a}\le C_a e_\ell.          \tag{15}
 \end{split}
\]
Here is the count for these estimates.

* Differentiating a face product directly inserts the corresponding color or its negative into the hatted product, up to the remaining hatted links. Replacing the other factors by identity costs \(O_a(\ell^{3/2}/\sqrt t)\) in \(L^a\) after the scale \(\sqrt t\) of \(X\) has been removed. Differentiating its frame instead gives a commutator with \(\widehat U_f\), bounded by \(C|\widehat U_f-1|\), since any single link occurs at most once in the tree path. The matrix \(t^{-1/2}\partial X-d\) can be nonzero only on the four face links and the path to the face base in each output row. Thus it has \(O(\ell^5)\) possible nonzero entries. Its Frobenius norm has \(L^a\) norm at most \(C_a\ell^4/\sqrt t\) by summing the squared entry bounds. Multiplication by \(z\) costs \(C\ell\), giving the second line.
* The derivative of a face price through the frame is zero. In the direct derivative of \(|\widehat U_f-1|^2/2\), the scaled face deviation has \(L^{2a}\) norm at most \(C_a\sqrt\ell\). Replacing the differentiated product by its leading signed imaginary color therefore costs \(O_a(\ell^2/\sqrt t)\) per incidence by Hölder. The resulting main term in the scaled action derivative is precisely the weighted pairing of \(X\) with the incidence column. Each test link has bounded incidence degree. The seam contribution divided by \(\sqrt t\) is at most \(C/\sqrt t\) per link by (3) and the uniform heat bounds, even if the seam joins the two tested arms. Finally \(\|z\|_1\le C\ell^2\|z\|_2\le C\ell^3\), proving the first line.

Here \(O_a\) for a random error refers to its \(L^a\) norm. Apply Haar integration by parts with test \(G(h)^{p-1}\) for even integers \(p\ge2\). If \(M=\|G(h)\|_{L^p}\), formula (15) and Hölder imply
\[
      M^p\le(p-1)(1+C_p e_\ell) M^{p-2}
                                   +C_p e_\ell M^{p-1}.
\]
All moments exist at each fixed input by compactness. For \(M>0\) division by \(M^{p-2}\) gives a quadratic bound independent of the input. This proves the needed uniform moment estimates before using them to price errors. Integration by parts next with the linear and cubic products of the other tests proves (14) by the product rule in (15), replacing each resulting second moment by the first line of (14).

For one patch the weighted mean square of \(X\) is at most
\[
             \mathbb E\|X\|_w^2
                 \le 9\ell^4+C\ell^4\sqrt{\log\ell/\ell}.          \tag{16}
\]
Indeed \(|X_f|^2\le2t p_f\). For each orientation and depth the number of internal faces is at most \(\ell^3\) and their prices have the same expectation at every spatial position, by spatial translation of the full law. Use (9) with the two magnetic half weights at the ends of this patch. On the other hand summing (14) on an orthonormal basis of the range of \(\Pi\) in this patch gives \(\mathbb E\|G\|_w^2={\rm rank}\,\Pi+O(\ell^4 e_\ell)\). Orthogonal subtraction, (12) and (13) imply
\[
      \mathbb E\|P X\|_w^2\le C\ell^4\rho_\ell^2,\qquad
      u=P d_B a,\qquad
      \mathbb E\|u\|_w^2\le C\ell^4\rho_\ell^2,\qquad
          P X=u+P\xi .                                              \tag{17}
\]
In particular the same bound applies separately on both sides of a seam without any assumption of a measured covariance between the sides.

### 7. Reflection and conversion to a boundary price

The field \(u\) in (17) is a difference of two exact box curls, so its next exterior difference vanishes on internal cubes. It is also orthogonal in the weighted metric to every allowed curl, giving the weighted adjoint equation on all allowed links. Reflect across the plane of depth zero, extending the magnetic faces evenly and the mixed faces oddly, with a mixed face of lower time \(j\) reflected to lower time \(-j-1\). In a box centered near the target face and a fixed fraction of \(\ell\) away from the spatial sides and the two reflected top planes, the extension is closed and has zero ordinary curl adjoint. Indeed every cube lies on one side of the plane, and the pairing of the extended field with the curl of a compactly supported link test there equals twice the weighted pairing in the half box with the symmetrized test. On the fixed plane the factor two cancels the magnetic weight \(1/2\). Reflection commutes with incidence with the chosen orientation signs. The argument uses all bottom test links away from the lateral boundary.

Each scalar component is therefore lattice harmonic there. The sum of the products of exterior difference and its adjoint on faces in the two adjacent degrees is the scalar positive nearest-neighbor Laplacian, as one sees by exterior multiplication and contraction with the Fourier difference vector. For any such component \(v\) at the central target the interior estimate is
\[
                            |v_i|\le C\ell^{-2}\|v\|_2 .             \tag{18}
\]
Here the right side can use the whole local box of harmonicity. We recall a proof as in YM-R272 Section 3. Sum the harmonic equation by parts against a smooth lattice cutoff times \(v\), using the test \(\chi^2 v\). The edge identity
\[
  (v_x-v_y)(\chi_x^2v_x-\chi_y^2v_y)
      =(\chi_x v_x-\chi_y v_y)^2-v_x v_y(\chi_x-\chi_y)^2
\]
bounds the first difference on a smaller box by \(C\ell^{-1}\|v\|_2\). Iterate through order three on nested interior boxes since differences are harmonic further inside. Choosing a final cutoff equal to one at the target with \(j\)-th differences \(O(\ell^{-j})\) gives the same bounds for the cut-off function extended by zero, by the difference product rule. In normalized Fourier variables on \(\mathbb Z^4\) put \(\omega=\sum_\mu |e^{ik_\mu}-1|^2\). Parseval bounds the integral of \((1+\ell^2\omega)^3|\widehat{\chi v}|^2\) by \(C\|v\|_2^2\), and \(\int(1+\ell^2\omega)^{-3}\le C\ell^{-4}\). Fourier inversion and Cauchy–Schwarz give (18). The margins for the finitely many boxes can all be fixed fractions of \(\ell\).

The norm of the reflected field needed here is at most a constant times its weighted box norm. Thus for every scalar color component of a target face (13), (17) and (18) give
\[
            \|X_i-G_i\|_{L^2}
                 \le C\ell^{-2}(\mathbb E\|u\|_w^2)^{1/2}
                       + C(\mathbb E\|\xi\|_w^2)^{1/2}
                 \le C\rho_\ell .                                  \tag{19}
\]
For the single coordinate \(G_i\) the test in (14) is \(h_i=\Pi(\delta_i/w_i)\), of norm at most \(\sqrt2\). Tests from different patches are orthogonal even when the law couples the patches.

The explicit constant in (5) follows from the deterministic estimate
\[
                          \|h_i\|_w^2=1+O(\ell^{-4})                \tag{20}
\]
for a boundary magnetic component near the spatial center. To verify it, use the infinite half-space with magnetic weight \(1/2\) at depth zero and one elsewhere. Let \(\Pi_+\) be the projection onto the closure of finite curls in this metric. The allowed patch curls extend by zero to this subspace since all incident faces are included and their top magnetic components are zero. The extension preserves the norm, including at the top where the weight convention for a general box field differs. Thus the extended \(h_i\) is the orthogonal projection onto this smaller subspace of the same vector \(e_i^w=\delta_i/w_i\).

Write \(\|\cdot\|_+\) for the infinite half-space norm. Then \(\|\Pi_+ e_i^w\|_+^2=1\). Extend the test with the indicated reflection signs, counting each boundary magnetic face just once. Divide every value, including each boundary value, by \(\sqrt2\). This is an isometry to the reflection-fixed full-space subspace. It identifies the closed curl spaces there, since finite half-space curls extend by reflection of their links and finite full-lattice approximations can be symmetrized. In full space the per-color curl projection symbol is \(d(k)d(k)^*/\omega(k)\) off the single zero frequency, where \(d(k)\) is exterior multiplication by the vector of Fourier differences on links. This is verified by taking the orthogonal complement of the kernel of the adjoint multiplier. It has rank three. Its diagonal on a given spatially and temporally translated face of a fixed orientation is \(1/2\) by permutation symmetry among the six orientations. The boundary vector \(e_i^w\) maps to \(\sqrt2\delta_i\) under the isometry, proving the value one.

The difference \(z=\Pi_+ e_i^w-h_i\) is closed in the patch and orthogonal to all its allowed curls. It obeys the same reflected harmonic estimate (18). Since the two projected spaces are nested in the infinite half-space, while the finite patch underweights its last magnetic faces, we have
\[
 \|z\|_+^2=\langle z,e_i^w\rangle_+=z_i
        \le C\ell^{-2}\|z|_{\rm patch}\|_w
        \le C\ell^{-2}\|z\|_+ .
\]
The first inequality uses (18) in the patch where the unweighted norm is at most \(\sqrt2\) times the weighted one. The top weight discrepancy does not affect orthogonality to any allowed patch curl since that curl vanishes on the affected faces.
This proves (20) by orthogonal subtraction. This deterministic part uses the infinite lattice only to evaluate the local projection coefficient, with no limit theorem for a random field required.

Now let \(f,f'\) be the two matched magnetic faces on opposite sides of one seam. In either law the last line of (9) gives all fixed moments of \(X_f,X_{f'}\) bounded uniformly. The identity \(2t p_f=|X_f|^2+t p_f^2\) replaces \(t p_f\) by \(|X_f|^2/2\) with \(O(1/t)\) error in every fixed finite moment norm. Replacing the four scalar factors in \(|X_f|^2|X_{f'}|^2\) by those of \(G\) changes the expectation by \(O(\rho_\ell)\). Apply (19) on one difference at a time and the bounded sixth moments of the other three factors by (9) and (14). In the fourth moment of \(G\) the two cross pairings vanish at leading order by orthogonality of the two patch subspaces. Equations (14) and (20) give
\[
       \mathbb E_i[t p_f\,t p_{f'}]
          =\tfrac14\sum_{a,b=1}^3 \|h_{f,a}\|_w^2\|h_{f',b}\|_w^2
                                    +O(\rho_\ell)=9/4+O(\rho_\ell).
\]
This proves (5). No separate sign or independence assertion for the original two endpoint prices is used.

### 8. The corrected interaction and the trace

We give the expansion inputs for (4) explicitly. In YM-R281 (6)–(7), group terms of the seam log by total degree \(j\) in the nonconstant link heat factors. After subtracting the separate boundary terms as in (3), any \(4\le j<n\) is bounded in absolute value by a bilinear price sum with a nonnegative matrix of row and column sums at most \(C j^{18}Q^j\). This is the termwise estimate in that proof, from separate conjugations and two differentiations in each field. All \(j\ge n\) together cost at most \(8VQ^n\). On either measure in (4), Cauchy–Schwarz and the last line of (9) bound every paired price expectation by \(C/t^2\), even for nonmatching spatial positions. Therefore the total expected absolute contribution for \(j\ge5\) is at most
\[
                       C V Q^5/t^2+8VQ^n .                         \tag{21}
\]
The sum over \(j<n\) here uses \(Q\le Q_*\le1/2\). The constants include the fixed \(D\) of YM-R281.

Degree four consists only of elementary squares, since every selected edge support has no leaves and the spatial period is at least eight. No lower positive degree contributes to the log. On the four chosen edges the lowest heat term is \(e^{-12s}\) times the tensor product of degree-one sphere projections followed by site averaging. The site-invariant part in this product space has dimension one. A tree gauge on the square reduces its function to a conjugation-invariant linear coordinate of the remaining link, proportional to its real part. Conversely \(f_p(x)={\rm Tr}(U_p(x))\) is linear on each of the four link quaternions separately, and is invariant. It has squared norm one by Haar distribution of the holonomy. The projected kernel is therefore \(e^{-12s} f_p(x) f_p(y)\). The four-term difference in (3) changes this to \(4 e^{-12s}p(x)p(y)\).

The other terms on the same square have a factor of harmonic degree at least two and the other three of degree at least one. Their derivatives through order four are \(O(e^{-17s})\), by the differentiated convergent sphere heat series of YM-R281 Section 3 and \(8+3+3+3=17\). In a square tree gauge the only nonidentity coordinate is the chord holonomy. The first derivative at identity in either argument vanishes by its independent conjugation symmetry. Integrating the mixed second derivative in each argument along the two chord geodesics gives a bound \(C e^{-17s}p(x)p(y)\) after subtraction. Indeed the geodesic length squared is bounded by a constant times the price. The expected absolute sum of these errors in either law is \(O(Ve^{-17s}/t^2)\).

There are \(3V\) spatial plaquettes. By (5) the leading mixed contribution to the expectation on any seam in either law is
\[
        4 e^{-12s}\frac{3V}{t^2}\left(\frac94+O(\rho_\ell)\right)
                           =27\alpha_s+O(\alpha_s\rho_\ell).
\]
Combining with (21) and the higher harmonics on the square proves the same estimate for the upper and lower expectations in (4), with total error bounded by the right side of (1). Since \(q\le6\), (4) proves (1).

Finally positivity gives \(0\le\log N(s)\le 2\log Z_2(s)-\log Z_4(s)\) and \(\log(1+C(s))\ge0\) by Cauchy–Schwarz. The latter log is \(\log Z_2+\log Z_6-2\log Z_4\). In these two combinations both \(q\log J_s\) and \(27q\alpha_s\) cancel. The result follows without bounding an exponential moment of a centered interaction by an expression growing like \(e^{C\alpha_s}\).

## Not done / not checked

GAP: The growing window in (2) still has heat time tending to infinity on the logarithmic trajectory. The estimate does not establish small trace curvature at earlier times. Uniform bounds on each boundary interaction separately do not remove the remaining factor \(\alpha_s\). No occurrence of the physical seed, continuum construction or mass gap is proved.

## Resume here

Check the pressure comparison first, especially the normalization in (8) with one pinned initial array, then the spatial projection with an actual joined seam in (11). Separately check the relative curl space at a free boundary, the weighted pointwise harmonic bound, and the use of moment estimates under the joined law in (21). Any extension to smaller heat times needs a stronger comparison of the two expectations in (4), or a different treatment of their common fluctuations.
