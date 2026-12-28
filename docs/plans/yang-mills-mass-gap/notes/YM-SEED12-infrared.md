# YM-SEED12. A projected infrared test for the signed Wilson pairing

## Result

Take the ordinary empty-mask Wilson experiment of SEED4 and the signed middle integral B of SEED9. For fixed macroscopic readings \(A=A(X)\), \(C=C(Y)\) let \(G_c=G(A;C)\) be the binary test of §1 on their actual joint distribution. Write
\[
         D=I(X;Y)-I(A;C).
\]
Then
\[
  G_c-2\eta\le B\le G(X;Y)
       \le G_c+\frac{32}{27}D-\mathcal R,\qquad \mathcal R\ge0 .    \tag{1}
\]
Equation (5) gives the **exact signed correction** before the upper comparison. The universal coefficient \(32/27\) is sharp, including for positive laws with arbitrarily small coarse signal. Section 3 bounds the actual projected force pairing through an intermediate channel as a separate option.

The new Wilson input can be specified by just two inequalities. One sufficient allocation is
\[
 \boxed{G_c\le4\cdot10^{-6},\qquad D\le6\cdot10^{-6}.}               \tag{2}
\]
Section 4 supplies a finite sufficient bound for D through conditional annular predictions of fresh faces. It has one surface count and no positive power of the bare coupling outside the prediction errors. Both inequalities in (2) remain open on the issued family.

There is a fixed finite macroscopic reading for which the **massless three-color Gaussian curl** on the same periodic lattice has \(G_c>1/50000\) for all sufficiently large sides with \(i=\lfloor s/4\rfloor,\ j=\lceil3s/4\rceil\). It uses one radial squared flux on each of two parallel facets. Even the middle signed heat integral in the comparison model exceeds the SEED4 threshold. Thus the first inequality alone asks for an improvement over the massless prediction at this geometry. Merely propagating the short-scale power law of SEED11 would not supply it.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for earlier inputs. Three parallel author-side analyses contributed the projected binary inequality, the intermediate projection and the free-field control. No acquisition or code validation.

## Evidence and dependencies

SEED4 at 87a1416d0 with clarification 51ce10b78 supplies the heat endpoints and one-face moment. SEED5 at 075e8235a gives the Laplace subtraction for force scores. SEED6 §6 gives the fresh face ordering, SEED9 at cb91f99db the signed pairing, and SEED11 at 9ba1cd175 the microscopic benchmark. GLUE10 §§1–2 consider massless core correlations for different geometry. The benchmark here uses the actual cubic aspect and the two-alternative normalization.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 9ba1cd175:"$N/YM-SEED9-two-ended.md" | sed -n '45,68p'
git show 9ba1cd175:"$N/YM-SEED4-first-mask.md" | grep -n 'G_u=\|G_0=\|G(C;D)'
git show 9ba1cd175:"$N/YM-SEED11-propagated.md" | head -9
~~~

### 1. What is projected

Use fundamental SU(2) with ordinary periodic density proportional to \(\exp[-\beta\sum_f(1-\operatorname{ReTr}U_f/2)]\) against product probability Haar on positive links, on the \(4s,8s,8s,8s\) torus. The skin \(\partial_i\) reads every positive link anchored on the one-anchor boundary of \([-i,s-1+i]^4\). Take \(X=\partial_i,\ Y=\partial_j\) for \(0\le i\le\lfloor s/4\rfloor,\ \lceil3s/4\rceil\le j\le s\), \(s\ge8,\ \beta\ge1\). Use \(\eta=10^{-6},\ \epsilon=1/150000\), and the precise heat endpoints
\[
  n_*=108s^3,\qquad u_0=\eta/(18\beta n_*),\qquad
  U=\max\{(26/3)\log 2,\ (126\log 2+\log(n_*/(\eta\beta^2)))/12\}.
\]

For two readings with marginals \(\mu,\nu\) write \(t=dP_{XY}/d(\mu\otimes\nu)\), with \(t'=t(x,y')\). Let \(E_0\) use \(\mu(dx)\nu(dy)\nu(dy')\). Then
\[
      G(X;Y)=E_0 F(t,t'),\qquad
      F(t,b)=\frac{(t-b)^2}{2(t+b)} .                              \tag{3}
\]
Equivalently draw a fair sign J, two independent candidate Y values and an X conditional on the selected candidate. Then G is the expected square of the posterior sign mean given all three observations. Coarsen each reading by its own map, the same one for both Y alternatives. Coarse G is the squared norm of the projected posterior sign. These statements include additional independent random seeds if attached to their respective readings first.

With \(Z_u\) obtained from X by independent round \(\Delta/2\) heat, the SEED9 integral is
\[
 B=G(Z_{u_0};Y)-G(Z_U;Y),\qquad
             0\le G(X;Y)-B\le 2\eta .                             \tag{4}
\]
Here the signed terminal operator in SEED9 keeps the common score subtraction. Equation (4) is its integrated identity by SEED4 (4)–(5) and SEED5 (1). We project the entire zero-time binary experiment and pay the two endpoint differences once. This avoids assuming that a nonlinear projection commutes with heat. Sections 1–2 use only the stated two-sided law. In particular the projected experiment need not be Markov.

In (2) the right side of (1) is at most \((4+64/9)10^{-6}<2\epsilon-\epsilon^2-2\eta\). Thus it suffices even for the middle test. A direct bound on \(G(X;Y)\) may instead use \(2\epsilon-\epsilon^2\) by SEED4 (2)–(3).

### 2. The correction for discarded observations

Let \(\tau=E_0[t\mid A,C]\) be the lifted coarse likelihood. Write \(\tau'=\tau(x,y')\). Define
\[
 \begin{split}
 \mathcal R&=2\int_0^\infty\int
   \left[\int(t e^{-\lambda t}-\tau e^{-\lambda\tau})\,d\nu\right]^2
                                                d\mu\,d\lambda,\\
 G(X;Y)-G_c
       &=E_0\frac{4(\tau')^2(t-\tau)^2}
                    {(\tau+\tau')^2(t+\tau')}-\mathcal R .          \tag{5}
 \end{split}
\]
In particular the residual is nonnegative by the posterior projection interpretation. The subtraction in (5) keeps a response shared among alternatives at the same x.

To verify it, split \(F(t,b)=(t+b)/2-2tb/(t+b)\). The last kernel without the coefficient equals \(\int_0^\infty t e^{-\lambda t} b e^{-\lambda b}\,d\lambda\). Expand the difference of the two quadratic forms at fixed x around the coarse law, then average. This gives
\[
 G-G_c=2 E_0[F(t,\tau')-F(\tau,\tau')]-\mathcal R.
\]
The tangent \(F_1(\tau,\tau')(t-\tau)\) averages to zero because the coefficient depends only on the two coarse labels and the independent third reading. Subtraction of this tangent gives the rational term in (5). The positive square integrals are finite since the corresponding diagonal and cross kernel integrals are bounded by the first moments.

For \(x,b>0\),
\[
       2F_{11}(x,b)=8b^2/(x+b)^3\le (32/27)/x ,
\]
by maximizing at \(b=2x\) for fixed x. Compare the two Taylor remainders with the same tangent convention, the second for \(x\log x\). Since \(E_0[t\log(t/\tau)-t+\tau]=D\), this proves (1).

For sharpness take independent reference marginals each consisting of a rare coarse bit with probability \(\alpha\) and an independent fair sign. On the four bit pairs put
\[
 \tau_{11}=1/2,\quad \tau_{10}=\tau_{01}=1+\alpha/[2(1-\alpha)],
 \qquad \tau_{00}=1-\alpha^2/[2(1-\alpha)^2].
\]
The weighted row and column sums are one. Perturb by \(t=\tau+z\,1_{11}\sigma\sigma'\) using the two fine signs. For \(\alpha<1/2,\ |z|<1/4\) this is positive and has the same marginals. As z tends to zero at fixed \(\alpha\), \(D\sim\alpha^2 z^2\) and \(\mathcal R=O_\alpha(z^4)\) by sign averaging and exponential decay in \(\lambda\). The main term divided by \(\alpha^2 z^2\) tends to the mean of \(4b^2/(1/2+b)^3\) for b drawn from row 1 of \(\tau\) with the reference column weights. Sending \(\alpha\) to zero gives \(32/27\), while \(G_c\to0\). This is a probability example only.

### 3. Projecting inside the actual signed pairing

Here is an alternative if the available coarse tensor lives between X and Y. Let T be a finite randomized observation of an intermediate skin \(\partial_k,\ i+2\le k<j\), with fresh randomness independent given that skin. Take a fixed channel at all heat times. At \(Z_u=z\) use the true posterior \(\pi\) of Y, and the SEED9 (2) operator \(\mathcal L\) for the continuous kernel. Explicitly, with \(t_y=p(z\mid y)/p(z)\),
\[
 \mathcal L f(y)=\frac2{t_y}\int
       \frac{2t_y^2t_b^2}{(t_y+t_b)^3}\,[f(y)-f(b)]\,d\nu(b),
      \qquad 0\preceq\mathcal L\preceq(16/27)I\quad\text{in }L^2(\pi).
\]
Let S be the original X force of SEED9. In the integrated norm \(\|f\|^2=\int_{u_0}^U E|f|^2\,du\), define
\[
 v=E[S\mid Z_u,Y]-E[S\mid Z_u],\quad
 f_T=E[S\mid Z_u,T]-E[S\mid Z_u],\quad q=E[f_T\mid Z_u,Y].
\]
Then \(B=\|\mathcal L^{1/2}v\|^2\). For \(B_T=\|\mathcal L^{1/2}q\|^2\) one has
\[
 |\sqrt B-\sqrt{B_T}|\le
 \sqrt{\tfrac{16}{27}\,D_T},\qquad
 D_T=2[I(Z_{u_0};Y\mid T)-I(Z_U;Y\mid T)]\le2I(X;Y\mid T).         \tag{6}
\]
Indeed \(v-q\) is the conditional projection given \(Z_u,Y\) of
\(E[S\mid Z_u,Y,T]-E[S\mid Z_u,T]\).
The latter vector has integrated squared norm \(D_T\) by conditional heat dissipation. The fixed channel on the intermediate links has zero X derivative. Jensen and the operator bound give (6). A coarse T need not separate X from Y.

At fixed z write \(p_a=P(T=a\mid z)\) and \(r_a(y)=P(T=a\mid z,y)/p_a\) for positive masses. With \(f_a\) the value of \(f_T\) at a, \(q(y)=\sum_a p_a(r_a(y)-1)f_a\). Therefore \(B_T\) is the integrated contraction of the vectors \(\sqrt{p_a} f_a\) with the finite matrix
\[
         \left[\sqrt{p_ap_b}
            \langle r_a-1,\mathcal L(r_b-1)\rangle_\pi\right]_{a,b}.
\]
This uses the actual likelihood and signed subtraction at Y. It need not equal the answer for a chain obtained by replacing the entire intermediate skin by T. For example, independent bits in T seen separately by X and Y can have strongly predictive individual channels and zero q. The intermediate experiment in this section and the endpoint experiment of (1) are separate sufficient tests.

### 4. A Wilson bound on the residual information

Use the unheated law for (1). With deterministic A,C, the chain rule gives
\[
 \begin{split}
 D&=I(X;Y\mid C)+I(X;C\mid A)\\
  &\le I(X;Y\mid C)+I(Y;X\mid A).                                  \tag{7}
 \end{split}
\]
Alternatively one may calculate the exact second term directly. The following bound applies to either term of the upper sum and also to \(I(X;Y\mid T)\) in (6).

Write the generic cost as \(I(L;O\mid P)\). Here L is the skin being revealed, O the other skin, and P a channel of the opposite skin or of an intermediate one. Require the vertex set of L disjoint from the pin support. Use the SEED6 §6 fresh-square order on L. In that order an edge reaching a new vertex costs no conditional information by the independent gauge there, even at a partial history and given O. For each chord e the previous readings make its change to the fresh face product w Haar preserving. Let \(\mathcal H_e\) comprise P and the previous L links. Under this history let p be the conditional density of w and \(p_o\) that given O as well. The chain increment is \(E_{\mathcal H_e,O}D_{\rm KL}(p_o\Vert p)\).

A density for w given the history and any additional readings that do not use e is bounded by
\[
   \Lambda=c_\Lambda\beta^{3/2},\qquad
   c_\Lambda=16e^{1/2}6^{3/2}.
\]
This follows from the vMF one-link conditional with field length at most \(6\beta\) and mixing as in SEED6. For w fixed define the attenuation
\[
 \delta_e(\mathcal H_e,w)
    =\frac{\operatorname{Var}_{O\mid\mathcal H_e}p_O(w)}
                   {\Lambda p(w)}\ \in[0,1].
\]
It can be bounded using the actual transfer through the intervening annuli. For instance, start from the analogous density given a separating skin and this history. Its centered prediction given O is \(p_O-p\) by separation. The starting squared norm is at most \(\Lambda p\). Thus \(\delta_e\) is bounded by the product of squared centered conditional expectation norms across the chosen chain, **at this history**. The pin on an intermediate skin should be included at its location in the chain. The likelihood of each side-specific history factors there. One may keep just the actual direction instead of taking operator norms.

For \(0<q_0<1\) put
\[
 \begin{split}
 b&=\beta(1-q_0)/(2q_0),\qquad
 J(b)=\int e^{-bc(w)}dw,\qquad c(w)=1-\operatorname{ReTr}w/2,\\
 r_e&=E_{\mathcal H_e}\int\delta_e(\mathcal H_e,w)
                                      e^{-bc(w)}dw/J(b).
 \end{split}
\]
This uses the actual history law and one independent auxiliary face test, without a lower density cutoff. Then
\[
 I(L;O\mid P)
 \ \le\ \sum_{\text{chords }e}
 \frac{512^{1-q_0}}{q_0}
 \left[64 e^{1/2}\left(\frac{12q_0}{1-q_0}\right)^{3/2} r_e\right]^{q_0}.
                                                                    \tag{8}
\]
Here \(dw\) is probability Haar and all unmarked expectations over histories use the original field.

At fixed history and w, size-bias the conditional O law by \(p_O(w)/p(w)\). Jensen for the log yields
\[
 E_{O\mid\mathcal H_e}[p_O(w)\log(p_O(w)/p(w))]
 \le p(w)\log(1+\Lambda\delta_e/p(w))
 \le \frac{\Lambda^{q_0}}{q_0}p(w)^{1-q_0}\delta_e^{q_0}.
\]
In the final integral over history and Haar w, write the product as
\((p e^{\beta c(w)/2})^{1-q_0}(\delta_e e^{-bc(w)})^{q_0}\).
Hölder gives the two factors \(512^{1-q_0}\) by the **unconditional** SEED4 (6) and \([J(b)r_e]^{q_0}\). Indeed w in the first integral is an actual original elementary face after restoring the previous links. Using \(J(b)\le4 b^{-3/2}\) proves (8), including \(b<1\) by \(J(b)\le1\). The constants are independent of the number of possible pin values and the bound holds for each chosen exponent. The one-link cap alone would have carried a power of \(\beta\).

This is a directional sufficient condition, with all unresolved effects in \(r_e\). For example if the sum in (7) has n contributing chord terms, a sufficient uniform target for the residual in (2) is
\[
 r_e\le\frac1{64e^{1/2}(12q_0/(1-q_0))^{3/2}}
          \left(\frac{6\cdot10^{-6}q_0}{n\,512^{1-q_0}}\right)^{1/q_0}.
\]
The summed version allows different exposures. A small number of well-controlled chords alone would be insufficient.

### 5. A fixed physical-scale reading and a direct rejection test

Take \(i=\lfloor s/4\rfloor,\ j=\lceil3s/4\rceil,\ m=s+2i,\ d=j-i\). On the positive time facet of X take the spatial 12-plaquettes based at \(-i+(n_1,n_2,n_3)\) in spatial coordinates with
\[
        0\le n_j\le m-2,\qquad
        w_n=c_m\prod_{j=1}^3\sin(\pi(n_j+1)/m),\qquad
                                    \sum_n w_n^2=1 .               \tag{9}
\]
Use the translated patch on Y, displaced in time by d with the same spatial coordinates. All required tangential links lie on the respective skin. The smearing width and the separation are both comparable to s.

One precise Wilson channel uses coordinate paths in spatial order from the lower corner in each plane separately. For each spatial plaquette transport its product to the corresponding corner with that path, take its imaginary quaternion part, and sum the vectors with weights (9). Call the sum L and set
\[
       f=\frac{|L|^2/v-3}{\sqrt6},\qquad v=E|L|^2/3 .
\]
The variance scale is fixed by the unconditioned one-plane marginal at that regulator. It is positive, since the finite Wilson density is positive. With all other links at identity one can vary a rim edge belonging to a single selected 12-square, whose weight is positive. The norm removes the independent corner gauges. For example take A and C to be their respective f readings clipped in magnitude at \(10^6\) and rounded toward zero on a \(10^{-6}\) grid. This is a fixed finite alphabet as s grows. Smaller alphabets or other smoothings require their own estimates. The area bounds in §4 do not assume that bare tree paths faithfully preserve long-distance information. If these paths lose the signal, D in (1) still charges the unresolved part.

For any functions \(a(A),b(C)\) with zero marginal means and finite displayed moments, test the binary posterior by \(a(A)(b(C_+)-b(C_-))\), where the subscripts denote candidates. Cauchy–Schwarz gives
\[
           G_c\ge
     \frac{(E[a b])^2}{E[a^2b^2]+E[a^2]E[b^2]}.                   \tag{10}
\]
Here paired terms use the actual joint law. This follows by multiplying the trial by the label J and averaging, then computing the trial second moment under its mixture. The same formula works with only b centered, since the independent candidate then has zero mean. A zero denominator gives no test. In particular (2) requires an inequality between a physical-scale connected correlation and explicitly normalized joint moments. Any such lower witness also tests the original B via (1) with the endpoint allowance.

### 6. Massless calibration on the same box and separation

Use three independent real Gaussian linear curls on the same torus. In each color let the covariance be \(\beta^{-1}\Pi\) where \(\Pi\) projects onto the range of periodic lattice curl. This removes the harmonic mode. Read the tangential face curls on each skin, meaning those elementary faces lying entirely in a facet with all their links on the skin. Use the same spatial arrays (9) without color transport in this linear model. The radial test is invariant under an independent global color rotation on each plane. This is a control with additive curls. We do not identify its gauge group or observation channel with the nonlinear one.

Write \(\rho\) for the correlation of one color of the two sums. Let \(k\) be a spatial Fourier mode with coordinates \(2\pi n/(8s)\), and use
\[
  t=\sqrt{\kappa},\qquad \kappa=\sum_j4\sin^2(k_j/2),\qquad
  \omega=2\operatorname{arsinh}(t/2),\qquad
  \kappa_{12}=\sum_{j=1}^2 4\sin^2(k_j/2).
\]
In this section only, t denotes momentum magnitude. Let \(E_w\) average against the squared unitary Fourier coefficients of (9). The 12-face symbol of the curl projection is \(\kappa_{12}/(\kappa+2-2\cos k_0)\) at nonzero four-momentum. At spatial zero the numerator vanishes and the whole mode contributes zero. Periodizing the infinite normal Green function of SEED11 §1 gives the following weight for the variance and the multiplier for the covariance at \(t>0\):
\[
 \frac{\kappa_{12}}{2\sinh\omega}\coth(2s\omega),\qquad
     r_d(t)=\frac{e^{-d\omega}+e^{-(4s-d)\omega}}{1+e^{-4s\omega}} .
\]
The common \(1/\beta\) cancels. By permutation symmetry in the three spatial coordinates one may replace \(\kappa_{12}\) by \(2\kappa/3\) in the sums. Thus \(\rho\) averages \(r_d\) with weight proportional to \(t\coth(2s\omega)/\sqrt{4+t^2}\) on positive t. Since \(r_d\ge e^{-dt}\) and the multiplier of t in that weight is decreasing, comparison of monotone functions under the t-size-biased law and Jensen yield
\[
                     \rho\ge\exp[-d\,E_w t^2/E_w t].              \tag{11}
\]

Here are elementary constants for this actual geometry. The Dirichlet sine eigenvalue gives \(E_w t^2=12\sin^2(\pi/(2m))\), so \(s^2 E_w t^2\to4\pi^2/3<13.18\). For a fixed integer n, the one-dimensional squared Fourier weight converges to
\[
       w_n^{(1)}=\frac{3}{2\pi^2}
                \frac{\cos^2(3\pi n/16)}{(1-9n^2/64)^2}.
\]
Indeed rescale the spatial period to 8 and use the Riemann sum for the cosine profile centered on an interval of length \(3/2\), divided by its second norm and \(\sqrt8\). Translation changes only phase. By the Euclidean norm bound \(t\ge\sum_j|2\sin(k_j/2)|/\sqrt3\), keeping \(n=\pm1,\ldots,\pm6\) in each marginal gives
\[
 \liminf s E_w t\ \ge\ \sqrt3\,\frac{3}{4\pi}
          \sum_{n=1}^6\frac{n\cos^2(3\pi n/16)}
                              {(1-9n^2/64)^2}>2.64 .
\]
For reproducibility the squared cosines are at least
\((.690,.146,.038,.500,.960,.850)\) by the half-angle identities. The six summands are at least \((.93,1.52,1.61,1.28,.75,.30)\), with sum at least 6.39. Use \(\sqrt3>1.732,\ \pi<22/7\). Since \(d/s\to1/2\), (11) gives
\[
                   \liminf\rho\ge e^{-13.18/(2\cdot2.64)}
                                  >e^{-5/2}>2/25 .                 \tag{12}
\]

For the two standardized three-color Gaussians take the radial f,g of §5. Their variances are one and \(E[fg]=\rho^2\). Moreover
\[
              E[f^2g^2]=1+\tfrac83\rho^2+\tfrac{10}3\rho^4 .
\]
For example \(f^2=1+\sqrt{8/3}\,f+H_4\), where the fourth-degree Gaussian chaos has squared norm \(10/3\) by the chi-square moments. The second-order part is radial by rotation invariance, and Gaussian regression on these two degrees gives multipliers \(\rho^2,\rho^4\). Thus (10) on the unrounded observations gives at least \(\rho^4/(2+8\rho^2/3+10\rho^4/3)\).

The lower bound still exceeds \(1/50000\) for the finite alphabet of §5. Let \(f',g'\) denote the rounded values. Their pointwise magnitudes can only decrease. The second-norm errors are below \(\zeta=4\cdot10^{-6}\) by \(E f^4=E g^4=7\) and the clipping and grid thresholds. Use \(a=f'\), \(b=g'-Eg'\) in the trial. The trial computation of (10) only requires b centered. The numerator before squaring is at least \(\rho^2-2\zeta-\zeta^2\). Its denominator is at most \(2+8\rho^2/3+10\rho^4/3+2\sqrt7\,\zeta+\zeta^2\) by Cauchy–Schwarz and the pointwise bounds. The ratio of these bounds after squaring the numerator is increasing in \(\rho^2\) for \(\rho\ge2/25\), by differentiation. At \(2/25\) it exceeds \(1/50000\). This proves the strict coarse rejection for sufficiently large s.

### 7. The middle heat interval on the Gaussian control

Independently add real Gaussian noise of variance u to each observed X face component, the Euclidean heat counterpart of the Wilson link observation. Write \(B_{\rm free}=G(Z_{u_0};Y)-G(Z_U;Y)\) at the same numerical heat endpoints. This comparison does not use the Wilson high-heat theorem for the Euclidean model.

The one-color smeared variance before heat is at least \(c/(\beta s)\) by the preceding variance symbol, keeping the fixed mode \((1,0,0)\) with positive limiting weight. The added variance at \(u_0\) for the unit-norm profile is \(O(1/(\beta s^3))\). Thus the lower bound \(\rho>2/25\) eventually still holds for the test normalized by its own noisy variance, and \(G(Z_{u_0};Y)>1/50000\).

For the upper endpoint, write \(C_{\rm pred}=\operatorname{Cov}(E[X\mid Y])\) in the Gaussian law. Then
\[
  G(Z_U;Y)\le2I(Z_U;Y)\le U^{-1}\operatorname{tr} C_{\rm pred}
                                      \le C(\beta U)^{-1}s^{-1/2}. \tag{13}
\]
The first bound follows by testing the fair sign and using Pinsker against its prior. The sign information is at most \(I(Z_U;Y)\) by comparison with the unconditional observation density in both alternatives. The second bound is the Gaussian log determinant estimate with conditional noise covariance at least \(UI\).

For the last step, in the white-noise representation every face contributes \(\beta^{-1}\) times the squared projection of \(\Pi\delta_f\) onto the span of \(\Pi\delta_g\) at observed outer faces. A curl supported strictly away from Y is orthogonal to that span. Approximate \(\Pi\delta_f\) by such a curl. On the periodic cochains let \(\Delta\) be the positive scalar lattice Laplacian on components, \(P_0=I-\Delta/32,\ S_n=32^{-1}\sum_{k<n}P_0^k\) and \(n=\lfloor s^{7/4}\rfloor\). With edge-to-face derivative \(d_1\),
\[
              d_1d_1^*S_n\delta_f=\Pi(1-P_0^n)\delta_f .
\]
The equality holds also on harmonic modes. The squared remainder is bounded by \(\|P_0^n\delta_f\|^2\le C(n^{-2}+s^{-4})\) by the finite Fourier sum of \(e^{-c n |k|^2}\), bounding each coordinate sum by one plus its Gaussian integral. Truncate the potential \(d_1^*S_n\delta_f\) to max distance \(s/8\) from f. The discarded one-norm is at most \(C n e^{-c s^2/n}\) by lifting the bounded-step walk and comparing its translates, as in SEED10 §4. Its curl error is negligible in second norm. The retained curl misses Y since \(d\ge s/2\). Summing the \(O(s^{-7/2})\) squared projection bound over \(O(s^3)\) inner faces and colors proves (13). The argument uses only the true joint Gaussian law and allows deterministic linear dependencies among the outer readings.

It follows that
\[
           \liminf B_{\rm free}\ge 1/50000>2\epsilon-\epsilon^2-2\eta .
                                                                    \tag{14}
\]
The calibration is for this specific pair of skins and model. A failed sufficient test on a pair does not rule out a different pair, an average or another proof.

## Not done / not checked

**GAP:** Neither the coarse table in (2) nor the conditional prediction errors in (8) are known to pass at fixed physical L on the running Wilson family. In particular a small covariance for one chosen trial would give no upper bound on the coarse table. The radial test in §5 names an actual channel, with no assertion that this single channel captures all the relevant information. Equation (1) pays for everything it misses. The free calculation tests the scale of the required improvement without extrapolating the microscopic Wilson approximation to a separation comparable to s.

Use \(s=\lceil L/a_{\rm mesh}\rceil\) with the exact integer fit where required in SEED2. All inequalities are evaluated at the same fixed regulator and extend to predetermined averages of costs. For physical use require joint success of all masks in the issued order, for example eventual cutoff success at frequently returned outer indices, with SEED2's other matching, reconstruction, parity and divergence hypotheses. No continuum conclusion follows from this one-mask reduction.

## Resume here

One can refine the finite macroscopic alphabet by several smooth relative flux readings on neighboring patches. The coarse cost increases under refinement, and the residual information decreases. Test both on the same law. In particular one may seek an annular prediction estimate in (8) after excluding the modes already paid for by the coarse table. The massless rejection in (14) gives a separate check against any argument that uses only short-distance Gaussian behavior.
