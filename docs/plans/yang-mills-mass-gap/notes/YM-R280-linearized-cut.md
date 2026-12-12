# YM-R280 | A linear extension from opposite slices into the Wilson heat form

## Result

Take the ordinary periodic fundamental \(SU(2)\) Wilson law \(\mu\) with spatial sides \(2m\), time length \(m=2r\ge4\), spatial site count \(V=(2m)^3\) and plaquette weight \(\exp[-t(1-\operatorname{ReTr} U_p/2)]\) at \(t>0\). Let \(X,Y\) be the spatial fields at times zero and \(r\) with common law \(\rho\). Write
\[
       Pf(y)=\mathbb E[f(X)\mid Y=y],\qquad Jf=f(Y),\qquad
       Q_0=63/25,\qquad b=\frac{tQ_0}{2r^2}.
\]
Use the site-gauge-invariant subspace of \(L^2(\rho)\). The opposite correlation operator \(P\) is a positive semidefinite self-adjoint contraction there. The full gradient generator \(\mathcal L\) uses the product unit round metrics and energy \(\mathcal E(G)=\int |dG|^2d\mu\), restricted to invariants even under time reflection about zero. All temporal links and all spatial center sectors are retained.

There is a linear contraction \(A\) from the slice space into the full ring space with image in the form domain and
\[
       \boxed{\quad J^* A=P,\qquad A^*\mathcal L A\preceq b(I-P^2).\quad}     \tag{1}
\]
The energy notation means a quadratic form throughout. In particular, on the centered spaces a full ring Poincaré gap \(g>0\) implies \(\|P\|^2\le b/(b+g)\). All the singular values have a comparison in Section 4.

For \(s>0,\ C=bs\), put
\[
 \eta=\min(\pi/2,1/\sqrt C),\qquad
 K(C)=\min\left(1+C,\frac{1+\sin(\eta/(2r))}{\sin^2\eta}\right).
\]
With a different choice of extension weights when useful, we obtain
\[
 \boxed{\quad
   J^*(I+s\mathcal L)^{-1}J
          \succeq P^2\big[P^2+K(C)(I-P^2)\big]^{-1} .
       \quad}                                                       \tag{2}
\]
For any centered slice feature \(f\), including separable Hilbert values, write
\[
 v=\|f\|_2^2,\quad M=\mathbb E\langle f(X),f(Y)\rangle,\quad
 \Delta=v-\|Pf\|_2^2,\quad D_f(s)=\langle Jf,(I-e^{-s\mathcal L})Jf\rangle .
\]
Then
\[
 D_f(s)\le 2K(C/2)\Delta\le(2+C)\Delta,\qquad
 \Delta\le2(v-M).                                                   \tag{3}
\]
At short times Section 6 gives a separate relative estimate approaching \(v-M\). A compact spin control in Section 7 shows why a sublinear replacement of the large-\(C\) growth would need additional structure.

For the centered normalized row \(f\) of YM-R264, write \(D_h=\log(S_m/S_{m+r})\), \(K_m=2\log S_m-\log S_{2m}\), where \(S_j={\rm Tr}(T/\lambda_0)^j\) for the projected Wilson transfer at the same spatial size and coupling. At \(m\ge128\) and \(s=m^2/t\),
\[
 \boxed{\quad
 D_h\le1/50,\quad K_m\ge1/20
 \quad\Longrightarrow\quad
 \langle Jf,e^{-s\mathcal L}Jf\rangle>v/3,\qquad
 \langle Jf,(I+s\mathcal L)^{-1}Jf\rangle>49v/100 .
 \quad}                                                            \tag{4}
\]
Only one opposite feature is used. These are implications from finite premises.

## Labels

**conjectured**. Paper calculation. Uses the Gaussian bank split of YM-R216, the simultaneous gauge derivative matrices of YM-R273 Section 3, the normalized row identities of YM-R264 and, for the short-time supplement, the weighted Hodge estimate of YM-R254. The smooth extension is obtained from the original source, with no optimization over priors. No measurement or formal verification.

## Evidence

### 1. All cuts including the two merged endpoints

Let \(C_i\) record the two spatial fields at times \(i,-i\) for \(0<i<r\), with single fields \(C_0=X,\ C_r=Y\). At cut \(0\le i<r\), write \(G_i\) for the temporal links oriented outward from level \(i\) to \(i+1\) on the two arms. Use inverses on the negative arm. In lists only, copy a single endpoint twice when needed. The action on a spatial link at sites \(a,b\) is \(x_{ab}\mapsto g_a x_{ab}g_b^{-1}\).

Use two lists \(B_i^-,B_i^+\) of \(6V\) unit quaternions in the following frames.
\[
 \begin{array}{c|cc}
        & B_i^- & B_i^+\\ \hline
       i=0 &G_0^{-1}\cdot C_0 &C_1\\
       1\le i<r & C_i &G_i\cdot C_{i+1}
 \end{array}
\]
At cut zero, \(\langle G_0^{-1}\cdot C_0,C_1\rangle=\langle C_0,G_0\cdot C_1\rangle\) by orthogonality, with the duplication convention. At the first cut \(G_0\) is included in the inner bank. At all other cuts \(G_i\) is in the outer bank. In both cases the crossing factor in the unnormalized weight is proportional to \(\exp(t B_i^-\cdot B_i^+)\), with the remaining factors internal to the two banks. This follows by writing each crossing plaquette as the quaternion inner product after transport. There is one such plaquette per spatial link per arm.

For a real log amplitude \(a\), observe
\[
 Z_{i,a}=\sqrt t(e^a B_i^-+e^{-a} B_i^+)+N_i
\]
with independent standard real Gaussian noise in dimension \(24V\). Conditioning on this observation cancels the crossing factor by the cross term in the Gaussian square. The lists have fixed lengths. Hence the inner and outer banks are conditionally independent. This remains true after tilting the inner bank by a density \(h(X)\). In particular the outer conditional law given the observation is unchanged by the tilt.

For any integrable invariant \(h(X)\), the two endpoint predictions at this cut satisfy
\[
 \mathbb E[h(X)\mid B_i^-]=\mathbb E[h(X)\mid C_i],\qquad
 \mathbb E[h(X)\mid B_i^+]=\mathbb E[h(X)\mid C_{i+1}].             \tag{5}
\]
For the first cut the transported old fields each determine the orbit of \(X\), and the new fields are \(C_1\). Otherwise the first identity is immediate. For the second, site gauges on level \(i\) multiply \(G_i\) on the left by arbitrary independent site rotations on both arms while fixing \(C_{i+1}\) and \(h(X)\). Averaging over those rotations makes \(G_i\) independent probability Haar given \((C_{i+1},h(X))\). The conditional mean given \(C_{i+1}\) is invariant under its site gauges and so is readable from \(B_i^+\). For the last cut a single transported copy suffices to read the orbit of \(Y\). These arguments require \(r\ge2\), so that level one has two distinct slices and the gauges on the final inner level still fix the source.

The spatial process in levels, with the crossing variables, is Markov by the product of the bank factors over the successive layers. For \(i\ge1\), future crossings and fields are conditionally independent of \(h(X)\) given \(C_i\). At \(i=0\) an invariant \(h(X)\) is determined by \(B_i^-\). Thus the observation is a channel from \(B_i^-\) as far as the tilted-to-original likelihood is concerned. It further predicts \(B_i^+\) by the conditional independence just proved.

### 2. A probability identity before linearization

Let \(h\ge0,\ \int h\,d\rho=1\) be invariant with finite entropy. Put \(d\nu=h(X)d\mu\), let \(D_i\) be its divergence relative to \(\mu\) on \(C_i\), and define
\[
 g_{i,a}(z)=\mathbb E_\mu[h(X)\mid Z_{i,a}=z],\qquad
 d_i(a)=D(\nu_{Z_{i,a}}\Vert\mu_{Z_{i,a}}).
\]
The densities of the Gaussian mixtures are strictly positive. The derivative identity below uses a tilt in the inner bank alone. A tilt involving both banks need not preserve the outer law conditional on the observation. The entropy telescope also uses (5) for this particular tilt. We have
\[
 d_i'(a)=\mathbb E_{\nu,N_i}|\nabla_z\log g_{i,a}(Z_{i,a})|^2,\qquad
 \int_{\mathbb R}d_i'(a)\,da=D_i-D_{i+1}.                           \tag{6}
\]

To prove the derivative formula, write \(S=\sqrt t(e^a B_i^-+e^{-a}B_i^+)\) and suppress the indices. Differentiation of the Gaussian gives
\[
 \nabla\log g(z)=\mathbb E_\nu[S\mid Z=z]-\mathbb E_\mu[S\mid Z=z].
\]
Since the conditional law of \(B_i^+\) is unchanged by the tilt, the right side is the same with \(S\) replaced by \(\partial_a S\). Differentiate \(\mathbb E_{\nu,N}\log g(Z)\). The explicit derivative of \(\log g\) at fixed \(z\) contributes
\(-\int g\,\partial_a p_\mu\,dz=-\mathbb E_{\mu,N}\nabla g(Z)\cdot\partial_a S\), where \(p_\mu\) is the original output density. Here the derivative of the tilted density has integral zero, and the last identity differentiates the original expectation of a fixed test. The moving argument adds \(\mathbb E_{\nu,N}\nabla\log g(Z)\cdot\partial_a S\). Subtract by conditioning on \(Z\), giving (6). On bounded amplitude intervals the signals and their derivatives are bounded. The log density ratio and its amplitude derivative grow at most linearly in \(|z|\), the log score is bounded and the two probabilities have Gaussian tails. These bounds follow directly from the Gaussian formula, including when \(h\) has zeros or is unbounded.

For the upper endpoint, data processing gives \(d_i(a)\le D_i\) by (5). The scaled observation \(Z/(\sqrt t e^a)\) converges in law to \(B_i^-\) under both probabilities as \(a\to+\infty\). The relative entropy lower bound follows by testing bounded continuous functions in the entropy variational formula and then taking their supremum. For this use the bounded measurable tests from truncating the log density ratio may be approximated in both measures by continuous functions with the same uniform bound. The analogous lower bound at \(-\infty\) is \(D_{i+1}\). For the upper bound there, reveal \(B_i^+\) too, subtract its known shift and use the chain rule. At fixed \(B_i^+\) the remaining observation is a Gaussian mixture shifted by \(\sqrt t e^a B_i^-\). Its divergence is at most \(t e^{2a}\operatorname{diam}(B_i^-)^2/2\) by coupling the two conditional inputs and using the divergence of Gaussians with identity covariance followed by data processing. This tends to zero. The endpoint limits prove the integral identity.

Let \(w(a)\) be the even compactly supported probability density from YM-R273 Section 3. For nonnegative cut weights \(p_i\) with sum one, write
\[
  \mathcal B(u)=\sum_i p_i \int w(a)\mathbb E_{N_i}u_{i,a}(Z_{i,a})\,da .
\]
For smooth invariant tests of the Gaussian outputs with gradients bounded by \(C_1 e^{C_2|z|}\) and uniformly bounded values at zero on the compact amplitude range, we will use
\[
 |d\mathcal B(u)|^2\le tQ_0\sum_i p_i^2
                   \int_{\operatorname{supp} w}
                       \mathbb E_{N_i}|\nabla u_{i,a}(Z_{i,a})|^2\,da .         \tag{7}
\]
Invariance here means a simultaneous site rotation of both signal lists in their common frame, acting on the output, independently on each arm. The likelihoods in (6) have this invariance by the chosen frame and invariance of the source. The tests below also respect the reflection swapping arms.

For (7), the tangent calculation in YM-R273 (4)–(6) permits adding an infinitesimal common frame rotation to the signal derivative inside each averaged directional derivative. Indeed the Gaussian average is invariant under that rotation, by noise isotropy. Take exactly the two adjustments there at opposite log amplitudes. For the first cut exchange the names of the two lists and change \(a\) to \(-a\) in the derivative calculation, using evenness of \(w\) and the arbitrary independent rotations at \(C_1\). The temporal variables there are inverted, an isometry. At the final cut the transported copies of \(Y\) have a common original spatial tangent, and the frames are the two distinct slices at level \(r-1\). Over all cuts each spatial tangent occurs twice counting multiplicity, and each temporal tangent once. The estimates \(|p|^2,|q'|^2\le12|\xi|^2\) for the two site variations there hold on each arm, including at the two end cuts. Thus the sum of squared adjusted derivatives in a unit tangent integrated with \(w^2\) is at most \(tQ_0\), by the same two matrices in YM-R273 (6). Put the factors \(p_i\) on the output scores in Cauchy, use Jensen in the noise, and take the tangent supremum. This proves (7) pointwise. A finite interval on which the Gaussian derivatives are dominated by integrable functions of the noise suffices for the differentiation.

For instance \(\Psi=\mathcal B(\log g)\) satisfies
\[
 \int |d\Psi|^2d\nu\le tQ_0\sum_i p_i^2(D_i-D_{i+1}),\qquad
 \int e^\Psi d\mu\le1,\qquad
 \int(\log h(X)-\Psi)d\nu\le D_0-D_r .
\]
The energy follows from (6)–(7), the exponential from Jensen and the last inequality from \(d_i(a)\ge D_{i+1}\ge D_r\). The square-root version \(W=\mathcal B(\sqrt g)\) has
\[
 \mathcal E(W)\le(tQ_0/4)\sum_i p_i^2(D_i-D_{i+1}),\qquad
 \|\sqrt{h(X)}-W\|_2^2\le D_0-D_r .
\]
Here \(|\nabla\sqrt g|^2=g|\nabla\log g|^2/4\), with Gaussian domination of the differentiated integrals since \(g\) grows at most exponentially in \(|z|\). For the residual use Jensen and
\((\sqrt x-\sqrt y)^2\le x\log(x/y)-x+y\)
with \(x=h(X)\), \(y=g(Z)\), then take the original expectation including the noise. The cost at a single amplitude is at most \(D_0-d_i(a)\).

### 3. The linear map and orthogonality across cuts

For a bounded real centered invariant \(f\), let
\[
  a_i=\|\mathbb E[f(X)\mid C_i]\|_2^2,\quad
  \Delta_i=a_i-a_{i+1},\quad
  H_{i,a}(z)=\mathbb E[f(X)\mid Z_{i,a}=z].
\]
We have \(a_0=v,\ a_r=\|Pf\|^2,\ \sum_i\Delta_i=\Delta\), and each difference is nonnegative. In (6) set \(h=1+\epsilon f\) with \(|\epsilon|\|f\|_\infty\le1/2\). Then \(g_{i,a}=1+\epsilon H_{i,a}\), and after division by \(\epsilon^2\) the integrand on the right of the derivative identity is the original expectation of \(|\nabla H_{i,a}|^2/(1+\epsilon H_{i,a})\). The denominator stays between \(1/2\) and \(3/2\), so a fixed nonzero admissible \(\epsilon\) proves integrability for passage to zero. The entropy expansion at the two levels gives
\[
       \int_{\mathbb R}\mathbb E_{\mu,N_i}|\nabla H_{i,a}|^2da
                            =\Delta_i/2 .                           \tag{8}
\]
The factor \(1/2\) uses the exact source identity.

Put \(F_i=\int w(a)\mathbb E_{N_i}H_{i,a}(Z_{i,a})da\) and \(A_p f=\sum_i p_i F_i\). This linear map preserves constants, preserves the mean and contracts the second norm. The outer bank contains \(Y\), so by the conditional split
\[
            J^*F_i=Pf,\qquad
            \mathcal E(A_p f)\le(tQ_0/2)\sum_i p_i^2\Delta_i .       \tag{9}
\]
For the first identity pair with any function of \(Y\) and condition on \(Z_{i,a}\). The second uses (7) and (8). Uniform weights give (1).

Write \(b_i=\int w(a)\mathbb E H_{i,a}(Z_{i,a})^2da\). Then \(a_{i+1}\le b_i\le a_i\) by the two prediction channels in Section 1, and \(\|F_i\|^2\le b_i\). For \(i<j\),
\[
             \langle F_i,F_j\rangle=b_j .
\]
Indeed use independent amplitudes and noises, including the amplitude in each enlarged observation. At cut \(i\) the later observation belongs to the outer bank with independent noise. Its posterior can be paired with \(f(X)\) in place of the earlier posterior by conditional independence. The resulting pairing is \(b_j\). Consequently for \(q_i=\sum_{k\le i}p_k\),
\[
 \|A_p f\|^2\le\sum_{i,j}p_i p_j a_{\max(i,j)}
              =a_r+\sum_i q_i^2\Delta_i .                           \tag{10}
\]
The last equality counts both indices at most \(i\) for a contribution of \(\Delta_i\).

For square-integrable invariant inputs approximate by bounded invariant inputs, centering where needed. The energy of each difference in (9) is at most a constant times its squared input norm, so convergence holds in the closed form domain. The identities also hold on constants. For features in a real separable Hilbert space use finite orthogonal projections, sum the scalar inequalities, and pass to the second-norm and form limits. No spatial differentiability of the input is used.

### 4. Spectral comparisons and optimized cut weights

The opposite pair has symmetric density proportional to \(T^r(x,y)^2\) against spatial Haar in both variables. The projected transfer has nonnegative spectrum. For a bounded real spatial test, the pairing across the opposite pair is the normalized trace of the two multiplication operators alternating with \(T^r\). Expansion in a real transfer eigenbasis gives a sum of squares with nonnegative coefficients. Approximation gives positivity on \(L^2(\rho)\), and conditional Jensen gives contraction. The continuous normalized kernel on the compact slice also gives compactness.

Let \(\sigma_j>0\) be the decreasing nonzero singular values of \(P\) on the centered space, with multiplicities. Let \(\lambda_j\) be the nondecreasing eigenvalues of \(\mathcal L\) in the centered invariant reflection-even sector, starting at one for the index. The compact form embedding on the compact product with strictly positive smooth density gives the discrete min–max formulation, also on the closed sector. On the first \(j\) slice modes (1) implies
\[
 \|Af\|^2\ge\|Pf\|^2\ge\sigma_j^2\|f\|^2,\qquad
 \mathcal E(Af)\le b(1-\sigma_j^2)\|f\|^2 .
\]
This subspace maps injectively, so
\[
            \lambda_j\le b(\sigma_j^{-2}-1).
\]
The Poincaré implication in the Result follows either here or directly from (1). The \(\sigma_j\) refer to the opposite pair on the finite ring. They need not be powers of the normalized transfer eigenvalues.

For \(s>0\), (9)–(10) give
\[
 \|A_p f\|^2+s\mathcal E(A_p f)
      \le\|Pf\|^2+\sum_{i=0}^{r-1}(q_i^2+C r^2 p_i^2)\Delta_i .
\]
Uniform weights bound each coefficient by \(1+C\). Alternatively use
\[
        q_i=\frac{\sin((i+1)\eta/r)}{\sin\eta},\qquad
        p_i=q_i-q_{i-1},\qquad q_{-1}=0
\]
for \(\eta\) in the Result. These are cumulative probabilities and nonnegative weights with sum one. For \(x=(i+1)\eta/r,\ h=\eta/(2r)\),
\[
 \begin{split}
  (q_i^2+C r^2p_i^2)\sin^2\eta
      &=\sin^2 x+4Cr^2\sin^2 h\cos^2(x-h)\\
      &\le\sin^2 x+\cos^2(x-h)
       \le 1+\sin h ,
 \end{split}
\]
since \(C\eta^2\le1\). Choose the better of the two weight lists and set \(B=P^2+K(C)(I-P^2)\succeq I\). In the resolvent variational formula at \(Jf\), use full test \(A_p u\) with \(u\) arbitrary in the slice space. This gives
\[
 \begin{split}
 \langle Jf,(I+s\mathcal L)^{-1}Jf\rangle
   &\ge\sup_u \big[2\langle Pf,u\rangle-\langle u,Bu\rangle\big]\\
   &=\langle Pf,B^{-1}Pf\rangle ,
 \end{split}
\]
which proves (2) as \(B\) commutes with \(P\). In particular, with \(V_s=\langle Jf,(I+s\mathcal L)^{-1}Jf\rangle\), for \(v>0\)
\[
 \frac{V_s}{v}\ge\frac{1-\alpha}{1-\alpha+K(C)\alpha},
          \qquad \alpha=\Delta/v\le1-(M/v)^2 .                    \tag{11}
\]
In particular \(M=\langle f,Pf\rangle\ge0\). Use Jensen on the spectral measure of \(P^2\), since \(y/[y+K(1-y)]\) is increasing and convex on \([0,1]\) for \(K\ge1\), and then Cauchy. This includes vector features.

The resolvent loss is at most \(K(C)\Delta\). For \(x\ge0\),
\(1-e^{-x}\le 2(1-(1+x/2)^{-1})\), since \(e^{-x}\ge(2-x)/(2+x)\) by differentiation on \([0,2]\) and positivity after that. This proves (3), using also \(I-P^2\preceq2(I-P)\). It gives a loss of order \(D_h\) at any fixed \(s=\tau m^2/t\) for the normalized row below. For a zero-one bit the factor \(2(v-M)\) equals the opposite disagreement probability, so (3) applies without smoothing an indicator by hand.

### 5. The finite row constants

Use the normalized spatial marginal \(d\rho(x)=a(x)^2dx\), where \(dx\) is spatial probability Haar and \(a(x)^2=T^m(x,x)/Z_m,\ Z_m={\rm Tr}\,T^m\). In \(L^2(\rho)\) let
\[
 H(x)(y)=\frac{T^r(x,y)}{\sqrt{Z_m}\,a(x)a(y)},\qquad
 f(x)=H(x)-\mathbb E H(X),\qquad
 c=\mathbb E\langle H(X),H(Y)\rangle .
\]
These are unit rows before centering. By YM-R264 (1),
\[
  v\ge p=1-1/S_m,\qquad v-M=1-c\le 1-e^{-2D_h}.
\]
Under the premises of (4), \(p>1/41\) since \(K_m\le2\log S_m\). In fact \(p>19/40\). To see this, YM-R264 (4) gives
\[
  1-e^{-D_h}\ge p(1-\sqrt{p/(1-p)}) .
\]
The right side is concave on \([1/41,19/40]\) since \(p^{3/2}(1-p)^{-1/2}\) is convex. Its endpoint values exceed \(1/50\), using \(1/\sqrt{40}<1/6\) and \(\sqrt{19/21}<20/21\). This excludes that interval.

Now \(1-c\le1-e^{-1/25}<19/480\), using the cubic Taylor lower bound on \(e^{-1/25}\). Thus \(M/v>11/12\) and \(\alpha<23/144\). At \(s=m^2/t\) one has \(C=126/25\). The two weights needed below satisfy
\[
 K(126/25)<109/20,\qquad K(84/25)<19/5 .
\]
Indeed in both cases \(\eta=1/\sqrt C<2/3\) for the argument \(C\) of \(K\). Use \(\sin^2\eta\ge\eta^2(1-\eta^2/3)\) and \(1+\sin(\eta/(2r))\le193/192\) since \(m\ge128\). The respective rational upper bounds are
\[
     \frac{193}{192}\frac{126}{25}\frac{378}{353},\qquad
     \frac{193}{192}\frac{84}{25}\frac{252}{227}.
\]
From (11),
\[
 \frac{V_s}{v}>\frac1{1+(109/20)(23/121)}>49/100,\qquad
 \frac{V_{2s/3}}{v}>\frac1{1+(19/5)(23/121)}>11/19 .
\]

For the heat estimate use \(y=(1+2x/3)^{-1}\) and \(\phi(y)=\exp[-(3/2)(1/y-1)]\) on \(0<y\le1\), with \(\phi(0)=0\). The tangent at \(y_*=11/19\) is a global lower bound. Indeed \(\phi\) is convex up to \(3/4\) and concave thereafter. The value at 1 of the tangent line from \(y_*\) is
\[
         e^{-T_*}(1+T_*+(2/3)T_*^2)\le1,\qquad T_*=12/11 .
\]
The inequality follows through the cubic term of \(e^{T_*}\) since \(T_*>1\). Thus concavity on the last interval preserves the lower bound by the line. Use this line in the spectral measure of \(s\mathcal L\) at \(Jf\), divided by \(v\). Its mean \(y\) exceeds \(11/19\). Hence the normalized heat pairing is greater than \(e^{-12/11}>1/3\), since \(\log3=2\operatorname{arctanh}(1/2)>1+1/12+1/80>12/11\). This proves (4).

For the asymptotic form, if \(D_h\to0\) and \(K_m\ge1/20\), then eventually \(v>19/40\), \(\Delta\le2(1-c)\le4D_h\). Equation (3) gives \(D_f(\tau m^2/t)/v=O_\tau(D_h)\) for each fixed \(\tau>0\). In particular no logarithmic loss or mesh-dependent lower floor is needed.

### 6. Short heat times by a relative propagation estimate

This supplement uses an independent argument. For smooth full-field functions \(F,G\) supported on opposite spatial slices define \(D_F(s)=\langle F,(I-e^{-s\mathcal L})F\rangle\) and similarly for \(G\). Compute with the ordinary full heat, which agrees with the restricted heat on our invariant endpoint inputs. For \(\kappa>0\) let
\[
       B_\kappa=3t(\cosh\kappa-1),\qquad
       \epsilon=\frac{2e^{B_\kappa s}-1}{\cosh(\kappa r)} .
\]
Then
\[
 |\langle F,(I-e^{-s\mathcal L})G\rangle|
                 \le\epsilon\sqrt{D_F(s)D_G(s)} .                  \tag{12}
\]
In particular \(D_f(s)\le(v-M)/(1-\epsilon)\) whenever \(\epsilon<1\). For this take the two translates \(F=f(X), G=f(Y)\), whose individual losses agree, and expand the loss on their difference, using \(I-e^{-s\mathcal L}\preceq I\).

For the proof, let \(a_u=d e^{-u\mathcal L}F\), let \(d_i\) be circular distance of the time coordinate of link \(i\) to the support slice (midpoints on temporal links), and put \(Q_i=\sinh(\kappa d_i)\), \(R_i=\cosh(\kappa d_i)\). YM-R254 Section 3 gives
\[
 \tfrac12(\|Q a_u\|^2)'\le B_\kappa(\|Q a_u\|^2+\|a_u\|^2),
               \qquad Q a_0=0 .
\]
Only nonnegativity of the one-form Hodge operator is used. Integrating by the exponential factor and reversing the two time integrals gives
\[
  \int_0^{s/2}\|Q a_u\|^2du
   \le\int_0^{s/2}(e^{2B_\kappa(s/2-u)}-1)\|a_u\|^2du
   \le(e^{B_\kappa s}-1)D_F(s)/2 .
\]
For \(R\) the factor in parentheses in the last expression becomes \(e^{B_\kappa s}\). For \(G\) use \(a'_u=d e^{-u\mathcal L}G\) and the analogous \(Q',R'\) from its own slice. Then \(\cosh(\kappa r)\le R_iR'_i+Q_iQ'_i\) on each link by the distance inequality. In the cross pairing
\(2\int_0^{s/2}\langle a_u,a'_u\rangle du\)
multiply by \(\cosh(\kappa r)\), take absolute values by link and use Cauchy on the two terms. This proves (12). Spatial smooth approximation and finite coordinate sums extend it to square-integrable Hilbert features, including at \(s=0\) by continuity.

For instance, at \(r\ge5,\ s_0=r^2/(16t),\ \kappa=5/r\), one has \(B_\kappa s_0\le165/64\) using \(\cosh x-1\le(11/20)x^2\) on \([0,1]\) by its series. Thus \(\epsilon<4e^{-155/64}<3/8\), the last inequality following by the first seven terms of \(e^{12/5}\). Spectral concavity gives
\[
       D_f(s)\le(8/5)\max(1,16ts/r^2)(v-M).
\]
With the distance multiplier \(Q_i=d_i\) instead, the same weighted Hodge identity gives
\(\tfrac12(\|Qa_u\|^2)'\le(3t/2)\|a_u\|^2\). Indeed the mixed derivative row cost for \((d_i-d_j)^2\) has at most two unit and four half-step occurrences in a spatial row, and twelve half-step occurrences in a temporal row, with each occurrence bounded by \(t\) before the square. Thus \(\int_0^{s/2}\|Qa_u\|^2du\le(3ts/2)D_F(s)/2\). Use \(r\le d_i+d'_i\) in the same cross integral for (12) with \(\epsilon=\sqrt{6ts}/r\). Taking \(s_0=2r^2/(27t)\) gives \(D_f(s)\le\max(3,(81/2)ts/r^2)(v-M)\).

At large \(ts/r^2\) the coefficient in (3) against \(v-M\) has slope at most \(63/25\), compared with \(128/5\) and \(81/2\) from these two specific concavity extensions. At small \(ts/r^2\) the relative bound (12) is useful since the choice \(\kappa r\) large can make its error small. For example along \(ts/r^2\to0,\ r\to\infty\), take \(\kappa r=\min(r,(r^2/(ts))^{1/4})\) with \(s>0\).

### 7. A compact control requiring linear growth

Use the same four-dimensional torus and let \(N=mV\) be its site count. Change to unit site spins \(\sigma_z\in S^{n-1}\subset\mathbb R^n\), fixed \(n\ge2\), with product uniform probability on the spheres tilted by
\[
                  \exp\left[-\frac t2\sum_{z\sim z'}
                                  |\sigma_z-\sigma_{z'}|^2\right]
\]
using unordered nearest-neighbor edges. Use the ordinary full-spin heat in the product unit round metric. Let \(f\) be the average first coordinate over a spatial slice and use \(v,M,\Delta,D_f\) as before with this model's opposite conditional expectation. We will show
\[
 \liminf\frac{D_f(s)}{\Delta}\frac{r^2}{ts}\ \ge\ \frac{n-1}{n}
   \quad\text{as }t\to\infty,\ m\to\infty,\quad 0<s=o(mV).            \tag{13}
\]
This includes \(t\sim a_0\log M_{\rm mesh}\), \(m=L M_{\rm mesh}\) even at fixed \(L\), for example \(s=r^2\) so that \(ts/r^2\to\infty\).

Here is a finite proof of the needed spin estimate. Write \(D\) for the unweighted graph Laplacian, \(D^\dagger\) its inverse on mean-zero site vectors and zero on constants. For real \(u\) of sum zero,
\[
        \mathbb E\left|\sum_z u_z\sigma_z^1\right|^2
                      \le t^{-1}\langle u,D^\dagger u\rangle .     \tag{14}
\]
To see this, introduce site shifts \(h_z\in\mathbb R^n\) and replace each \(\sigma_z\) by \(\sigma_z-h_z\) in the edge energy only. The shifted partition function attains a maximum modulo constant shifts. Indeed it is continuous and tends to zero as mean-zero shifts escape to infinity, since on this finite connected graph some edge difference then diverges. Among maximizers minimize the number of edges with unequal shifts. If one such edge remains, reflect across its bisecting plane and the opposite parallel plane. The even periods give two equal halves with only reflected site pairs joined across the cuts. In the shifted variables the cross kernel is a product of positive semidefinite Gaussian kernels \(\exp(-t|x-y|^2/2)\), as seen by expanding \(\exp(t x\cdot y)\) after the two diagonal factors. Integrate the two half weights against this kernel and apply Cauchy. The partition function is bounded by the geometric mean of the ones with the left and right shift patterns respectively copied to the other half by reflection. Both must then maximize. The sum of their unequal-edge counts is twice the number of unequal edges internal to the two halves, strictly less than twice the original count. This contradicts minimality. Thus zero shift maximizes. Taking the second derivative there for shifts \(\epsilon (D^\dagger u)_z e_1\) gives (14).

For \(u_z\) equal to the difference of the two uniform slice weights, the inverse energy is \(m/(4V)\). Solve the one-dimensional cycle with equal currents \(1/(2V)\) along each of the two length-\(r\) arms, constant in space. Hence
\[
       \Delta\le\mathbb E|f(X)-f(Y)|^2\le m/(4tV).
\]
For \(u\) a site point mass minus the uniform weight on the torus, the inverse energy is bounded by an absolute constant. In centered frequency representatives the eigenvalues are \(4\sum_j\sin^2(\pi k_j/L_j)\) with \(L_j=m,2m,2m,2m\). At max norm \(R\ge1\) each is at least \(4R^2/m^2\), with \(O(R^3)\) frequencies at that norm and \(R\le m\). The sum of the reciprocals divided by \(N\) is bounded. By (14) each coordinate at one site differs from its global average by a second moment at most \(C_0/t\). Translation invariance makes its pairing with the average the second moment of that average. Rotation symmetry gives the single-site second moment \(1/n\). Thus \(v\ge 1/n-C_0/t\) by Jensen over time slices.

Finally put \(X_{ab}=\sum_z X_{ab,z}\) for the generator of simultaneous rotations in coordinate plane \(a,b\), where \(X_{ab,z}\) acts at site \(z\) alone. Pointwise \(\sum_{a<b}|X_{ab,z}F|^2=|\nabla_z F|^2\) since these are the squared components of the wedge of a unit spin with its tangent gradient. Cauchy therefore gives
\(\sum_{a<b}\|X_{ab}F\|_2^2\le N\mathcal E(F)\).
The simultaneous generators are skew adjoint by the symmetry and \(-\sum_{a<b} X_{ab}^2 f=(n-1)f\) by the action on each coordinate. The heat commutes with this rotation action, so the same eigenvalue holds for its smoothed \(f\). Differentiating the squared norm at heat time \(s/2\) yields
\[
                    D_f(s)\ge v(1-e^{-(n-1)s/N}).
\]
Together with the upper bound on \(\Delta\) this proves (13). The denominator is positive at each finite size by strict positivity of the joint law and nonconstancy of \(f\).

The example has bounded spins and bounded local degree, a fixed number of components, and isotropy of the action. At \(n=4\) its spins are unit quaternions. Its global rotation is a physical symmetry of a site-spin theory. There is no Wilson site-gauge quotient. In this class an estimate of order \((1+\sqrt{ts}/r)\Delta\) for the covariance loss fails, even on the stated logarithmic slope. Taking large fixed \(n\) also brings the lower coefficient in (13) arbitrarily close to one. This is no claim of sharpness for Wilson fields.

## Not done / not checked

GAP: At \(t\sim a_0\log M_{\rm mesh}\), \(m=L M_{\rm mesh}\) with fixed \(L\), a physical hit by (4) would require \(D_h\le1/50\) and either of the two complementary upper bounds on the same arbitrarily fine qualifying meshes. The large-\(L\) version using (3) needs common qualifying meshes at each selected \(L\), with the pressure change tending to zero in iterated upper limit and a simultaneous nonvanishing fraction of covariance loss. None of those Wilson estimates is proved here. The extension gives no unconditional physical trace seed, continuum limit or mass gap.

## Resume here

For the normalized row, test an upper bound on the single resolvent pairing in (4) by one admissible weighted divergence on the ordinary ring. For spectral applications retain the full operator comparison (2) and check the number of large singular values of the finite opposite conditional operator before passing to any long-ring limit.
