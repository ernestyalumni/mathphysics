# YM-R229 | Ordinary heat information and the entropy of an ensemble

## Result

Ordinary stationary endpoint information can tend to zero while a smooth ensemble retains any prescribed positive information and its mean square-root Dirichlet energy times elapsed time tends to zero. This happens for local elliptic diffusions on the same flat two-torus. Only the smooth positive equilibrium density changes. In this example the mean log return density at twice the elapsed time diverges. An exceptional family of heat paths makes the return and transition statistics substantially different.

There is a replacement with an explicit defect. One may charge the large changes in each actual likelihood along a stationary heat step, and bound the other changes by its initial Dirichlet energy. For an ensemble of uniformly bounded likelihoods a further regularization gives an arbitrarily small additive defect, without requiring a positive lower bound. Its energy factor grows logarithmically with the upper cutoff divided by the mixing proportion. A Wilson application would need an estimate on the actual optimizing ensembles or on their heat evolutions.

## Labels

**conjectured**. Paper calculation. The negative examples concern abstract invariant heat, with the trivial action allowed. The positive inequalities apply to any reversible heat with the indicated integrability. The Wilson weight and its optimizing ensembles have extra structure. The physical screening estimate remains open.

## Evidence

### 1. Setup and two exact comparisons

Let \(P_s=e^{-sL}\) be reversible heat for a nonnegative generator on a compact probability space \((M,\mu)\). In a smooth example the generator has Dirichlet form \(\mathcal E(f)=\int|\nabla f|^2\,d\mu\). Use a symmetric transition density \(k_s\) against \(\mu\) and stationary endpoints \(X_0,X_s\). All logarithms are natural. For a heat restricted to an invariant subspace we use the kernel after projection and take invariant likelihoods. Then \(P_s\) converges to the identity on the test space as \(s\downarrow0\), and it is the projected kernel that defines the endpoint pair at positive times. Write
\[
 I(s)=I(X_0;X_s),\qquad H(s)=\int\log k_s(x,x)\,d\mu(x).
\]
Jensen with probability \(k_s(x,y)\mu(dy)\), followed by symmetry and the semigroup law, gives
\[
 I(s)\le H(2s)\le\log\operatorname{Tr}P_{2s}.                 \tag{1}
\]

Give label \(i\) a positive prior \(\pi_i\). Suppose \(h_i\ge0\), \(\int h_i\,d\mu=1\), \(\sum_i\pi_i=1\) and \(\sum_i\pi_i h_i=1\) pointwise. Use the experiment \(i\to X_0\to X_s\) with \(X_0\mid i\sim h_i\mu\). Let
\[
 D_0=\sum_i\pi_i\operatorname{Ent}_\mu h_i,\quad
 D_s=\sum_i\pi_i\operatorname{Ent}_\mu P_s h_i,\quad
 E_0=\sum_i\pi_i\mathcal E(\sqrt{h_i}).
\]
Here \(D_0=I(i;X_0)\) and \(D_s=I(i;X_s)\le I(s)\) by data processing. The chain rule gives \(D_0-D_s=I(i;X_0\mid X_s)\). In a smooth weighted diffusion, integration by parts also gives
\[
 D_0-D_s=4\int_0^s\sum_i\pi_i\mathcal E(\sqrt{P_vh_i})\,dv .  \tag{2}
\]
Smooth positive likelihoods suffice. Statements about countably many labels follow where indicated by summing nonnegative quantities. An integrated upper bound in (2) by \(4AsE_0+\delta\) is already a sufficient test on the ensemble under consideration.

### 2. Finite refresh chain

For uniform probability on \(n\) points, use \(L=1-\Pi\), with \(\Pi\) the averaging projection. Its heat retains its input with probability \(r=e^{-s}\) and otherwise draws a fresh uniform point. For \(h_i=n{\bf1}_{\{i\}}\) with equal prior,
\[
 D_0=\log n,\qquad E_0=1-1/n,\qquad I(s)\le r\log n,\qquad
 H(2s)=\log(1+(n-1)e^{-2s}).                                 \tag{3}
\]
For the information bound, reveal the independent Bernoulli choice to the receiver and average the conditional mutual informations. At \(s=\sqrt{\log n}\), \(I(s)\to0\), \(sE_0/D_0\to0\) and \(H(2s)\to\infty\). This model has jumps. The next construction uses a fixed smooth metric and continuous paths.

### 3. A connected smooth example with a fixed flat metric

Take \((r,\theta)\) on two circles of circumference one, with the flat product metric. Fix an even smooth \(u(r)\in[0,1]\), nonincreasing in \(d=\operatorname{dist}(r,0)\), equal to one for \(d\le1/8\) and zero for \(d\ge1/4\). Choose a nonnegative smooth one-periodic \(b\) with integral one supported strictly in the middle third of each period \([j-1/2,j+1/2]\), \(j\) integral. For \(n\ge4\) take
\[
 \epsilon=n^{-4},\quad v_n(\theta)=\epsilon+(1-\epsilon)b(n\theta),
 \qquad w_n(r,\theta)=1+u(r)(v_n(\theta)-1).                  \tag{4}
\]
The stationary law is \(d\mu_n=w_n\,dr\,d\theta\). Its radial marginal is uniform. There is a constant \(M\) independent of \(n\) with \(\epsilon\le w_n\le M\). The local generator of the diffusion is
\[
 -L_n f=w_n^{-1}\operatorname{div}(w_n\nabla f)
       =\Delta f+\nabla\log w_n\cdot\nabla f .
\]
This is ordinary weighted heat for the same flat Laplacian principal part at every \(n\).

#### 3.1. Endpoint information tends to zero

There exist \(a>0\) and a probability \(\nu\), both independent of \(n\), such that \(P_2(x,\cdot)\ge a\nu(\cdot)\) from every starting point. To prove this fix \(h=1/3\) and \(K=\{d\ge h\}\), a compact radial arc inside the connected fast arc \(J=\{d>1/4\}\). Before hitting \(K\), the outward radial drift away from \(d=0\) is
\[
 u'(d)(v_n-1)/[1+u(d)(v_n-1)]\ge -\|u'\|_\infty M.
\]
For \(v_n<1\) the drift is outward. For \(v_n\ge1\) the denominator is at least one. Up to the first hit of \(h\), apply Tanaka's formula in the signed radial coordinate. The distance process has a nonnegative local-time term at zero and martingale part \(\sqrt2\,B\), where \(B\) is the integral of the sign of the signed coordinate against the driving Brownian motion. Its quadratic variation is elapsed time since the diffusion spends zero Lebesgue time at zero. This Brownian motion can be continued after the hit. For \(C=\|u'\|_\infty M\), the event \(\sqrt2 B_1>h+C\) forces a hit by time one, using any Brownian continuation after the hit. This gives a uniform positive lower probability. Start directly at time zero when the initial radial point lies in \(K\). At the hitting time, the independent flat radial and angular Brownian motions until exit from \(J\) have product transition density given by the Dirichlet interval heat kernel and the circle heat kernel. For elapsed times in \([1,2]\) this density is bounded below on radial starts and ends in \(K\) and on all angles. This follows from continuity and strict positivity on the indicated compact sets. If \(p_0=\Pr(\sqrt2 B_1>h+C)\) and \(q_0>0\) is this common density lower bound, the strong Markov property gives the minorization with \(\nu\) uniform on \(K\times S^1\) and \(a=p_0 q_0 |K|>0\), where \(|K|\) is radial length. Decreasing \(a\) if necessary, take it less than one.

Writing \(P_2=a\nu+(1-a)Q\) row by row, joint convexity and data processing give
\[
 D(\lambda P_2\Vert\lambda'P_2)\le (1-a)D(\lambda\Vert\lambda').
\]
For an initial smoothing time, the min-max principle compares the eigenvalues of \(L_n\) with those of the flat Laplacian including multiplicities. The numerator of each Rayleigh quotient is at least \(\epsilon\) times the flat numerator and the denominator is at most \(M\) times its flat denominator. Hence
\[
 I(1)\le\log\operatorname{Tr}P_2
 \le\log\!\sum_{\ell\in\mathbb Z^2}
            e^{-8\pi^2\epsilon |\ell|^2/M}=O(1+\log n).       \tag{5}
\]
The estimate follows by comparison of the one-dimensional Gaussian sums with their integrals. Apply contraction to each row at time one against the stationary comparison law, integrate over the initial point and use monotonicity in time. With \(s_n=\sqrt{\log n}\) this gives
\[
 I(s_n)\le(1-a)^{\lfloor(s_n-1)/2\rfloor} O(1+\log n)\longrightarrow0. \tag{6}
\]

#### 3.2. Smooth likelihoods can have large entropy and bounded energy

Choose smooth nonnegative translated functions \(u_i(\theta)\), \(i\) modulo \(n\), with \(\sum_i u_i^2=1\). Take \(u_i=1\) on the middle third of the cell centered at \(i/n\). On the gap between neighboring middle thirds interpolate by \((\cos\psi,\sin\psi)\) on these two cells, where \(\psi\) increases smoothly from \(0\) to \(\pi/2\) and is constant near the endpoints. At most two functions are nonzero, \(\sum_i|\partial_\theta u_i|^2\le Cn^2\), and all derivatives are supported where \(v_n=\epsilon\). Cyclic symmetry gives \(\int u_i^2 v_n\,d\theta=1/n\).

Take a smooth \(\phi(r)\in[0,\pi/4]\) supported in \(d<1/8\), equal to \(\pi/4\) on a subinterval of length \(l>0\). Define
\[
 \pi_i=1/n,\qquad h_i=\cos^2\phi+n\sin^2\phi\,u_i^2.          \tag{7}
\]
These likelihoods are smooth and at least \(1/2\), with pointwise mean one. By cyclic symmetry their individual integrals are one. On the radial plateau, the posterior on labels is a half-and-half mixture of the uniform prior and a law supported on at most two labels. Revealing the independent mixture choice costs at most \(\log 2\). The posterior entropy there is at most \(\log 2+\tfrac12\log n+\tfrac12\log 2\). The information at other points is nonnegative. Therefore \(D_0\ge l(\tfrac12\log n-\tfrac32\log 2)\).

For the square-root energy bound use \(\sqrt{h_i}=|(\cos\phi,\sqrt n\sin\phi\,u_i)|\) and the Euclidean norm's Lipschitz constant one. After averaging the radial squared derivative is bounded by \(|\phi'|^2\). The angular term is bounded in integral by \(C n^2\epsilon\), since on the support of \(\sin\phi\) the weight is \(v_n\). Thus \(E_0\le C'\), independent of \(n\).

For any prescribed \(d_*>0\) and \(D_0>d_*\), give the original ensemble a combined prior \(b_*=d_*/D_0\) and add one constant likelihood with the remaining prior. The pointwise mean stays one. The new ensemble has information exactly \(d_*\), energy \(b_* E_0\) and the same unconditioned law. Equations (6) and (7) give
\[
 D_0^{\rm new}=d_*,\qquad I(s_n)\to0,\qquad s_n E_0^{\rm new}\to0.
                                                                    \tag{8}
\]
For any fixed finite constants \(c,C\), an inequality \(D_0\le cI(s)+CsE_0+\delta\) on this class requires \(\liminf\delta_n\ge d_*\) on (8). This rules out a uniform vanishing defect, even at one fixed value of ensemble entropy. A finite absolute defect uniform in \(d_*\) also fails, by choosing \(d_*\) larger. For each \(d_*>0\) use sufficiently large \(n\) that \(D_0>d_*\). The scale-free ratio \(s_n E_0^{\rm new}/D_0^{\rm new}=O(1/\sqrt{\log n})\) tends to zero. Equivalently, rescaling each generator by \(s_n\) puts the example at time one with \(E_0^{\rm new}/D_0^{\rm new}\to0\). The unrescaled statements already use one common flat metric.

#### 3.3. Mean log return density diverges in the same smooth example

Write \(T_s\) for angular heat on the circle with stationary density \(v_n\). The spectral theorem gives
\[
 \sum_i\|T_su_i-u_i\|^2_{L^2(v_n)}
 \le s\sum_i\int |\partial_\theta u_i|^2v_n\,d\theta
 \le C s n^{-2},
\]
using \((1-e^{-z})^2\le z\). The union of middle thirds has \(v_n\)-mass at least \(1-\epsilon\). On each such third the corresponding \(u_i=1\). Except on a subset of their union of total \(v_n\)-mass at most \(4Csn^{-2}\), its corresponding \(T_su_i\ge1/2\). By Cauchy–Schwarz, the angular diagonal density against \(v_n\,d\theta\) there satisfies
\[
 k_{2s}^{\theta}(\theta,\theta)\ge |T_su_i(\theta)|^2/\|u_i\|_2^2
 \ge n/4 .
\]
Restrict the full transition to paths whose radial motion stays in an interval \(J_0\) strictly inside \(d<1/8\). Its kernel factors as killed flat radial heat times the angular weighted heat, since the two coordinates evolve independently until exit. On an inner radial subinterval with positive length the radial diagonal is bounded below by \(c e^{-2\lambda_1 s}\) from the normalized first Dirichlet sine eigenfunction on \(J_0\). Off this product set the full diagonal is at least one by symmetry, the semigroup law and Cauchy–Schwarz. At \(s=s_n\) this proves
\[
 H(2s_n)\ \ge\ c_1(1-\epsilon-4C s_n n^{-2})
              [\,\log n-2\lambda_1 s_n-c_2\,]\longrightarrow\infty. \tag{9}
\]
The large return contribution comes from trajectories retained in a slow angular cell. Its contribution to ordinary endpoint information obeys (6).

### 4. Positive repair for the actual likelihoods

For each smooth positive likelihood \(h\), positivity of \(D(P_s h\,\mu\Vert h\mu)\) gives
\[
 \operatorname{Ent} h-\operatorname{Ent}P_s h
 \le \langle h-P_s h,\log h\rangle
 =\tfrac12\,\mathbb E[(h(X_0)-h(X_s))(\log h(X_0)-\log h(X_s))].
\]
Put \(a_i=h_i(X_0)\), \(b_i=h_i(X_s)\), and \(R_i=\max(a_i/b_i,b_i/a_i)\). For a threshold \(R>1\), let
\[
 \mathcal T_R=\tfrac12\sum_i\pi_i
  \mathbb E[(a_i-b_i)(\log a_i-\log b_i){\bf1}_{R_i>R}].
\]
For \(a,b>0\) with \(\max(a/b,b/a)\le R\),
\[
 (a-b)(\log a-\log b)
 \le c_R(\sqrt a-\sqrt b)^2,\qquad
 c_R=\frac{\sqrt R+1}{\sqrt R-1}\log R.                      \tag{10}
\]
The ratio of the two sides before introducing \(c_R\) is \(4z\coth z\) with \(z=|\log(a/b)|/4\). It increases with \(z\) and has limit four at zero. Reversibility and \(1-e^{-z}\le z\) imply \(\tfrac12\mathbb E[(f(X_0)-f(X_s))^2]\le s\mathcal E(f)\). Adding over labels gives
\[
                 D_0\le I(s)+c_R s E_0+\mathcal T_R.          \tag{11}
\]
The exceptional charge is weighted by the changed likelihood as well as its logarithm. For example it can be bounded by \(\tfrac12\sum_{j\ge0}(\log R+(j+1)\log 2)\sum_i\pi_i\mathbb E[|a_i-b_i|{\bf1}_{2^jR<R_i\le2^{j+1}R}]\). A probability cutoff by itself supplies no corresponding universal cost. For positive smooth finite ensembles compactness makes each term finite at each fixed volume.

An absolute upper cutoff is another sufficient input. If \(h_i\le L_*\) for all labels, choose \(0<\eta<1\) and use \(\widetilde h_i=(1-\eta)h_i+\eta\). These form an ensemble with ratio at most \(R=((1-\eta)L_*+\eta)/\eta\), so \(R>1\). For a finite ensemble the mean constraint itself gives \(L_*=1/\min_i\pi_i\), which can diverge under refinement of labels. Revealing the independent mixing choice and then forgetting it shows \((1-\eta)D_0\le\widetilde D_0+h_2(\eta)\), where \(h_2\) is binary entropy. Convexity of entropy and of the square-root Dirichlet energy gives \(\widetilde D_s\le(1-\eta)D_s\) and \(\widetilde E_0\le(1-\eta)E_0\). Using the proof of (11) with \(\widetilde D_s\) in place of \(I(s)\) yields
\[
              D_0\le I(s)+c_R sE_0+\frac{h_2(\eta)}{1-\eta}.  \tag{12}
\]
This applies to smooth likelihoods that may vanish whenever their square roots have finite energy. A lower cutoff alone is insufficient, as (7) illustrates.

### 5. Consequences for the Wilson application

The R227 kinetic estimate supplied for its special optimizing ensembles has the form \(E_0\le\gamma D_0\), with \(\gamma=tQ/\alpha^2\) in that task's variables. The counterexamples disprove a general inference from that inequality and ordinary stationary heat information. They do not construct one of the Wilson optimizers. The only symmetry needed for the counterexample is the trivial action. An independent Haar factor acted on transitively can also be appended and projected away, giving the same invariant heat. The examples use a flat torus and the artificial weights (4). They give no lower or upper estimate for the heat of the actual gauge-invariant Wilson field.

For a genuine candidate ensemble, any \(R>1,\eta_1\ge0,\delta\ge0\) with
\(\mathcal T_R\le\eta_1 D_0+\delta\) and \(\eta_1+c_Rs\gamma<1\) give
\[
       D_0\le\frac{I(s)+\delta}{1-\eta_1-c_R s\gamma}.         \tag{13}
\]
A bound through (2) can serve the same role. With the automatic finite-label cutoff, (12) gives
\[
     D_0\le\frac{I(s)+h_2(\eta)/(1-\eta)}{1-c_Rs\gamma}
               \quad\text{when }c_Rs\gamma<1 .
\]
Its denominator needs control since \(c_R\sim\log R\) as \(R\to\infty\). Thus finite-label admissibility does not by itself control arbitrarily fine label partitions. Each test requires control on the chosen finite-volume optimizer or all justified approximate optimizers, with the physical size, coupling, elapsed heat time and additive error tracked along the intended sequence. None of those physical controls follows from a scalar mean-energy budget, and no physical mass gap follows from the comparison above.

## Not done / not checked

GAP: no large-likelihood-ratio bound on the actual optimizing ensemble of YM-R227 is proved. The abstract elliptic counterexample does not decide the Wilson version.

## Resume here

Test the tails in (11) for distributions whose log likelihoods are constructed from the neighboring Gaussian channels, retaining the common normalization in YM-R227 (6). An estimate for all bounded-energy families would conflict with Section 3.
