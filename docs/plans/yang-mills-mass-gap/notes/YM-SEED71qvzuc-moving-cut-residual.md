# YM-SEED71qvzuc. The cost of moving the observed cuts

## Result

Keep the spatial side \(2m\), the coupling \(\beta\), and the physical sector fixed. Start at even period t. At stage j compare the opposite cuts on the period-\((t+4j)\) ring with the two cuts from the original t-ring advanced independently by j stationary steps. The signed statistic is the mean, on the longer ring, of the log likelihood ratio of the advanced cuts to their own independent marginals.

One can further coarsen the observations. Suppose b more stationary steps can be sampled from what is retained. Write \(F_h=\log\operatorname{Tr}(T/\|T\|)^h\), \(D=F_t-F_{t+4K}\), \(1\le b\le K\), and \(n=K-b+1\). For the coarsened signed means \(\bar J_j\) defined below,
\[
  (2-\bar p)F_{t+4K}
   \le F_t+\frac1n\sum_{j=0}^{K-b}\bar J_j
                     +\bar p\log(1/\bar p),\qquad
      0\le\bar p\le\min(1,bD/n).                                   \tag{A}
\]
Here \(\bar p\) is specified in (5). A direct inequality at each stage gives a smaller correction. There is no \(F_{t/2}\) in (A). Section 3 gives a separate entropy bound on the loss of the **original** signed mean, together with a convex modification that limits the entropy to \(F_t+2\) if only the thermal implication is needed.

The Wilson Gaussian bridge gives a second comparison. On the middle half of each of the K steps the integrated squared gradient of the signed log likelihood under the normalized propagated square is at most
\[
    \beta\big[8D+12eD(1+D+\log(3456\beta NK/\epsilon))+3\epsilon\big],
       \qquad 0<\epsilon\le1,\quad N=(2m)^3,\quad\beta\ge1 .          \tag{B}
\]
The integral uses time of total length \(K/2\). Section 5 gives the corresponding conditional entropy estimate. At integer times the normalized square gives the exact longer ring. Fractional times use a specified auxiliary law.

The most useful thermal criterion is (13)–(14) of §6. For a
different observation that uses the stationary bridge, the correction
for the observation cancels against a part of the time decrement. The physical implication then
uses just signed means over \(O(\log m)\) successive periods, with
no prior small entropy bound on the starting box.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the Wilson transfer convention and the downstream thermal thresholds. The analysis starts at finite cutoff. Parallel readers checked the moving laws and suggested the time correction in (13). The smallness of the retained signed means on the running family remains open.

## Evidence and dependencies

Use the Gaussian factorization of SEED71qvzp §1, the sector convention of SEED71qvzu (1), and the product reference of SEED71qvzub §1. The starting signed comparison is equation (2a) in `YM-forward-typical-cut-recursion.md`. We give the proof for the exact Perron transition to keep the observation laws explicit.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 17e800ca7:"$N/YM-forward-typical-cut-recursion.md"
for f in SEED71qvzp-pair-heat SEED71qvzu-two-cut-window SEED71qvzub-observed-recursion SEED71qvzn-diagonal-sectors SEED71qvzo-mixed-transverse-entropy
do
    git show f8000bc1e:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The two laws

Take \(t\ge2\) even. On raw probability Haar use the fundamental Wilson transfer
\[
 T=D_0\Pi,\qquad
 D_0(x,y)=a_0(x)e^{-\beta |x-y|^2/2}a_0(y).
\]
Here \(a_0\) is the magnetic half weight and \(\Pi\) averages all site gauges, optionally including the spatial half translation. The group acts orthogonally, so \(\Pi\) commutes with \(D_0\). The projected kernel is strictly positive pointwise and positive semidefinite as an operator. Use a positive unit Perron vector \(\varphi\), \(\lambda=\|T\|\),
\[
 \pi(dx)=\varphi(x)^2dx,\quad
 P f=T(\varphi f)/(\lambda\varphi),\qquad C=P\otimes P.
\]
Write \(u_i=\lambda_i(T)/\lambda\) for the positive spectrum with multiplicities, \(M_h=\sum_i u_i^h\), \(F_h=\log M_h\). Then \(u_1=1\), \(F_h\ge0\) and \(F_h\) is decreasing and convex in h. All powers used below are trace class.

Put \(t_j=t+4j\). The opposite-cut law \(L_j\) has density \(T^{t_j/2}(x,y)^2/\operatorname{Tr} T^{t_j}\) against two raw Haar measures. Let
\[
 Q_j=L_0 C^j,\qquad q_j=(Q_j)_1=(Q_j)_2,\qquad
 G_j=q_j\otimes q_j,\quad R_j=dQ_j/dG_j,\quad J_j=E_{L_j}\log R_j .
\]
Relative to \(\pi^{\otimes2}\), let \(f_0\) be the positive square root of the density of \(L_0\), and \(f_j=C^j f_0\). By reversibility this applies P on both sides of the amplitude kernel. Conjugation to Haar gives
\[
 f_j\ \longleftrightarrow\ \frac{(T/\lambda)^{t_j/2}}{\sqrt{M_t}},
 \qquad c_j=\|f_j\|_2^2=M_{t_j}/M_t,\qquad
 f_j^2\,d\pi^{\otimes2}=c_j L_j .                                  \tag{1}
\]
The norm in \(c_j\) is the scalar \(L^2\) norm, or Hilbert–Schmidt norm. The operator norm is \(M_t^{-1/2}\). In particular for all integers \(b\ge0\),
\[
 Q_j\ge c_j L_j,\qquad L_j C^b\ge(c_{j+b}/c_j)L_{j+b}.              \tag{2}
\]
Both are Jensen inequalities for the scalar square. The second uses the same operator at every time.

For any product probability G on the two arms the affinity of \(L_j\) with G is at most \(M_{t_j}^{-1/2}\). This follows by pairing the normalized kernel in (1) with the two unit square roots of the marginal densities. Singular parts can only reduce the bound. Jensen for the logarithm therefore gives
\[
 H_j=D_{\rm KL}(L_j\Vert G_j)\ge F_{t_j},\qquad
 D_{\rm KL}(L_j\Vert Q_j)\le F_t-F_{t_j},\qquad
 J_j\ge 2F_{t_j}-F_t.                                              \tag{3}
\]
All log likelihoods in (3) use the actual two marginals of \(Q_j\).

### 2. A direct comparison at the next period

For \(0\le j\le K-b\) take any product observation \(O_j\) such that \(O_j B_j=C^b\) for a Markov kernel \(B_j\) on its output. One can retain just the two advanced endpoints or additional intermediate data. Write bars for the pushforwards by \(O_j\), and let \(\bar J_j=E_{\bar L_j}\log(d\bar Q_j/d\bar G_j)\). The product assumption ensures that \(\bar G_j\) is the product of the actual observed marginals. By data processing and (2),
\[
 \bar J_j\ge D_{\rm KL}(L_j C^b\Vert G_{j+b})-(F_t-F_{t_j}).
\]
Set \(a_j=c_{j+b}/c_j,\ p_j=1-a_j\), and \(h_2(p)=-p\log p-(1-p)\log(1-p)\), with zero endpoint terms. The mixture \(L_jC^b=a_jL_{j+b}+p_j B'_j\) has divergence at least \(a_j H_{j+b}-h_2(p_j)\) against \(G_{j+b}\). Indeed forgetting the mixture label costs at most its entropy. Substitute \(F_{t_j}=F_{t_{j+b}}-\log a_j\) to get
\[
 (2-p_j)F_{t_{j+b}}
       \le F_t+\bar J_j+p_j\log\frac{1-p_j}{p_j}.                    \tag{4}
\]
This includes \(p_j=0\) by continuity. The last term can be negative.

Let
\[
 \bar p=n^{-1}\sum_{j=0}^{K-b}p_j,\qquad
 D=\log(1/c_K),\qquad n=K-b+1.                                    \tag{5}
\]
Each elementary log decrement occurs at most b times in the sum of \(-\log a_j\), so \(n\bar p\le bD\). Replace \(F_{t_{j+b}}\) in (4) by \(F_{t+4K}\), drop the term \(p_j\log(1-p_j)\) and use concavity of \(-p\log p\) to prove (A). One may use \(\bar p\log((1-\bar p)/\bar p)\) instead since this function is also concave.

For fixed \(O_j\), building \(\bar Q_j,\bar G_j\) from j steps of a trial with \(\|\log(v/\varphi)\|_\infty\le\delta\) costs at most \(8j\delta\) in \(\bar J_j\). Each transition has log error at most \(2\delta\), each of the pair and the product has log error at most \(4j\delta\), and observation preserves the bounds. The factorization through \(C^b\) still refers to the exact P. Changing the observation itself would require another comparison.

### 3. Entropy lost in the observation

For the original statistic there is a simultaneous comparison
\[
 J_j\le\bar J_j+e_j,\qquad
 e_j=H_j-D_{\rm KL}(L_jC^b\Vert G_{j+b})\ge0.
\]
This subtracts the nonnegative divergence loss against \(Q_j\) and uses the factorization of \(C^b\). For \(l=\lceil K/b\rceil\) and an upper \(H_j\le U\) through \(j=K\),
\[
 \boxed{\displaystyle
 \sum_{j=0}^{K-b}e_j\le b\left[U-F_{t+4K}+DU+
                    l h_2(\min\{1/2,D/l\})\right].}                 \tag{6}
\]
Indeed \(e_j\le H_j-H_{j+b}+p_j H_{j+b}+h_2(p_j)\). Sum on each residue class modulo b. There are at most l terms and their \(p_j\)'s sum to at most D. Pad with zeros before using concavity.

An elementary choice is \(U=2F_{t/2}-F_t+3D\). To verify it, for \(w=t_j\) expand the raw kernel of \((T/\lambda)^{w/2}\) in an orthonormal eigenbasis. Cauchy bounds its square by the product of its two diagonal values. Thus \(L_j\) is bounded by \(M_{w/2}^2/M_w\) times the product of the two normalized diagonals at period \(w/2\). The product of its own marginals minimizes relative entropy over product probabilities. This gives \(I(L_j)\le 2F_{w/2}-F_w\). Each marginal costs at most \(-\log c_j\) against \(q_j\) by (2).

**Original loss after a delay.** There is an upper for the uncapped loss using only periods from t onward. Start the sum in (6) at \(j_0\ge1\), \(j_0\le K-b\). On its right one can keep D and l and take
\[
                   U=F_t+(2+t/(4j_0))D .                          \tag{6a}
\]
Indeed, at period \(w=t_j>t\), let \(p_i=u_i^w/M_w\), use real orthonormal Haar eigenfunctions \(\psi_i\), and write \(\mu(x)=\sum p_i\psi_i(x)^2\). At fixed x put \(a_i=\sqrt{p_i}\psi_i(x)/\sqrt{\mu(x)}\). This vector has unit norm. The square root of the conditional density of the other endpoint relative to \(\mu\) is
\(g(y)=\sum_i a_i\psi_i(y)/\sqrt{\mu(y)}\).

For \(0<\theta<1\), interpolation on the strip gives
\[
     \|g\|_{L^{2/(1-\theta)}(\mu)}^2\le\sum_i |a_i|^2 p_i^{-\theta}.
\]
To see this, use the operator taking z on the strip to the map
\(b\mapsto\sum_i b_i p_i^{z/2}\psi_i/\sqrt\mu\).
On \(\Re z=0\) it is contractive from \(\ell^2\) to \(L^2(\mu)\) by orthonormality. On \(\Re z=1\) it is contractive to \(L^\infty\) by Cauchy. For a finite sequence, pair against a simple dual unit vector h in \(L^{2/(1+\theta)}(\mu)\) using its fixed phase and magnitude \(|h|^{(1+z)/(1+\theta)}\), and apply the three-lines inequality. At \(\theta\) take \(b_i=a_i p_i^{-\theta/2}\). Pass to limits by truncation. For the value of \(\theta\) below the right side is integrable over x, which suffices.

Jensen applied under \(g^2\,d\mu\) and then over x gives
\[
 I(L_j)\le\theta^{-1}\log\sum_i p_i^{1-\theta}
    = F_w+(F_{(1-\theta)w}-F_w)/\theta .
\]
Take \(\theta=1-t/w\), then pay the two marginal divergences as above. This proves (6a). The price \(t/(4j_0)\) records the delay, and the sum omits the first \(j_0\) tests.

**A bound without delay for the thermal target.** If only the thermal conclusion is required, take a common cap \(B\ge F_t\) and put
\[
 \Phi_B(x)=
 \begin{cases}
 x\log x,&0\le x\le e^B,\\
 (B+2)x-2e^{B/2}\sqrt x,&x>e^B.
 \end{cases}
\]
Use \(\Phi_B(0)=0\). Both \(\Phi_B\) and \(x\log x-\Phi_B(x)\) are convex. At the join the first derivatives agree and on the upper part \(\Phi_B''(x)=e^{B/2}/(2x^{3/2})\le 1/x\). Also
\[
 \Phi_B(x)=\sup_{v\le B}\big[(v+2)x-2e^{v/2}\sqrt x\big].
\]
With \(H_j^B=\int\Phi_B(dL_j/dG_j)\,dG_j\) this gives
\[
 F_{t_j}\le H_j^B\le B+2 .
\]
For the lower bound use \(v=F_{t_j}\) and the affinity estimate of §1. For a mixture, the convexity loss for \(\Phi_B\) is bounded by the loss for \(x\log x\), hence by the entropy of the label. Therefore (6) holds for the corresponding nonnegative \(e_j^B\) with \(U=B+2\), and
\[
 2F_{t_j}-F_t
 \le H_j^B-D_{\rm KL}(L_j\Vert Q_j)
 \le \bar J_j+e_j^B .                                               \tag{7}
\]
The last step uses data processing for both divergences and \(\Phi_B\le x\log x\). This gives a capped entropy proof with \(B=F_t\). Formula (4) is sharper for the final target. Formula (7) does not assert an upper on \(J_j-\bar J_j\) by \(e_j^B\).

**Why the distinction matters.** For an abstract positive transfer on n equally likely states take \(P=\Pi_0+u(I-\Pi_0)\), with \(\Pi_0\) uniform averaging and \(u^t=1/(n-1)\). Then \(F_t=\log2\). Under \(L_0\), the probability of equal endpoints is \([1+(n-1)u^{t/2}]^2/(2n)\to1/2\), while under the product it is \(1/n\). For fixed even t and one further step on each arm, the excess diagonal probability is multiplied by \(u^2\). Both pair laws are uniform on and off the diagonal. The observed divergence is \(o(\log n)\) while the original is asymptotic to \((\log n)/2\). Thus the original one-step entropy loss cannot in general cost only \(F_t\). This example has no Wilson locality.

### 4. A continuous estimate from the Wilson electric kernel

Here the interpolation is specific to the Wilson transfer. Use \(s\in(0,1)\) to interpolate the step from j to \(j+1\), and let \(\tau=j+s\). Write \(b_0=a_0\varphi\), let \(\phi_v\) be the Euclidean Gaussian density of covariance \(vI\) on \(\mathbb R^{12N}\), and put
\[
 h_s(z;g)=\int\phi_{s/\beta}(z-x)b_0(x)g(x)\,dx,\qquad
 h_s=h_s(\cdot;1),\quad W_sg=h_s(\cdot;g)/h_s,\quad
 d\nu_s\propto h_s h_{1-s}\,dz .
\]
Use independent bridges on the two arms. The normalization of \(\nu_s\) is constant in s by convolution. In the stationary aligned pair law with density \(\varphi(x)D_0(x,y)\varphi(y)/\lambda\), the intermediate point has the representation
\[
 Z_s=(1-s)X+sY+\sqrt{s(1-s)/\beta}\,G
\]
with G standard Gaussian independent of the pair. The bridge conditional mean of \(g(X)\) is \(W_sg\). On invariant functions \(W_0=I,\ W_1=P\) in the endpoint limit. Indeed the aligned transition equals P there. All input densities in (1) and on either side of (2) are invariant separately on each arm. Thus the aligned bridge reproduces the projected endpoint formulas, including the even sector. One can explicitly project the last raw output to simulate the projected transition on arbitrary raw inputs.

On \(\nu_s^{\otimes2}\) use the densities and amplitudes
\[
 f=(W_s\otimes W_s)f_j,\quad a=f^2,\quad
 Q=(W_s\otimes W_s)(dQ_j/d\pi^{\otimes2}),\quad
 q=W_s(dq_j/d\pi),\qquad \alpha(x)=\int a(x,y)\,d\nu_s(y).
\]
Write \(c=\int a,\ dL=(a/c)\,d\nu_s^{\otimes2},\ R=Q/(q\otimes q)\).
The ratios \(a/Q,\ \alpha/q\) lie in \((0,1]\) by conditional Jensen, and c goes from \(c_j\) to \(c_{j+1}\). At a fractional time L is the normalized square of a conditional mean. In general it differs from the observation of \(L_j\). The latter uses a conditional mean of a square.

In each of the two cases in the following table put \(r=A/B_0\). Use the reference \(\nu_s^{\otimes2}\) or \(\nu_s\) appropriate to the row, and use full Euclidean gradients.
\[
 \begin{array}{c|c|l}
 A&B_0& J\\ \hline
 a& Q& |\nabla f|^2\\
 \alpha& q&\displaystyle\int |\nabla f(x,y)|^2\,d\nu_s(y)
 \end{array}
\]
In the second row J includes the gradients on **both** arms.

Let \({\cal L}_s=(\Delta+2\nabla\log h_s\cdot\nabla)/(2\beta)\), summed over the arms in use. Differentiation gives \((\partial_s-{\cal L}_s)W_s g=0\) and
\[
 \frac d{ds}\int u\,d\nu_s=\int(\partial_s-{\cal L}_s)u\,d\nu_s.
\]
For the second identity, differentiate \(h_s h_{1-s}\) to obtain
\(\operatorname{div}(h_{1-s}\nabla h_s-h_s\nabla h_{1-s})/(2\beta)\), then integrate by parts. The identities tensorize. Hence
\((\partial_s-{\cal L}_s)A=-J/\beta\) and
\((\partial_s-{\cal L}_s)B_0=0\), including the integrated row by the moving-measure identity. In particular \(c'=-\int J/\beta\).

For \(0<\eta\le1\), write \(V=\int B_0 r^{1+\eta}\). The scalar chain rule gives
\[
 -V'=\frac{1+\eta}{\beta}\int r^\eta J
       +\frac{\eta(1+\eta)}{2\beta}
                      \int A r^\eta|\nabla\log r|^2 .                \tag{8}
\]
Indeed the Hessian of the perspective \(B_0\Phi(A/B_0)\) contributes \(B_0\Phi''(r)|\nabla r|^2\) before the factor \(1/(2\beta)\). The factors in (8) use \(\Phi(r)=r^{1+\eta}\).

All integrations by parts first take place on closed s intervals inside \((0,1)\). At each finite regulator the raw positive inputs have finite upper and positive lower bounds, inherited by their conditional averages. Gaussian tails and bounded endpoint coordinates justify the differentiations. In the limit at zero, the bridge point predicts the original raw point in second mean, hence predicts bounded continuous input functions by extension. At one, the convolution formula is continuous at the limiting raw Y. These give the endpoint limits of the integrated quantities, including the marginal ones by taking two independent copies of the integrated variable. The nonnegative integrals then extend to the endpoints. Between consecutive steps \(V,c\) agree at the common raw law.

Jensen gives \(c^{1+\eta}\le V\le c\) and \(V(0)=c(0)=1\). Summing over all K intervals,
\[
 \int_0^K\frac{-V'}c\,d\tau
  =1-\frac{V(K)}{c_K}+\int_0^K\frac{V(-c')}{c^2}\,d\tau
  \le 1-e^{-\eta D}+D\le(1+\eta)D .
\]
Thus each row satisfies the volume-free estimate
\[
 \boxed{\displaystyle \int_0^K\frac1c\int A r^\eta
          |\nabla\log r|^2\,d\tau\le\frac{2\beta D}{\eta}.}           \tag{9}
\]
The spatial integrals throughout this section use their moving reference. In particular \(\int_0^K c^{-1}\int|\nabla f|^2\,d\tau=\beta D\).

### 5. Removing the weight and retaining Gaussian observations

Set \({\cal I}=\bigcup_{j=0}^{K-1}[j+1/4,j+3/4]\), of length \(K/2\), and
\[
 B_*=\frac{3456\beta NK}{\epsilon},\qquad
 \eta=(1+D+\log B_*)^{-1}.
\]
For any positive input g, differentiation of the Gaussian ratio gives
\(\nabla\log W_sg=(\beta/s)(E_g[X\mid Z_s]-E[X\mid Z_s])\), where the first mean tilts the conditional law by g. Each raw point has norm \(\sqrt{3N}\). On \({\cal I}\) the log gradient per arm of \(f,Q,q\) is bounded by \(8\beta\sqrt{3N}\). Squaring f doubles its log gradient, and integrating out one arm preserves the corresponding bound on the other. Thus \(|\nabla\log r|^2\le3456\beta^2 N\) in either row.

Under \(A/c\) the event \(r<e^{-D}/B_*\) has probability at most \(1/B_*\), since \(c\ge e^{-D}\) and \(B_0\) integrates to one. On the complement \(r^\eta\ge e^{-1}\). Consequently (9) implies for each row
\[
 \int_{\cal I}\frac1c\int A|\nabla\log r|^2\,d\tau
          \le\beta(2eD/\eta+\epsilon/2).                             \tag{10}
\]
No exceptional set is removed from the statement.

The vector \(\nabla\log(a/(\alpha\otimes\alpha))\) is the residual of the joint score \(\nabla\log a\) after projecting each component on its own arm in \(L^2(L)\). The latter projections are the corresponding marginal scores. The same residual is therefore orthogonal to the vector of the two \(\nabla\log(\alpha/q)\). Adding the squared norms gives
\[
 \int_{\cal I} E_L|\nabla\log(a/(q\otimes q))|^2\,d\tau
 \le \beta(4D+4eD/\eta+\epsilon),                                   \tag{11}
\]
where the joint score of a uses \(a|\nabla\log a|^2=4|\nabla f|^2\).
Subtract \(\nabla\log(a/Q)\), use \(|v-w|^2\le2|v|^2+2|w|^2\), and apply (10) for the first row. This proves (B).

Here is a product observation with a quantitative signed comparison. At a fractional time take the reference marginal \(q\,d\nu_s\). It comes from the aligned stationary bridge with its raw starting distribution changed to \(q_j\). Generate an observation of either the pair of raw endpoints, or just its interpolation center \((1-s)X+sY\), by their **posterior under this marginal** given \(Z_s\). Apply these channels independently on the two arms to L, Q and the reference product. Write \(\widehat J_\tau\) for the resulting signed expectation. The channel is held fixed across the three input laws. Under the reference product, conditional on the observation, the two ambient points have independent Gaussian laws of covariance \(s(1-s)I/\beta\).

The chain rule for relative entropy bounds \(E_L\log R-\widehat J_\tau\) from above by the conditional divergence loss against the reference product. For a density l against a Gaussian of covariance \(\sigma^2 I\), the loss on a fiber is bounded by \((\sigma^2/2)E_l|\nabla\log l|^2\). To see the constant, apply the standard Gaussian Ornstein–Uhlenbeck averaging \(H_v\) with noise variance \(1-e^{-2v}\) to the rescaled density. Its entropy derivative is \(-\int|\nabla H_v l|^2/(H_v l)\), whose absolute value is at most \(e^{-2v}\int|\nabla l|^2/l\) by the gradient commutation and Cauchy. Integrate to infinity and rescale. On each fiber the likelihood is \(a/(c\,q\otimes q)\) divided by its conditional normalizer, so the log gradient in (11) applies. This proves
\[
 \frac2K\int_{\cal I}(E_L\log R-\widehat J_\tau)\,d\tau
       \le \frac{4D+4eD/\eta+\epsilon}{4K}.
\]
Finally \(\|f\|_{\rm op}\le M_t^{-1/2}\) by conditional expectation on both sides. The normalized amplitude has operator norm at most \((c M_t)^{-1/2}\). The affinity and domination proof of (3) gives
\(E_L\log R\ge F_t+2\log c\ge 2F_{t+4K}-F_t\). Thus
\[
 \boxed{\displaystyle F_{t+4K}\le
 \frac{F_t}{2}+\frac1K\int_{\cal I}\widehat J_\tau\,d\tau+
                  \frac{4D+4eD/\eta+\epsilon}{8K}.}                \tag{12}
\]
The first two terms use the average over \({\cal I}\) with coefficient one half. This channel discloses a latent center sampled through the true one-arm marginal. The proof uses the exact posteriors and gives no fast method to sample them.

### 6. A stationary channel with no initial pressure hypothesis

There is a stronger use of the Gaussian fibers for the *thermal*
target. Change the observation law of §5. On each arm sample the
latent center given the point using the original stationary bridge
marginal \(\nu_s\), with neither endpoint reweighted. One may instead
reveal its latent ordered pair. As before, apply the very same product
of channels to L and Q. Denote their two output laws by \(L^o,Q^o\)
and the output of the stationary product by \((\nu^o)^{\otimes2}\).
In this section define
\[
 J^o_\tau = E_{L^o}\log\frac{dQ^o}{d(Q_1^o\otimes Q_2^o)},\qquad
 J^\circ=\frac1K\int_0^K J^o_\tau\,d\tau .
\]
The product on the right uses the true marginals of the observed Q.
Here we allow \(K=1\). With \(\tau=j+s\) as in §4,
\[
 \boxed{\displaystyle
   2F_{t+4K}+\frac2K\int_0^K(j+s^2)\,d'(\tau)\,d\tau
                       \le F_t+J^\circ,\qquad d=-\log c .}               \tag{13}
\]
The hypotheses of (12) on the reference marginal have changed.
In particular this does not estimate the gradient in (B) without
the terms involving the auxiliary exponent.

To prove (13), let \(I(\mu)\) denote mutual information between the
two arms. The same affinity argument from §5, now against the
product of L's own marginals, gives \(I(L)\ge F_t+\log c\).
Conditional Jensen gives \(Q\ge c L\), so
\(D_{\rm KL}(L\Vert Q)\le-\log c\). Therefore
\[
 \begin{aligned}
 J^o_\tau
    &\ge I(L^o)-D_{\rm KL}(L^o\Vert Q^o)\\
    &\ge F_t-2d(\tau)-[I(L)-I(L^o)] .
 \end{aligned}
\]
Disintegration against a product gives
\[
 I(L)-I(L^o)\le
 D_{\rm KL}(L\Vert\nu_s^{\otimes2})
     -D_{\rm KL}(L^o\Vert(\nu^o)^{\otimes2}).
\]
Indeed the extra two marginal differences are nonnegative by data
processing. Under the stationary input the conditional law of the
two points given the two centers is an independent product Gaussian.
The fiber log-gradient for the last difference is
\(2\nabla f/f\), with no marginal score to subtract. The Gaussian
inequality from §5 now bounds the difference by
\[
       \frac{2s(1-s)}{\beta c}\int|\nabla f|^2
                  =2s(1-s)d'(\tau).
\]
Integrate over all the steps, including their ends by limits,
and use
\(\int_0^K(D-d)\,d\tau=\int_0^K\tau d'(\tau)\,d\tau\).
This proves (13) because \(\tau-s(1-s)=j+s^2\). The log
density ratios are bounded at each fixed cutoff by raw positive
input bounds and conditional averaging. The integrated derivative
of d is D by monotonicity, the differentiability in each open step,
and the endpoint limits.

The proof works with any positive product in the denominator of
\(J^o_\tau\) for which the expectations exist. The smallest such
mean uses \(L^o_1\otimes L^o_2\), since its difference from that
minimum is exactly the sum of the two marginal divergences from
\(L^o_i\) to the chosen reference marginals.

For example take \(1\le K=O(m^{3/4})\) and
\(l=\lceil 5\log_2 m\rceil\) successive increments of \(4K\),
ending at \(m'=2\lfloor m/2\rfloor\). The initial period
\(t_*=m'-4Kl\) is positive and even for all sufficiently large m.
At \(m\ge\beta\to\infty\), the elementary bound
\(F_{t_*}\le F_1\le12\beta N\) follows from the pointwise kernel
bounds \(e^{-12\beta N}\le T\le1\). If the \(J^\circ\)'s are at
most a common nonnegative \(B_{\rm obs}+o(1)\) uniformly, then
\[
                  \limsup F_m\le B_{\rm obs}.                     \tag{14}
\]
Indeed the initial term is bounded by \(2^{-l}12\beta N=o(1)\)
and the coefficients of the observed means sum to at most one.
The same conclusion follows from an upper bound on their actual
weighted sum. This stronger version needs no smallness premise
on the initial short-period pressure.

**General observation and time weight.** For each \(\tau=j+s\)
one can use any measurable family of independent observation
channels on the two arms, applied in common to the three laws.
Write \(E_0\) for the stationary product joint law of points and
outputs O. Assume
\[
 E_0\operatorname{Ent}_{\,\cdot\mid O}(f^2)
                \le C_\tau\int |\nabla f|^2\,d\nu_s^{\otimes2}.       \tag{15}
\]
Here \(\operatorname{Ent}(h)=E[h\log h]-E[h]\log E[h]\) and the
left side uses the conditional distribution of the inputs.
In particular a conditional log-Sobolev estimate for each stationary
arm with the stated coefficient suffices by tensorization. Only
(15) for the actual f is needed. Dividing by c pays the exact joint
divergence loss against the stationary product. Thus for any
probability density w on \((0,K)\), \(W(\tau)=\int_0^\tau w\),
\[
 2F_{t+4K}+\int_0^K[2W(\tau)-\beta C_\tau w(\tau)] d'(\tau)\,d\tau
              \le F_t+\int_0^K w(\tau)J^o_\tau\,d\tau.               \tag{16}
\]
This follows by the same integration, with
\(\int w(D-d)=\int Wd'\). A finite upper bound on
\(\int C_\tau w d'\) suffices. If \(2W\ge\beta C_\tau w\), then
the thermal recursion with coefficient \(1/2\) is preserved.
For the original stationary center channel
\(\beta C_\tau=2s(1-s)\).

In particular suppose a given channel has \(\beta C_\tau\le 2A\)
uniformly. At uniform time weight,
\[
 F_{t+4K}\le
 \frac{1+2A/K}{2+2A/K} F_t+
 \frac{1}{2+2A/K} J^\circ .                                        \tag{17}
\]
This follows by dropping the nonnegative \(2W\) contribution and
using \(\int d'=D\). If \(A\le K\), the initial coefficient is at
most \(3/4\). In (14) one can then use \(l=\lceil12\log_2m\rceil\)
increments and \(K=o(m/\log m)\). Indeed
\((3/4)^l12\beta N=o(1)\). For the unmodified half coefficient one
may instead use the original stationary center channel for
\(\tau<A\) and the new channel for \(\tau\ge A\). This makes the
integrand coefficient in (16) nonnegative at uniform weight.

### 7. Other physical schedules and scope

For even m one can use \(K=\lfloor m^{3/4}\rfloor\), \(J_*=\lceil4\log_2m\rceil\), and successive starting periods \(t=m-4KJ_*,\ldots,m-4K\) with increment \(4K\). For odd m stop at \(2\lfloor m/2\rfloor\) and use monotonicity, always keeping spatial side \(2m\). Denote the first period by \(t_*\) and take \(m\ge\beta\to\infty\).

* In (A) it suffices that \(bF_{t_*}/K=o(1)\) with \(b\le K/2\). Indeed \(D\le F_t\le F_{t_*}\), so \(\bar p=o(1)\) uniformly. In particular \(b=\lfloor m^{1/2}\rfloor\) is allowed with \(F_{t_*}=o(m^{1/4})\). No trace at half that period is needed.
* In (12) take \(\epsilon=1\). The error tends to zero uniformly if \(F_{t_*}=o(m^{3/8})\). This uses \(D\le F_{t_*}\), \(N=(2m)^3\) and \(\log B_*=O(\log m)\).
* To bound the **uncapped** difference of the original and observed means via (6), \(F_{t_*/2}=o(m^{1/4})\) allows \(b=\lfloor m^{1/2}\rfloor\). Indeed convexity gives \(D\le(8K/t)(F_{t/2}-F_t)=o(1)\). Then \(U=o(m^{1/4})\), and the entropy term inside the bracket of (6) is \(O(1+\log K)\). Divide by n.
* For the uncapped comparison with delay, take \(j_0=\lceil K/3\rceil\), \(b=\lfloor m^{1/4}\rfloor\) and \(F_{t_*}=o(m^{1/8})\). Then \(U=o(m^{3/8})\) in (6a), \(DU=o(m^{1/2})\), and division by the number of remaining terms gives mean loss \(o(1)\). This version uses only periods from \(t_*\) onward.

In either of the first two cases suppose the indicated observed averages, respectively \(n^{-1}\sum\bar J_j\) and \((2/K)\int_{\cal I}\widehat J_\tau\,d\tau\), are bounded by a common \(B_{\rm obs}\ge0\) up to uniform \(o(1)\). Then
\[
                         \limsup F_m\le B_{\rm obs}.
\]
For (A) the coefficient on \(F_t\) is \(1/2+o(1)\) uniformly. Bound it by \(3/5\) for the initial term, which vanishes since \(F_{t_*}=o(K)\), and sum the remaining geometric series with the uniform coefficient tending to \(1/2\). The same argument applies to (12).

## Not done / not checked

**GAP.** A strict \(B_{\rm obs}<\log(1.0328)\) in the full sector or \(B_{\rm obs}<\log(1.0164)\) in the even sector suffices for the thermal comparisons in SEED71qvzn and qvzo. These conditions concern the full normalized spectrum. The signed averages remain unbounded here, including in (14), which avoids the starting pressure estimate. The score estimate controls changes with the observation. It does not fix the amount of correlation already present in the retained data.
