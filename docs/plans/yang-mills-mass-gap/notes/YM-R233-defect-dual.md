# YM-R233 | An exact dual formula for the mean-constrained entropy defect

## Result

Let \(M\) be a connected, compact smooth Riemannian manifold without boundary, \(\mu\) a probability with smooth strictly positive density, and \(G\) a compact group of isometries preserving \(\mu\). Work throughout with real \(G\)-invariant functions (invariance of an equivalence class means equality almost everywhere after each fixed action), including the case of the trivial group. The metric is fixed in the optimization. For a one-point manifold the identity below is immediate, so assume positive dimension in its proof. Fix \(\theta>0\). For a probability \(\eta\) use
\[
 \mathcal E_\eta(f)=\int|\nabla f|^2d\eta,\qquad
 \operatorname{Ent}_\eta(h)=\int h\log h\,d\eta
                      -\left(\int h\,d\eta\right)\log\int h\,d\eta .
\]
Use the entropy convention \(0\log0=0\). Define the cost
\[
  \Gamma_\mu(\theta)=
    \sup \sum_i\pi_i\left[\operatorname{Ent}_\mu(h_i)
                       -\theta\mathcal E_\mu(\sqrt{h_i})\right],     \tag{1}
\]
over **finite** ensembles with \(\pi_i>0,\ \sum_i\pi_i=1\), each \(h_i\ge0\) invariant, \(\int h_i\,d\mu=1\), \(\sqrt{h_i}\in H^1\), and \(\sum_i\pi_i h_i=1\) almost everywhere.

Let \(\mathcal S_\theta\) be the invariant smooth positive probability laws \(\nu\) satisfying
\[
             \operatorname{Ent}_\nu(g^2)
                         \le\theta\mathcal E_\nu(g)
               \quad\text{for all smooth invariant }g.              \tag{2}
\]
In the convention with \(2C\) on the right the coefficient is \(C=\theta/2\). We obtain the identity
\[
  \boxed{\displaystyle
    \Gamma_\mu(\theta)=\inf_{\nu\in\mathcal S_\theta}
         \left[
           \frac{\theta}{4}\int\left|\nabla\log\frac{d\mu}{d\nu}\right|^2d\mu
                       -D_{\rm KL}(\mu\Vert\nu)
         \right].}                                                  \tag{3}
\]
In particular this class of comparison laws is nonempty for every \(\theta>0\). Only an infimum is asserted. The **minus sign** and the direction of both relative quantities matter. An upper bound needs just one comparison law at each time.

On the unconditioned Wilson ring, \(\Gamma_\mu\) may replace the mean log return density everywhere in the absolute strip test of YM-R227. Equation (3) characterizes exactly the best additive cost when asking for an entropy estimate on all finite ensembles with this prescribed mean. The specific maximizing families in YM-R227 could have a smaller cost. Nothing here bounds (3) along a physical Wilson trajectory.

## Labels

**conjectured**. Paper proof. For the information-theoretic context see A. Pensia, V. Jog and P.-L. Loh, *Extracting robust and accurate features via a robust information bottleneck*, arXiv:1910.06893, Section 2.3, (3), and the upper concave envelope on p. 10. Algebraically, taking an identity relevance target, no separate compression term and Fisher penalty \(\theta/4\) gives the objective (1) with reversed optimization sign. Indeed the channel probabilities here are \(p(i\mid x)=\pi_i h_i(x)\), and the statistical Fisher penalty before its scalar multiplier is \(4\sum_i\pi_i\mathcal E_\mu(\sqrt{h_i})\). We use the finite-label formula with the square-root convention at zeros. We do not import any Gaussian optimizer theorem or assert priority. The proof below uses standard Sobolev compactness, elliptic regularity and separation of convex sets. There is no numerical measurement or formal replay.

## Evidence

### 1. Change of reference and the easy inequality

Write \(d\nu=f^2d\mu\) with \(f>0\) smooth invariant, and \(L_\mu=-\Delta-\langle\nabla\log w,\nabla\rangle\) for \(w=d\mu/d{\rm vol}\). Define
\[
        V_f=\log f^2-\theta L_\mu f/f,\quad
        B_\mu(u)=\operatorname{Ent}_\mu(u^2)-\theta\mathcal E_\mu(u).
\]
Direct expansion and integration by parts give
\[
             B_\mu(fg)-\int V_f f^2g^2d\mu=B_\nu(g).                 \tag{4}
\]
Indeed the change of entropy adds \(\int f^2g^2\log f^2d\mu\), and the extra gradient terms give \(\int\langle\nabla f,\nabla(fg^2)\rangle d\mu=\int f g^2L_\mu f\,d\mu\) on smooth tests. Both (2) when assumed and (4) extend to \(H^1\) by smooth approximation and Sobolev embedding into some \(L^p,\ p>2\). Invariance can be preserved by group averaging or the commuting heat.

If \(\nu\in\mathcal S_\theta\), (4) gives \(B_\mu(u)\le\int V_fu^2\,d\mu\). With \(u=\sqrt{h_i}\), average this inequality and use the exact mean in (1). We get
\[
       \Gamma_\mu(\theta)\le
       \int V_f\,d\mu
       =\theta\int|\nabla\log f|^2d\mu+\int\log f^2d\mu,              \tag{5}
\]
since \(\int(L_\mu f)/f\,d\mu=-\int|\nabla\log f|^2d\mu\). This is the objective on the right of (3). It is nonnegative by (2) applied to \(1/f\). Without the mean constraint a separate term depending on every input would remain.

### 2. Upper semicontinuity on the space of probabilities

Let \(\mathscr P\) be the compact metrizable space of \(G\)-invariant probabilities on \(M\) with weak convergence. For \(\lambda\in\mathscr P\) let
\[
  b(\lambda)=B_\mu(u),\qquad
  E(\lambda)=\mathcal E_\mu(u)
  \quad\text{if }\lambda=u^2\mu,\quad 0\le u\in H^1 ,
\]
and set \(b=-\infty,\ E=+\infty\) otherwise. In the finite case write \(D(\lambda)=D_{\rm KL}(\lambda\Vert\mu)=\operatorname{Ent}_\mu(u^2)\).

We need the elementary bound, for every \(\xi>0\),
\[
             D(\lambda)\le \xi E(\lambda)+C_\xi .                   \tag{6}
\]
Indeed on a compact smooth manifold the \(H^1\) norm controls \(\|u\|_p\) for some fixed \(p>2\) (use any subcritical exponent), also for smooth positive weights. For \(\|u\|_2=1\), Jensen under \(u^2\mu\) gives \(D\le \frac{2}{p-2}\log\left(\int |u|^p\,d\mu\right)\), bounded by a constant times \(1+\log(1+E)\). This gives (6).

In particular \(b\le C_{\theta/2}-(\theta/2)E\). On any sequence where \(b\) is bounded below, the square roots are bounded in \(H^1\), and along a subsequence converge weakly in \(H^1\), strongly in \(L^2\) and strongly in a subcritical \(L^{p'}\) with \(2<p'<p\). The probability limit is the square of that nonnegative function times \(\mu\). The entropies converge by uniform integrability (the negative part of \(u^2\log u^2\) is bounded and its positive part is bounded by \(C(1+|u|^a)\) with \(2<a<p'\)), and energy is lower semicontinuous. Taking a subsequence approaching the limsup proves upper semicontinuity of the extended \(b\) on \(\mathscr P\). The same compactness argument on energy sublevels gives lower semicontinuity of \(E\).

### 3. Mixtures and the dual potential

First allow arbitrary probability mixtures \(\sigma\) on \(\mathscr P\) with barycenter \(\mu\), and maximize \(\int b(\lambda)d\sigma(\lambda)\). The barycenter map is weakly continuous by testing on continuous functions on \(M\). The objective is upper semicontinuous by the bounded-above upper semicontinuity just proved. Compactness gives a maximizer. The relaxed value \(\widetilde\Gamma_\mu(\theta)\) is finite and at least zero by the point mass at \(\mu\). By (6) any candidate of finite objective has \(\int E\,d\sigma<\infty\) and \(\int D\,d\sigma<\infty\).

This relaxation does not increase (1). Partition \(\mathscr P\) into finitely many Borel sets of diameter at most \(1/n\) in a compatible metric. Replace each cell of positive probability by its own conditional barycenter \(\lambda_A\) with weight \(\sigma(A)\). For each continuous test the values on \(\lambda\) and \(\lambda_A\) differ by at most the uniform oscillation of the test integral on cells. Thus the replacement \(\lambda_{A(\lambda)}\) converges weakly to \(\lambda\) almost everywhere, omitting null cells of all partitions. The overall mean stays exactly \(\mu\).

The energy \(E\) is convex. For a finite mixture the square root of the density is the Euclidean norm of the vector of its weighted square roots, so the squared derivative is bounded by the sum of their squared derivatives by the Sobolev chain rule for the Lipschitz norm, including the zero set where the scalar derivative vanishes almost everywhere. Lower semicontinuity extends Jensen to probability barycenters. For clarity, the closed convex epigraph of \(E\) in signed measures with the weak topology times the real line is separated from each point below it by a continuous affine functional. A barycenter of epigraph points of finite mean height therefore belongs to this epigraph. Consequently each positive-mass cell has finite energy and the new total energy is at most \(\int E\,d\sigma\). Write \(\lambda_n(\lambda)\) for the conditional barycenter of the cell containing \(\lambda\). It is a measurable, finite-valued function of \(\lambda\). For \(F=E\) or \(D\), Jensen gives \(\int F(\lambda_n(\lambda))d\sigma(\lambda)\le\int F(\lambda)d\sigma(\lambda)\) **at each finite partition**. For \(D\), convexity and weak lower semicontinuity also follow from the supremum over continuous \(b_0\) of \(\int b_0 d\lambda-\log\int e^{b_0}d\mu\). At the limit we have both inequalities
\[
 \int F(\lambda)d\sigma(\lambda)
 \le \int\liminf_{n\to\infty} F(\lambda_n(\lambda))d\sigma(\lambda)
 \le \liminf_{n\to\infty}\sum_A\sigma(A) F(\lambda_A)
 \le \limsup_{n\to\infty}\sum_A\sigma(A) F(\lambda_A)
 \le \int F(\lambda)d\sigma(\lambda) .
\]
The first step is pointwise lower semicontinuity at the almost everywhere weak limit just established. The second is Fatou for the nonnegative functions on the fixed mixture space. Both integrals are finite. At fixed mesh either sum can be strictly smaller than its own limit. The signs of the two losses in the objective are opposite. We have convergence for the two terms separately and hence convergence of their difference with the energy coefficient. It is equality of suprema that follows. Each finite replacement is admissible in (1), so \(\Gamma_\mu(\theta)\ge\widetilde\Gamma_\mu(\theta)\). Conversely every finite ensemble is a discrete mixture. This also justifies using finite partitions without approximating the mean by a nearby law.

Now consider the convex set of pairs
\[
      \mathscr C=\left\{(\bar\lambda_\sigma,a):
             \sigma\in\mathscr P(\mathscr P),\
             a\in\mathbb R,\ a\le\int b\,d\sigma\right\}
\]
where \(\mathscr P(\mathscr P)\) here denotes all probabilities on \(\mathscr P\) and \(\bar\lambda_\sigma\) the barycenter. This set is closed in signed measures with the weak topology from continuous tests, times \(\mathbb R\). One can restrict to the closed metrizable product \(\mathscr P\times\mathbb R\) and take a convergent subsequence of the mixing laws. The upper semicontinuity argument then applies. For any \(\varepsilon>0\), strictly separate \((\mu,\Gamma_\mu(\theta)+\varepsilon)\) above this set. In a separating functional \((\lambda,a)\mapsto\int W\,d\lambda+c a\), the coefficient \(c\) must be nonnegative by downward closure and cannot be zero since \((\mu,\Gamma_\mu(\theta))\in\mathscr C\). Applying the separation to point masses in the space of mixtures gives a continuous potential \(V\) with
\[
        b(\lambda)\le\int V\,d\lambda\quad(\lambda\in\mathscr P),
              \qquad \int V\,d\mu\le\Gamma_\mu(\theta)+\varepsilon .
                                                                    \tag{7}
\]
For instance take \(V=\Gamma_\mu(\theta)+\varepsilon+(\int Wd\mu-W)/c\). It can be group averaged. A uniform smooth approximation with error at most \(\varepsilon/2\), averaged again and shifted upward by the approximation error, gives a smooth invariant majorant with cost at most \(\Gamma_\mu(\theta)+2\varepsilon\).

### 4. Strictly positive contact for a smooth potential

For one such smooth \(V\) take
\[
         a=\max_{\lambda\in\mathscr P}
                 \left(b(\lambda)-\int V\,d\lambda\right)\le0,\qquad
         U=V+a .
\]
The maximum is finite and attained by Section 2. The new upper bound \(U\) has no larger integral and is attained at \(\lambda=f^2\mu\), \(f\ge0\), \(\|f\|_2=1\). Thus
\[
          B_\mu(v)-\int U v^2d\mu\le0
\]
for every invariant \(v\in H^1\) by homogeneity and the absolute-value contraction, with equality at \(f\). The differential at \(f\) along each smooth invariant test vanishes. The derivative of \(x^2\log x^2\) extends continuously at zero with value zero. Differentiation under the integral for bounded test directions follows from the growth bound \(C_\eta(1+|x|^{1+\eta})\) for small \(\eta>0\). The derivative of the entropy normalization removes the linear term. Consequently
\[
               \theta L_\mu f=(\log f^2-U) f                         \tag{8}
\]
weakly, with \(f\log f^2=0\) at \(f=0\). This holds against every smooth test since the difference of the two sides is an invariant distribution and testing against a group average gives the same pairing.

Here are details on positivity, because simply treating \(\log f\) as a bounded potential at this point could lose minimizers. The single point case is immediate. Write \(n=\dim M\ge1\). Start with \(f\in L^p\) for some \(p>2\). For a fixed small \(\eta>0\) with \(\eta/p<1/n\) and \(p/(1+\eta)>1\), elliptic \(L^a\) regularity for the smooth weighted Laplacian gives \(f\in W^{2,p/(1+\eta)}\) by (8). As long as \(p/(1+\eta)<n/2\), we can replace \(1/p\) by \((1+\eta)/p-2/n\), an improvement of more than \(1/n\). At equality the embedding gives every finite target exponent. Hence after finitely many steps \(f\) is bounded and Hölder continuous. The right side of (8) is Hölder continuous with some smaller positive exponent, since \(z\log z^2\) is Hölder of any order below one on a bounded nonnegative interval. Schauder regularity gives \(f\in C^2\).

Let \(\Delta_\mu=-L_\mu\). On \(0\le f\le1\) we have
\[
              \Delta_\mu f\le C f(1-\log f)
\]
with \(C=\max(\|U\|_\infty,2)/\theta\) and the continuous convention at zero. The function \(z(1-\log z)\) is increasing on \([0,1]\). Take any point where \(f>0\). In geodesic distance \(r\) from this point choose \(0<r_0<R\) below the injectivity radius with \(f\ge b>0\) on \(r\le r_0\) and \(b\le1\). On the closed annulus \(\Delta_\mu r\) is bounded in magnitude by \(K\) depending on the annulus. Choose \(A\) after fixing that bound. Set
\[
             z=b e^{-A(R-r_0)}(e^{A(R-r)}-1),\quad
             y=b e^{-A(R-r_0)}e^{A(R-r)} .
\]
We have \(0\le z\le y\le1\) and \(z\le f\) on both boundaries. For sufficiently large \(A\),
\[
    \Delta_\mu z\ge(A^2-AK)y
       > C(1-\log b+A(R-r_0))y\ge C z(1-\log z).
\]
At a positive interior maximum of \(z-f\), \(0\le f<z\le1\) and the inequalities would give \(\Delta_\mu(z-f)>0\), a contradiction. This proves \(f>0\) in the open ball of radius \(R\). Compactness supplies a common positive radius below the injectivity radii. Any point in the closure of the positive set therefore lies in such a ball about a positive center. The positive set is open, closed and nonempty, hence the whole manifold. Equation (8) now gives smoothness by elliptic bootstrap. This proof needs no smoothness of the space of gauge orbits.

Dividing (8) by \(f\) gives \(U=V_f\). Use (4) with \(v=fg\) in the contact inequality. Then \(\nu=f^2\mu\) satisfies (2). Its cost in (5) is exactly \(\int U\,d\mu\le\Gamma_\mu(\theta)+2\varepsilon\). This proves (3) by taking the infimum and letting \(\varepsilon\downarrow0\). The class used in (2) can be restricted to smooth invariant functions even though the contact argument allowed all invariant \(H^1\) tests.

### 5. Checks and consequences

The function \(\Gamma_\mu\) is nonnegative, nonincreasing and convex in \(\theta>0\) as a supremum of affine functions, and is finite there by (6). It is therefore continuous on that open half-line. For a one-point field or a law already satisfying (2), the cost is zero. Conversely \(\Gamma_\mu(\theta)=0\) implies (2) for \(\mu\). Indeed take any smooth invariant \(h\ge0\) of mean one with \(\sqrt h\in H^1\), give it small prior \(p\), and use \((1-ph)/(1-p)\) as the other density. The latter is uniformly bounded away from zero for small \(p\) and has entropy and square-root energy \(O(p^2)\). Divide the objective inequality by \(p\) and let \(p\to0\), then use \(h=g^2/\|g\|_2^2\). Thus the useful relaxation here comes from allowing a **positive** cost.

One can restrict (1) to strictly positive smooth ensembles without changing it. Apply the \(\mu\)-heat for a common small time to every density. It preserves mean, normalization and invariance. For a smooth positive input the weighted Bochner identity and a finite lower curvature bound \(-K\) at this fixed manifold give \(\mathcal E_\mu(\sqrt{P_s h})\le e^{2Ks}\mathcal E_\mu(\sqrt h)\), using the Fisher identity in YM-R190 Section 8. To extend the estimate, approximate the square root in \(H^1\) by smooth functions, square, add a small positive constant and normalize. The square-root energy limsup is bounded by the original energy using the Lipschitz norm map, and the densities converge in \(L^1\). At fixed positive time smoothing gives convergence of the evolved densities with derivatives and a positive limit. Now entropy is lower semicontinuous as time decreases to zero. The liminf of each finite ensemble objective is at least its initial value. No uniform curvature bound in volume has entered. In particular YM-R227 (3) proves
\[
           0\le\Gamma_\mu(\theta)\le\int\log k_\theta(x,x)\,d\mu(x).
                                                                    \tag{9}
\]

For product laws with product metrics and product symmetry groups the cost adds. For a finite label with conditional densities on two independent fields, the entropy chain rule separates the marginal information on the first field from the conditional information on the second. For fixed first coordinate the conditional label priors are the original priors times the first marginal likelihoods. The mean with these priors is one on the second field, since the base law is a product. Differentiation in the second field therefore charges exactly its part of the energy upon integrating over the first. The gradient of the square root of a marginal density on the first field is bounded in squared norm by the average first-field gradient square of the original square root, by Cauchy–Schwarz. These arguments on smooth positive families give the upper bound by the sum. Product ensembles give the reverse bound. In an interacting field the differentiated conditional law adds a covariance term, so a product argument without that term cannot eliminate Wilson links.

In the periodic Wilson setting of YM-R227, at each weighted observation optimization the maximizing ensemble is already smooth, positive and invariant with mean one. Hence one can replace \(H(\theta)\) by \(\Gamma_\mu(\theta)\) in the proof there, first with \(\theta_w=q^2d^2/(2tQ_w)\). For the compactly supported weights in YM-R227 Section 4 one has \(Q_w\to Q_*>0\), so continuity on the positive half-line applies. In particular with \(\theta=q^2d^2/(2t Q_*)\), the estimate is
\[
      I_v\le q I_u +2(1-q)\Gamma_\mu(\theta).
\]
All of (9) in YM-R227 then holds with the same substitution. For an upper bound it is enough at each specified heat time to exhibit one invariant reweighting \(\nu\) satisfying (2) and to charge (5), always integrating costs against the true Wilson law. Taking a different comparison at different times is allowed. In particular a comparison having a favorable entropy inequality far from the original law could still cost too much. The dual formula gives no estimate on this trade-off without a construction.

## Not done / not checked

GAP: no family of comparison laws with an adequate budget for Wilson fields at physical running has been constructed. The compactness and regularity arguments at fixed dimension give no bounds uniform in the number of links. Connectedness cannot be dropped in general. On two disjoint connected components with trivial group, any positive smooth law violates (2) on a component indicator of zero energy. The right side of (3) would be infinite, whereas (6) still bounds the left side. The identity concerns upper bounds valid for all exact-mean ensembles, and no lower bound on the physical transfer follows. This does not establish a physical seed, continuum construction or mass gap.

## Resume here

Look for reweightings depending on a limited set of collective variables. The only relative information charged by (3) is the difference between the Fisher term and the divergence in the indicated direction. A proof that upper bounds the former and drops the latter can lose cancellation.
