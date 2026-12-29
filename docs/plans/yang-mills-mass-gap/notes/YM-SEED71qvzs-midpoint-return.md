# YM-SEED71qvzs. An upper test by centered returns at a single observation time

## Result

Take the same trial vacuum v, aligned pair law \(\rho\), normalization ratio L and chosen invariant sector \(\mathcal G\) as SEED71qvzp. Let \(\eta\) be the law under \(\rho\) of the **ambient midpoint** \(C=(X+Y)/2\). Set \(p=12N,\ \sigma^2=1/(4\beta)\). Observe
\(Z=C+\sigma G\) for an independent standard normal G, with density \(n=\phi_{\sigma^2}*\eta\) on Euclidean space. Define the following reversible Markov step B on Z.

1. Given Z, draw C from its posterior with prior \(\eta\) and this observation density.
2. Refresh the Gaussian at that C, independently.

The step is used at one regulator, on the same spatial box and at the same coupling. Put
\(A_t=\operatorname{Tr}_{\mathcal G}(B^t)-1\).
For the full weighted excited sum of SEED71qvzp on the chosen sector I obtain
\[
 \boxed{\displaystyle
   S_m^{\mathcal G}\le L^m \sum_{n'=m}^{\infty}
       2^{-n'}{n'-1\choose m-1} A_{n'}
   \ \le\ L^m\left[A_{2m-d}+(1+d/m)^{-m} A_m\right],
       \quad 1\le d\le m .}                                      \tag{1}
\]
Here d may be integral. No auxiliary elliptic spectrum is needed. For even m, for example, \(L^m=1+o(1)\) and
\[
       \limsup A_{2m}\le .0164,\qquad
       \log(1+A_m)=o(\sqrt m)
                                                                    \tag{2}
\]
in the sector even under the specified half translation suffice for the thermal conclusion of SEED71qvzp. Only two centered return norms occur. There is no use of a dimension estimate for the number of significant eigenvalues of B. Estimating the returns in (2) for the actual Wilson law remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson transfer, the trial normalization and the physical implication. The projection formula was developed while analyzing a Gaussian residual update in parallel with the pair-diffusion construction. The PI and author-side readers checked the additive comparison, the finite family and the four-draw correction. The PI suggested the signed Markov obstruction and Chebyshev step. The PI checked the derivative estimate (13) and pointed out its raw curvature limitation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show df1a78c8f:"$N/YM-SEED71qvzp-pair-heat.md"
git show df1a78c8f:"$N/YM-SEED71qvzo-mixed-transverse-entropy.md"
~~~

### 1. The observation and the additive sector

Write \(J f(x,y)=E[f(Z)\mid X=x,Y=y]\), and \(W e(z)=E[e(X)\mid Z=z]\). Then \(B=J^*J\). These operators respect \(\mathcal G\). At every finite regulator J is Hilbert–Schmidt. Indeed
\[
        \|J\|_{\rm HS}^2
        =\int\frac{\int\phi_{\sigma^2}(z-c)^2\,d\eta(c)}{n(z)}\,dz
           \le (1+\sqrt{2/\pi}/\sigma)^p                           \tag{3}
\]
by integrating the supremum of the density over centers in \([-1,1]^p\). In the actual step one can draw X and Y independently given z. Their common density against Haar is proportional to
\(\phi_{1/(2\beta)}(z-x)a(x)v(x)\),
where \(a(x)\) is the magnetic half weight. This follows by completing the Gaussian square with the aligned electric term. In particular \(W^*W=P_v\), the normalized endpoint step of SEED71qvzp, and \(R=WW^*\) has its positive eigenvalues \(\xi_i\), including the unique value 1.

In \(L^2(\rho)\) write
\[
         \Psi e=\frac{e(X)+e(Y)}{\sqrt2},\qquad
         \Psi^*\Psi=1+P_v,\qquad \Psi^*J=\sqrt2\,W^* .
\]
The range of \(\Psi\) is closed since \(P_v\ge0\). Projecting J to this range gives the exact identity
\[
       B=F+J^*(1-\Pi_{\rm add})J,\qquad
       F=2W(1+P_v)^{-1}W^*=\frac{2R}{1+R},
       \qquad \Pi_{\rm add}=\Psi(1+P_v)^{-1}\Psi^* .               \tag{4}
\]
This uses the true conditional denominator, including the trial. The residual in (4) measures precisely the part of the Gaussian-smoothed function of the midpoint that cannot be predicted by a sum of identical functions of its two endpoints.

Write \(b_i\) for the ordered eigenvalues of B on the chosen sector with multiplicity, starting with the constant. Its strictly positive kernel makes that top eigenvalue simple. By min–max and (4),
\[
                \frac{2\xi_i}{1+\xi_i}\le b_i,\qquad
                u_i\le L\,\xi_i\le L\,\frac{b_i}{2-b_i}.           \tag{5}
\]
Equivalently on the observation space,
\(R=2(2-F)^{-1}-1\preceq2(2-B)^{-1}-1\).
The inverse relation here is operator monotone on the indicated interval. Only the ordered eigenvalues are subsequently powered.

### 2. What times are needed

For \(0\le b\le1\) the positive series for \((b/(2-b))^m\) has coefficients \(2^{-n'}{n'-1\choose m-1}\) at powers \(n'\ge m\). The sum of coefficients is one and their mean index is \(2m\). The exact mean index cannot simply replace the random index in an upper estimate, by convexity of \(b^t\). Sum the coefficients after removing the constant to obtain the first inequality of (1).

For \(x=d/m\in(0,1)\), split at \(b=1-x\). Above the split, \((2-b)b^{1-x}\ge1\). Indeed the log is concave in b, vanishes at 1 and at \(1-x\) it equals \(\log(1+x)+(1-x)\log(1-x)\ge0\) by differentiation in x. Thus \((b/(2-b))^m\le b^{2m-d}\). Below the split the same quantity is at most \((1+x)^{-m}b^m\), and for \(x=1\) the \(b^m\) bound suffices everywhere. This proves (1).

For (2) take any integers d with
\(1+\log(1+A_m)\ll d\ll m/(1+\log(1+A_m))\)
where \(\ll\) here means a vanishing ratio. For example take \(d=\lceil\sqrt m\rceil\). The second term tends to zero using \(\log(1+x)\ge x/2\). Hölder on the excited sums gives
\[
               A_{2m-d}\le A_{2m}^{1-d/m} A_m^{d/m}.
\]
This has limsup at most .0164, also when one of the sums tends to zero. SEED71qvzp now gives the implication. At a single regulator one can use (1) directly with a certified L. A simpler sufficient alternative uses \(d\) near \(m/2\), a small \(A_{2m-d}\) and \(\log(1+A_m)=o(m)\).

### 3. Explicit contractions and a monotone correction

Let \(\overline B\) denote B followed by the group average and \(\Pi_0\) the constant projection. Then
\[
        A_{2h}=\|(\overline B)^h-\Pi_0\|_{\rm HS}^2 .               \tag{6}
\]
To see the scalar densities, conjugate B from \(L^2(n\,dz)\) to Lebesgue measure by multiplication by \(\sqrt n\). Its kernel becomes
\[
     \frac{\phi_{2\sigma^2}(z-z')\,
       (\phi_{\sigma^2/2}*\eta)((z+z')/2)}{\sqrt{n(z)n(z')}} .       \tag{7}
\]
This is the joint density of the two observations at a common center divided by the two square roots, by independence of their mean and difference conditional on C. For (6) average an endpoint over the compact group, take h ordinary kernel steps and subtract \(\sqrt{n(z)n(z')}\) before squaring and integrating. Thus the proposed two times are centered kernel norms on one and the same observation space. If n is specified only up to scale, numerator and denominator in (7) must use the same unnormalized measure \(\eta\). Use normalized n for the subtracted rank-one kernel.

There is a sequence of upper tests descending to the exact excited sum of the normalized trial step. Let \(Q\) be any orthogonal projection in the symmetric pair space orthogonal to all additive functions, and commuting with \(\mathcal G\). Replace B in (1) and (5) by \(B_Q=B-J^*QJ\). Then (4) gives \(F\preceq B_Q\preceq B,\ B_Q1=1\); the trace argument uses only positive semidefiniteness and the fixed constant. The replacement operator need not have a pointwise nonnegative kernel. This reduces the upper bound without an inverse resolvent of \(P_v\).

Here is a concrete construction of Q. Use smooth real functions h on the two slices with zero Haar integral separately in each variable at each value of the other. Symmetrize in the endpoints and make invariant by group averaging. For example one can start with products of centered coordinate polynomials on the slice. Use any finite family of the resulting functions divided by
\(p_\rho(x,y)=d\rho/(dx\,dy)>0\)
as spanning vectors in \(L^2(\rho)\). They have zero conditional mean in both directions. More local choices can be made by taking a Haar-divergence derivative in x and a Haar-divergence derivative in y of \(p_\rho(x,y)\) times a smooth tensor before division. Both derivatives are taken before symmetrization and averaging. The projected kernel correction uses the Gram pseudoinverse and the conditional expectations of these vectors given Z. In particular an orthonormal family \(u_j\) gives a sum of outer products of \(E[u_j\mid Z]\).

At a fixed regulator, smooth positive \(p_\rho\) is bounded above and below. The invariant symmetric family just described is dense in the corresponding orthogonal complement of the additive subspace. Indeed a vector in that complement has zero conditional means by symmetry, so multiplying it by \(p_\rho\) gives zero Haar marginals. Tensor polynomials are dense in the product Haar second norm by compactness and separation of points. Centering separately, symmetrizing and averaging preserve convergence. Thus increasing finite spans can yield \(\operatorname{Tr}_{\mathcal G}(B_Q-F)\to0\) by (3) and strong projection convergence. For the function \(f_m(b)=(b/(2-b))^m\) on \([0,1]\), \(0\le f_m'\le2m\). Consequently the difference between the first upper sum in (1), before multiplication by \(L^m\), with \(B_Q\) and the actual normalized trial sum is bounded by
\[
                    2m\,\operatorname{Tr}_{\mathcal G}(B_Q-F).
                                                                    \tag{8}
\]
Here the constant is excluded from both sums, and scalar Lipschitz continuity is applied to the ordered spectra. This is a convergence proof. The right side of (8) itself involves F, and a finite-rank bound needs a separate estimate.

### 4. A uniform, expensive finite correction

The following bound gives a finite sufficient size for the correction in (8) at any given \(\beta\ge1\). Rescale v so that \(1\le v\le e^{b_*}\) and put \(D_0=(1+\beta)N+b_*\). For the Perron vector one can take \(b_*\le C\beta N\) by comparing the kernel rows. For any positive supersolution \(Tv\le\Lambda v\) one may first replace it by Tv, which obeys the same supersolution inequality and the same row comparison.

For \(0<\epsilon<1\), there is an explicit space for Q of dimension at most
\[
              3{2p+k\choose k},\qquad
              k=\left\lceil C(D_0+\log(2m/\epsilon))\right\rceil   \tag{9}
\]
for a sufficiently large absolute C, giving \(2m\operatorname{Tr}_{\mathcal G}(B_Q-F)\le\epsilon\) before multiplication by \(L^m\). The correction requires integrals of the actual trial and pair density. Its size bound alone is not an efficient procedure for computing a thermal number. The space needs no unknown inverse on the additive subspace.

To see this, for each real z put \(G_z(x,y)=\phi_{\sigma^2}(z-(x+y)/2)\), and let \(h_z=(1+P_v)^{-1}E[G_z\mid X=\cdot]\). The kernel of \((1-\Pi_{\rm add})J\), before division by \(\sqrt{n(z)}\) for the Lebesgue observation space, is
\[
       H_z(x,y)=G_z(x,y)-h_z(x)-h_z(y),\qquad
       (Tv)(x)h_z(x)=
           \int D(x,y)v(y)[G_z(x,y)-h_z(y)]\,dy .                  \tag{10}
\]
It has zero conditional marginals. Everything here can be computed on the full raw spaces for the identity, then projected on the invariant observation inputs. At fixed smooth trial all equations have continuous versions.

Use the following spanning functions on the two raw slices. For each ambient real polynomial P of total degree at most k use
\[
             p_\rho P,\qquad
             \frac{p_\rho}{(Tv)(x)}P,\qquad
             \frac{p_\rho}{(Tv)(y)}P .
\]
Center each separately in x and y against **product Haar**, then symmetrize, group-average and divide by \(p_\rho\), as in §3. Let Q be projection onto their span. This space has dimension at most (9).

For completeness, the degree estimate can be checked by dilation of a single complex scalar. In the kernel \(D(x,y)=a(x)e^{-\beta|x-y|^2/2}a(y)\), extend each real square bilinearly and each plaquette as its real-coordinate polynomial. For a dilation argument of modulus at most 2 on x, or on the pair, this extension has modulus at most \(e^{C\beta N}\). Each link, including a reversed one, enters a given plaquette word of degree four with quaternion norm bounded by an absolute constant. Product Haar, \(n(z)\) and all other real integration measures stay unchanged. Real \(p_\rho,\pi_v,Tv\) and their reciprocals on their compact domains are bounded by \(e^{C D_0}\), since \(e^{-C\beta N}\le D(x,y)\le1\) there.

For these dilations put \(c_\sigma=(2\pi\sigma^2)^{-p/2}\). Young's inequality on the cross term with the center of norm at most \(2\sqrt p\) gives
\[
 |G_z|\le c_\sigma e^{C\beta N-3|z|^2/(8\sigma^2)},\qquad
 n(z)\ge c_\sigma e^{-C\beta N-5|z|^2/(8\sigma^2)} .
\]
The inverse \( (1+P_v)^{-1}\) has norm at most one. Thus \(\|h_z\|_{L^2(\pi_v)}\) is bounded by the first envelope. The integral in (10) gives an entire extension of \((Tv)h_z\) in x, with the same first envelope after enlarging its constant to \(C D_0\). This uses just the real integral of \(|v h_z|\), with the lower bound on the marginal density. It avoids expanding the reciprocal of a complex conditional normalizer.

Expand \(G_z\) and each of the two numerators \((Tv)h_z\) to total degree k by scalar dilation. Cauchy's estimate on radius two gives errors at most \(2^{-k}\) times their respective envelopes. With the three fixed weights used to define Q this approximates \(p_\rho H_z\). Haar centering leaves \(p_\rho H_z\) unchanged and is an orthogonal projection in product Haar second norm. The averaging steps preserve the invariant target kernel after projection of the observation input to invariants. Indeed simultaneous equivariance identifies this projection with averaging its pair variables. Divide by \(p_\rho\) and integrate the squared error against \(d\rho\,dz/n(z)\). The resulting squared Hilbert–Schmidt error is at most
\[
            4^{-k} e^{CD_0}
                   \int c_\sigma e^{-|z|^2/(8\sigma^2)}dz
                 \le 4^{-k} e^{C'D_0}.
\]
By least squares the same upper bound holds for \(\operatorname{Tr}_{\mathcal G}(B_Q-F)\), since this trace is the squared Hilbert–Schmidt norm of \((1-\Pi_{\rm add}-Q)J\) on invariant inputs. This proves (9). No derivatives of v or of any inverse Gram matrix are required.

### 5. A correction using four conditional draws

There is another monotone test with no choice of global polynomial basis. At the same observation Z, draw \(X,X',Y,Y'\) independently from its one-endpoint posterior. Define the bounded self-adjoint operator D on symmetric pair functions by its quadratic form
\[
  \langle g,Dg\rangle_\rho
    =\tfrac14 E |g(X,Y)-g(X',Y)-g(X,Y')+g(X',Y')|^2 .             \tag{11}
\]
Here D denotes the correction operator only in this section. At each fixed Z the conditional right side is the squared distance to the additive subspace in that conditional product measure. This follows by centering separately in both variables and using independence on the four terms. Hence \(0\preceq D\preceq1\). Its null space is precisely the range of \(\Psi\). Indeed the conditional laws are positive everywhere, with bounded density and reciprocal for fixed Z at each finite cutoff. A zero interaction therefore identifies an additive function also under \(\rho\). The operator commutes with the simultaneous group.

Consequently
\[
          B_j=J^*(1-D)^j J\ \downarrow\ F,\qquad B_0=B             \tag{12}
\]
in quadratic forms and trace norm by (3) and the spectral theorem. Each of these operators is a positive semidefinite contraction fixing the constant. The first inequality of (1) remains true with \(A_t=\operatorname{Tr}_{\mathcal G}B_j^t-1\) for any j, and its right side decreases to \(L^m\sum_{i>1}\xi_i^m\). The subtraction in (11) has to occur inside the common observation history. Taking four independent endpoints from their unconditional marginals would change both the metric and the correction.

For example a crude finite bound follows from the event \(|Z|\le C\sqrt p\), of probability at least \(1/2\) for \(\beta\ge1\), using the bounded centers. There the one-endpoint posterior density is at least \(e^{-C'D_0}\) against Haar by the Gaussian formula. Its conditional product law thus dominates \(e^{-C''D_0}\rho\) by the density bounds of §4. Minimize over additive functions at each observation. This gives
\[
       D\succeq e^{-C'''D_0}(1-\Pi_{\rm add}),\qquad
       \operatorname{Tr}(B_j-F)
             \le e^{-j\exp(-C'''D_0)}(1+\sqrt{2/\pi}/\sigma)^p .
\]
It is an exponential cost. It provides no favorable scale for the actual projected low energies.

### 6. What would accelerate the four-draw test

First there is a sign constraint. The operator \(1-D\) in §5 averages
\[
 E[g(X,Y')\mid X,Z]+E[g(X',Y)\mid Y,Z]-E[g(X',Y')\mid Z]
\]
over Z conditional on the original pair. This fixes every additive function but can take a nonnegative product of two indicators to a negative value when both endpoints miss the indicated set. More generally a stationary Markov step on pairs fixing all invariant symmetric additive functions cannot remove the interaction sector. Take a bounded nonconstant invariant e. Along a stationary step both \(e(X)+e(Y)\) and \(e(X)^2+e(Y)^2\) must be preserved almost surely because their expected squared changes vanish. Thus their product combination \(e(X)e(Y)\) is preserved too. Its interaction part is nonzero by equivalence to product Haar and separate Haar centering. In particular replacing (12) by an ordinary Markov step with the same fixed subspace requires an additional argument.

Here is a gap estimate exposing a smaller conditional problem. Let \(C_*\) bound the ordinary Euclidean Poincaré constants of \(Z\mid X=x\) for almost every x, and let \(V_*=\sup_z\|\operatorname{Cov}(Y\mid Z=z)\|_{\rm op}\). Then
\[
             D\succeq
           (1+16\beta^2 C_* V_*)^{-1}(1-\Pi_{\rm add}).           \tag{13}
\]
More precisely one may replace \(C_*V_*\) by a Poincaré constant for \(Z\mid X=x\) with gradient cost \(\langle\nabla f,\operatorname{Cov}(Y\mid Z)^{-1}\nabla f\rangle\), uniformly in x. The covariance is positive definite by positivity on the entire product of spheres.

To prove this take a smooth symmetric pair function g orthogonal to the additive space. In particular \(E[g\mid X]=0\). Write \(h=h(X,Z)=E[g\mid X,Z]\), \(u=E[g\mid Z]\), \(a=h-u/2\), \(d_Z=g-h(X,Z)-h(Y,Z)+u\). The one-endpoint posterior is an exponential tilt by \(2\beta z\cdot Y\). Differentiating under the integral and using symmetry gives the centered response
\[
              \nabla_z a(x,z)=
                2\beta E[(Y-E[Y\mid Z])d_Z\mid X=x,Z=z] .
\]
The squared gradient in the inverse covariance metric is therefore at most \(4\beta^2 E[d_Z^2\mid X,Z]\) by Cauchy in each dual direction. On the other hand,
\[
 \begin{split}
 E\operatorname{Var}(a\mid X)
    &=\|h\|^2-\tfrac34\|u\|^2-\tfrac14\|E[u\mid X]\|^2\\
    &\ge \tfrac34\|h\|^2-\tfrac12\|u\|^2
      \ge \tfrac14(\|g\|^2-\langle g,Dg\rangle).
 \end{split}
\]
Indeed \(\|E[u\mid X]\|^2\le\|u-h\|^2=\|h\|^2-\|u\|^2\), and \(2\|h\|^2-\|u\|^2=\|g\|^2-\langle g,Dg\rangle\). This proves (13), extending by density. In applying a gradient inequality one can first cut off at large z. For a locally unbounded inverse covariance it suffices to postulate the inequality on these bounded smooth forecasts with finite energy. This comparison keeps the actual conditional law. The conditional constant is a new premise for an improved rate.

For example the Hessian of the negative log density of \(Z\mid X=x\) is \(4\beta[I-\beta\operatorname{Cov}(Y\mid Z=z)]\). At \(z=0\) the one-endpoint law is proportional to \(a(y)v(y)\), since \(|y|^2=3N\). This law is gauge invariant. Each raw link has Haar marginal, hence has covariance block \(I_4/4\). For \(\beta>4\) there is a negative direction at that point. A global convexity proof using this Hessian cannot supply the desired uniform constant.

Given any certified gap \(0<\alpha<1\) on the interaction space, take
\[
          p_j(x)=\frac{T_j((1+\alpha-2x)/(1-\alpha))}
                        {T_j((1+\alpha)/(1-\alpha))}
\]
with \(T_j\) the Chebyshev polynomial. This is one at zero and bounded on \([\alpha,1]\) by \(2e^{-2j\sqrt\alpha}\) and by one. Hence
\[
     F\preceq J^*p_j(D)^2J\preceq B,\qquad
     \operatorname{Tr}(J^*p_j(D)^2J-F)
             \le 4 e^{-4j\sqrt\alpha}\operatorname{Tr}B .
\]
This only asserts the bounds for each j. The accelerated family need not decrease successively, and a signed implementation still has to control its variance.

## Not done

**GAP.** The estimates are upper tests on the actual weighted multiplicities. There is no bound of the required size on the two centered returns, nor on a corrected return, for the physical regulators. The trial and the conditional samplers in these formulas are mathematical specifications. Neither a sampler cost nor a continuum gap follows.
