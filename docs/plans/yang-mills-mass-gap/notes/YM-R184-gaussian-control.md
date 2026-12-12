# YM-R184 | The cut Poincaré constant and a growing number of channels

## Result

An ordinary Poincaré estimate for the unconditioned Gaussian observation in YM-R182 can hold with coefficient at most \(m/1000\) on a set of cuts of measure at least \(m/4\), while the strip cost tends to infinity. We give a Gaussian and a compact example. In both, many independent weak correlations survive. The full likelihood ratio then escapes every fixed truncation under the joint law.

The compact example uses \(O(4)\) rotors and a nearest-neighbor interaction in time. An extension uses crossing strength \(t\sim a\log M\) per unit vector by coupling many vectors into groups within each slice. It needs separate, increasingly strong interactions inside each group. The construction lacks the Wilson spatial plaquettes and independent local gauge symmetry.

## Labels

**conjectured**. Analytic controls from a parallel Codex investigation. The calculations below concern auxiliary models only. No measurements, formal replay or conclusion on the Wilson seed.

## Evidence

### 1. Common observation and range of cuts

Let \(m\) be a multiple of eight, \(m\ge16\), and take \((2m)^3\) spatial sites. The examples have a symmetric positive transfer \(T\), with positive semidefinite operator and positive kernel, and a probability law on the \(m\)-ring proportional to the product of its steps. Multiplying \(T\) by a constant does not change
\[
               K_m=2\log\operatorname{Tr}T^m-\log\operatorname{Tr}T^{2m}.
\]
As in the moving-cut setting let \(U,O\) be the fields at times \(0,m/2\), let \(X\) contain the fields at \(n,-n\), and let \(Y\) contain those at \(n+1,-n-1\). There is no gauge projector to remove in these models. For the crossing strength \(\tau>0\), take the observation
\[
  Z=A X+B Y+G,\qquad A=\sqrt\tau\,e^s,\quad B=\sqrt\tau\,e^{-s},
             \qquad G\sim\mathcal N(0,I)
\]
with independent noise in every component. The only interaction across the cut is \(\exp(\tau X\cdot Y)\). Expanding the Gaussian density cancels that factor and puts \(\exp(-A^2|X|^2/2)\) and \(\exp(-B^2|Y|^2/2)\) on the separate banks. The separation \(U\to X\to Z\to Y\to O\) therefore holds also for nonconstant norms.

Use the indices and strengths
\[
                  m/4\le n\le 3m/8,\qquad |s|\le1 .                 \tag{1}
\]
Here \(n\le m/2-2\), and the counting measure times Lebesgue measure is \(2(m/8+1)\ge m/4\). The two time arcs left after removing the chosen crossings have lengths \(2n\) and \(m-2n-2\), both at least \(m/8\). We bound the ordinary Poincaré constant of the law \(\mu\) of \(Z\), meaning the coefficient in
\(\operatorname{Var}_\mu f\le C_P\int|\nabla f|^2\,d\mu\)
for all smooth functions of finite variance and energy.

Fix \(c=10^8\) to avoid optimizing constants. We study \(m=LM\) for any fixed positive integer \(L\), taking \(M\) through multiples of eight. The convergence in the examples can be extremely slow. Only the stated asymptotic claim is intended.

### 2. Independent Gaussian chains

At each spatial site independently, take one real coordinate with one-step kernel against Lebesgue measure
\[
 T_\epsilon(x,y)=\exp[-\cosh(\epsilon)(x^2+y^2)/2+xy],
                    \qquad \epsilon=c/M .
\]
This is Hilbert–Schmidt and positive semidefinite by the power series of \(e^{xy}\) between the two equal multipliers. The expansion passes to the limit by domination with \(e^{|xy|}\) times those multipliers. The crossing strength is one.

The precision on an \(h\)-ring for \(h=m,2m\) has eigenvalues \(2\cosh\epsilon-2\cos(2\pi j/h)\). Their product is \(e^{h\epsilon}(1-e^{-h\epsilon})^2\) by factoring over the \(h\)-th roots of unity. Thus the one-site trace equals \((2\pi)^{h/2}/[2\sinh(h\epsilon/2)]\) and
\[
                K_m=(2m)^3\log\coth(Lc/2)\longrightarrow\infty .
\]
By differentiating the log determinant in \(\epsilon\), each time coordinate on the short ring has variance \(v=\coth(Lc/2)/(2\sinh\epsilon)\). The covariance norm of the four coordinates in \(X,Y\) at a single site is at most their trace \(4v\). The linear map \((X,Y)\mapsto AX+BY\) has squared norm \(A^2+B^2\le2\cosh 2\) on (1). The full field is a product of centered Gaussians over the spatial sites. Gaussian Poincaré gives
\[
       C_P\le1+8\cosh(2)\,v
          \le1+4\cosh(2)\coth(Lc/2)\,M/c<m/1000
\]
for all sufficiently large \(M\). The cost adds over sites whereas the Poincaré coefficient takes their maximum. There is no spatial dispersion to suppress the multiplicity.

### 3. A compact rotor calculation

On each site take a unit quaternion \(x\), with normalized Haar on \(S^3\), and normalized kernel
\[
    P_\tau(x,y)=\frac{e^{\tau x\cdot y}}{\int e^{\tau x\cdot v}\,dv},
                   \qquad \tau\sim M/c .
\]
The denominator is independent of \(x\). This kernel again has a positive power-series representation and is a convolution on \(SU(2)\). We first record the estimates for one rotor.

Write \(I_k(\tau)=\pi^{-1}\int_0^\pi e^{\tau\cos\theta}\cos(k\theta)\,d\theta\) for integers \(k\ge0\). The representation of dimension \(j+1\), \(j\ge0\), has character \(\sin((j+1)\theta)/\sin\theta\). Integrating it against the central weight with Haar radial density \(2\sin^2\theta/\pi\) gives
\(I_j-I_{j+2}=2(j+1)I_{j+1}/\tau\) by integration by parts. Dividing by the normalization and the dimension gives the convolution eigenvalue
\[
                 \gamma_j=I_{j+1}/I_1
\]
with multiplicity \((j+1)^2\) by the usual matrix coefficient decomposition on \(SU(2)\).

For clarity, the ratios \(I_{k+1}/I_k\), \(k\ge1\), are the means of \(x\) under densities proportional to \(e^{\tau x}(1-x^2)^{k-1/2}\) on \((-1,1)\). To see this, the integral \(J_k\) of that density before normalization satisfies
\[
   J_k=\sqrt\pi\,\Gamma(k+1/2)(2/\tau)^k I_k .
\]
This follows by integrating the exponential series by the beta integral and using \(I_k=\sum_{r\ge0}(\tau/2)^{2r+k}/[r!(r+k)!]\), also obtained by multiplying the two exponentials in its Fourier series. Differentiation gives \(J'_k/J_k=I_{k+1}/I_k\). The conditional mean given \(|x|\) is \(|x|\tanh(\tau|x|)\), increasing in \(|x|\). Raising \(k\) by one reweights by \(1-x^2\), decreasing in \(|x|\), so the ratios decrease. For \(\rho=I_2/I_1\), this proves \(0<\gamma_j\le\rho^j\) for \(j\ge1\), with \(\gamma_0=1\). Under the \(k=1\) density, changing variable to \(v=\tau(1-x)\) gives a weight proportional to \(e^{-v}\sqrt v\sqrt{2-v/\tau}\) on \((0,2\tau)\). Dominated convergence for its mass and first moment yields
\[
              \tau(1-\rho)\longrightarrow 3/2,\qquad
              \rho^m\longrightarrow e^{-3Lc/2}>0.                    \tag{2}
\]

For \(h\ge m/8\), the character bound \(|\chi_j|\le j+1\) and the convergent expansion show
\[
 |P_\tau^h(x,y)-1|\le\sum_{j\ge1}(j+1)^2\rho^{jh}
           =\frac{1+\rho^h}{(1-\rho^h)^3}-1<1/2
\]
eventually, since \(\rho^{m/8}\to e^{-3Lc/16}<1/100\). Here powers of kernels mean composition. On the other hand \(\operatorname{Tr}P_\tau^{2m}\le\operatorname{Tr}P_\tau^m\), so each site contributes at least \(\log(1+4\rho^m)\) to \(K_m\). By (2), any number of independent copies tending to infinity forces \(K_m\to\infty\).

### 4. Uniform variance bound for the rotor observations

The four-spin marginal at one site has density proportional to
\[
 P_\tau^{2n}(x_+,x_-)\,P_\tau(x_+,y_+)\,P_\tau(x_-,y_-)\,
                    P_\tau^{m-2n-2}(y_+,y_-).
\]
The two long factors together vary between \(1/4\) and \(9/4\). Dropping them leaves two independent copies of \((x,xg)\) where \(x\) is Haar and \(g\) has density proportional to \(e^{\tau\operatorname{Re}g}\) independently of \(x\).

The Poincaré constant for \(g\) with the round metric is at most \(\pi^2\), uniformly in \(\tau\). Indeed the angle \(\theta\in[0,\pi]\) has density proportional to \(\sin^2\theta\,e^{\tau\cos\theta}\), increasing then decreasing since its derivative has the sign of \(2\cos\theta-\tau\sin^2\theta\). For a unimodal density \(p\) with mode \(b\), estimate the variance by the mean square deviation from the value at \(b\). For \(x>b\), Cauchy gives \(|f(x)-f(b)|^2\le\pi\int_b^x |f'|^2\), and \(\int_y^\pi p(x)\,dx\le\pi p(y)\) for \(y>b\). The left interval has the same estimate. This gives the one-dimensional bound \(\pi^2\). The remaining direction is independent uniform on \(S^2\), with Poincaré constant \(1/2\). Tensorizing and using the factor \(1/\sin^2\theta\) on the spherical part of the gradient proves the claim, including Haar at \(\tau=0\).

The map \((x,g)\mapsto(x,xg)\) has squared differential norm at most three by the triangle inequality and invariance of the metric. Thus the product of the two pairs has coefficient at most \(3\pi^2\). Restoring the long factors costs at most the ratio of the largest and smallest densities, at most nine. This follows by comparing the variance about the old mean and then comparing the energies. The four-spin law therefore has coefficient at most \(27\pi^2\).

Finally condition on the four spins in computing \(\operatorname{Var} f(Z)\). The conditional variance is at most the Gaussian energy, and the conditional mean as a function of the four spins has squared gradient at most \((A^2+B^2)\mathbb E[|\nabla f(Z)|^2\mid X,Y]\). This follows by differentiating the Gaussian average, projecting to the sphere tangents and applying Jensen. Consequently
\[
             C_P\le 1+54\pi^2\cosh(2)\,\tau<m/2000                   \tag{3}
\]
for sufficiently large \(M\). All the product inequalities here follow by successively conditioning and using Jensen on gradients of conditional means for independent factors. In particular (3) persists for the full product with \((2m)^3\) independent sites. The compact calculation so far uses a coupling growing linearly in the mesh denominator.

### 5. Logarithmic crossing strength with extra spatial interactions

Fix \(a>0\), \(t=t_M\sim a\log M\), and \(k=\lfloor M/(ct)\rfloor\). For sufficiently large \(M\), partition the \((2m)^3\) sites into \(J=\lfloor(2m)^3/k\rfloor\) groups of sizes \(k,k+1\). This is possible since the remainder is less than \(k\) and \(k\le J\). Thus \(J\to\infty\). First constrain all spins within each group to coincide on each slice, with independent Haar representatives. Use the crossing \(e^{t x\cdot y}\) at each individual site. A group of size \(b\) then contributes one independent rotor with \(\tau=bt\sim M/c\). The costs diverge as in Section 3, uniformly over the two possible group sizes for fixed \(L\).

For the observation use \(A=\sqrt t\,e^s\), \(B=\sqrt t\,e^{-s}\) before grouping. An orthogonal change of coordinates in each group and arm separates the normalized sum of the \(b\) copies from their contrasts. The sum gives the observation with \(A,B\) multiplied by \(\sqrt b\), exactly the rotor with parameter \(\tau\). The contrasts are independent standard noise. This proves (3) for the constrained model.

The constraint can also be replaced by smooth positive weights, retaining \(C_P\le m/1000\) and divergence of the cost. For a group on each slice use the probability density proportional to
\[
                  \exp\!\left(\eta\sum_{i=1}^{b-1}x_i\cdot x_{i+1}\right)
\]
against independent Haar, with a chosen ordering within the group and a new strength \(\eta>0\). In time keep the original crossing interaction of strength \(t\). This is a symmetric positive semidefinite transfer against the new slice probability. Equivalently one can put square roots of the slice density on the two ends of the kernel against product Haar. Conditional on the first Haar vector the successive relative quaternions are independent with the tilted law of Section 4 at parameter \(\eta\). They concentrate at identity by the angle calculation of Section 3. Thus at fixed \(M,L\) the slice law tends weakly to the constrained one as \(\eta\to\infty\). All ring integrands in the slice probability convention are bounded continuous and the normalizers stay positive at that fixed box. This proves convergence of the two partition integrals and of the laws of the four selected slices.

For the variance bound one needs a stability argument. In a fixed finite dimension let \(\mu_j\) be convolutions of probability measures supported in a common ball of radius \(R\) with the standard Gaussian. If the input measures converge weakly, then
\[
              \limsup_j C_P(\mu_j)\le C_P(\mu_\infty).
\]
To prove it, the densities \(p_j\) converge locally uniformly to the strictly positive limiting Gaussian mixture by boundedness and equicontinuity on each compact set. The scores satisfy \(\nabla\log p_j(z)=b_j(z)-z\), with \(|b_j|\le R\) by conditional averaging. Suppose the assertion fails and pass to a subsequence with smooth tests of zero mean, unit variance and energy bounded by \(1/C_*\) for some \(C_*>C_P(\mu_\infty)\). One can use compactly supported smooth functions before centering by truncation and smoothing on bounded sets. For \(D_j=\int |z|^2 f_j^2\,d\mu_j\), integrating the divergence of \(z f_j^2 p_j\) gives in dimension \(d\)
\[
                D_j\le d+(R+2/\sqrt{C_*})\sqrt{D_j}.
\]
This bounds the \(L^2\) tails uniformly. On every fixed ball the functions are bounded in ordinary \(H^1\) by the local positive density bound. Local Rellich compactness and a diagonal extraction give strong local \(L^2\) and weak local \(H^1\) convergence. The tail bound passes the zero means and unit norms to the limit. Local uniform convergence of the weights and lower semicontinuity bound the limiting energy by \(1/C_*\), first on balls and then globally. This contradicts the limiting Poincaré inequality, which extends to the weighted Sobolev space by the same cutoff and smoothing argument.

At fixed \(M,L\) the possible \(n\)'s in (1) are finite and \([-1,1]\) is compact. If the bound \(m/1000\) failed for observations at arbitrarily large \(\eta\), pass to constant \(n\) and convergent \(s\) along that sequence. The input signals lie in a fixed compact set and converge weakly to the constrained input at the limiting \(s\). The stability statement contradicts (3) whenever its strict margin holds.

One may choose a single finite \(\eta_M\) at each \(M\) by requiring for all integers \(1\le L\le M\) that the costs change by at most one, and that the observation bound \(m/1000\) hold whenever the constrained constant is uniformly below \(m/2000\) on (1). This is a finite list of convergence requirements. For every fixed \(L\) the resulting smooth models eventually have the asserted bounds. This is an existence argument without any estimate on the extra strength needed. The prescribed grouping and the extra coupling can change with the mesh.

### 6. A version symmetric under permutations of the axes

In the independent compact example put four unit vectors at each spacetime point, one for each direction. Couple a vector only to the same species at the next site in its own direction, with parameter \(\tau\sim M/c\) for all four directions. This local rule is covariant under permutations of the axes and the species. The species along time gives exactly Sections 3 and 4. Each other species contributes independent, identically distributed entire spatial fields at different times. Thus each of the latter three partition factors on a ring of length \(h\) is a positive slice integral raised to the \(h\)-th power. These factors cancel in \(K_m\). For that time crossing, the observations only need the time species. The other species give zero crossing strength, so any additional observation coordinates can be independent standard Gaussian noise. The Poincaré estimate persists by tensorization. This version has a parameter growing linearly with \(M\), and does not enforce a coupled four-dimensional field. Axis permutations alone do not prevent large multiplicity.

### 7. The likelihood price in these examples

Let \(P\) be the joint law of \(U,Z\), let \(P_0\) be the product of its marginals, and put \(h=dP/dP_0\). The amplitude affinity argument of YM-R182 Section 2 uses only positivity, the two trace powers and the separation through \(Z\). It applies to all the above models, including the Gaussian chain by its finite trace integrals. Therefore for every \(R\ge1\),
\[
       P(h\le R)\le\sqrt R\int\sqrt h\,dP_0
               \le\sqrt R\, e^{-K_m/4}.
\]
In particular \(P(h>R)\to1\) at every fixed \(R\) and the higher moment \(\mathbb E_P\sqrt h\ge e^{K_m/4}\) by Cauchy with \(\mathbb E_P h^{-1/2}\). There is no conflict with the sufficient conditions that retain the likelihood price. Replacing \(c\) by an even larger fixed number in these examples can make the asymptotic coefficient \(C_P/m\) arbitrarily small while still leaving \(K_m\to\infty\).

## Not done / not checked

GAP: the models show the failure of an inference using only a small unconditioned Poincaré coefficient on the indicated cuts, the product crossing law and positive transfer structure. Even the axis-symmetric extension has independent species. The examples with separate time chains discard the spatial dynamics of the transmitted degrees of freedom, and the grouped example imposes a size-dependent pattern and an additional spatial coupling. They do not establish a failure of a Wilson estimate or exclude bounds using the full spatial structure, an additional likelihood condition, or the labeled mixture.

## Resume here

Control the number of independent soft modes visible in the likelihood ratio at the chosen cut. An estimate of a single longest correlation time or an ordinary variance constant can leave the total information uncontrolled when the multiplicity grows.
