# YM-R222r | Review of the bounded likelihood, small-support and one-exponent tests

## Result

The three finite screening implications survive the checks below. YM-R222 requires ordinary gauge-invariant Poincaré on the entire periodic field and a reference cost in the same spatial volume within its quadratic allowance. YM-R224 and YM-R225 can take a bounded smaller-volume reference through the cubic spatial comparison. They then require an additional estimate on the larger ring. The three choices include a lower bound on the energy of small-support vectors, a normalized Beckner inequality at one exponent, or an entropy bound on every unit vector in one low spectral subspace. Each hypothesis must hold on the meshes used for that reference.

## Labels

**conjectured**. Paper check of the finite conditional results, including the revised YM-R222, YM-R224 and YM-R225. Their Gaussian-cut inputs concern the same unconditioned periodic law. A physical estimate for any of these tests remains open.

## Evidence

### 1. The maximizer, the angular weight and postselection

Fix a cap \(R>0\). The variational derivative used in YM-R222 (4) is an affine lower bound on the sum of output divergences. Its error at a competitor is the sum of that competitor's output divergences relative to the optimizing outputs. Thus any maximizer also maximizes the linear entropy problem over the cap. The solution is \(h=\exp\min(R,F/\alpha-c)\). The cap is closed under weak convergence on the compact field space. Gaussian mixtures with uniformly bounded means give continuous output entropies. The smooth soft minimum bounds the squared gradient of \(\sqrt h\) by \(h|dF|^2/(4\alpha^2)\). Gauge invariance is preserved.

Taylor expansion in \(\sqrt h\) on its capped interval gives \(D(h)\le2(2+R)\operatorname{Var}\sqrt h\). At the maximizer ordinary Poincaré and the Gaussian gradient estimate then give \(D(h)\le 2(2+R)C_PtQ_w D(h)/\alpha^2\). This justifies the sharp threshold in the variational bound by decreasing \(\alpha\). The factor in the gradient estimate uses the weights \(2e^{2s}+14e^{-2s}\) from the periodic two-arm count in YM-R216. Integrating their reciprocal on the real line gives \(\pi/(8\sqrt7)\). Hence \(Q_* = 8\sqrt7/\pi\) and \(b(C)^2=2tQ_*C\). Compactly truncated reciprocal weights approach this infimum. The lower bounds on the output at each cut are independent of the weight parameter. Passing to the limit **after** using those bounds gives exactly \(Q_*\) in the endpoint implications. A fixed loss from compact support is unnecessary.

For a one-bank density the conditional expectation given a later layer retains the same cap, invariance, and subsequent marginals by the reference Markov property. The backward tail-sum recursion in YM-R222 (6) follows. For a two-ended postselected tilt a different inequality applies. Conditional independence of the endpoint banks given a Gaussian cut under the reference gives \(H_u+H_v\le D+H_Z\) by the relative entropy chain rule. If the probability of \(g>e^z,\ h\le e^{2z}\) under the one-bank tilt exceeds \(e^{-z/2}\), conditioning on this event gives an invariant law capped at \(5z/2\). The input conditional divergence costs at most \(z/2\), and the output marginal has divergence at least \(z\). This gives \(H_Z\ge z/2\) at every cut. There is no restart of this postselected law. The layer-tilted field \(h_{x,u}\mu\) reproduces the true \(C_u\) and subsequent marginals given \(X=x\). It need not reproduce conditional layers on the far side of \(C_u\) toward \(X\). The source weights at all restarts remain \(P_X\).

### 2. YM-R222 and YM-R224

The projected transfer is pointwise positive and positive semidefinite. Bounding the two incoming kernels by geometric means of their diagonals gives product domination at logarithmic cost \(K_0=2\log S_r-\log S_m\). The two ratios of the majorant marginals to the true marginals have unit means. Splitting their sum of log likelihoods yields \(\tau_r(z)\le2e^{-(z-K_0)/2}\). Subdividing at descending thresholds costs less than \(42b_*\sqrt{R_0}\) layers including rounding, since \(12\sqrt2/(\sqrt2-1)<42\). The sum of the corresponding exceptional probabilities is at most \(3e^{-z/2}\). A subdivision can depend on \(z\) because the terminal layer and its true law stay fixed. This yields \(\tau_j(z)\le5e^{-z/8}\) above one and information at most \(1+40e^{-1/8}<37\). The printed 41 suffices.

At the final cutoff \(R\), replacing the removed mass \(p_x\) with the constant density \(p_x\) restores normalization, caps the density at \(e^R+1\), and has entropy at most the original for \(R\ge1\). Charging the binary mixing labels and integrating their concave entropy leaves \(R\tau_j(R)+\int_R^\infty\tau_j(z)\,dz+2h_2(\tau_j(R))\). This charge uses the true joint law. At \(R=160\) and final distance at least \(196b_*\), the total information is at most \(41e^{-13}+1050e^{-20}\). The affinity of the opposite-layer law with the product of its marginals is at most \(S_m^{-1/2}\), giving \(K_m\le2I(X,Y)\) in mutual information notation.

In YM-R224 a failed likelihood step yields a witness without using Poincaré. At \(\alpha=d/10\), the postselected law gives objective at least \(dz/4\). Since the objective is at most \((d-\alpha)D\) at the maximizer, its entropy is at least \(5z/18\), and its cap bounds its entropy above by \(5z/2\). The weight \(\mathbf1_{[-1,1]}/2\) gives \(Q_w=4\sinh 2<16\). Thus \(\mathcal E(\sqrt{\rho})\le4000tz/d^2\). For the optional link bound, each transported or direct occurrence contributes at most \(2t(1+\sinh(2)/2)<6t\) in the angular average, with at most six contributions per link. Clipping gives \(|\nabla_e\log\rho|\le360t/d\).

The event \(\log\rho\ge z/8\) has tilted mass at least \(1/20\). At \(z\ge32\), the truncation \(F=(\sqrt\rho-e^{z/32})_+\) has squared norm at least \(1/80\) and support of reference probability at most \(e^{-z/16}\). Its energy quotient is at most \(320000tz/d^2\). At a distance of \(600\sqrt{t z_i/\lambda_i}\) the upper quotient is at most \(8\lambda_i/9\), incompatible with a lower bound \(\lambda_i\). Interpolating the dyadic tail bounds by monotonicity costs a factor two in the exponent. With \(R=512\) and final distance \(400b_*\), the information is at most \(112e^{-15}+2970e^{-32}\). The full small-support profile is monotone. If only truncated maximizing vectors are tested, every required vector at every higher threshold and distance must be covered separately.

For YM-R224 (8) a unit vector \(u\) in the low band satisfies \(\|\mathbf1_S u\|_2\le e^{-s/8}\) when the support set \(S\) has mass at most \(e^{-s}\). The restricted norm is the object being bounded. Duality gives high-band squared norm at least \(1-e^{-s/4}\) for a unit vector supported on \(S\), hence energy at least \(E/3\) for \(s\ge2\).

### 3. YM-R225, the spectral test and the order of the limits

For \(q=1-1/s\), integrating the second derivative comparison up to \(e^s\) and using \(\psi(x)\ge x/8\) above \(e^s\) gives \(D(h)\le8\max(s,R)\mathcal B_{2q}(\sqrt h)\). In a postselected step the energy coefficient is \(16C\max(1,5z/(2s))\) and the additive defect is \(8\epsilon\max(s,5z/2)\). An exact bound forces a zero-entropy maximizer at \(\alpha>\sqrt{A_z tQ_w}\). With defect \(\Delta_z\le z/8\), taking \(\alpha=\sqrt{2A_z tQ_w}\) instead gives \(D\le2\Delta_z\le z/4\). Combining these bounds with \(H_Z\ge z/2\) yields the strict thresholds in (7). The integer distances with coefficients 23 and 64 exceed those thresholds. The latter applies for \(z\ge s\) at \(\epsilon\le1/160\). An exact inequality gives Poincaré by expansion at the constant. A defective inequality needs a separate Poincaré input.

The dyadic distance coefficients \(38,79,219\) dominate \(11,23,64\) respectively times \(\sqrt2/(\sqrt2-1)\). Integer rounding adds at most \(P_0\) before the final step. In (12), duality represents \(\sqrt{\mathcal B_p}\) as an infimum of seminorms dominated by the \(L^2\) norm. Each is 1-Lipschitz, so the infimum is also 1-Lipschitz, including at \(p=1\). The cutoff \(s/C\) pays for the high component with its own energy, and squaring the sum introduces the factor two. In (13), \(G=\log\max(1,f^2)\) obeys \(\int e^G\le2\) and \(G\le R\). The entropy variational principle on the normalized low component costs \(D_\Lambda+\log 2\) and the high component costs \(R\mathcal E(f)/\Lambda\), both with factor two. Thus \(z_*=16(D_\Lambda+\log 2)\) suffices. Both spectral tests concern all superpositions.

Writing the transfer cost at width \(r\) in the large spatial box as \(K_{\rm large}\), positivity gives \(K_0\le2K_{\rm large}\). YM-R165 (1) gives \(K_{\rm large}\le(2L/b-1)^3K_r\) at the same coupling. This supplies neither the quadratic reference allowance in YM-R222 nor a small-support or spectral estimate in the other two notes. In YM-R224 the dyadic distances in mesh units are at most \(2400M\sqrt{s_i/\omega(s_i)}+1\). A common \(\omega(s)/s^{1/3}\to\infty\) makes their sum \(o(LM)\) in the stated order. A large fixed coefficient at \(s^{1/3}\) also works by summing a geometric series. The one-level alternative uses the full profile's monotonicity.

For YM-R225 the exact-exponent route permits \(s_L/L\to\infty\). The displayed defective-exponent argument additionally uses \(s_L=o(L^2)\). The low-band entropy route uses \(D_{s_L/C_P}=o(L^2)\) uniformly on the selected fine meshes at each multiplier. For \(s_L=cL\), the large-\(L\) strict margin uses 79 for the exact and spectral cases, and 219 for the defective case. The available fraction at fixed \(L\) is \(1/2-b/L\). All required tests must meet on arbitrarily fine meshes at each of arbitrarily large fixed multipliers with common physical constants. One then selects one multiplier with strict margin and takes its hits. Logarithmic running alone supplies none of these inequalities.

### 4. Independent readings and amendments

Kimi K3.1 Pro and Opus 5.5 each reviewed YM-R222, YM-R224 and YM-R225. Their angular normalizations, exceptional charges and finite implications agree. The revised YM-R222 already separates the generator of the full periodic field from the transfer in Euclidean time. The revised YM-R225 states positivity, the imported spatial comparison and the fixed-multiplier margin. Its third example resolves the missing direction at the specified cutoff. A bit of mass \(e^{-L^3}\) refreshed at \(3s/(4C_0)\) lies in the band through \(s/C_0\). The exact Beckner bound holds because \(\mathcal B_p(f)\le\operatorname{Var}(f)\le(2C_0/s)\mathcal E(f)\). The normalized indicator gives entropy \(L^3\). Changing the cutoff could remove the example.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R222 | Kimi K3.1 Pro | 8e8af7d50d87e9de775b947d3b5f4155ad9f365296b46976e5339886a6f3d418 | 9beaa47473d6fa66e33a19d3f66f981525a8992cb45c5fcff9cbb7eec6ba0766 |
| R222 | Opus 5.5 | 8e8af7d50d87e9de775b947d3b5f4155ad9f365296b46976e5339886a6f3d418 | efd6632ff77f62a86bfe0974731bc44817d952320b484c3588a30e7de8080eb4 |
| R224 | Kimi K3.1 Pro | 382485129e0ca9a0909d7b6d8c4d3e6987cec2be596755ef2c18b616d4c0c71a | cd705c6953af251e0727d611ef6e5ce44976f040a514b8c2d6978d6f9c2f4c5a |
| R224 | Opus 5.5 | 382485129e0ca9a0909d7b6d8c4d3e6987cec2be596755ef2c18b616d4c0c71a | 65ac4b8edda6cb62e4397951776df225eb468ed72677cca980ed55f92b160d5f |
| R225 | Kimi K3.1 Pro | 1158efe2cb2d242acd9eaeefc27b92c87b0c68750b42d228ba99bcb07b976df6 | 33359ac4ddd331ef1ee9800aa2f5d6c6d0df8218d82ba9c51a262d0cbe5e7cf7 |
| R225 | Opus 5.5 | 1158efe2cb2d242acd9eaeefc27b92c87b0c68750b42d228ba99bcb07b976df6 | 20e419e426f4e89230a29a715161a5de89489760ab76a8ee5cd6ddf8f7de674b |

## Not done / not checked

GAP: No unconditioned Wilson Poincaré, Beckner, small-support or low-band concentration bound at the required physical scale was established. The common smaller-volume reference in YM-R224 and YM-R225 is also an open input. These comparisons give finite sufficient conditions for a strip hit. They do not establish a continuum mass gap.

## Resume here

YM-R224 now states the invariance, tilted marginals and restricted norm at f50de88b after the readings of 2ebc7a1b. The printed numerical margins in all three notes can be kept.
