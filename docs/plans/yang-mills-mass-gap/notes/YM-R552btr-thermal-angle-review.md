# YM-R552btr — Contrarian source review of thermal compaction and the two-ended angle

## Verdict

Same-family paper review of R552br at 0a27a2685, R552bs at 300f718e4, and R552bt at 314ecc902. Accept the conditional implications at the stated fixed-period order of limits, with the scope and two extra controls below. The Wilson short normalized heat bound and the uniformly strict actual-bridge angle remain unproved inputs. This is not the independent-family reliance receipt.

## 1. R552br: compact feature argument and actual pinned laws

The normalized kernel powers use the same bare coupling and spatial geometry at each fixed cutoff. I checked R552bp at f970b8e86, section 3, for the endpoint half weights, Haar composition, temporal link assignments, and actual return factor. This is the correct probability reference for the sampled cyclic marginal. The scalar top normalization cancels in its density. The positive gauge-projected kernel can act on the original full slice space with zero modes; none of the argument requires invertibility or completeness of its nonzero spectrum.

The feature normalization is exact. With \(s=S_N(\tau_N)\), \(D=K_{\tau_N}(x,x)/s\) and the features \(z_i\) of R552br section 2, one has \(\|z(x)\|_{\ell^2}=1\), \(\int z_i z_j\,d\mu_N=\delta_{ij}e^{-\tau_N E_i}/s\), and the factor \(D\) at every cyclic vertex is absorbed once by the change of reference measure. A continuous positive kernel on the finite product compact slice supplies the spectral diagonal. The bound
\[
 (i+1)e^{-\tau_NE_{N,i}}\le C
\]
makes the tail of \(k_{N,t}\) small uniformly on the coordinatewise compact unit ball whenever \(t-\tau_N\) is bounded below by a positive number. Coordinate weak convergence and bounded finite-prefix coefficients therefore suffice for the stated uniform kernel convergence and coordinate orthogonality. Escaping Hilbert-space norm of the features is allowed, because the limiting compact coordinate space is the closed unit ball, not its unit sphere. No illicit assumption that the limiting eigenfunctions form a complete basis is used.

On the limiting support, pointwise nonnegativity follows by approximating both points through the finite raw feature images and using aligned times. The semigroup formula is preserved by integrating finite prefixes and their uniform tails. The positive-time analyticity argument relating a positive pair to every \(T>2\tau\) works: splitting one positive pair integral produces a positive-measure set of intermediate points; for those points both analytic factors are nonzero and nonnegative, so their product is positive for almost every split of any \(T>2\tau\). Fubini applies to the bounded kernels. Continuity on the support makes transitivity at an intermediate point valid. Active classes need not be connected geometrically or have a common lower density.

In the hybrid-path proof the conditional-copy law uses the density \(F_N(b,x)F_N(b,y)/p_N(b)\) against independent raw reference variables with pins taken once. Averaging the rare event \(p_N<\gamma\) uses its actual weighted marginal and costs at most \(\gamma\), not a reference-law probability bound. On the nonrare event, uniform convergence of products and the limiting support relation imply the probability of a hybrid density below \(\delta\) tends to zero as claimed. The bound for a consecutive projected hybrid pair has unused coordinates integrated out against probability references. The exact resampling pair density uses the same reference variables and the denominator \(p_{N,-i}\) only once. On the retained event this yields the claimed \(C^{3m}/(\gamma\delta^2)\) domination. This proof works for raw measurable functions varying with cutoff, even if no limiting coordinate representation of the functions exists. It genuinely needs a nonempty common pin. The two-state control in section 5 correctly blocks deleting that pin.

## 2. R552bs: local residual sign with an explicit defect

The actual two-ended bridge density (1) follows after fixing the full remaining sampled slices. Its endpoints are distributed under the actual cyclic marginal with the complementary return kernel. Because the pointwise defect is a supremum over bounded real tests for each pair of endpoints, the same defect also applies to tests that additionally depend measurably on the rest. The local conditional covariance argument therefore does not replace an exterior-dependent function by a test fixed before observing the other slices.

One can give a direct uniform defect estimate for (3) without compactness of the three-vector Gram matrices. Let \(f=F-\mathbb E[F\mid\text{rest}]\) and \(u=P_i f,v=P_j f\). For \(|F|\le1\), their ordinary norms, and the projection residual norms, are at most one. As in R552bs,
\[
 |\langle u,v\rangle|\le\rho\|u\|\|v\|+\varepsilon,\qquad
 \varepsilon=4\,\mathbb E[e(x,y)] .
\]
Write \(a=\|u\|\), \(b=\|v\|\). If \(ab\ge\sqrt\varepsilon>0\), the two normalized projection lines have absolute inner product at most \(\rho+\sqrt\varepsilon\). Decompose \(f\) into their span and its orthogonal complement. In the span the two residuals are orthogonal to their respective projection lines, so the cross term is bounded below by minus \((\rho+\sqrt\varepsilon)\) times their norm product. The common orthogonal complement contributes a nonnegative squared norm. If instead \(ab<\sqrt\varepsilon\),
\[
 \langle f-u,f-v\rangle=\|f\|^2-a^2-b^2+\langle u,v\rangle
 \ge-\min(a^2,b^2)-ab\ge-2\sqrt\varepsilon .
\]
For zero \(\varepsilon\) use the first case when \(ab>0\) and the nonnegative direct residual when one projection vanishes. Thus (3) follows with the explicit choice
\[
                     \delta_N=4\sqrt{\mathbb E[e(x,y)]}.
\]
Take its maximum over finitely many positions at fixed period. This preserves the cutoff-wise defect order and is useful if a future measurement produces certified angle defects. It is still not enough to use a defect that vanishes only with the outer period without controlling the persistence constants.

For the propagation bound I recomputed \(D'_t/2\) using idempotence of each \(Q_i\). Nonadjacent conditional projections commute because their two sites are conditionally independent given the remaining slices. On a free adjacent edge the weighted loss is indeed \(\rho(b_i+b_{i+1})r_i r_{i+1}=2\rho\cosh(\kappa)y_i y_{i+1}\). The sum over the open path, and the weighted errors counted twice per interior site, give (4). Its damping coefficient \(1-2\rho\cosh\kappa\) is correct. The Poissonized update generator preserves the bound one and the pin conditional mean. For fixed period, the eventual variance inequality from R552br at any given tolerance applies to the evolving bounded cutoff functions. Sending cutoff first, heat time second, tolerance last gives (6); no rate uniform in the physical period is invoked. Integrating the weighted derivative with the support counts gives (7) with the stated exponent and a period-independent prefactor for fixed support widths.

## 3. Actual native early pin and order of returns

Checked R552bo at b24e693e4 sections 4–5, R552be at d6e54e553 section 1, R552am at 1229b1c1c sections 3–4, and R552bf at 58851261e section 4. In particular R552am section 3 explicitly says that integer schedule shifts embed on every lattice. The early sample pin at \(-M\) and plane \(-M+1\) in R552bs are therefore aligned when \(M\) is an integer. Any global aligned translation of the sampled grid preserves the actual Wilson endpoint laws used in (2). The time-spacing rounding is harmless at fixed finite period as the cutoff is removed, and the fixed pin does not change the bridge by dropping the complementary thermal arc.

For the reflected band test, include the full fine dependence cones at each fixed opening, not only central coarse links. R552bf's disjoint-seed identities are the reason conditional products can be pulled back to the fine paired readings. Given all sampled full slices, separated arcs are independent under the ordinary fine cyclic law. The conditional averages therefore have support only in their own sampled bands and bracketing slices. At fixed \(D,M\), choose periods and then cutoffs for fit. The distance in stride indices has a lower bound \(2D/h-O(1)\) for sufficiently late periods at that fixed \(D\), since \(h_P\to h\). This is compatible with a common additive constant after the outer return and before \(D\to\infty\).

For the projection onto the actual early pin, the ordinary \(L^2\) dual function of that slice has a bounded version at each finite cutoff (its bound need not be uniform). It is used on the strictly past side of the aligned plane, where its reflected norm is at most its ordinary norm. The shifted future primitive in the time difference lies strictly on the other side for the chosen delayed band. Reflection Cauchy–Schwarz and the simultaneous Gram shift from the source then cost at most \(C_f/(M+2)\). Taking \(M\to\infty\) after the iterated cutoff/period return disposes of the early pin without assuming a positive finite-temperature spectrum on a finite torus. The auxiliary test difference introduces the factor \((1-X)^2\) and can exclude only positive energy intervals. R552am norm approximation and the reducing native space give the required transfer from all fixed bounded copied templates. The proof does not establish simplicity of the zero-energy space. The native margin, aligned fine-copies, and common-countable-selection source hypotheses are inherited as stated, not proved here from Wilson alone.

## 4. R552bt: Hilbert–Schmidt argument below the old threshold

The constructed common probability space can carry the raw slices and the limiting feature simultaneously by the partition coupling described in section 1. It is acceptable to have no convergence of raw configurations. The lifted \(b_{N,i}\) with finite limiting energy are uniformly bounded at each such index and converge in probability, hence strongly in \(L^2\); fleeing energies give vanishing operator norm. The uniform eigenvalue tail bound from R552br and the Hilbert–Schmidt estimate
\[
 \sum_{i>J}e^{-2t_NE_{N,i}}
 \le C e^{-(2t_N-\tau_N)E_{N,J+1}}
\]
establish precisely the required strict threshold \(2t>\tau\). Positivity preservation on the common probability space follows from the lifted positive raw kernel at aligned times and the closed positive cone after norm convergence. No convergence to the identity on the enlarged space at zero is asserted.

The class argument works at short times: if for positive \(f,g\) the scalar semigroup pairing is positive at time \(s>0\), then \(v=\min(f,T_sg)\) has nonzero overlap with the active spectral span. By positivity preservation \( \langle f,T_{s+d}g\rangle\ge\langle v,T_d v\rangle>0\) for all \(d>0\). Analyticity then supplies an earlier positive value before any prescribed positive duration. This proves the positive-pair dichotomy and the preservation of each large-time class. Active classes are relatively open and countable. For \(t>\tau/2\), the extra row argument, applying \(T_{t-s}\) to the nonzero nonnegative \(L^2\) rows at any \(s\in(\tau/2,t)\), really is needed to get strict positivity of the short-time kernels almost everywhere within each class. It is valid by Fubini and the Hilbert–Schmidt composition rule.

The bound on the integral of a cyclic product of absolute kernels by their \(L^2\) norms follows by repeated two-edge convolution and Cauchy–Schwarz. Thus each of the finitely many cycle telescoping terms tends to zero in \(L^1\) when \(\tau<2h\). On the lifted product reference, conditioning on extra reference information in a subset of coordinates does not change a predictor of a raw function: the product reference is independent across positions and the full density uses only the raw coordinates. The variance/energy comparisons via infima of bounded quadratic prediction losses then differ by at most \(4\) times TV. I checked R552bb at e23ef2574 section 3 for this bounded-loss method.

Two conditional copies under the fixed limit density have all hybrid endpoints in the same active class through their common pin. The consecutive hybrid pair law is absolutely continuous with respect to the exact conditional resampling pair law. Strict densities almost everywhere on class squares suffice because each hybrid samples distinct independent reference coordinates in the base law. For bounded moving functions, absolute continuity with a **fixed** limiting Radon–Nikodym derivative transfers vanishing residuals via truncation of that derivative. This avoids assuming any uniform density ratio in cutoff. A new subsequence can be taken at every violating fixed period; no claim of uniform TV over growing \(m\) follows.

## 5. New endpoint and short-trace counterexamples

The condition \(\tau<2h\) is sharp for the TV compaction mechanism in section 3 of R552bt, even with fixed sample count \(m\ge3\). Take \(n\) independent two-state coordinates with uniform reference, and a strictly positive reversible one-bit transfer kernel \(K_t(s,s')=1+e^{-tE_n}ss'\) on signs. Its constant mode has eigenvalue one and its centered sign has eigenvalue \(e^{-tE_n}\). Let \(E_n=\log(n)/(2h)\), choose aligned mesh \(h/n\), and take the tensor product of the \(n\) kernels. Then
\[
 S_n(2h)=(1+1/n)^n\le e,\qquad E_n\to\infty.
\]
The normalized diagonal reference \(\mu_n\) is exactly uniform because the diagonal kernel is constant. All nonconstant eigenmodes escape to infinite energy, so the limiting operators on the common probability space have only the constant mode and limiting cyclic density one.

At each actual \(m\)-slice ring with stride \(h\), consider one adjacent pair of full slices. Its \(n\) independent sign products have mean
\[
 c_n=\frac{r_n+r_n^{m-1}}{1+r_n^m},\qquad r_n=n^{-1/2}.
\]
This follows directly by integrating the remaining ring arcs. Thus \(\sqrt n\,c_n\to1\). The sum of the \(n\) products divided by \(\sqrt n\) converges in law to a normal with mean one and variance one (bounded independent triangular array). Under the independent uniform product reference it instead converges to the standard normal. The event that this normalized sum exceeds \(1/2\) has limiting probability difference \(2\Phi(1/2)-1>0\). Hence the actual cycle laws cannot converge in TV to the constant limiting density on any such common-space coupling. The event is allowed to depend on the raw cutoff variables. This does not disprove pinned irreducibility at equality; it disproves extending the **TV proof** to equality using the same trace premise. The simple heat-cap counterexample already in R552bt also blocks uniform Hilbert–Schmidt tails there.

A bound on the normalized trace at the full period alone does not provide a short-duration bound. For \(0<\tau<\sigma<P\), take a finite positive reset transfer with one constant eigenmode and \(\lfloor e^{\sigma n}\rfloor\) excited modes of energy \(n\), with uniform stationary probability. For all positive times the normalized kernel is \(e^{-nt}I+(1-e^{-nt})\Pi_{\rm const}\) as an operator. Then \(S_n(P)\to1\) while \(S_n(\tau)\to\infty\). Purity at a fixed full period likewise tends to one. This checks against importing the full-period seed or entropy measurements as the required short thermal bound. A bound at \(\tau<2h_P\) needs a separate actual-geometry argument or a corresponding short-period observable.

No model or hardware run was used in this review. All counterexamples are abstract finite transfer families, not Wilson counterexamples. The strengthened conditional bridge criterion remains contingent on two actual Wilson estimates and its specified native return hypotheses.
