# YM-R196r | Review of conditional relaxation and the physical scale

## Result

The Kimi and Opus readings of YM-R196, YM-R198 and YM-R199 support the finite conditional implications. The two fixed-coupling thresholds \(m\ge512\) and \(m\ge224\) check for even \(m\), spatial periods \(2m\) and \(0<t\le7/20\), subject to the residual-field estimates used in YM-R196. At running coupling the proposed uniform Poincaré criterion would suppress every normalized correlation across a positive fraction of a fixed physical box. A surviving correlation on the same sequence rules it out. The averaged test in YM-R199 avoids that inference and still needs a physical estimate including the sum over all relevant links.

## Labels

**conjectured**. Paper review. The matching and residual-field estimates of YM-R190 and YM-R192, the compact smooth heat theory and the symmetric positive Wilson transfer are inputs. No simulation, formal replay or continuum construction.

## Evidence

### 1. Transfer, conditional densities and information

With the spatial weight split into equal halves, the temporal transfer \(T\) is symmetric and has a pointwise positive kernel. The opposite joint density is \(p(x,y)=T^{m/2}(x,y)^2/Z_m\). The squared Hilbert–Schmidt norm of \(\sqrt p\) is one. The sum of fourth powers of its singular values is \(Z_{2m}/Z_m^2\) by the four-kernel integral. The largest singular value dominates the pairing with the product of the square roots of the marginal densities. Jensen under \(p\) bounds that pairing below by \(\exp[-I(X,Y)/2]\), where \(I\) denotes mutual information. This proves \(0\le K_m\le2I(X,Y)\).

At each prefix keep \(U_i\) free. Its conditional density \(F_z\) given the remaining variables is independent of the coordinate \(U_i\) and satisfies \(\int F_z\,d\sigma(z)=1\) pointwise. The latter normalization, stressed by Kimi, and \(F_z^2\le H_t F_z\) give the integrated bound in YM-R196 (4). Indeed six disjoint three-link routes give \(|dw_i|\le\sqrt{18}\) in operator norm, while differentiating the log normalizer subtracts the mean of a unit spin. Thus \(|dF_z|\le2t\sqrt{18}F_z\). Those routes lie within \(w+1\) of time zero including for temporal observations. The tower property applies since \(Y\) excludes the coordinate being revealed. Write \(p_Y(z)=\mathbb E[F_z\mid Y]\), \(p(z)=\mathbb E F_z\), with both expectations at the given prefix.

The sign test against \(p_Y-p\) gives the \(L^1\) error. Adding reverse relative entropy is valid at each \(Y\). The term containing \(\log p\) drops out on averaging over \(Y\), since \(\mathbb E p_Y=p\). The remaining log is bounded in absolute value by \(12t\). As Opus observes, subtracting its range midpoint would give \(9t\), with no change to the sufficient scale. In YM-R198 the centered regression \(q_z=p_Y(z)-p(z)\) instead gives \({\rm Cov}(F_z,q_z)=\|q_z\|_2^2\). For squared maximal correlation at most \(\rho^2\) this implies
\[
 I_{\mu_i}(U_i,Y)\le \int\frac{\|q_z\|_2^2}{p(z)}\,d\sigma(z)
 \le \rho^2\int(H_t-p(z))\,d\sigma(z)=\rho^2(H_t-1).
\]
The zero regression needs no division by its norm. The denominator is the one-link marginal at the same prefix.

The separator gives \(I(X,Y)\le I(R,Y)\) by conditional independence. The information chain rule then averages each next-link term over the true law of its prefix. A bad prefix costs at most \(\log H_t\le6t\) by comparison with Haar. Consequently the exceptional charges after doubling are \(12t\sum_i p_i^{\rm bad}\) in YM-R196 and \(2\log H_t\sum_i p_i^{\rm bad}\) in YM-R198. A small fraction by itself gives no size-independent bound.

### 2. Full one-form energy and scalar relaxation

The weights act on link summands independently of the field. The product connection preserves these summands, including the drift in the weighted rough Laplacian. With links fixed, every mixed plaquette block on the free product has norm at most \(t\) per occurrence. For \(c_a=\cosh(a\kappa)-1\) the time-weighted row bounds are \(t(2c_1+4c_{1/2})\) and \(12t c_{1/2}\). Both are at most \(b=3tc_1\). These counts use spatial layers and temporal midpoints. The whole Hodge form dominates \(\|d^*h\|^2\) even after weighting or projecting a gradient onto a set of link components.

In YM-R196 the initial weighted norm is \(\|dF\|\). Integrating the weighted energy and using \(b=1/C\), \(S=C\kappa D/2\) gives the two terms \(\sqrt C/2\) and \(\sqrt C\), each with factor \(e^{-\kappa D/2}\|dF\|\sqrt{{\rm Var}\,G}\). Only the second uses scalar relaxation. Approximate a nonsmooth far test within its own coordinate set.

In YM-R198 the initial weighted form vanishes because \(Q_i=\sinh v_i\) is zero on the source. In the difference of the two energy expressions the mixed Hessian occurs with coefficient \(-(Q_i-Q_j)^2/2\) in the ordered sum. Since
\[
 (\sinh x-\sinh y)^2/2
   \le(\cosh(x-y)-1)\cosh x\cosh y ,
\]
the error is at most \(b(\|Qa_s\|^2+\|a_s\|^2)\). The integrated terminal term at positive time is \(e^{-2bS}\|Qa_S\|^2\) before division by two, correcting a derivative mark in Kimi's integrated display. Dropping this nonnegative term and using \(2\int_0^S\|a_s\|^2ds\le1\) gives (3) as printed. No inverse of \(Q\) occurs. Every far derivative component sees the same \(\sinh x\), \(x=\kappa D\). With \(S=(C/2)\log(2\sinh x)\) for \(x\ge\log5\), (4) gives squared correlation at most \(4e^{-x}/(1-e^{-2x})\le5e^{-x}\). For smaller \(x\) use one. This gain in the total information calculation comes from regression and the squared bound.

### 3. Pins and finite constants

The collar in YM-R196 selects only residual links, at most \(11V\). All six transports for each selected spatial link of the zero slice are then determined by the complete collar. Each face contains exactly one selected link. Thus those selected spins separate from the other free variables given the collar. At every intermediate prefix the selected spins are still free. The log density after integrating them is the restriction of the original residual log density up to a constant. Extend residual velocities by zero to use the full Hessian bound. Every free residual coordinate retains its six occurrences and its one-coordinate derivative bound. This verifies the use of \(C_X=(3-473t^2/20)^{-1}\) with those inputs.

For a selected spin conjugate to Haar and take the complement of the Haar constant as a trial subspace for the second eigenvalue. With the degree-one and higher components of norms \(a_*,b_*\), parity and the projection bound \((1+2a_1^2)/6-a_1^2/4\le1/4\) for a unit linear harmonic give \(|\int u f^2|\le a_*b_*+b_*^2\). After subtracting twice the norm squared and dropping the positive quadratic potential the lower bound at \(r\le21/10\) is
\[
 a_*^2+(57/20)b_*^2-(63/20)a_*b_*\ge0 .
\]
Every two-dimensional space meets this codimension-one trial space. The true ground vector may vary with \(r\). The comparison gives \(C_Y=1/2\) by tensorization. The conditional score variance costs at most \(108t^2/4\) per squared unit velocity. Cauchy and variance decomposition give \(C=C_Y+C_X(1+27t^2 C_Y)\le43283/1646<27\).

In particular \(\kappa\ge13/50\). With \(N\le88m^3\), \(\sqrt{H_t}<3\) and \(H_t-1<8\), the two respective log upper bounds at the claimed thresholds are
\[
 43\log2-33.02<-3,\qquad
 13\log2+3\log224-28.6<-3 .
\]
Indeed the prefactors are bounded by \(2^{16}m^3\) and \(2^{13}m^3\), and \(D=m/2-2\). Both log bounds decrease thereafter. This yields \(K_m<1/20\) for the indicated fixed parameters. Any subsequent growth argument has its own lower width requirement.

### 4. What a uniform gap would exclude

Take \(m=LM\) with fixed \(L\), \(t\sim a\log M\), and \(C=m^2/(ct\log^2m)\). In YM-R196 the prefactor is \(O(m^4(\log m)^{5/4})\) and \(\kappa D/(2\log m)\to\sqrt{c/24}\), so \(c>384\) suffices for this term. In YM-R198 the prefactor is \(O(m^3(\log m)^{3/2})\) and \(\kappa D/\log m\to\sqrt{c/6}\), so \(c>54\) suffices. The exceptional sums retain their own charges. The empty prefix is deterministic. Under the stated small exceptional charges it must be good eventually, since \(t\to\infty\) and \(H_t\to\infty\) by dominated convergence applied to \(e^{-6t}j(6t)\).

Opus's objection applies to the full Poincaré version. YM-R198 (1) then forces squared maximal correlation across \(\delta m\) to be at most \(5m^{-\delta\sqrt{2c/3}+o(1)}\) for fixed \(0<\delta\le1/2\). If the opposite slices retain correlation at least \(\epsilon>0\), their coefficient must satisfy
\[
 C\ge\frac1{3t(\cosh(2\log(5/\epsilon^2)/m)-1)} .
\]
A surviving normalized correlation is an extra hypothesis. Neither its existence nor a universal perturbative estimate for Wilson measure is established by the readings. The one-time relaxation test on the specific link densities does not give the full maximal-correlation conclusion.

Kimi's normalization point concerns YM-R198 Section 4. At each finite period center and normalize the ratio eigenfunction in that period's own marginal. At fixed separation and fixed spatial torus the Hilbert–Schmidt limit gives mean zero and variance one for the original ratio and correlation \(r^d\). Take \(d\)-th roots only after this limit. The projected Wilson transfer has nonnegative spectrum. This argument requires control along unbounded time periods at each given spatial size.

The finite-period hypothesis at a given growing box cannot simply be inserted into that stationary argument. Separately, a conclusion \(K_m=o(1)\) already forces \(S_m-1=o(1)\) by \(S_m=\sum_j r_j^m\le e^{K_m}\). A small fixed bound on \(K_m\) allows a strictly positive limiting cost.

### 5. Coordinate projections and the order of the heat intervals

As both readers of YM-R199 emphasize, a projection onto coordinate summands can destroy exactness. The full one-form argument of Section 2 applies to the new initial data. The estimates in YM-R199 (5) follow from the weighted norm and dissipation bounds. In the integral estimate one uses \(\int_0^s e^{2bu}du\le s e^{2bs}\), which includes \(b=0\). The projections affect coordinates, leaving the field variables and the conditional law unchanged.

The induction runs from \(J\) down to zero while heat always runs forward. Start the interval at \(s_{j+1}\) and evolve for \(s_j/2\). The component at distance less than \(r_{j+1}\) from the initial support has gap at least \(r_j-r_{j+1}\ge r_j/8\) to the projection defining \(R_j\), and at least \(D-r_{j+1}\ge r_j/8\) to the far test because \(D=r_0\ge r_j\). With \(\kappa=\min(1,r_j/(48ts_j))\) the exponent is at most \(-\kappa r_j/16=-L_j\). For the other component use contractivity and the integral estimate with zero weight exponent. Thus \(R_j\le R_{j+1}+e^{-L_j}\|a_{s_{j+1}}\|\) with \(R_J\le e^{-L_J}\|df\|\).

The prefactor sum including the first interval \([0,s_J]\), divided by \(\sqrt S\), is \(1+1/\sqrt2-2^{-J/2}<2\). Monotonicity of the gradient norm and the scalar energy identity on \([s_{j+2},s_{j+1}]\) give \((s_j/4)\|a_{s_{j+1}}\|^2\le\|P_{s_{j+2}}f\|^2/2\). This explains the index \(J+1\) at the shortest required heat time. Approximate the far test only in its own coordinates. The argument works without centering that test since the divergence pairs to zero with constants.

For each \(i\) the squared norm in the direct sum integrates against the prefix law, \(d\sigma(z)/p_i(z)\) and \(\mu_i\) in the remaining coordinates. Each summand has its own dimension and generator. The smooth positive densities on every fixed box give measurable heat operators by conjugation to Haar and continuity of the bounded potential in the pins. Cauchy, the one-link estimates and the triangle inequality in this direct sum give (7), including the terminal \(2\sqrt{72St^2NH_t}\,e^{-L_J}\). The spectral version also keeps this term. In fact, for \(x=S\lambda\), splitting at \(2^{j/2}=x^{1/3}\) gives \(2^{j/2}/1536+x/2^{j+2}\ge x^{1/3}/1536\) before squaring the heat exponential. The full bound in that version is \(A_*\sqrt{B_*}+2\sqrt{72St^2NH_t}\,e^{-L_J}\) for \(\sqrt{K_m/2}\). It counts overlap with the density tests.

### 6. What averaging permits

For \(S=D^2/t\) and \(J=\lceil2\log_2(3072\log m)\rceil\), \(2^{3J/4}\le48D\) eventually at bounded collar width. Hence \(L_j=2^{j/2}/768\) through \(J\), \(e^{-L_J}\le m^{-4}\), and the terminal cost is \(O(m^{-3/2}(\log m)^{5/4})\). The smallest tested time is \(S/2^{J+1}\). This list still reaches below \(S\) by a factor of order \(\log^2m\). It asks for no logarithmic gain in a uniform Poincaré coefficient.

Opus correctly stresses the required uniformity in \(t\). The common \(A,\eta,C_0,w_0\) in YM-R199 Section 5 must hold independently of the running \(t\sim a\log M\), the multiplier and the fine mesh. A growing prefactor \(H_t\) in the proposed estimate could spoil the fixed-\(L\) argument. The initial bound at time zero does not by itself force any such loss at the tested times. For an unbounded set of fixed multipliers one needs arbitrarily fine meshes at each, with all times on the same mesh satisfying the bounds. At \(s=S/2^k\), \(\sqrt V/D^{3/2}\le\sqrt{512}\) and \(ts/M^2\ge L^2/(16\cdot2^k)\). With \(k=j+2\) the summable majorant is a constant times \(2^{5j/4}e^{-2^{j/2}/768}\). Consequently one sufficiently large fixed multiplier gives the budget on all its sufficiently fine qualifying meshes. The upper bound on the limiting cost along those meshes tends to zero as the qualifying multipliers grow. Kimi's quantifier distinction is important. A uniform positive lower bound along arbitrarily large qualifying multipliers and arbitrarily fine qualifying meshes contradicts the profile. A small positive limit at one fixed multiplier is compatible.

Opus also notes a useful gauge reduction. For the full spatial slice, order a spanning tree first, growing it from one vertex. At each of the first \(V-1\) edges a new endpoint has no pinned incident link. A gauge transformation there fixes the prefix and \(Y\) and acts transitively on the edge by left or right multiplication. Thus \(p_Y=p=1\) and the regression is zero. Omit these terms in the regression sum and the ensuing upper bounds, keeping the tree pins in all later laws. This leaves \(2V+1\) charged indices. Their number still has cubic order.

The omitted heat variances themselves need not vanish. At a new endpoint the group average of \(f_{i,z}\) vanishes by equivariance of \(F_{i,z}\) and its Haar normalization. This property is preserved by heat since the action is an isometry preserving the conditional density. For such a test \(g\), applying the Haar sphere gap three along that vertex orbit and averaging in the field gives \(\|g\|^2\le(8/3)\|dg\|^2\), since the derivative of the action meets eight incident links. Scalar heat dissipation yields the squared-norm factor \(e^{-3s/4}\). Exact omission uses the zero regression. This does not settle the remaining indices. The empty-prefix objection in Section 4 applies to a full Poincaré bound imposed there. A modified test dropping that term makes no such demand.

The table records SHA-256 identifiers for the six readings.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R196 | Kimi K3.1 Pro | 1f2f65c24e6a081bd9a875e8cc9e0a31d6adc66dc3a064ebeb1d464e2bfddc76 | b641e5f2d45cfd7e3bd032ae23303bca9f5aa1378b8952c74b6e58f6f4d8ce88 |
| R196 | Opus 5.5 | 1f2f65c24e6a081bd9a875e8cc9e0a31d6adc66dc3a064ebeb1d464e2bfddc76 | 408aa8475c72f06863d463feaba79c56bff6c6e7a426a5abf84125bb27e8a9c0 |
| R198 | Kimi K3.1 Pro | 201868045e4c3eb153586c291730a96ad2da7640c9c60dd17d7469ca1151a1fd | dbac581f97f6b4f0b42be7b5c53ff1397b427457ce8dcf323fdbcfece81de7c3 |
| R198 | Opus 5.5 | ef22d40bd9fda4b31b21a0ff4a39fe0541039a4cdfc620c58813e4b0bcab7d92 | 81c9e059cc128526191cb598b3ca20d0de504409303e8a1b10be6f84c6f3bc37 |
| R199 | Kimi K3.1 Pro | 1e67ad8c6a22f500a452091402c4babb1a5ed59d11c4da83562a11d845ae8f59 | 8682637d431374e3e581e7b8341a22d0775eed26d54451e5b6978e28b4405bab |
| R199 | Opus 5.5 | 1e67ad8c6a22f500a452091402c4babb1a5ed59d11c4da83562a11d845ae8f59 | 1f54c722dbaee32531d8ea2b3f70e86eaad49196a6e3b48d35b49d2fe0da5c32 |

## Not done / not checked

GAP: no running-coupling estimate for the averaged density tests is established. Averaging avoids an inference about every normalized correlation, while retaining the need to control a nonnegative sum of order \(m^3\) contributions. The finite checks do not prove a physical seed, a continuum measure, uniqueness or a mass gap.

## Resume here

Compare the weighted spectral overlaps with the massive Gaussian calibration in YM-R200. For Wilson measure, separate the contributions that vanish by gauge symmetry and seek a bound uniform in the running coupling for the remaining conditional laws.
