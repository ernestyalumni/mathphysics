# YM-N09 cross-family review

## Result

- R1. The ten completed reductions replay, and independent batch errors support all point-estimate readings at the registered nodes. The second half of prediction 2 fails in all five specified cells. Prediction 7 remains open at D6.
- R2. The thermodynamic integration, transfer-step symmetry, conditional-link estimator, and necessary-condition algebra check out. The 12-node data leave quadrature bias unresolved, especially at B6 and C6.
- R3. The free real scalar determinant and Nambu–Goto ground-level formula check out within the model. The determinant contains multiparticle excitations of a single species, so it gives no count of excited string levels.
- R4. Fresh offline Lean compilation reproduces all nine axiom reports. The lattice interpretation of the finite-family theorems requires a separate argument.
- R5. **Changes requested.** Qualify the threshold and model summaries, report the numerical sensitivity, and correct the neighbor-cache and completion/checking claims below.

## Labels

- R1 — **reproduced**. Findings 5, 8, and 11.
- R2 — **verified** for the identities and **inconclusive** for a bound on the observed quadrature bias. Findings 1–4 and 7.
- R3 — **reproduced** for the determinant and standard ground-level formula. The description of the Wilson data by the scalar field remains **conjectured**. Findings 13–14.
- R4 — **kernel-checked** for the declarations in finding 15. Findings 15–16 record the verification scope.
- R5 — **verified** for the specific reproducible discrepancies. The verdict also reflects the **inconclusive** numerical systematics.

## Evidence

Citations below use these pinned file names. Line numbers refer to the cited versions.

| Key | Source |
|---|---|
| D | `mathphysics@78f1deb:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N09/design.md` |
| F | `mathphysics@95830e7:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N09/report-n4.txt` |
| R | `mathphysics@ea6df55:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N09/report.txt` |
| N | `mathphysics@ea6df55:docs/plans/yang-mills-mass-gap/notes/YM-N09-twist-ratios.md` |
| A | `mathphysics@a185310:Rust/lattice-gauge/examples/twist_node.rs` |
| B | `mathphysics@78f1deb:Rust/lattice-gauge/examples/twist_reduce.rs` |
| W | `mathphysics@a185310:Rust/lattice-gauge/src/wilson.rs` |
| L | `mathphysics@c04e7af:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-Q02/SectorSplit.lean` |
| C | `mathphysics@c04e7af:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-Q02/check.sh` |
| K | `mathphysics@c04e7af:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R63/Walsh.lean` |

### Method and numerical uncertainty

1. **Confirmed — thermodynamic integration.** The implemented shifted coupling gives density proportional to $e^{\beta(Y+zX)}$, with an action constant independent of $z$. The finite lattice and bounded $X$ permit differentiation inside the integral. Thus $d\log Z/dz=\beta\langle X\rangle_z$, and $\log r_k=\log Z(-1)-\log Z(1)=-\beta\int_{-1}^1\langle X\rangle_z\,dz$. The observable is the unweighted stack sum. [D:9; A:6–12, 83–91]

2. **Confirmed — transfer step and odd cancellation.** Define $T_z$ by modifying only the temporal plaquette factors on the seam at short time zero. On one side of its kernel, $C_k$ flips each spatial link in direction $i$ with $x_i=0$ for which $k_i=1$. Spatial plaquettes have zero or two flipped links per axis. Each selected temporal stack plaquette has one flipped spatial link on that side. All other temporal plaquettes are invariant. Integration over the seam's temporal links and gauge projection preserve the identity $T_{-z}=C_kT_z$. Using cyclicity, $[C_k,T]=0$, and $P_\pm=(1\pm C_k)/2$ gives $Z(z)=t_+(z)+t_-(z)$ and $Z(-z)=t_+(z)-t_-(z)$ with $t_\pm(z)=\operatorname{Tr}(P_\pm T^{n-1}T_z)$. The strict positivity of both partition functions gives $|t_-|<t_+$, so $\log Z(z)-\log Z(-z)=2\operatorname{artanh}(t_-/t_+)$. Its derivative is $\beta(\langle X\rangle_z+\langle X\rangle_{-z})$. Each opposite-node pair with equal weights cancels the odd part in exact arithmetic. Independent Monte Carlo samples still contribute noise to the pair, and the even part still has a quadrature error. [D:9; A:83–87; B:39–64, 161–171; `mathphysics@8d2be19:docs/plans/yang-mills-mass-gap/notes/YM-Q01-topological-field-theory-and-the-seed.md:34`]

3. **Confirmed — link integration with multiple stacks.** For fixed other links the conditional density is $\exp[\beta a_0(UW)]$, with $W$ summing all touching staples times their actual couplings, including negative or fractional $z$. Write $V=UW/|W|$ for nonzero $W$. Its Haar normalizer is $2I_1(b)/b$ for $b=\beta|W|$. Differentiating the log normalizer in $b$ gives $E[a_0(V)]=I_2(b)/I_1(b)$. Conjugation symmetry gives $E[V]=(I_2/I_1)\mathbf 1$, hence $E[a_0(UR)]=(I_2/I_1)a_0(W^\dagger R)/|W|$. Here $R$ is the bare plaquette staple because differentiation with respect to $z$ introduces no extra $z$. The $W=0$ expectation is zero. The small-$b$ code uses $\beta/4$ for the coefficient, with relative correction of magnitude $b^2/24+O(b^4)$ for $b<10^{-6}$. For multiple stacks apply the tower property to each plaquette's own conditioning sigma-algebra and sum by linearity. The selected links can share other links in their staples without affecting this expectation under the equilibrium law. [A:15–21, 36–52; W:89–115]

4. **Confirmed — sector bounds and thresholds.** Normalize the eigenweights of $T^n$ to probabilities $a_j$ and sum them by flux sector to obtain $w_e$. Then $e^{-\kappa}=\sum_j a_j^2\le\sum_e w_e^2$. For the unnormalized Walsh transform $r_k=\sum_e(-1)^{k\cdot e}w_e$, character orthogonality gives $\sum_e w_e^2=\sum_k r_k^2/8$. Cubic symmetry gives multiplicities $1,3,3,1$. Grouping sectors by the sign of $C_k$ gives masses $(1\pm r_k)/2$ and hence $\sum_e w_e^2\le(1+r_k^2)/2$. Positivity of the Wilson integrand at the twisted endpoint gives $r_k>0$, selecting the positive square root for the loss bound. The thresholds are $e^{-1/45}=0.9780228724846005\ldots$ and $1-\sqrt{2e^{-1/45}-1}=0.0222240824354483\ldots$. The rounded 0.02222 is the registered statistical cutoff. [D:5–7, 39; N:7; B:220–231; K:12–21, 35–40]

5. **Confirmed — Monte Carlo standard errors are a reasonable approximation for these records.** For a stationary chain of $m$ block means with variance $s^2$, the asymptotic variance of its mean is $2\tau s^2/m$, where $\tau=\tfrac12+\sum_{t>0}\rho_t$ in block units. The reducer uses the pooled sample variance but computes $\tau$ separately for each replica and takes their maximum with a floor of $1/2$. This is a conservative plug-in choice under similar within-run variances and known autocorrelation times. It is heuristic for finite series with estimated autocorrelations and gives no protection against shared transient bias. Distinct node streams justify adding the weighted variances under the simulation's independence assumption. Multiplying by $r$ to get the loss error is first-order propagation. The independent estimator uses nonoverlapping batches of 5, 20, and 50 recorded blocks within each run, computes sample variance of batch means divided by the number of batches, and averages the two independent replica means. Its paired plain-minus-integrated comparison retains within-sample covariance. The largest paired discrepancy is 1.69 batch errors, while the registered larger-marginal-error rule gives 0.49 as stated. [D:37–39, 52; B:67–95, 138–173; `mathphysics@8d2be19:Rust/lattice-gauge/src/stats.rs:30`; N:38, 44]

6. **Gap — equilibration is only partly diagnosed.** From the 240 complete runs, the table gives hot minus cold and early-half minus late-half for integrated `log r`, with standard errors from 20-block batches. E4 and B4-a0 agree closely by start type. B4-a012 differs by 2.50 errors across starts and B4-a0 changes by 2.32 errors across retained halves. The largest individual node hot/cold discrepancy was 2.73 errors (C6-a0, across 120 comparisons). These diagnostics are compatible with fluctuations across many comparisons. They are insufficient to certify adequate burn-in or exclude a bias common to both starts. Report the two label-level discrepancies and the diagnostic limits. [D:23–39; A:23–25, 95–110; N:69]

   | Label | Hot minus cold | Early minus late | 20-block SE of `log r` | Original SE |
   |---|---:|---:|---:|---:|
   | B4-a0 | −0.01455 ± 0.06496 | +0.14924 ± 0.06432 | 0.03248 | 0.03299 |
   | B4-a01 | −0.02442 ± 0.05922 | −0.01112 ± 0.05944 | 0.02961 | 0.02876 |
   | B4-a012 | +0.13428 ± 0.05378 | −0.00865 ± 0.05365 | 0.02689 | 0.02768 |
   | B6-a0 | +0.06311 ± 0.07581 | −0.04487 ± 0.07563 | 0.03791 | 0.03898 |
   | C4-a0 | −0.02171 ± 0.03165 | −0.03188 ± 0.03171 | 0.01582 | 0.01691 |
   | C4-a01 | −0.00596 ± 0.03041 | −0.03443 ± 0.03034 | 0.01520 | 0.01593 |
   | C4-a012 | −0.00124 ± 0.03022 | −0.04311 ± 0.03021 | 0.01511 | 0.01533 |
   | C6-a0 | +0.04652 ± 0.04161 | +0.00819 ± 0.04163 | 0.02080 | 0.02040 |
   | D4-a0 | −0.02433 ± 0.01906 | +0.00853 ± 0.01906 | 0.00953 | 0.00946 |
   | E4-a0 | +0.00229 ± 0.01143 | −0.00937 ± 0.01143 | 0.00571 | 0.00572 |

7. **Gap — the data do not establish negligible quadrature error.** Treat the six measured sums $g(z)=\langle X\rangle_z+\langle X\rangle_{-z}$ as independent points on $[0,1]$. I compared the registered estimate of $-\log r$ with integrals of weighted even polynomial fits and piecewise linear interpolation in $z^2$, extending the first and last segments to the endpoints. Errors of differences use the difference of the two rules' weights against the same node errors. The smooth alternatives agree closely at E4. At B6 the piecewise shift exceeds the Monte Carlo error, and the degree-six fit has $\chi^2=69.24$ for two degrees of freedom. At C6 the same fit has $\chi^2=14.19$ for two degrees of freedom. This is sensitivity to the chosen interpolation. The existing data give no tight bound on the actual bias.

   | Label | Piecewise minus GL12, $-\log r$ | Degree-six minus GL12 | GL12 Monte Carlo SE |
   |---|---:|---:|---:|
   | E4-a0 | +0.000851 ± 0.000572 | −0.000040 ± 0.000215 | 0.005718 |
   | C4-a012 | −0.007563 ± 0.001495 | +0.000113 ± 0.000173 | 0.015332 |
   | B4-a012 | −0.025547 ± 0.002762 | −0.000621 ± 0.000819 | 0.027684 |
   | C6-a0 | +0.013840 ± 0.002212 | −0.027850 ± 0.007748 | 0.020397 |
   | B6-a0 | +0.052793 ± 0.004284 | −0.164341 ± 0.019764 | 0.038978 |

   A polynomial proportional to $P_{12}(z)^2$ is even and invisible at all the sampled nodes while changing the integral. A sharp rigorous bound needs additional information, for example a bound on the 24th derivative of the even integrand on $[-1,1]$, multiplied by the Gauss remainder constant $2^{25}(12!)^4/[25(24!)^3]$. A data-based but coarse bracket can use monotonicity of the *unpaired* mean ($d\langle X\rangle_z/dz=\beta\,\mathrm{Var}_z X$), simultaneous node intervals, and the stack size as an absolute bound at the two ends. For an empirical resolution check, sample extra nodes, especially near the observed peak at B6 and C6, and compare a denser or subdivided symmetric rule with noise propagated for the difference. State the registered violations as statistical calls under GL12 while this gap is open. [D:9, 39; R:19–25, 70–76, 147–153, 200–206, 227–233, 254–260; N:9–20, 36–38]

### Replay, code, and registration

8. **Confirmed — replay and independent reduction.** The full replay matches R:2–265 line by line. It then emits `D6-a0: node 4 has no complete run; no result`. R:1 and R:266–267 are editorial framing. The three separately invoked scalar commands match R:268–282 line by line. The registered reducer at `a185310` applied to the four-label subset matches all 106 lines after the header in F. The independent Rust program validates the headers, seeds, node positions, block counts, and completion records for the ten labels. It obtains E4-a0 `log r = −0.066582 ± 0.005714` and C4-a012 `−0.581790 ± 0.015108`, versus `−0.06658 ± 0.00572` and `−0.58179 ± 0.01533` in R. In those two labels the 5- and 50-block errors are respectively (0.005616,0.005599) and (0.014956,0.015020). Both point estimates and errors reproduce closely by an independent calculation. [F:1–107; R:1–282; B:138–175, 220–275; N:38]

9. **Error — the reporting code does not enforce registered completeness.** The default report needs at least one completed run per node and accepts up to 64 replicas. With one finished run per node it would publish a ratio even if the second replica for each node were missing. This matters to the registered D6 rule. Here the diagnostic prevents a partial ratio because node 4 is absent. In a controlled replay with only the 12 hot runs of C4-a012, both report forms print a ratio. The default model comparator prints the three-axis loss 0.24429, while the explicit-label form prints the one-axis loss 0.08914. Enforce the registered 24-run requirement on the registered report or mark partial output plainly, and use the label's axis count in the explicit path. [D:30, 37, 73; B:138–151, 179–184, 220–237; N:66–67]

10. **Error — the neighbor-table change preserves the tested records once timing is removed, and introduces a public-field regression.** Constructor entries tabulate the same periodic neighbors and the staple sum keeps its arithmetic order and sign indices. The single-thread shortcut also computes the whole class before writing links, preserving the update order and random counters. In a controlled comparison against the previous `wilson.rs`, two seeded replicas of each example agree after normalizing the elapsed-time field. Literal byte identity cannot be claimed for a file whose footer includes elapsed time. A standalone call to `staple` after replacing the public `torus` now uses stale neighbors. Construct a cold `[2,4]` lattice, replace the torus with `[4,2]`, set link `(4,0)` to $-\mathbf 1$, and evaluate `staple(0,0).half_trace()`. Direct lookup returns −2 and the table returns +2. This probe calls the staple directly, independent of the preexisting checkerboard cache. Restore coherence between the public geometry and the staple or define and enforce a supported geometry interface. [D:19; W:13–24, 43–68, 89–155; A:116; `mathphysics@8d2be19:Rust/lattice-gauge/examples/winding_scale.rs:229`]

11. **Confirmed — registered criteria on available data.** I evaluated the literal rules below with the registered point estimates and errors, conditional on GL12 and equilibration. The independent batch errors preserve all these readings.

    | Prediction | Reading |
    |---|---|
    | 1 [D:52, N:44] | Pass on all ten completed labels with the registered larger marginal error. D6 was unevaluable. |
    | 2 [D:53, N:45] | The one-state excess exceeds two errors at all five specified cells. The second condition fails upward at all five, with factors 3.23, 3.25, 2.82, 2.11, and 3.16 using the summed momentum model in B4, C4, D4, E4, and C6 order. |
    | 3 [D:54, N:46] | The four point estimates decrease in exactly the registered order. |
    | 4 [D:55, N:47] | C4/C6 and B4/B6 loss ratios are 1.031 and 1.072, below 1.5. |
    | 5 [D:39, 56, N:48] | The Gaussian 95% lower limits for B4, C4, and D4 are 0.6594, 0.2665, and 0.1355, above 0.02222. E4, C6, and B6 also pass this violation rule as additional observations. |
    | 6 [D:57, N:49] | The ratios have the predicted order at B4 and C4. The smaller of the two adjacent gaps is the two-versus-three-plane gap at each size, 0.02260 ± 0.00781 and 0.04287 ± 0.01286, respectively. |
    | 7 [D:73, N:50] | C6 at 0.28142 is in the registered band. D6 remains unevaluated. |
    | 8 [D:74, N:51] | Both C4 losses are within the registered windows. Propagating the measured $r_1$ error and the other independent errors gives differences from the respective independent-axis losses of 0.09768 ± 0.01957 and 0.20100 ± 0.02008, or about 5.0 and 10.0 errors. |
    | 9 [D:75, N:52] | B6 loss 0.63445 exceeds 0.5. The design gives no extra prediction for B4 with two or three planes. |

12. **Gap — commit history fixes the recorded order and conflicts with one printed minute.** UTC author and commit times agree. The original design is committed at 20:40:01 (`a185310`), the first four-label report at 21:35:44 (`95830e7`), the addendum at 21:37:25 (`78f1deb`), and the complete-label report at 23:06:36 (`ea6df55`), all December 5. This is consistent with N:67's sequence and its 21:37 timestamp. The 21:38 heading at D:61 should be aligned with the commit time or explained. The claimed intermediate readings at 22:35 and with 18 completed C4-a012 runs, the exact time of first viewing any output, and the absence of pre-registration views or production configurations are author-reported. Git records document order. Independent timestamps or logs would be needed to substantiate those chronology claims. [D:3, 61–65; F:1; R:1; N:36–38, 66–67]

### Scalar model, formal statements, and summaries

13. **Confirmed — scalar determinant, coefficient, and ground level.** Set $L=2n$ and $\alpha=k/2$. For one real scalar $Z_k\propto\det(-\Delta_\alpha+M^2)^{-1/2}$. Subtract $\log Z_k$ from $\log Z_0$, using a common regulator. With $H_\alpha(s)=\sum_{m\in\mathbb Z^3}\exp[-s(2\pi/L)^2|m+\alpha|^2]$ the difference is

    $$
    -\log r_k=\frac12\int_0^\infty\frac{ds}{s}e^{-M^2s}\,[H_0(s)-H_\alpha(s)].
    $$

    Poisson summation gives $H_\alpha(s)=L^3(4\pi s)^{-3/2}\sum_w(-1)^{k\cdot w}e^{-L^2|w|^2/(4s)}$. The zero winding cancels, and $1-(-1)^{k\cdot w}=2$ on odd windings cancels the determinant's factor of one-half. For every signed winding of length $\ell$, the proper-time integral is $2(2M/(L\ell))^{3/2}K_{3/2}(ML\ell)$ before the factor $L^3/(4\pi)^{3/2}$. Inserting $K_{3/2}(y)=\sqrt{\pi/(2y)}e^{-y}(1+1/y)$ yields $A(\ell)=(1+v\ell)e^{-v\ell}/(2\pi\ell^3)$ with $v=ML$. Sum over all $k\cdot w$ odd, including both $w$ and $-w$, diagonals, and higher odd-parity windings.

    For a closed string of physical length $na$ and zero longitudinal momentum, the Nambu–Goto square-root spectrum has squared ground energy $(\sigma na)^2-\pi\sigma(D-2)/3$. The two chiral zero-point sums give the intercept $-(D-2)/12$ in the $4\pi\sigma$ oscillator term. With $D=4$, $x^2=\sigma(na)^2$, and lattice mass $M$, this gives $nM=x^2\sqrt{1-2\pi/(3x^2)}$, with model endpoint $\sqrt{2\pi/3}=1.44720$. It supplies a model mass at these sizes.

    The independent evaluation integrates the heat trace as a product of one-dimensional integer and half-integer mode sums, using their Jacobi form for small proper time. Doubling Simpson panels from 1024 to 2048 preserves the displayed numbers. At $x=1.55$ it gives $-\log r=(0.37459663,0.49207049,0.56097425)$ and $1-r=(0.31243344,0.38864073,0.42934717)$. The three values agree with the winding-sum command, as do the outputs at 1.65 and 1.75. Solving the model crossings gives $x=1.89800$ and $2.02761$ for the one- and three-ratio conditions. [D:67–77; B:238–275; R:268–282; N:54–55, 68]

14. **Overstatement — the scalar determinant omits the excited string spectrum.** One mass supplies a single relativistic scalar species, with its momenta, multiparticle Fock states, and winding contributions in the determinant. Excited string oscillator levels would require more input. A dual-channel interpretation in terms of the actual Wilson flux spectrum, including diagonal sectors, still needs a matching argument. The scalar estimate of $1-w_0$ at $x=2.506$ is $1.919\times10^{-4}$, while the $1.07\times10^{-4}$ from YM-N07 is an exploratory included-state sum relative to the vacuum. It gives an order-of-magnitude comparison with a different normalization and unresolved spectral systematics. At the doubled period the scalar's odd weight is $3.26\times10^{-4}$ using $v=(2x)^2\sqrt{1-2\pi/[3(2x)^2]}$ at $x=1.55$. The comparison with $w_-^2/p\approx0.021$ is a model extrapolation for the doubled box. [D:69; N:56, 79; `mathphysics@8d2be19:docs/plans/yang-mills-mass-gap/notes/YM-N07-dispersion.md:100`, :104]

15. **Confirmed — exact scope of the nine Lean declarations.** Let $a_j$ be a finite real family and $e(j)$ a label. Write $W_e(a)=\sum_{e(j)=e}a_j$, $Q_e(a)=\sum_{e(j)=e}a_j^2$, $P(a)=\sum_j a_j^2$, and $\pi_e(a)=Q_e(a)/W_e(a)^2$. For raw weights $\mu$, $a_j=\mu_j/\sum_i\mu_i$ in the cost statements and $\mathrm{cost}(\mu)=-\log P(a)$. With eight labels the declaration `spec` is $r_k(w)=\sum_e \mathrm{had}(k,e)w_e$ for the table in K:12–21, 35. The nine declarations examined by the axiom audit assert the following.

    | Declaration | Statement and hypotheses |
    |---|---|
    | `purity_eq_sum_sectors` [L:54] | $P(a)=\sum_e Q_e(a)$ for any real $a$ and finite label type. |
    | `cost_ge_flux` [L:118–121] | For $\mu_j\ge0$, $\sum_j\mu_j>0$, and finite labels, $-\log\sum_e W_e(a)^2\le\mathrm{cost}(\mu)$. |
    | `cost_le_flux_plus_sector` [L:129–131] | For finite labels and a sector with $W_e(a)>0$ and $Q_e(a)>0$, $\mathrm{cost}(\mu)\le -2\log W_e(a)-\log\pi_e(a)$. These sector hypotheses also permit signed raw weights. |
    | `sectorPurity_le_one` [L:142–146] | For $a_j\ge0$ and $W_e(a)>0$, $\pi_e(a)\le1$. The label type can be arbitrary. |
    | `one_twist_bound` [L:188–189] | For eight nonnegative weights summing to one and each $k$, $\sum_e w_e^2\le(1+r_k(w)^2)/2$. |
    | `seed_requires_twists` [L:222–228] | For $\mu_j\ge0$, $\sum_j\mu_j>0$, labels in `Fin 8`, and $\mathrm{cost}(\mu)\le1/45$, $e^{-1/45}\le\sum_k r_k(W(a))^2/8$. |
    | `seed_requires_one_twist` [L:231–245] | Under those same hypotheses, for every $k$ in `Fin 8`, $e^{-1/45}\le(1+r_k(W(a))^2)/2$. |
    | `sectorSquare_eq` [L:150–153] | For any real $a$ and $W_e(a)\ne0$, $Q_e(a)=\pi_e(a)W_e(a)^2$. |
    | `two_period_test` [L:158–172] | For nonnegative $a$ and $0<p\le P(a)$, $Q_e(a)/P(a)\le W_e(a)^2/p$. Arbitrary labels and unnormalized weights are allowed. |

    The two seed theorems have the asserted squared Walsh inequalities for finite families. Positivity of twisted partition functions, cubic symmetry, the decimal loss bound, and the lattice operator interpretation are additional mathematical steps. For normalized transfer eigenweights, $Q_e(a)/P(a)$ is the sector mass after squaring and renormalizing, giving the doubled-period interpretation. State the upper cost bound in N:23 for positive-weight, positive-purity sectors. The Parseval declaration L:178 is compiled as well, outside the nine selected reports. Fresh Walsh and SectorSplit objects were built with the pinned image and the SectorSplit axiom lines match the recorded audit exactly. [K:12–21, 35–40; L:20–21, 32–39, 87–91, 177–179, 251–259; C:11–26; N:23, 29, 60, 71]

16. **Gap — the Lean wrapper can mask a failed run with stale output.** The inner shell captures the Lean exit code and ends by echoing it. The outer script tests diagnostic text and the existence of a final object. A silent failure after truncating the log could therefore pass with an old object, and the final report count is printed without enforcing nine. Cached Walsh objects are accepted by existence alone. Propagate the actual Lean status, require the expected report count, and use a fresh output directory or validate the cache against source and toolchain. The fresh audit in finding 15 avoids those failure modes. [C:11–26; `mathphysics@c04e7af:docs/plans/yang-mills-mass-gap/ledger/evidence/YM-Q02/lean-audit.txt:1`]

17. **Overstatement — the Result and tracker wording exceed the registered readings.** In N:20 the plug-in lower-bound estimates are 0.71565 at C4 and 1.69539 at B4. First-order Monte Carlo errors from independent labels are 0.01598 and 0.01472, computed using $\partial S/\partial r_j=m_j r_j/4$ for $S=\sum_e w_e^2$ and $\partial(-\log S)/\partial S=-1/S$. Label these as estimates of the lower bound, conditional on the integration and sampling. The exact sector identity yields an inequality for $\kappa$. State sampled coarse lattice boxes and the registered decision rule in place of a claim excluding physical sizes. This also applies to “every size up to $x=1.75$” in the Q5 summary. At B4, the quoted $T/T_c\approx1.04$ follows from $1/(1.35\cdot0.709)$ and the adopted scale. It is a temperature estimate relative to the quoted $T_c$, with the finite-lattice phase interpretation unresolved. The data include the zero-flux mass $w_0$ through the inverse transform. Its internal purity remains unmeasured. [N:9–25, 58, 73; R:80, 157; `mathphysics@8d2be19:docs/plans/yang-mills-mass-gap/notes/YM-Q01-topological-field-theory-and-the-seed.md:114`; `mathphysics@8d2be19:docs/plans/yang-mills-mass-gap/notes/YM-N07-dispersion.md:204`]

18. **Overstatement — “its three predictions hold” obscures what was tested.** The scalar was selected using the first four labels, and its quoted agreement there is in-sample. Prediction 7 passed its C6 window and remains unevaluated at D6. Prediction 8 passed the multi-plane windows and independent-axis comparisons. Prediction 9 was a separate empirical expectation below the model endpoint. The scalar command yields no value there. These distinctions should appear in the Result and Labels. The exact scalar sum has zero adjustable parameters given the scale inputs, and the observed agreement is evidence for its exploratory windows at the tested boxes. [D:63–77; N:22, 31, 50–52, 66; B:243–248]

### Commands and receipts

Run from the repository root. `STUDY_DATA` denotes the supplied read-only input directory. `AUDIT_TMP` denotes the scratch directory used for builds and output, and `LEAN_PACKAGES` denotes the already-built Mathlib packages supplied to the container. Raw receipts remain in the scratch directory. The tables and line comparisons above record the review results here.

```bash
set -euo pipefail
PLAN=docs/plans/yang-mills-mass-gap
crate=Rust/lattice-gauge
export CARGO_TARGET_DIR="$AUDIT_TMP/target"
cargo build --offline --release --manifest-path "$crate/Cargo.toml" --examples
cargo test --offline --release --manifest-path "$crate/Cargo.toml" \
  --test wilson_2d --test wilson_4d --test twist_2d --test twist_surfaces --test stats \
  > "$AUDIT_TMP/targeted-test.txt" 2>&1
bin="$CARGO_TARGET_DIR/release/examples"
"$bin/twist_reduce" report "$STUDY_DATA" > "$AUDIT_TMP/report.txt"
for x in 1.55 1.65 1.75; do "$bin/twist_reduce" scalar "$x"; done > "$AUDIT_TMP/scalar.txt"
diff -u <(sed -n '2,265p' "$PLAN/ledger/evidence/YM-N09/report.txt") <(sed '$d' "$AUDIT_TMP/report.txt")
diff -u <(sed -n '268,282p' "$PLAN/ledger/evidence/YM-N09/report.txt") "$AUDIT_TMP/scalar.txt"
"$bin/twist_review" "$STUDY_DATA" > "$AUDIT_TMP/independent.txt"
python3 "$PLAN/ledger/evidence/YM-N09/review_checks.py" "$AUDIT_TMP/report.txt" > "$AUDIT_TMP/numerics.txt"

mkdir -p "$AUDIT_TMP/one-replica"
for file in "$STUDY_DATA"/C4-a012-k*-r0.tsv; do ln -sf "$file" "$AUDIT_TMP/one-replica/"; done
"$bin/twist_reduce" report "$AUDIT_TMP/one-replica" > "$AUDIT_TMP/one-replica.txt"
"$bin/twist_reduce" report "$AUDIT_TMP/one-replica" C4-a012 2.2796 1.55 > "$AUDIT_TMP/explicit.txt"

mkdir -p "$AUDIT_TMP/first-reading" "$AUDIT_TMP/registered-crate"
for label in E4-a0 D4-a0 C4-a0 B4-a0; do
  for file in "$STUDY_DATA"/"$label"-k*.tsv; do
    ln -sf "$file" "$AUDIT_TMP/first-reading/"
  done
done
git archive a185310 "$crate" | tar -x -C "$AUDIT_TMP/registered-crate"
CARGO_TARGET_DIR="$AUDIT_TMP/registered-target" cargo build --offline --release \
  --manifest-path "$AUDIT_TMP/registered-crate/$crate/Cargo.toml" --example twist_reduce
"$AUDIT_TMP/registered-target/release/examples/twist_reduce" report "$AUDIT_TMP/first-reading" > "$AUDIT_TMP/report-n4.txt"
diff -u <(tail -n +2 "$PLAN/ledger/evidence/YM-N09/report-n4.txt") "$AUDIT_TMP/report-n4.txt"

mkdir -p "$AUDIT_TMP/parent-crate" "$AUDIT_TMP/compare"
cp -a "$crate/." "$AUDIT_TMP/parent-crate/"
git show a185310^:Rust/lattice-gauge/src/wilson.rs > "$AUDIT_TMP/parent-crate/src/wilson.rs"
CARGO_TARGET_DIR="$AUDIT_TMP/parent-target" cargo build --offline --release \
  --manifest-path "$AUDIT_TMP/parent-crate/Cargo.toml" --example twist_node --example winding_scale
for version in parent-target target; do
  compare_bin="$AUDIT_TMP/$version/release/examples"
  for replica in 0 1; do
    "$compare_bin/winding_scale" 2 2.2796 12345 "$replica" 50 100 10 1 1 "$AUDIT_TMP/compare/$version-winding-$replica.tsv"
    "$compare_bin/twist_node" 2 2.2796 012 -0.769902674194 12345 "$replica" 50 10000 1 100 "$AUDIT_TMP/compare/$version-node-$replica.tsv"
  done
done
for replica in 0 1; do
  for example in node winding; do
    diff -u \
      <(sed -E 's/(seconds|minutes)=[0-9.]+/\1=ELAPSED/' "$AUDIT_TMP/compare/parent-target-$example-$replica.tsv") \
      <(sed -E 's/(seconds|minutes)=[0-9.]+/\1=ELAPSED/' "$AUDIT_TMP/compare/target-$example-$replica.tsv")
  done
done

docker image inspect ym-lean:4.32.0 --format '{{.Id}}'
mkdir -p "$AUDIT_TMP/lean"
bash "$PLAN/ledger/evidence/YM-Q02/check.sh" "$LEAN_PACKAGES" "$AUDIT_TMP/lean"
diff -u "$PLAN/ledger/evidence/YM-Q02/lean-audit.txt" "$AUDIT_TMP/lean/SectorSplit.log"
git log -6 --format='%h %aI %cI %s' -- "$PLAN/ledger/evidence/YM-N09/"
```

The targeted Rust run passed 16 tests. To replay the public-geometry probe in finding 10, save this source as `$AUDIT_TMP/replace_torus.rs`.

```rust
use lattice_gauge::{su2::Quaternion, torus::Torus, wilson::Lattice};

fn main() {
    let mut lattice = Lattice::cold(&[2, 4], 1.0, 0, 0).unwrap();
    lattice.torus = Torus::new(&[4, 2]).unwrap();
    lattice.links[lattice.torus.link_index(4, 0)] = Quaternion::IDENTITY.scale(-1.0);
    println!("{}", lattice.staple(0, 0).half_trace());
}
```

```bash
for version in parent-target target; do
  deps="$AUDIT_TMP/$version/release/deps"
  library=$(find "$deps" -name 'liblattice_gauge-*.rlib' -print -quit)
  rustc --edition=2021 "$AUDIT_TMP/replace_torus.rs" --extern "lattice_gauge=$library" \
    -L "dependency=$deps" -o "$AUDIT_TMP/staple-$version"
  "$AUDIT_TMP/staple-$version"
done
```

## Not done / not checked

- D6 remains incomplete. The recorded production trajectories were reduced from blocks. This review did not regenerate them or reconstruct the earlier validation ensembles.
- The data contain only the registered nodes and post-burn-in blocks. A denser integration and longer-burn replicates would be needed to resolve the observed numerical sensitivity independently of interpolation and drift assumptions.
- Verification of the reading order is limited to the recorded commits and reports. Private first-view times and the machine-change chronology were not independently established.
- No continuum, scale calibration, string-spectrum matching, or Wilson-transfer Lean formalization was attempted. The results at the model crossings and on the doubled box remain model evaluations.
