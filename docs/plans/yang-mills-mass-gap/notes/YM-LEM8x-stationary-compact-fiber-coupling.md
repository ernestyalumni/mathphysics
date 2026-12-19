# YM-LEM8x — Stationary coupling of actual compact fiber updates with a local bad-boundary charge

## Proposed result

The strengthened supergood-pin reset of YM-LEM8v and the convex comparison of YM-LEM8k yield a restricted Hamming response bound for actual compact Wilson fiber cube updates. More importantly, the exceptional boundary configurations can be paid by stationary marginal probabilities in a coupled dynamics. This gives local bounded-observable variance decay for the **actual** heat-bath semigroup, with an exponentially small fine-failure charge at logarithmic-size update cubes. No uniform response on all arbitrary bad boundary configurations is assumed.

Together with finite-range propagation of local oscillations, it supplies a covariance bound for actual bounded local fiber observables with uniform exponential rate in cube-distance units and an explicit local error. For supports polynomial in the large Wilson coupling and sufficiently good coarse patches, that error is exponentially small in the coupling. The abstract stationary-coupling variance argument can be used in place of an all-function weak Poincare input for a selected bounded local family, as in the coarse-output criterion R552an, if its hypotheses are separately proved for that actual output law.

The native output laws and the projected conditional fibers are different objects. The present result treats the ordinary projected compact Wilson fiber at fixed coarse field and does not establish the required output-law comparison.

## Labels

- **conjectured**: the restricted update, stationary coupling, local coarse eligibility charge and covariance arguments below, conditional on LEM8u, LEM8v and the convex comparison of LEM8k.
- No numerical experiment, formal verification or model call was used.

## Evidence

### 1. Locally good pins and restricted cube response

Let $b_0=r_0$ be the radius of the convex product chart of LEM8j. Choose a smaller pin threshold $b_1>0$ as in LEM8v Section 3 for target threshold $b_0$, and, if allowing a common prescribed pattern of complete cells in the full fiber law, choose $b_2\le b_1$ from the same pin extension with target threshold $b_1$. All common prescribed cells are assumed within the $b_2$ threshold for the result with such extra pinning. The actual unpinned fiber case has no such restriction. Use the fixed smaller coarse-angle threshold and larger reset radius needed by these finitely many tail estimates and the good comparison. Let
$$
 p_0(\beta)=A_0e^{-e_0\beta_W},\qquad
 p_1(\beta)=A_1e^{-e_1\beta_W}
$$
be the corresponding failure bounds for thresholds $b_0,b_1$ (capped by one), with positive $e_0,e_1$. The $p_0$ bound permits prescribed cells within $b_1$ and the $p_1$ bound permits prescribed cells within $b_2$. In these statements the coarse field is locally eligible for the relevant reset. All radii are fixed once the thresholds are chosen. Enlarge $R_*$ to cover them and all chart interaction ranges and needed reference coarse plaquette supports.

Take a cube $B$ of side $\ell$ of chart cells. The true fiber heat-bath update resamples its free coordinates conditional on the full exterior. Consider two exterior assignments differing at a single relevant free exterior cell $j$, such that in both assignments all prescribed values in the requisite reset collar of $B$ satisfy $w_i\le b_1^2$. Also suppose the coarse field is good in the fixed enlargement needed by the entire cube. Any additional common pins in $B$ satisfy the preceding pin threshold. The stronger reset tail of LEM8v then bounds failure of any free cell of $B$ by $p_0(\beta)$ under either heat-bath law, despite pins immediately next to its reset. Hence the probability that some free variable in $B$ is outside the convex good domain is at most $\ell^4 p_0$ in each version.

Condition each update law on its event that all free cells of the cube are good. This restricted law is the convex comparison specification on the free cells of $B$, with its actual prescribed good boundary values. To verify this identity, all terms involving a resampled cell have chart arguments within the good cube or its prescribed good collar. The corresponding coarse reference faces are within the local good patch. Therefore there are no deleted comparison terms touching free cells, and the actual product good-domain restriction has exactly the comparison density. Prescribed cells outside the necessary collar can be clipped to reference values without changing the kernel.

For a subset $T_r$ of the cube's free cells at distance greater than $r$ from $j$, LEM8k (3), with the common additional good pinning, bounds the TV difference of these convex marginal versions by $C\beta_W e^{-ar}$. Consequently the **actual** two conditional marginals on $T_r$ differ in TV by at most
$$
 2\ell^4p_0+C\beta_W e^{-ar}.                         \tag{1}
$$
The two failure probabilities were paid separately; no uniform convexity of the actual compact laws was assumed. First maximally couple the full collections indexed by $T_r$, then couple the remaining conditional variables. Their expected total Hamming discrepancy on the cube is at most
$$
 C_R(1+r)^4+\ell^4(2\ell^4p_0+C\beta_W e^{-ar}).       \tag{2}
$$
One may use the empty-target case if all its cells lie in the near region. The constants are independent of the full torus, exterior values in the specified class, and fitting geometry. This is a restricted response for arbitrary common good pins, not a bound on updates with arbitrary bad exterior pins.

Choose $r=\lceil a^{-1}\log(2+C\beta_W\ell^4)\rceil$ and
$$
 \ell=\ell(\beta_W)=\left\lceil C_0(1+\log(1+\beta_W))^6\right\rceil,
 \qquad \eta=\frac{\log2}{\ell+R+1},
$$
with $R$ covering the finite chart support range, $C_0$ fixed sufficiently large and $\beta_W$ sufficiently large that all fixed reset radii fit the estimates. The response $C_g$ in (2) is at most
$$
 C'[1+\log(2+\beta_W\ell^4)]^4+2\ell^8p_0+1.
$$
A changed exterior cell outside the fixed interaction range of $B$ has exactly zero response, including for bad boundaries, by locality of the conditional specification. Each free $j$ is in $\ell^4$ translated cube updates, and the number of cube origins outside but within range of it is at most $C_R\ell^3$. For weights whose ratios are at most $e^{\eta d(i,j)}$, the ratio from each nonzero restricted response is at most two. Hence the weighted restricted column ratio satisfies
$$
 \alpha_g\le \frac{2C_R C_g}{\ell}\le\frac12            \tag{3}
$$
on this range. The choice of exponent six beats the fourth power of the logarithm, and the polynomial factor multiplying $p_0$ is absorbed by its exponential decay.

### 2. Pay the exceptional boundaries in a stationary coupling

Fix $c$. Let $\mu_c$ be the actual compact fiber law, optionally conditioned on the common sufficiently small prescribed cells from Section 1. Let $P_B$ be its actual conditional expectation over the free part of cube $B$. Use the reversible continuous-time dynamics with generator
$$
 -A,\qquad A=\ell^{-4}\sum_B(I-P_B).
$$
All translated cube updates are included; prescribed coordinates are never resampled. The projections are the actual compact conditional kernels.

For a local target support $T$, set $\omega_i=e^{-\eta d(i,T)}$ on the free cells and $V_\omega=\sum_i\omega_i$. Consider a pair of copies $(X_s,Y_s)$ started independently with law $\mu_c$, and thereafter use common Poisson cube update times. At a cube update, couple the two conditional kernels as follows. Call a cube **eligible** if the deterministic fixed coarse field is good throughout the fixed enlargement needed for Sections 1 and 2, including the reset neighborhoods for the relevant exterior collar cells at the smaller threshold $b_1$. For an eligible cube call its pair of exteriors good if all their free cells in this collar have $w_i$-energy at most $b_1^2$ (use the chart energy coordinate of LEM8u here, as distinct from the weights $w_i$ in the metric). All common prescribed values are already sufficiently small.

On a good pair of exteriors telescope changes at their discrepant cells one at a time within the fixed influence range of $B$. Every intermediate exterior is assembled from the two good exteriors and common prescribed values. Thus the restricted response applies at every step. A weighted Hamming coupling of these cube laws has expected weighted inside discrepancy at most
$$
 2 C_g \sum_{j\notin B:\ d(j,B)\le R}
                \omega_j\mathbf1_{X_j\ne Y_j}.
$$
This follows by the transport triangle inequality and the weight ratio bound preceding (3). One may use measurable approximate couplings and send their errors to zero as in the hereditary comparison proofs. If the exteriors are exceptional, couple arbitrarily, with expected weighted inside cost at most $\sum_{i\in B}\omega_i$. In both cases each marginal update is exactly its own actual heat-bath kernel, so $X_s$ and $Y_s$ each retain the stationary law $\mu_c$ separately for all times. Their joint disagreement configuration need not be stationary or independent.

Put $D_s=\sum_i\omega_i\mathbf1_{X_s(i)\ne Y_s(i)}$. Every cube update removes the old inside part of this cost. Summing these losses over the $\ell^{-4}$-normalized translates removes precisely the total old $D_s$, since every free cell belongs to $\ell^4$ cubes. The good response bound summed over all cubes is at most $\alpha_g D_s$ by (3). The exceptional addition is at most
$$
 \ell^{-4}\sum_B\mathbf1_{\rm exceptional(B)}
                                  \sum_{i\in B\text{ free}}\omega_i.       \tag{4}
$$

Now use stationarity of each marginal, rather than attempting an estimate uniform in these exceptional exteriors. At each eligible cube the probability that either exterior has a cell of its collar outside the smaller threshold $b_1$ is bounded by a union bound using the true conditional tail at that threshold. Additional fixed pins, if present, are within $b_2$. Thus for all times
$$
 \mathbb P(\text{exception at eligible }B)
       \le C(\ell+R_*)^4p_1=:\delta_\beta .
$$
There is no assumed independence between the two copies, the discrepancy process and the failure event. For an ineligible coarse cube pay probability one. Write its deterministic charge as
$$
 E_c(T)=\ell^{-4}\sum_{B\ {\rm ineligible}}\sum_{i\in B\text{ free}}\omega_i .
$$
Taking expectations in (4) and using the exact translate count yields
$$
 \frac d{ds}\mathbb E D_s\le
   -(1-\alpha_g)\mathbb E D_s+\delta_\beta V_\omega+E_c(T).
$$
The coupled jump process is a finite-rate Poisson-update process on each fitting finite torus, and the bounded Hamming cost admits this generator expectation inequality. Since $D_0\le V_\omega$ and (3) holds,
$$
 \boxed{\mathbb E D_s\le e^{-s/2}V_\omega+2\delta_\beta V_\omega+2 E_c(T).}        \tag{5}
$$
The exceptional charge is additive, rather than a claimed small supremum column ratio on bad exteriors.

If the fixed coarse patch of radius $L_g$ around $T$ has all the necessary good reference faces, every cube intersecting the smaller region of radius $L_g-\ell-C_R'$ is eligible, for a fixed enlarged geometry radius $C_R'$. Thus for a target inside a box of side $m$, periodic shell summation gives
$$
 V_\omega\le C(m+\eta^{-1})^4,\qquad
 E_c(T)\le C(m+\eta^{-1})^4
                  e^{-\eta(L_g-\ell-C_R')/2}                  \tag{6}
$$
when that smaller radius is nonnegative. The first bound counts the number of cells at each distance from a target box; for the second, an ineligible cube has all its cells outside the smaller region, and summing the contributions of cubes containing a cell costs at most $\ell^4$ copies, canceled by the normalization. Use half of the exponential decay to sum the remaining tail. In the globally good coarse case the deterministic term $E_c(T)$ vanishes.

### 3. Actual semigroup variance and bounded local covariance

For bounded real $f$ supported on $T$ at fixed $c$, put $O_f=\operatorname{osc}(f|c)$. If the two coupled copies coincide on $T$, their observable values agree. Their initial assignments were independent draws from $\mu_c$. The marginal property of the coupled process gives
$$
 \begin{aligned}
 \operatorname{Var}_{\mu_c}(e^{-sA}f)
 &=\tfrac12\mathbb E[(e^{-sA}f(X_0)-e^{-sA}f(Y_0))^2]\\
 &\le\tfrac12\mathbb E[(f(X_s)-f(Y_s))^2]
 \le\tfrac12 O_f^2\mathbb E D_s .
 \end{aligned}
$$
The first inequality is conditional Jensen on the coupled process given its two initial states; each marginal has the correct semigroup even conditionally on that pair. Equation (5) proves the actual local variance bound
$$
 \boxed{\operatorname{Var}_{\mu_c}(e^{-sA}f)
 \le \tfrac12 O_f^2[e^{-s/2}V_\omega+2\delta_\beta V_\omega+2E_c(T)].}        \tag{7}
$$
This statement requires bounded local $f$ rather than a Poincare inequality for all functions. It pays the random failure information through the stationary marginal tail and the locality of the weighted error. For the random coarse field, restrict to the stated local eligibility event and use the trivial variance bound $O_f^2/4$ on its complement, paying its actual probability explicitly.

For completeness, the finite-range propagation estimate used in R552an applies to the actual chart cube generator here with a common exponent in cube-distance units. Indeed conditional kernels of disjoint-range cubes agree for exterior changes far beyond the fixed interaction support. Taking the TV bound one for any nearby relevant cube pair and zero for cubes outside that range gives a weighted influence ratio in R552an (5) bounded independently of $\ell$ and $\beta_W$ (assuming $\ell\ge R$). No restricted-good comparison is needed for this finite-speed upper bound. Thus for a bounded local $f$ and another bounded local $g$, with update-support sets $Z_f,Z_g$ and $d_*=d_\infty(Z_f,Z_g)/\ell$, their pairing derivative has the bound of R552an (9),
$$
 |\langle e^{-vA}f,Ag\rangle|
 \le s_f O_f O_g e^{-\eta_0 d_*+Qv},
 \qquad s_f=|Z_f|/\ell^4 ,
$$
with uniform $\eta_0>0,Q<\infty$. This can also be checked by the weighted oscillation propagation proof there. Integrating the covariance derivative and using (7) proves
$$
 \begin{aligned}
 |\operatorname{Cov}_{\mu_c}(f,g)|
 \le\;& O_f\sqrt{\operatorname{Var}(g)/2}
            \sqrt{e^{-s/2}V_\omega+2\delta_\beta V_\omega+2E_c(T)}\\
 &+s,s_f O_f O_g e^{-\eta_0 d_*+Qs}.
 \end{aligned}                                                   \tag{8}
$$
Choose $s=\eta_0 d_*/(2\max(1,Q))$. This gives a uniform exponential rate in cube-distance units plus the explicit local failure and ineligible-coarse-patch error. For support sizes polynomial in $\beta_W$, the factor $V_\omega$ and $\ell$ are polynomial in $\beta_W$, the stationary boundary charge decays exponentially, and the deterministic coarse tail in (6) can be made exponential by a patch radius of order $\beta_W/\eta$ beyond the support. These are actual bounded-local estimates on the compact fiber including its random failures.

### 4. Transferable criterion and remaining distinction

The argument (4)–(7) only requires actual reversible block heat baths, a restricted weighted coupling on good pairs of exteriors, and a uniform bound on the exceptional-configuration probability under each of their stationary marginals. It does not require a worst-case column bound on those exceptional configurations. Thus it can replace the all-function weak block Poincare input in a bounded-local covariance criterion of the R552an form, if these hypotheses hold in the actual law in that criterion. The ordinary finite-speed sup influence bound used for the covariance derivative is a separate input, readily available for finite-range actions and more generally supplied by R552an (5).

For a sequence of fixed native output levels and their specified bounded approximants, the returned error terms in (7) would have to vanish, or be paid with a quantitative allowance before the outer return. The initial weighted volume and $s_f$ may be bounded separately at each fixed level if its lattice mesh and support are fixed as the later cutoff varies. The rate in cube-distance units must be common and the physical cube size uniformly bounded as required by R552an. Under those conditions (8) provides the required bounded-word decay without a full all-function fiber Poincare theorem. These are explicit tests for an actual output-law argument, not consequences automatically transferred from this projected Wilson fiber.

The remaining obstacles are precisely the native output conditional-response comparison and stationary exceptional-boundary tails (including the random coarse-field eligibility at the needed scales), and the physical return control when supports grow with the finest cutoff. The compact projected fiber estimates above do not establish them. Nor does (7) give all-function variance decay for rare-event normalizations; its oscillation factor is essential.

## Independent review targets

Check the restricted-pin tail and exact good-cube conditional density in Section 1, and the weighted response count with overlapping translated cubes. In Section 2 verify the stationary marginal property even when coupling choices depend on both states, the good-exterior telescoping with common pins, and application of the smaller-threshold tail for the full stationary fiber law. Check the generator loss and translate normalization in (4)–(5), the deterministic coarse-patch tail in (6), and the conditional Jensen argument for the actual semigroup in (7). The finite-speed covariance estimate of Section 3 is distinct from the restricted coupling, and neither native output identification nor vanishing returned defects should be assumed.
