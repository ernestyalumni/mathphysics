# YM-LEM8wr — Adversarial paper audit of the noisy projected posterior

## Result

Reviewed YM-LEM8w at 48b248dec. Same-family paper verdict: **accept the stated conditional posterior estimates**, conditional on the earlier compact projected chart and convex comparison inputs. No result-changing flaw was found in the triangular Haar coordinates, the joint reference Hessian, the local reset extension or the buffered score covariance. The precise small-observed-field and noise-precision assumptions are essential. The derivative bound has a fixed rare-failure floor at each fixed coupling and hence does not supply summable remote influence as presently stated.

The audit below rederives the joint coercivity and gives an explicit upper reset constant for the soft posterior, verifies the vanishing mixed Hessian block using the full latent reference submanifold (not a single reference point), and checks the shell conditioning without a conditional good-event normalization assumption. This is a same-model-family paper review, not the required independent-family acceptance.

## Evidence

### 1. Exact posterior and relative Haar chart

The source chart at main.tex:33354–33403, Proposition 444, changes the active fine links to the projected link field $V$ and the 45 private group variables per coarse cell, with density proportional to $e^{-\beta S(\Gamma(V,z))}\prod J(V,z)^{-1}$. The block tree gauges at inner vertices are identity at the roots. Thus the projected average is unchanged under these changes of variables and the added central likelihood in LEM8w is unchanged as well. Its normalizing scalar $Z_\rho$ is center-independent by probability-Haar invariance.

At fixed observed $c$, the triangular changes $\ell\mapsto\ell V^{-1}$ for the private crossings at fixed $V$, followed by $V\mapsto Vc^{-1}$, preserve product Haar. Inside variables are unchanged, and both changes have inverses by group multiplication. The product has 17 actual inside coordinates, 28 relative private crossings and four relative latent links in each cell. The posterior action formula (1) therefore has the claimed measure and support. The source inverse and determinant bounds at main.tex:33059–33090 apply uniformly in the latent field itself, even when it is far from the observed field.

### 2. Joint global coercivity and reset constants

Use quaternion angle units throughout, as in LEM8u and its audit. With the latent $V$ fixed, the original private-coordinate coercivity bound can use the concrete constant $6000\pi^2$ from LEM8ur, with type-zero and type-one witnesses within the two relevant coarse blocks and incidence at most five. In the new relative coordinates their supports still lie within those blocks: substituting $\ell=(\ell V^{-1})V$ attaches only the latent link of the same pair. Additionally for every latent coordinate
$$
 d(V_e,c_e)^2\le(\pi^2/2)(1-\tau(c_eV_e^{-1})).
$$
Multiplying noise by $\rho/\beta\ge r_-$ therefore yields a joint local energy estimate with, for example, constant
$$
 C_0^{\rm soft}=\max(6000\pi^2,\pi^2/(2r_-)).
$$
Include the four single-link noise terms along with the old witnesses. They have incidence one and the same local support property. The old incidence bound of five is sufficient for the combined set.

For the reset upper bound, explicitly compare to the observed-reference field $R(c)$. In one pair denote its latent distance by $a=d(V,c)$, its private relative distances by $\xi_b=d(\ell_b,V)$ and the inside deviations by $\theta(u_b),\theta(w_b)$. Then $d(\ell_b,c)\le\xi_b+a$. The source global inverse estimate Theorem 441(iii) with the coarse link now varying gives
$$
 d(g,c)\le 15a+\sum_{b\ne0}\xi_b+
                      \tfrac12\sum_{b\ne0}(\theta(u_b)+\theta(w_b)).
$$
The square is bounded by $236$ times the sum of the squared participating relative variables, because the sum of squared coefficients is $15^2+7+14/4=235.5$. A given independent inside coordinate enters at most two roots, and each latent or private crossing coordinate at most one. Consequently the sum of squared displacements of all affected root links is at most $472\sum w_h$ over their participating cells. For the non-root crossings use $d(\ell_b,c)^2\le2\xi_b^2+2a^2$, which costs at most $14\sum w_h$ on summing all seven private crossings per pair. The inside coordinates cost at most $\sum w_h$. Thus all affected fine link displacements squared total at most $487\sum w_h$.

For a fine plaquette the reference-angle-plus-distance argument of LEM8ur bounds the action above by $\delta^2+4\sum_{e\in p}d(U_e,R(c)_e)^2$. Every fine link belongs to at most six plaquettes and there are at most 96 fine plaquette bases per coarse cell. With a fixed range enlargement (radius four suffices for the original chart support, increased if needed for the chosen observed reference face neighborhoods), this yields
$$
 S_{\rm touched}\le96\delta^2 |B^+|+11688\sum_{h\in B^+}w_h.
$$
The observation terms touching the reset region contribute at most $(r_+/2)\sum w_h$ because their reference angle is zero and they depend only on their own latent coordinate. Thus the joint upper action estimate has the same form as LEM8u, with fixed constant $C_1^{\rm soft}=11688+r_+/2$. No bound on exterior latent or private chart values is required.

The reset selects its block using the same free-cell mass growth contradiction as LEM8u, now with $49\pi^2$ as the per-cell mass upper bound and fixed joint witness constants. The replacement changes only free relative group coordinates in the selected block. Non-root and root links affected by varying the latent coordinates can be outside the selected cell's private-variable list, but all affected action and Jacobian factors are counted through their relative-coordinate supports in the stated enlargement. The uniform Jacobian ratio follows from the original source bound on $J$ for arbitrary $(V,z)$. The product of reset Haar balls is in the independent relative-coordinate space, so its positive probability-Haar volume is independent of all exterior values. The normalization argument of LEM8u applies without a density assumption on the latent field. The local posterior tail and eligible connected-set estimate follow with fixed modified constants.

### 3. The crucial mixed Hessian and the good chart

Let $X$ denote all 45 private relative logarithms per cell and $L$ the latent relative logarithms. Consider just the type-zero and type-one fine action as a smooth function $F(X,L)$ near its reference submanifold. At $X=0$, inside links are identity and all private crossings equal their own latent projected link. The root equals that same latent link by the projected inverse. Thus
$$
 F(0,L)=0
$$
for every latent configuration, not just $V=c$. The function is nonnegative for all private variables as the sum of plaquette actions. Hence its partial gradient in $X$ vanishes at $(0,L)$ for every $L$ in the latent chart. Its latent gradient also vanishes because the restriction $F(0,\cdot)$ is identically zero. Differentiate these two gradient identities along any latent coordinate. Every Hessian entry in a latent column is zero on the reference submanifold. Therefore at $L=0$ its mixed and latent-latent blocks vanish exactly, while its private-private block is the uniform $d_*$ bound of LEM8j for fixed latent field. This argument addresses the potential mixed derivative coming from the dependence of the private group variables on $V$; using a block Hessian at a single minimizer alone would not suffice.

The relative latent logarithm is $A=\log(Vc^{-1})$. With observed $c$ fixed, $\tau(cV^{-1})=\cos|A|$. The noise term is precisely $\rho(1-\cos|A|)$ and has no private-coordinate dependence. At $A=0$ its Hessian is $\rho I$ in angle coordinates. Thus the joint normalized lower bound is at least $\min(d_*,r_-)$ on the reference field. For the retained type-two terms, their reference holonomies are the observed coarse plaquettes and the chain-rule negative contribution is $O(\delta)$ per local support as in LEM8j. Uniform bounded local third derivatives and incidence extend the lower and upper Hessian estimates to a fixed sufficiently small product ball. The Haar logarithm density and inverse Jacobian log factors have uniformly bounded second derivatives on these compact local charts and their spatial supports are fixed. The scaled posterior Hessian and first-moment estimates (3) follow for sufficiently large $\beta$ with $r_-,r_+$ fixed.

For a local window with good neighboring pinned relative variables, one can extend those variables arbitrarily within the good product chart elsewhere and use the auxiliary action deleting all high-observed type-two terms outside the relevant good patch. If the entire support of each action term touching a free coordinate has its reference face in the good patch, then the local conditional action and its Hessian are the same. The pinned principal-submatrix estimate gives the stated local convex law. The assumption $\rho/\beta\ge r_->0$ is used exactly for the latent Hessian; the deterministic private fiber curvature alone cannot provide this block.

### 4. Conditioning on the shell and the score identity

Fix two distinct observed links $e,f$, the prescribed observed field $c$, and a fitting window $W$ centered on $e$ with radius $r_b<D/3$. Require the locally good observed patch to cover the window, its finite-range exterior shell and the reset eligibility margin of all its cells. Use the posterior tail (2) with the good-chart radius in the enlarged window. Conditional on the entire fixed $c$, a union bound gives at most $C(1+r_b)^4p_\beta$ for any interior or relevant shell failure, with $p_\beta$ as in the reviewed note.

Let $G$ be the event that the variables inside $W$ lie in their good product balls, and condition on all exterior relative chart variables $\sigma$. If the exterior shell is good, the conditional law restricted to $G$ agrees exactly with the conditional convex posterior specification with its prescribed good shell. Terms touching $W$ only see good values within that shell and the good interior. All relevant observed reference faces are retained. The comparison to the reference-exterior conditional chart law is then by telescoping changes of the finitely many good shell cells. Along the straight relative-log paths the varying negative log density derivative has bounded local support and sup norm $C\beta$. The convex all-function covariance estimate of LEM8k, applied conditionally to this good window, gives marginal total variation $C\beta(1+r_b)^4e^{-a_0 r_b}$ (decrease $a_0$ or absorb fixed support shifts in $C$). This is valid for arbitrary bounded tests on the central latent link's arguments by the all-function version of that covariance estimate.

For any bounded real $a$ at that central link, write its conditional expectation as the good-interior mean times $\mathbb P(G\mid\sigma)$ plus the failed-interior mean times its complementary probability. On a good exterior shell the first mean differs from the reference good-window mean $A_0$ by the preceding convex TV error times $\operatorname{osc}(a)$; the second is charged at most the full oscillation. On a bad shell charge the full oscillation. After averaging, the shell probability and the expectation of the conditional interior failure probability are bounded by the actual posterior union probability above (the latter exactly by total expectation). This rederives (4), with no division by a potentially small conditional good-event probability. The positive conditional density gives a well-defined good-domain conditional kernel even on unusual exteriors.

For a bounded real function $b$ of link $f$ outside $W$, take its actual posterior centered value. The covariance is the expectation of
$$
 (\mathbb E[a\mid\sigma]-A_0)(b-\mathbb E b).
$$
This proves (5). To obtain the output pressure derivative, differentiate its positive finite compact integral in the original latent coordinates $V,z$, not the observed-relative chart. The only direct observed-coordinate dependence of its integrand is the independent likelihood factors, whose normalization is observed-center independent. On a unit-speed observed quaternion geodesic the score is $\rho$ times a derivative of the real fundamental trace, with absolute value at most $\rho$. The mixed derivative of different likelihood factors' scores vanishes, and differentiation of the normalized posterior expectation gives exactly their covariance. This checks (6), and their bounded oscillations in (5) prove (7).

The fixed failure floor in (7) persists at infinite link separation for a fixed $\beta$, so its remote sensitivity sum cannot be declared uniform. The argument is pointwise at a fixed observed field locally good near the measured link. It does not assume its typicality under the noisy output law.

## Not done / not checked

- Same-family audit only. No cross-family proof verification or numerical work.
- The weighted vector-form covariance estimate of LEM8k and compact good-chart proof of LEM8j are dependencies; they were not independently rebuilt in this note.
- This posterior is exactly deterministic projected average followed by independent central noise. No identification with the distinct native November stochastic tag/weighted-path kernel or its output law is made.
- A common full-space output mixing rate, vanishing returned defect and physical mass gap remain open.
