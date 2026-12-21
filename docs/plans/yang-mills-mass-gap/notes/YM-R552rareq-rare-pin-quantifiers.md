# YM-R552rareq. Rare-pin quantifiers and a single-phase obstruction to a fixed local defect

Paper-only independent audit of the pinned patch inputs of R552bg and R552bi, the covered-cube certificate R552star, and the design R552rare. The target is the quantifier and defect passage rather than the solvable-chain computations of R552rare. No measurement, external model call, or hardware claim.

## Result

1. The actual required pin quantifier in R552bi is an average of a uniform bounded-test defect (a measurable choice of tests after the pins is permitted). A bound for one fixed pair of tests, even uniformly over all pin-independent pairs after averaging, need not imply it.
2. A vanishing mean of uniform bounded-test defects need not imply an essential infimum of the pinned variance coefficient. This failure occurs in positive finite-state transfer chains with a ground-normalized transfer gap bounded away from zero. An independent four-state construction is given below.
3. A small **fixed** positive mean patch defect, even uniformly over pin-adaptive bounded tests, every needed finite patch shape, and a single mixing phase, is insufficient for the global fixed-defect inequality of CMV7root. The counterexample consists of summably rare independent slow modes with finite-range time Markov kernels. It supplies balanced slow tests on growing boxes. It is a structural counterexample, with no inference about the non-Abelian law.
4. A local cost can be carried without summing an unweighted error over the larger window if it is controlled **relative to the tested energy or variance**. The separated-copy amplifier then carries it as an additional energy, rather than eliminating it. Section 5 states this conditional sufficient form.

The pinned gates for the native law remain unproved. This note does not duplicate the boundary-repair calculation or the numerical chain work of R552rare.

## 1. The needed quantifiers

Sources: R552bg, equation (1) and the passage to (3), (5); R552bi, equations (2)--(4) and the pin conditioning in its tree; R552star at 69b22ff65, Theorem 4.1; rare-pin registration at a74642f8c; CMV7root at bf95d8525, equation (3.1) and Theorem 4.2.

Write y for the actual collar draw. The needed split input on the pinned law q_y is the existence of a measurable nonnegative bounded eta(y) with vanishing returned mean, and, for every pair of [0,1]-valued tests a(X), b(Y),

\[
 \operatorname{Cov}_{q_y}(a,b)
 \le \frac{\rho}{2}(\operatorname{Var}_{q_y}a+\operatorname{Var}_{q_y}b)+\eta(y).
 \tag{1}
\]

The direction is uniform at the pin. The proof uses conditional predictors of an arbitrary test restricted to the larger law's exterior, hence the tests can vary with that exterior and the pin. The bounded defect permits the transfer from trial to actual pin distributions. On finite state spaces the minimal defect is the supremum of the positive part of the displayed signed violation. On compact standard Borel spaces the same statement can be defined by a countable determining class of bounded simple functions, dense in pinned L2, with measurability of the conditional evaluations. This is an average of a supremum, allowing pin-adaptive tests. R552bg uses the corresponding inequality for all bounded patch tests; normalizing by their actual oscillation permits the full range.

Here is a finite positive-law separation of the quantifiers. Let y=j be uniform on {1,...,M}. Given j, two vectors X,Z in {-1,1}^M have joint law

\[
 2^{-2M}(1+c X_j Z_j),\qquad 0<c<1 .
\]

Both marginals are the uniform product. For fixed tests a(X), b(Z) independent of j, put alpha_j=E[a X_j], beta_j=E[b Z_j] in the uniform law. Then Cov_j(a,b)=c alpha_j beta_j, and Parseval and Cauchy--Schwarz give

\[
 M^{-1}\sum_j|\operatorname{Cov}_j(a,b)|
 \le c\sqrt{\operatorname{Var}a\operatorname{Var}b}/M .
\]

This vanishes uniformly over all pin-independent bounded pairs. But at each y=j the tests a=(1+X_j)/2, b=(1+Z_j)/2 give Cov_j=c/4 and both variances 1/4. For every target rho<c the uniform pinwise defect is at least (c-rho)/4 on every pin. Its mean does not vanish. Thus even the supremum over fixed pairs of the mean **absolute** violation would not license interchanging the two quantifiers in (1).

The mean of the true bounded defect, when vanishing, implies that defects above every fixed positive tolerance have vanishing pin probability by Markov's inequality. It does not force their essential supremum to vanish, and does not control standardized tests of arbitrarily small variance even at otherwise good pins. For example, two positively correlated Bernoulli bits of marginal p and correlation close to one have absolute covariance at most p for all [0,1]-valued tests, even as their standardized correlation tends to one with p tending to zero.

## 2. A gapped transfer with almost locked rare bridges

For t>0 sufficiently small, use states in order 0,+,-,* and the real symmetric transfer matrix

\[
 T_t=\begin{pmatrix}
 1&t^2&t^2&t^3\\
 t^2&1/2&t^2&t\\
 t^2&t^2&1/2&t\\
 t^3&t&t&8t^2
 \end{pmatrix}.
\]

All entries are positive. Its upper 3 by 3 block B has minimum eigenvalue at least 1/2-2t^2 by the row-sum perturbation bound. The last diagonal's Schur complement is positive for all sufficiently small t, since the joining column has squared norm 2t^2+t^6, and

\[
 8t^2-(2t^2+t^6)/(1/2-2t^2)>0.
\]

Thus T_t is positive definite. Its eigenvalues tend to those of diag(1,1/2,1/2,0); in particular the largest excited to vacuum ratio tends to 1/2. The positive Perron unit vector psi_t tends to the 0-state vector. The stationary reversible Markov law is defined by

\[
 P_t(i,j)=T_t(i,j)\psi_t(j)/(\lambda_0\psi_t(i)),\qquad
 \pi_t(i)=\psi_t(i)^2.
\]

It has positive Markov spectrum and the time-reflection-positive two-sided extension. The transfer gap stays bounded below in the given time-step units as t decreases. The bridge kernel for two inner sites u,v between outer pins x,y is proportional to T_t(x,u)T_t(u,v)T_t(v,y), since the Perron factors cancel.

At x=y=* the two diagonal paths u=v=+ and u=v=- each have weight t^2/2. All other weights are o(t^2): opposite-sign inner paths have weight t^4, paths involving the marker at an inner endpoint are O(t^4) or smaller, and paths through 0 have even higher total powers. The normalized inner pair law therefore tends to the equally weighted diagonal pair (+,+),(-,-). The correlation of the bounded sign tests tends to one, and their variances tend to one. The pinned two-block gate tends to zero: for F=sign(u)+sign(v), the variance tends to four and both one-coordinate residual variances tend to zero, by testing their conditional means against twice the observed sign. The pin (*,*) has positive probability at every t, however small.

On the typical pin x=y=0, the bridge tends to the deterministic pair (0,0), with O(t^4) mass elsewhere since the total normalization is at least 1. Every bounded split covariance on that pin is O(t^4) in absolute value by direct comparison to a point mass. Every other pin may be charged the trivial defect 1. Its total probability is at most 2(1-pi_t(0)), which tends to zero by Perron vector convergence. Thus (1) holds with rho=0 and mean defect tending to zero, uniformly over pin-adaptive bounded tests, while the essential supremum of the pinned angle tends to one and the essential infimum of the pinned gate tends to zero. These are distinct from the transfer gap, which stays positive. This explicit gapped model uses ordinary stationary three-leg bridges and is independent of the rare-pin numerical potential scans.

## 3. A finite-range, mixing, gapless obstruction to the fixed local defect

Consider the discrete field on Z^4 with one time coordinate and three spatial coordinates. At each spatial site s and mode j>=1 run mutually independent two-state stationary time Markov chains with stationary law Bernoulli(p_j) and transition

\[
 P_j(x,y)=\lambda_j\mathbf1_{x=y}+(1-\lambda_j)\pi_j(y),
 \qquad \lambda_j=e^{-a_j},\quad a_j>0,\quad a_j\downarrow0 .
\]

Choose 0<p_j<1/2 and sum_j p_j as small as desired, finite and nonzero. Include one independent fast iid Bernoulli coordinate at each spacetime site, so the majority local reference has a genuine nondegenerate update sector. Work first with finitely many modes m, taking m to infinity afterwards; at each m every state-space transition is positive. For finite m the field is nearest-neighbor Markov in time with independent spatial columns. Reflection positivity follows for each reversible two-state kernel from its nonnegative eigenvalues 1,lambda_j; tensor products preserve it, as does the finite-coordinate limit. The full returned law has a single time-mixing phase: correlations of finite-coordinate cylinders mix under every large time translation, and bounded-cylinder L2 approximation extends this to all L2 functions. The same property holds for the joint limits of bounded moving tests on fixed finite sets of lattice sites in this model. Indeed replacing the modes beyond M by zeros has squared L2 error bounded by a constant times the site count times sum_{j>M} p_j, uniformly in the number of modes and in tests bounded by one. On the finite retained alphabet take a diagonal subsequence of function values, then let M grow. Thus such a subsequential process is a measurable factor of the mixing returned field.

This is a discrete abstract model, not a continuum Lorentz-invariant theory. The opening parameter here increases the number of internal modes; the physical lattice geometry is fixed. It tests the structural inference from fixed-patch weak bounds and ordinary mixing. The transfer spectrum is gapless in its infinite-mode return, as the centered normalized mode bit at one spatial site has ordinary and reflected time correlations lambda_j^{|h|}, with excitation energies a_j tending to zero.

### Arbitrarily small positive uniform-mean patch defects

Let D_I be any one of the finite patch unions in a prescribed finite list, with any exterior collar pins y. The fast product field is independent of all tail modes and of its own exterior. Conditional on y, define the comparison law to have exactly that fast law in D_I and all tail bits zero there. The TV cost of this comparison is at most

\[
 b_I(y)=\Pr(\text{some tail bit in }D_I\text{ is one}\mid y).
\]

Average over the actual pin draw. The union bound gives E b_I<=|D_I| sum_j p_j, where the site count is fixed in this model. The bound is uniform in the mode cutoff m. Conditional distributions and trial comparison need not be uniform over pins.

For the comparison law, the variance is at most the sum of the unit-rate block residual variances on D_I, for either disjoint or overlapping updates covering the union. For instance decompose the product fast law into the orthogonal subset-coordinate expansions: each nonconstant component is removed by at least one update, so the sum counts its variance at least once. For an arbitrary pin-dependent [0,1]-valued u, both its variance and its integrated block conditional variances are infima of expectations of squared prediction errors over [0,1]-valued predictors. These functions take values in [0,1]. Every one of those infima changes by at most the TV distance of the two interior laws, even if the minimizing predictors differ. Consequently the actual pinned law satisfies

\[
 \operatorname{Var}_{q_y}u\le\sum_{i\in I}\mathbb E_{q_y}\operatorname{Var}(u\mid D_I\setminus V_i)
                +(1+|I|)b_I(y).
 \tag{2}
\]

A defect may be clipped at its trivial bound 1/4. Its mean can be chosen as small as desired, **fixed positive**, by choosing the initial summable tail probabilities sufficiently small, simultaneously for any fixed finite collection of patches. The displayed coefficient is g=1, above the positive finite-size thresholds in R552star (for the indicated full cubes). This comparison is uniform over bounded moving tests and is mean over the true pins, not an essential-infimum claim. For a prescribed split, the same comparison to the product reference bounds all bounded-test split covariances by a numerical constant times b_I(y), so the split version also has arbitrarily small mean defect.

### Balanced slow tests on growing windows

Take one rare mode j and M well-separated spatial sites s_i, all at time zero in a finite window. Separate them enough that each update cube meets at most one site. Set X_i to its bit of mode j. These are iid Bernoulli(p_j) across sites. Choose a smooth function chi:R->[0,1] with bounded derivative and form

\[
 S_M=\frac{\sum_{i=1}^M(X_i-p_j)}{\sqrt{M p_j(1-p_j)}},
 \qquad u_M=\chi(S_M).
\]

For each fixed j, M can be made large for the classical central limit theorem, so Var u_M approaches Var chi(G) for standard normal G. Choose steep bounded profiles chi so Var chi(G) approaches 1/4.

For any fixed-sized physical cube meeting a selected site, the window exterior contains a bit on the same time column within at most a fixed d temporal steps from time zero, if the support stays a cube width away from the window edge. Its squared prediction error is

\[
 \mathbb E(X_{0,s_i,j}-X_{-d,s_i,j})^2
 =2p_j(1-p_j)(1-\lambda_j^d)
 \le C p_j(1-p_j)a_j .
\]

The exact integrated conditional variance given the whole update exterior is no larger, by minimizing over predictors. The other chosen sites are exterior to the updated cube. Conditional variance of the Lipschitz function of X_i is at most its scalar squared Lipschitz constant times the conditional variance of X_i, using two conditionally iid copies. Thus the energy contribution of this cube is at most C ||chi'||_infty^2 a_j/M. Summing over the cube bases and dividing by the prescribed n^4 if all translates are used gives

\[
              \mathcal E_J(u_M)\le C'\|\chi'\|_\infty^2 a_j .
 \tag{3}
\]

The normalized number of cubes meeting each site is fixed; for the overlapping-index version it is uniformly bounded at fixed stride.

For a sequence of progressively steeper profiles choose successively higher j to make the right hand side arbitrarily small, then M for the Gaussian approximation, and then the corresponding larger fitting window. At each fixed test the law through m>=j is unchanged. Every test has values in [0,1]. These are precisely balanced slow tests in the sense of CMV7root: variance tends to 1/4 while block energy tends to zero. Therefore the global root inequality R(omega,theta) fails for every omega>0 and theta<1. This holds even with the single-phase mixing property and the arbitrary small fixed patch defects in (2). The order of selecting a window and then passing the regulator is respected. An estimate of the mere frequency of bad pins cannot bridge the missing step.

## 4. Implications for the finite-size square criterion

The sum in R552bg (5) is genuine: a bound on a translate's mean defect contributes once per translate of the patch, O(J^4) on the larger box at fixed patch size. R552star Theorem 4.1 uses the same completed-square input and its exact coefficient identity leaves a multiple of the sum of patch defects. The sign or orbit identities do not remove it. Mean defects tending to zero as k increases are sufficient for this error at each **fixed** J; then all enlargements may be made in the stated returned order. The essential infimum of a pinned gate may still vanish, as Section 2 demonstrates.

If those defects instead stay at a fixed nonzero value, boundedness of each defect does not give a root bound with a fixed global allowance below omega/4. Replacing every patch defect by a penalty weighted by the local conditional oscillation can improve a support-dependent estimate. But the sum for an evolved template normalized by its small variance can still be large. The example in Section 3 is an exact obstruction even if the bad-mode probability is arbitrarily small. It does not rule out repairing the local bound by absorbing its errors into boundary update energies, as envisaged in R552rare registration Run R2. Such a repair is a new quantitative statement about the pin-resampling probabilities, beyond small mean frequency.

## 5. What a localized defect amplifier would require

Here is a sufficient abstract variant that explains what can be retained without paying an unweighted error for every patch. Assume the hypotheses of the single-phase CMV7root amplification at fixed templates, and suppose a root inequality is available with a local nonnegative additional cost:

\[
 \omega\operatorname{Var}u
 \le\mathcal E_J(u)+\mathcal D_J(u)+\theta\omega/4+o(1),
 \quad
 \mathcal D_J(u)=\sum_z w_z\mathbb E[\epsilon_z\operatorname{osc}_{V_z}(u)^2].
 \tag{4}
\]

The weights w_z are the usual normalized counting weights. The oscillation varies only the updated variables with the rest fixed. Require epsilon_z bounded, exterior measurable, local to the same fixed window collar, and translation covariant. Assume the normalized update count meeting a fixed support is bounded. For a fixed bounded template x of variance sigma^2>0 let d(x) be the returned local cost sum on a fixed near window containing its support and these collar reads. We may include d's bounded local integrand in the reflected cylinder process of CMV7root.

For separated copies of x use u=chi(S_M), with S_M normalized as above by the template's sigma. For an update meeting just one copy i, the other copies are fixed. Taylor expansion with Lipschitz derivative bounds the squared oscillation by

\[
 \frac{\operatorname{osc}_{V_z}(x_i)^2}{M\sigma^2}
   \left[\chi'(S_M^{(i)})^2+O_{\chi,\sigma}(M^{-1/2})\right],
\]

where S_M^(i) omits that copy's centered variable. The error is uniform because x is bounded. The penalty from all other cubes is zero. Relative mixing and the fixed-support separated-copy limit from CMV7root then give, after the same ordinary Gaussian central limit theorem,

\[
 \omega\operatorname{Var}\chi(G)
 \le \mathbb E|\chi'(G)|^2\frac{e(x)+d(x)}{\sigma^2}
           +\theta\omega/4 ,
\]

where e(x) is the returned near-window energy (using the conditional residual comparison or mean TV comparison of the root review). Hence e(x)+d(x)>=omega c*(theta) Var x. It is the additional energy, not an erased defect, that appears. A sufficient uniform control on the evolved templates is

\[
 d(x)\le b\operatorname{Var}x+A e(x),\qquad A\ge0,\quad 0\le b<\omega c_*(\theta).
\]

This gives zero-defect e(x)>=(omega c*(theta)-b)/(1+A) Var x. Under the native comparison and propagation hypotheses that is the type of coefficient needed in the root route. It avoids summing a uniform patch error over the larger window, but requires the new relative bound. A bound d(x)<=epsilon times the normalized size of the fixed support is insufficient because sigma^2 can be arbitrarily small, and the support-normalized bound need not scale with energy. No derivation of (4) or the relative cost estimate from the finite-size square criterion is asserted here.

## Conclusion

R552bg/bi/star need not use an essential-infimum pinned gap. They do require uniform moving bounded-test statements with the actual pin averaging and the stated shape and window quantifiers. Vanishing mean defect is a valid weaker target. A small fixed nonvanishing local bad-pin defect by itself is insufficient for the CMV7root global fixed-defect amplification. Positive coverage would need an additional relative error absorption or a separately established global root budget. The examples isolate those logic boundaries without a claim about the actual Yang--Mills law.
