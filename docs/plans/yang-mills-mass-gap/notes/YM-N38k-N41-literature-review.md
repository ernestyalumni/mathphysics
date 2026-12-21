# N38k and N41: literature review of normalized row stability

**Status.** Independent same-family paper and literature review of pins f7ceea4d and 303db3b75. The finite-dimensional optimization and the use of Dobrushin coefficients have substantial classical antecedents. The exact two-budget probability bound in Section 2 below was not located as a stated theorem in the sources inspected. This limited search supports attribution of the methods. It does not establish originality or priority of the bound. All finite-corner and connected-graph conclusions retain their existing hypotheses and review status.

## 1. Bayesian posterior stability and classical ratio optimization

Use a probability reference \(\lambda\), a common nonnegative likelihood \(F\) of mean one, and probability densities \(p,p'\) relative to \(\lambda\). The normalized tilted rows
\[
 \nu_p=\frac{Fp}{\langle F,p\rangle}\lambda,\qquad
 a=\|F-1\|_{L^2(\lambda)}^2,\quad b\ge\max(\|p-1\|_2^2,\|p'-1\|_2^2)
\]
are ordinary prior-to-posterior updates. The budgets are Pearson chi-square divergences from the same reference. The assumption \(ab<1\) gives a strictly positive lower bound \(1-\sqrt{ab}\) for each evidence. Total variation is the supremum over events, equivalently half the \(L^1\) distance of densities.

The following exact statements were checked in the public full texts.

* Björn Sprungk, *On the local Lipschitz stability of Bayesian inverse problems*, Inverse Problems 36 (2020), 055015, DOI 10.1088/1361-6420/ab6f43, arXiv:1906.07120v3, Theorem 8 and Remark 9. For fixed nonnegative potential \(\Phi\), likelihood \(e^{-\Phi}\le1\), and two priors \(\mu,\tilde\mu\) with positive evidence, posterior TV is at most \(2d_{\rm TV}(\mu,\tilde\mu)/Z\), where \(Z=\int e^{-\Phi}d\mu\). Evidence dependence and stability under prior changes are established results. Scaling a bounded likelihood for this theorem introduces its essential supremum relative to our mean-one normalization. The theorem gives no uniform bound in terms of just the two square deviations above. [Full text](https://arxiv.org/pdf/1906.07120).
* Nada Cvetković and Han Cheng Lie, *Upper and lower bounds for local Lipschitz stability of Bayesian posteriors*, arXiv:2505.23541v2 (2025), Proposition 3.7(i), Proposition 3.9 and Section 8. For fixed \(\Phi\ge0\) normalized to have essential infimum zero under at least one prior, their TV upper bound is \((d_{\rm TV}(\mu_1,\mu_2)+|Z_1-Z_2|/2)/\max(Z_1,Z_2)\). Proposition 3.9 also uses two-sided pointwise prior density ratios. Their sharpness analysis concerns perturbation orders and evidence dependence, with hypotheses distinct from the present chi-square budgets. [Full text](https://arxiv.org/pdf/2505.23541).
* Paul Gustafson and Larry Wasserman, *Local sensitivity diagnostics for Bayesian inference*, Annals of Statistics 23 (1995), DOI 10.1214/aos/1034713652, Section 2.1, Eq. (2) and Lemma 1, and Section 2.3.1, Lemma 2. The TV sensitivity along linear mixture perturbations is characterized infinitesimally. The divergence sensitivity for smooth \(\phi\)-divergences, including chi-square, involves a ratio of posterior and prior variances of the contaminating density ratio. This connects the robust Bayesian and \(L^2\) viewpoints. The local derivative calculation has different quantifiers from a finite-radius diameter of all normalized rows. [Full text](https://projecteuclid.org/journals/annals-of-statistics/volume-23/issue-6/Local-sensitivity-diagnostics-for-Bayesian-inference/10.1214/aos/1034713652.pdf).
* Stephen Boyd and Laurent El Ghaoui, *Method of centers for minimizing generalized eigenvalues*, Linear Algebra and its Applications 188–189 (1993), 63–111, DOI 10.1016/0024-3795(93)90465-Z, Appendix D, Eqs. (101)–(104). They solve the exact linear-fractional extremum on a Euclidean ball. In our notation their maximum of \(\langle A,x\rangle/(1+\langle C,x\rangle)\) over \(\|x\|\le1\), \(\|C\|<1\), is
\[
 \frac{-\langle A,C\rangle+
 \sqrt{\langle A,C\rangle^2+(1-\|C\|^2)\|A\|^2}}{1-\|C\|^2}.
\]
The finite-dimensional result directly applies in the two-dimensional span of the event score and the centered likelihood. This is an exact antecedent of the eventwise quadratic in N38k, not merely a similar bound. [Author's full text](https://web.stanford.edu/~boyd/papers/pdf/gevc.pdf).

Indeed, with \(f=F-1\), \(t=\nu_1(E)\), \(h=F(1_E-t)\), and \(p=1+\sqrt b\,x\) for centered \(x\), the deviation of \(\nu_p(E)\) from \(t\) is the ratio with \(A=\sqrt b\,h\) and \(C=\sqrt b\,f\). Applying Boyd–El Ghaoui to \(A\) and \(-A\) gives the exact event width on the relaxed centered unit ball as
\[
 \frac{2\sqrt{b(1-ba)\|h\|^2+b^2\langle h,f\rangle^2}}{1-ba}.
\]
The density constraint \(1+\sqrt b\,x\ge0\) can reduce that width. Thus the unconstrained ratio maximization, including its discriminant, should be cited to the classical work. Obtaining a uniform probability bound by controlling the event score or applying the centered ellipsoid calculation is a further step.

## 2. Uniform probability bound and equality check

The asymmetric form of N38k reads
\[
  d_{\rm TV}(\nu_p,\nu_{p'})
       \le \min\left(1,\frac{\sqrt b(1+a)}{1-ab}\right). \tag{1}
\]
Its same-family Hilbert-space proof at 303db3b75, Section 6, actually applies to every \(a\ge0\) and \(b\ge0\) with \(ab<1\). The positive definiteness of \(I-b f\otimes f\), used in that proof, needs precisely \(ab<1\), including when \(a\ge1\). For the use at hand the variance bounds are small. Equation (1) is symmetric in the two prior rows but the likelihood and prior budget play different mathematical roles.

Here is an exact two-atom equality calibration on a region of the asymmetric budget plane. For \(0<a<1\), write \(r=\sqrt a\). On a two-atom space choose the centered \(f\) to have values
\[
 f_+=\frac{r(1+r)}{1-r},\qquad f_-=-\frac{r(1-r)}{1+r},
\]
with probabilities \(\lambda_+=-f_-/(f_+-f_-)\) and \(\lambda_-=1-\lambda_+\). Then \(\int f^2d\lambda=-f_+f_-=a\), \(F=1+f>0\), and \(|f-a|=rF\) pointwise. For
\[
 0\le\sqrt b\le\frac{1-r}{1+r}
\]
both \(p_\pm=1\pm\sqrt{b/a}\,f\) are nonnegative probability densities. Their squared deviations are \(b\), and their evidences are \(1\pm\sqrt{ab}\). Direct subtraction gives
\[
 \frac{p_+}{1+\sqrt{ab}}-\frac{p_-}{1-\sqrt{ab}}
   =\frac{2\sqrt{b/a}(f-a)}{1-ab}.
\]
Consequently the TV distance is exactly
\[
 \frac{\sqrt{b/a}\int F|f-a|d\lambda}{1-ab}
    =\frac{\sqrt b(1+a)}{1-ab}.
\]
This verifies equality in (1) throughout the stated region, and in particular for \(a=b=e\le(\sqrt2-1)^2\). For \(a=0\), a fair binary prior with \(p_\pm=1\pm\sqrt b\,X\), where \(X=\pm1\), gives equality for \(0\le b\le1\). Equality on other parts of the budget plane remains a separate optimization question. The two-atom example is a calibration of the precise normalized probability bound. It establishes no literature priority and makes no assertion that Wilson rows realize the example.

The specific constant (1) and its two-atom attainment region were not found in the inspected statements of posterior-stability results above. The underlying fractional optimization is known. Searches were restricted to public literature on prior perturbations, Bayesian robustness and chi-square neighborhoods, fractional programming, Dobrushin coefficients and maximal correlation. Further historical work on classes of robust priors may contain alternative proofs or more general exact extremal results.

## 3. Established two-direction contraction

For a pair of actual conditional laws, let \(L\) be conditional expectation from the second to the first marginal Hilbert space and \(L^*\) the reverse conditional expectation. The positive Markov operator \(K=L^*L\) acts on the second marginal, with centered norm equal to the squared maximal correlation. This connection and the use of row TV diameters are standard Gibbs-sampler theory.

* Yury Polyanskiy and Yihong Wu, *Strong data-processing inequalities for channels and Bayesian networks*, arXiv:1508.06025, Eqs. (7)–(9) and Theorem 1, identify TV contraction with Dobrushin row diameter, state upper bounds for all \(f\)-divergence contraction coefficients by this TV coefficient, and identify input-specific chi-square contraction with squared maximal correlation. Theorem 1 credits earlier results, including Cohen et al. and the general-alphabet monograph of Cohen, Kemperman and Zbăganu. [Full text](https://arxiv.org/pdf/1508.06025).
* Qian Qin and Guanyang Wang, *Spectral Telescope: Convergence Rate Bounds for Random-Scan Gibbs Samplers Based on a Hierarchical Structure*, Annals of Applied Probability 34 (2024), 1319–1349, DOI 10.1214/23-aap1992, arXiv:2208.11299v3, Section 3.5 and Corollary 5. This influence-matrix gap bound applies to the two-coordinate case with the discrete metric, giving the familiar dependence on the spectral radius of the matrix of directional TV influence coefficients. For the two-variable matrix with diagonal zero and off-diagonal entries \(v_f,v_r\), the spectral radius is \(\sqrt{v_fv_r}\). [Full text](https://arxiv.org/pdf/2208.11299).

For clarity one can obtain the product contraction directly. If the two directional row diameters are bounded by \(v_f,v_r\), \(K\) contracts oscillation by \(v_fv_r\). On a finite compact Wilson graph with strictly positive continuous conditional kernels, \(K\) is a compact positive self-adjoint Markov operator, and every eigenfunction for a nonzero eigenvalue has a continuous representative. Any nonconstant eigenfunction therefore has eigenvalue at most \(v_fv_r\), giving \(K\preceq v_fv_r I\) on centered functions. This is also consistent with the general data-processing argument applied to powers of \(K\). Using a single chi-square contraction inequality for \(K\) gives a weaker bound before taking powers. Neither the Dobrushin step nor the maximal-correlation interpretation merits a novelty claim.

## 4. What to attribute in the Yang--Mills application

For the actual ordinary Wilson return, f7ceea4d and 303db3b75 establish the common-likelihood input by the complementary arc. Symmetry of the electric crossing and positivity of the remaining measure express its normalized profile as a convex mixture of electric rows normalized in the *same* magnetic reference probability. Variance is convex under this mixture. The reverse crossing has its own corresponding positive profile. These facts supply the two directional centered variance bounds in the true conditional marginal spaces. This identification is specific to the ordinary-period Wilson application and is the main point to emphasize in a research manuscript.

With a common row and profile budget \(e\) the general bound (1) gives \(v^2\le e/(1-e)^2\). Combining it with positivity of the second return operator, the N35 one-stride comparison has the sufficient coefficient
\[
 q\ge \frac{e}{1-3e+e^2}
 \quad\text{when}\quad \frac{e}{(1-e)^2}<1.
\]
Thus the sharper finite-graph certificates can use the already established moment bounds, subject to their source review. For the connected N41 graph the relaxed sufficient moment targets still require a bound on every relevant shared-frame contribution. The literature review supplies no such bound. A finite corner result at the named couplings leaves spatial gluing, arbitrary lateral pins, appropriate scaling of the physical stride, and infrared continuum estimates open.

Suggested manuscript citation at the generic estimate: connect the normalized row problem to robust Bayesian stability, cite Sprungk and Cvetković--Lie for the stability background, Boyd--El Ghaoui for exact eventwise ratio maximization, and Polyanskiy--Wu plus Qin--Wang for the TV influence and spectral consequences. Present the two-budget moment estimate with its short proof and equality control, then separately derive the actual Wilson complementary-arc input. Avoid a priority claim for either the elementary moment estimate or its finite-graph application until a focused prior-art review of transfer-matrix conditional mixing and robust prior classes is complete.

No numerical experiment, new lattice acquisition, or hosted model call was used in this literature review.
