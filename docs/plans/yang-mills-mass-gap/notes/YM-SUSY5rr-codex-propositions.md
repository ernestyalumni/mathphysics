# YM-SUSY5rr. Independent review of the one-sided domain, vacuum lift, and phase average

Pin reviewed: `452d01ef421b54b80e08a626408b01ae1a0ac7bb` (YM-SUSY5r). This review concerns the three new propositions, not a second review of the entire SUSY packet chain. Paper audit only. Source locations and mathematical checks below are independently read, with no numerical experiment, Lean execution, or new external inference.

## Verdict

**ACCEPT WITH CHANGES** as conditional analytic implications.

1. Proposition 1 is valid given (P1), (N2), (N1'), the source Ward identity and unique phase vacuum. The domain proof should explicitly pass through the graph closure on filtered words before using the one-sided band estimates. This supplies compatible band forms and does not need energy estimates on the other cyclic fields.
2. Proposition 2 is valid under its stated (S), provided the polar truncations are taken separately for the nearly maximizing vector at each energy or are removed using the full upper spectral projection. The latter argument below repairs a missing step without requiring any new hypothesis. The uniform local approximation also needs the explicit one-sided norm bound and translated cone density argument below. Condition (S) is a substantial uniformity assumption and its validity for Yang--Mills is open.
3. Proposition 3 yields the stated common subsequence for almost every character. For differentiated stress correlators, supply the domination and measurability steps below, which follow from the ordinary positive spectral representation and the phase-average source laws. The unselected return can be defined directly by its Euclidean correlations. The conclusion is not an estimate in a predetermined character or a common gap across the whole phase measure.

No new pure Yang--Mills infrared estimate follows.

## 1. Sources checked

- `YM-SUSY2-stress-ward-bootstrap.md`, Sections 1 and 2, the compact hook charge and the iteration.
- `YM-SUSY4-stress-domain-and-entry.md`, the rescaled soft transfer bound and liminf entry.
- `YM-SUSY5-smooth-domain-from-band-bounds.md`, Sections 1--3, spectral-band localization and its graph-domain limitation.
- `YM-SUSY2r-november-ward.md`, Sections 1--3, the same-sector charge identity and graph core.
- Kai Xu, arXiv:2612.20720v2, Appendix D.2--D.3, distinguishing the supersymmetric local-projection estimate (D.4) from translated-cone approximation and polar truncation in the ensuing vacuum lift.
- November source `LEAN2@c1bb5a5566b2bad9d593980d470439f815895317`, relative to `lean/`: `YangMills/CorrelationHierarchy.lean:121--145` (normalized phase measure, continuity at fixed separated points, barycenter and ordered continuation), `YangMills/VacuumReconstruction.lean:104--142` (phase source and its ordered Euclidean/tempered boundary identification), `YangMills/Existence.lean:20--34` (the unselected finite-volume limit), and `YM/EveryPhase/Extension.lean:46--65` (one theory per character, zero-energy uniqueness, and the two barycenter statements). No proof of the prospective infrared inputs is imported from these claims.

## 2. Proposition 1: closure and one low-energy side

Let A be any compactly or Schwartz-smeared word operator on the invariant word domain, with its formal adjoint A^dagger on the same domain. Both s -> A U(s)v and s -> A^dagger U(s)v are continuous and have polynomial growth for a fixed word vector v. This uses the jointly continuous vector-valued word map and the polynomial growth of Schwartz seminorms under translation. In particular A is closable, since its adjoint contains the dense word domain.

For a smooth compact energy filter chi, the graph-valued integral

    (chi(H)v, integral ds checkchi(s) A U(s)v)

is approximated in the product Hilbert norm by finite Riemann sums of graph vectors of A. Indeed the tails are integrable and the integrands are continuous on compact time intervals. Therefore filtered words belong to the domain of the graph closure with the action given by this integral. The same argument applies to A^dagger; their closures are adjoint restrictions. This is slightly stronger than the adjoint-domain assertion in SUSY5r 2(a). In particular, an energy filter may have been represented by several different word integrals but the resulting smeared action is well defined by closability.

For the point form, use a compact approximate identity in the smear variable. With fixed word vectors on both sides the point matrix element is smooth: by translation invariance move the field to the origin and all the other test functions by the opposite translation, then use the resulting continuous tempered multilinear distribution. A distributional version of this identity follows by a change of variables in the jointly smeared correlation. It also holds for the filtered vectors by polynomial domination. For each fixed small energy pair, (P1), together with translation covariance and the spectral condition, makes the restricted translation of the bounded band form norm continuous. Thus the approximate identity converges there in operator norm. This identifies compatible point forms with the graph-closed smeared actions. Filtered word vectors with smooth cutoffs are dense in each open energy band by the spectral theorem; closed-band statements follow by using a slightly enlarged band, and the fixed e_* in (P1) may be decreased for this purpose.

One uses (P1) on a block with one side of energy below e_* and the other side within any cutoff E >= 1. The bound for the adjoint follows by Hermiticity. At small common cutoffs, (N2) gives B(E) <= C E^5 via (E',tau)=(KE,KE) with fixed K so that the filter is one on the transfer support of P_E, as in SUSY4. For a small external scale e and any intermediate upper energy Ke, K >= 1, one thus has the upper envelope

    || P_{Ke} D P_e || <= C e^5 K^m0

for m0 >= 5 chosen sufficiently large. When Ke is small use the common-band bound B(Ke). At larger Ke use (P1) and absorb the fixed cutoff crossover into C and m0. The bound is for a low-energy external side only; no high-high estimate enters the intermediate cut.

For the mollified commutator with L_R, expand both orders between the filtered external words using their graph-closed actions. The two factors are now actual Hilbert vectors. Insert the middle projection before passing to the point. On energies at most E_n use C R_n^4 B(E_n)^2. On the dyadic higher bands the Fourier cutoff of the compact charge gives C_N R_n^4 (R_n h)^(-N), and the preceding envelope bounds the factors. For fixed R_n this dominates the band sum uniformly in the mollifier. The resulting bounded form identity extends by density to the low external bands. This gives the same induction as SUSY2 and SUSY4. The scale e is chosen after the constants because (N1') is a liminf. The iteration forces P_{e/2} D_I P_{e/2}=0 for all components.

At the end choose d < e/2. The transfer-tail argument gives ||L_R^* P_d|| + ||L_R Omega|| -> 0. A filtered word psi below d belongs to the domain of the adjoint of every compact cyclic word A, by the graph integral already established. The finite-charge Ward identity can therefore be paired weakly between psi and Omega, with the term ||A^*psi||||L_R Omega|| tending to zero for that fixed psi; no uniform bound on ||A^* P_d|| is needed. Consequently <psi,H A Omega>=0 for all compact words A, with the stated consistent overall translation sign. Since psi has bounded energy, cyclicity gives H psi=0. Density then gives vanishing of H on P_{<d}; the unique vacuum statement is the one of the actual phase. This proves Proposition 1 conditional on its estimates.

## 3. Proposition 2: local approximation and the polar cut

The rescaled field is X_E(x)=E^(-5)D_I(x/E), with rescaled generator H/E. If a test f is smeared in these units, then X_E(f)=E^(-1)D_I(f(E .)). Consequently a spectral projection of |X_E(f)^*| onto an interval is exactly a projection of |D_I(f(E .))^*| onto the interval rescaled by E. (S) is uniform in the choice of that interval, including intervals varying with E.

As in Section 2, (P1) plus B(E)=O(E^5) yields a polynomial envelope uniform in E for the rescaled form with one external energy <=1 and the other within a larger rescaled cutoff K. Localizing the Fourier transfer to the successive dyadic bands then bounds

    ||X_E(f) P_1|| <= C p_N(f)

for a fixed finite Schwartz seminorm p_N. The relevant bound is one-sided. To see the domain assertion, first use the graph-closed actions on filtered word vectors. On this dense subset the dyadic block expansion converges in Hilbert norm by the polynomial estimate and smooth transfer tails, and gives the stated bound. The closure therefore acts boundedly on the entire low band.

The approximation of g by a local f uses a quotient in Schwartz space. Transfers from P_1 lie in the translated closed forward cone K0 = V_+ - 2e0, by the spectrum condition on both momenta. Let W be the subspace of Schwartz tests with compact Fourier support outside K0. Such tests give X_E(w)P_1=0 for all E by transfer localization. The sum of W and C_c^infty(B_eta) is dense in Schwartz space: an annihilating tempered distribution vanishes on B_eta and its Fourier support lies in K0 (with the Fourier sign chosen accordingly). Pair with a spatial test in a small spatial box contained in the ball for a time interval. Its time frequency is bounded on one side, so the boundary-value uniqueness of the half-plane analytic distribution extends its vanishing on the interval to all times. Cut to a compact time-frequency window. The remaining Fourier support is also bounded in spatial momentum by the translated cone, so it is spatially analytic and vanishes in the chosen spatial box. Removing the time-frequency window proves that the annihilator is zero. Hahn--Banach gives the claimed density.

Choose a fixed Schwartz g whose Fourier transform is one on the compact transfer band between P_1 vectors. Given epsilon, eta > 0, use this density to choose f supported in B_eta and w in W such that C p_N(g-f-w)<epsilon. Hence

    ||(X_E(g)-X_E(f))P_1|| < epsilon,
    ||X_E(f)P_1|| <= C p_N(g) + epsilon.

The same f works at all E. Crucially the latter bound is independent of eta for fixed g and epsilon. The seminorms of f itself can be large. For the vacuum adjoint limit they are fixed: at a fixed rescaled cutoff K, the vacuum component of X_E(f)^* is controlled by E^(-5) ||P_{KE}D_I Omega|| times the L1 test norm, while the omitted dyadic bands are controlled by the one-sided polynomial envelope and arbitrarily rapid Schwartz tails. Let E tend to zero and then let K tend to infinity. This proves ||X_E(f)^* Omega|| -> 0 from (V). The argument also works along one sequence E_j with the stated vacuum assumption for every fixed K.

Here is a direct version of the polar cut that avoids the unproved uniform truncation limit in the submitted text. Write X for the closed rescaled field smeared against f. It is densely defined and closable by the existence of the formal adjoint on word vectors, also for nonreal f. On the low band its graph closure has the bound just established. For lambda > 0 set

    L = 1_(sqrt(lambda),infinity)(|X^*|).

Although (S) is only stated for bounded intervals, it gives the same bound for L by monotone limit of the upper endpoints at each fixed E. More precisely, for the centered compressions weak lower semicontinuity of the norm gives the bound by the interval supremum at that E. Also

    omega(L) <= lambda^(-1) ||X^* Omega||^2,
    ||P_1 L||^2 = ||P_1 L P_1|| <= sigma(eta) + o(1),
    ||(1-L)X P_1|| <= sqrt(lambda).

The first estimate is the scalar spectral Markov inequality and the last uses the polar decomposition on Dom X. In the middle estimate P_1 denotes the band in rescaled units, P_E of the original energy. We have used (S) and the vanishing vacuum term. There is no inverse norm of a local density. Splitting the output of X into L and 1-L and using the uniform one-sided bound gives

    limsup ||P_1 X_E P_1||
      <= epsilon + (C p_N(g)+epsilon) sqrt(sigma(eta)) + sqrt(lambda).

Here the point compression equals P_1 X_E(g) P_1. Take lambda small, eta small with epsilon fixed, then epsilon small. Since the same proof works along the specified subsequence, the norm is o(1) there. Taking a maximum over finitely many tensor components proves Proposition 2. Condition (S) could equivalently be applied to bounded polar cuts with upper truncation depending on E and the chosen nearly maximizing vector; no uniform rate in the upper truncation is needed.

### Independent truncation and small-region controls

The missing truncation step cannot be justified from the one-sided norm bound alone. In two dimensions let X_n=n |b><b| and let P_n project onto v_n=sqrt(1-n^(-2))a+n^(-1)b for orthogonal unit vectors a,b. Then ||X_n P_n||=1 but cutting X_n to |X_n|<=Lambda at any fixed Lambda gives zero for n>Lambda, with one-sided error exactly one. This does not contradict the proposition: the interval supremum in (S) permits the argument above without such a fixed truncation.

There is a separate abstract control showing why the uniformity (S) is not a consequence of polynomial energy bounds and a small vacuum norm alone. Let H on the Hilbert space with basis Omega,a_j,b_j have energies 0,e_j,2e_j respectively, e_j=2^(-j), and trivial spatial translations. Let

    D = sum_j e_j^5 (|a_j><b_j|+|b_j><a_j|).

It is bounded and Hermitian and is a derivative i[H,Y] of a bounded Hermitian imaginary off-diagonal Y with coefficients of magnitude e_j^4. It has zero vacuum action and B(E)<=E^5, with B(2e_j)/(2e_j)^5=1/32 for every j. It obeys (P1) and a smooth soft cutoff estimate (N2) with, for example, alpha=4: the retained off-diagonal transfer has size e_j=O(tau), whence its norm is O(tau^5)<=O(E tau^4). On an energy sequence E_j=2e_j, choose a real test supported in an arbitrarily small spacetime ball whose Fourier transform at the rescaled timelike transfer 1/2 is nonzero. The rescaled smeared field |X_{E_j}(f)^*| has a strictly positive constant singular value on the j-th pair; a bounded interval containing that value and excluding zero gives a projection whose centered compression has norm one. Thus (S) fails at every small eta. The example has positive energy but no Lorentz-covariant local-field or genuine stress-charge structure. It isolates the role of (S), without giving a counterexample to the proposition or a claim about pure Yang--Mills.

A gap in a unique-vacuum phase implies (S) immediately at sufficiently small E, since P_E is then the vacuum projection. Conversely the vacuum criterion is sufficient for a gap only with (P1), (N2), (S), and the source Ward/local-field laws. Supersymmetry supplies a much stronger uniform local bound in Xu (D.4); this review makes no such inference for the pure theory.

## 4. Proposition 3: differentiation of the mixture and subsequence quantifiers

The source gives continuity and the barycenter equality for each separated correlation of fixed tags, and the same tags represent the stress of each character after its Wick factors. It is prudent to define the unselected C_D(t) as the correctly reflected derivative of the unselected separated Euclidean stress correlation. This avoids assuming an unselected pure phase Hilbert space.

At fixed t0>0 the phase two-point stress matrix has a positive tempered spectral measure with mass in the closed forward cone. For a Hermitian component T_I its separated diagonal return is C_(T,I)(t)=integral exp(-t omega) dmu_(T,I). The off-diagonal matrix measure is bounded by the geometric mean of the diagonal measures in each test, or by their sum after using Cauchy--Schwarz. On a neighborhood of a strictly positive imaginary time t0, every derivative of order at most two in time or space of the stress two-point function introduces at most C(1+omega)^2 by the spectrum condition. After reducing the time neighborhood, this factor times the heat exponential is bounded by C_t0 exp(-t0 omega/4). Therefore the absolute derivatives there are bounded by C_t0 sum_I C_(T,I)(t0/4). This uses only the usual positive spectral two-point representation of the phase, and the stress Wick factors are fixed constants. The right hand side is integrable over the probability phase measure by the separated barycenter law. It dominates the difference quotients as well. Measurability of the derivatives follows from that of stress values by countable difference limits. Dominated convergence thus differentiates the mixture at separated points, including spatial derivatives in the curl. Each phase's projected curl return is indeed nonnegative, because it is the reflected return of a Hermitian Minkowski derivative, with its time-index reflection signs. No phase mean is subtracted, since translations make every derivative vacuum mean zero.

Write C_i(t) for these returns and V_i(E) for the mass of the corresponding positive energy measure on [0,E], equivalently the sum of squared point-field vacuum band norms when those forms are defined. Positivity gives V_i(E)<=e C_i(1/E). For fixed K>0 and E>0 integrate to obtain

    integral V_i(KE) E^(-10) dmu(i)
      <= e E^(-10) C_D(1/(KE)) -> 0

by the hypothesis t^10 C_D(t)->0. Measurability of V_i can be obtained by recovering the finite measure exp(-omega) dnu_i(omega) from its Laplace moments C_i(n+1), n=0,1,..., using polynomial approximation in exp(-omega) on [0,1]; interval masses follow by monotone approximation. This can also be expressed as the usual measurable family of positive spectral measures.

Choose a strictly decreasing E_j tending to zero for which the integrals above are at most 2^(-j) simultaneously for K=1,...,j. For each fixed integer K the sum over j>=K of those nonnegative random variables has finite integral, hence is finite almost surely. Intersect these probability-one sets over all integer K. Along the single common subsequence, V_i(KE_j)/E_j^10 -> 0 on the resulting full-measure set, first at integer K and then for all finite K>0 by monotonicity of V_i. Proposition 3 follows. This is not a full E->0 statement or a uniform rate over the phase measure. A phase-dependent (P1), (N2) and (S) on that full-measure set would give each such phase a positive threshold by Propositions 1 and 2. No common threshold or property of the previously fixed selected character follows from the average alone. If one needs an unselected spectral exclusion, uniformity over phases or another argument would be necessary.

## Remaining target

No (P1), (N2), strict vacuum rate, or small-region (S) has been established for the issued pure Yang--Mills theory. The phase-average version is useful only when one derives the strict vacuum rate on the actual unselected correlations and the required uniformity conditions on an adequate collection of phases. The finite tensor calculations currently do not provide these bounds.
