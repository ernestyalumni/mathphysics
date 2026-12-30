# YM-SEED71qvzxph. Cancellation in a common particle estimate of the Wilson contrast

## Result

Use the ordinary SU(2) Wilson rings of PE at \(t\to\infty\), \(\log m\asymp t\), \(V=(2m)^3\), \(H=Z_{2m}/Z_m^2\). Consider testing the sign of
\[
                   Z_{2m}-\theta Z_m^2,\qquad \theta=17/18.
\]
The exact same particle genealogy can estimate both terms. Even the variance of the **difference**, divided by \(Z_m^4\), is exponentially large for the common scan in §2 at \(S\le e^{cV}\) particles. This includes the true centering \(\theta=H\), after dividing the difference by the additional factor H, and also without this extra normalization if one uses the pressure input in §4. For the Haar scan in §4 this covers every S in that range. For arbitrary lookahead proposals without an adequate change to the resampling distribution the result in §3 assumes \(S\ge n\), the number of stages.

The bounds concern an unbiased signed integral, including its variance at true centering. They do **not** directly bound the error probability for a quotient of two random estimates. Large second moments can come from rare particle systems. The last-coincidence identity (1) explains what must be controlled for this particular linear test to benefit from cancellation.

**Conjectured** paper derivation. Uses **Source-claims** PC and PG for the curvature and rank estimates, OS (1) for tree-face prices and optionally OL (1) for the matched pressure density. PF and PG considered a nonnegative terminal integrand. The PI independently checked the signed projection and suggested the signed control test.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 40463f78b "$N" | grep -E 'SEED71qvzx(ol|os|pa|pc|pe|pf|pg)-'
~~~

## 1. The signed term at the last coincidence

Use the multinomial procedure of PE (3). Write \(M_i\) for the probability proposal of group i given its prefix, \(G_i>0\) for the incremental weight, and \(\gamma\) for the final measure \(\prod_i M_i G_i\), finite and nonzero. The proposals and weights may be arbitrary fixed functions of the prefix and appended variables, with no further dependence on the empirical population. Assume the normalizations below are finite and the squared estimates integrable. For a signed terminal function f let \(\nu_i\) be the **unnormalized signed** i-prefix marginal of \(f\gamma\). It includes all future weights. Let \(\widehat\gamma(f)\) denote the unnormalized particle estimate. For nonempty \(I\subset\{1,\ldots,n\}\) put \(i=\max I\). Then
\[
  \operatorname{Var}\widehat\gamma(f)=
    \sum_{I\ne\varnothing} S^{-|I|}(1-1/S)^{n-|I|}
       \left[\,\int\left(\frac{d\nu_i}{dQ_{I,i}}\right)^2dQ_{I,i}
                          -\gamma(f)^2\,\right].                 \tag{1}
\]
The probability \(Q_{I,i}\) is generated on the prefix through i only. Draw each block strictly between successive indices of I, including the initial block, from its own normalized product of proposals and incremental weights given the current prefix. At each index in I use just \(M_j\), with no weight. This is the analogue of PF (2) stopped at the last hit. Each bracket is nonnegative by Cauchy.

To check (1), apply PE (3) with terminal observable \(f\otimes f\). At every coincidence replace the entire second prefix by the first before evaluating the current two weights. Integrating out the intervening second blocks gives their respective normalizers. At every hit the current weight is repeated, including at i. Those normalizers and repeats are exactly the density of the first weighted prefix through i relative to \(Q_{I,i}\). After i the two paths start from the same prefix and have independent continuations. Their remaining integral is the square of the signed conditional continuation with its future weights. Combining these terms gives the displayed second moment for that I. The empty set contributes \(\gamma(f)^2\), giving (1) by subtracting the squared mean. In particular it is essential to project **before** squaring. It would be incorrect to give every earlier coincidence the final signed density.

## 2. The common two-cylinder estimator

Use the raw labels of PA, fixing the spatial tree of PE on every slice. On the common cylinder array let \(h_0,h_1\) denote the two Boltzmann weights for the separate and joined closures. Their integral measures are \(Z_m^2 P_0\) and \(Z_{2m}P_1\). Use any common positive terminal weight and signed test such that
\[
                    \gamma f=(h_1-\theta h_0)\,d\lambda ,
\]
where \(\lambda\) is the common Haar reference. For example choose final weight \(h_1+h_0\) and \(f=(h_1-\theta h_0)/(h_1+h_0)\). A single particle population then gives both estimates by linearity. In the common scan process time levels of the two replicas in parallel with the initial layer first, reserving the last layer for the end.

More explicitly, collect each shared face at its last group, leaving all closing electric factors of both assignments for a terminal evaluation. This includes the wrap-tree factors if desired. The remaining pair of wrap products enters by its positive sum times the signed terminal test. The reference for group i is independent Haar on the two copies of each vertex group in PE. The natural untwisted resampling density at a prefix uses only its collected faces. Alternative proposal densities are divided out at each stage. A twist \(v_i\) changes the current weighted target by \(v_i\) via ratios \(v_i/v_{i-1}\), with \(v_0=v_n=1\). This is a common weighted target throughout, as required in (1). One can also integrate the two closures analytically on a remaining suffix when forming the terminal test.

Just before the last time level choose \(i-1\) to be the end of the first \(m-1\) levels. Let \(U,W\) be the two spatial slices of replica one at levels 0 and \(m-2\). They have lag two across the missing slice in orientation zero. In orientation one their shorter lag is \(m-2\). Choose Z near the middle of both open cylinders, for example both arrays of spatial links at time \(\lfloor m/2\rfloor\). For the chosen pin and slices all PC boxes avoid Z for large t. Write \(p_0,p_1\) for the respective probability densities of \((Z,U,W)\). These are marginals of the actual ordinary rings. PG applies to the first marginal since the second replica in \(P_0\) is independent. PC supplies an event E in the two readings with
\[
                     P_0(E^c)+P_1(E)\le C e^{-cV}.                \tag{2}
\]
We use \(P_j\) also for its indicated projections.

## 3. A single hit and the signed control test

Let q be the marginal on \((Z,U,W)\) of the normalized weighted prefix through \(i-1\). For \(I=\{i\}\) this is also the marginal of \(Q_{I,i}\), **regardless** of the proposal at i. The distinction is important because that proposal may already evaluate a lookahead. The untwisted prefix makes the two ends independent given Z by the open cylinder factorization of PF §3. More generally assume q has conditional density rank or square-root rank at most \(\exp(o(V))\) across the two ends at fixed Z. Then PG gives
\[
                     \operatorname{Aff}(p_0,q)\le e^{-dV}        \tag{3}
\]
for some \(d>0\). Conditional mixtures of that many products are included.

For \(0<\theta\le 1\) with \(H/\theta\le C_*\) fixed, put
\(\psi=(H/\theta)p_1-p_0\). This is the signed marginal relative to \(\theta Z_m^2\). Both \(17/18\) and H satisfy the ratio hypothesis. On \(E'=E\cap\{(H/\theta)p_1\le p_0/2\}\) one has \(P_0(E')\ge1-O(e^{-cV})\) by (2), and \(|\psi|\ge p_0/2\). Consequently
\[
       \int\psi^2/q\ \ge\
              \frac{P_0(E')^3}{4\operatorname{Aff}(p_0,q)^2}.     \tag{4}
\]
Indeed interpolate \(p_0=(p_0^2/q)^{1/3}(\sqrt{p_0 q})^{2/3}\) on the event. Projecting the signed prefix by conditional Cauchy can only decrease its second moment. Thus this lower bound applies to (1) in the stated units, with the squared mean \((H/\theta-1)^2\) subtracted in the bracket. At \(S\ge n\ge2\) the singleton probability is at least \(1/(eS)\). The resulting variance divided by \((\theta Z_m^2)^2\) is at least \(e^{c' V}/S\) for some \(c'>0\) and all large t.

The same conclusion holds if the integrated signed test is modified by a control whose projected signed density in these units is r of conditional ordinary rank \(\exp(o(V))\). Known deterministic constants added back do not affect variance. First replace r by
\(\tilde r=r+(\int(\psi-r))q\), so the projected variance bracket is exactly \(\int(\psi-\tilde r)^2/q\). The added term has ordinary conditional rank \(\exp(o(V))\), even in the square-root rank case by squaring the rank expansion. Hence the new control retains the rank order regardless of the size of its integral. Relabel it r and put \(v=\int |r|\). If \(v>e^{dV}\), the second moment is at least \((v-\|\psi\|_1)^2\). Otherwise PG gives \(\operatorname{Aff}(p_0,|r|/v)\le e^{-dV}\), decreasing d if necessary and skipping the zero control. Hence \(P_0(|r|>p_0/4)\le2\sqrt v e^{-dV}\). Intersect \(E'\) with the complementary event and use (4) with 16 in place of 4. This argument is about controls used with the same particle system. It imposes no constraint on a separately calculated nonlinear estimator.

## 4. Small populations for the Haar scan

Return to the shared untwisted Haar scan without controls, with the terminal observable evaluated on the full array at the last group n. Restrict (1) to sets I containing n. Then the normalized signed density in that bracket is the **full-field** version of \(\psi\). As in §3 let \(E'\) now use full densities in the likelihood comparison, still with the same E in (2). Then \(P_0(E')\ge1-O(e^{-cV})\) and
\[
  \int\psi^2/dQ_{I,n}
       \ \ge\ \tfrac14 P_0(E')^2
            \exp D\big(P_0(\cdot\mid E')\,\|\, Q_{I,n}\big).         \tag{5}
\]
Here the left side denotes the squared density integral relative to \(Q_{I,n}\). Use the pointwise signed lower bound on \(E'\), followed by Jensen for the normalized restriction.

Mark a group on each level when its spatial vertex has a tree neighbor earlier on that level, and use the first replica. There are at least \((V-1)/6\) such groups per level as in PF §2. Exclude the last group and call the resulting set G. At every \(i\in I\cap G\) the conditional proposal in \(Q_{I,n}\) is Haar. The electric tree price \(Y_i\) uses this temporal link and the earlier neighbor even on the final layer. OS (1) gives
\[
        E_{P_0(\cdot|E')}tY_i\le(3\log 2)/P_0(E') .
\]
The entropy chain rule and the conditional test \(-tY_i\) as in PF yield a factor at least \(c_1 t^{3/2}\) per such group on the right of (5). Conditional on inclusion of n, all remaining substitutions are independently present with probability \(1/S\). Sum only these nonnegative brackets to obtain
\[
 \frac{\operatorname{Var}\widehat\gamma(f)}{\theta^2 Z_m^4}
     \ge \frac1S\left\{
        \frac{P_0(E')^2}4
           [1+(c_1t^{3/2}-1)/S]^{|G|}
                 -(H/\theta-1)^2\right\}.                         \tag{6}
\]
For \(1\le S\le C_0 m\), with any fixed \(C_0\), this is at least \(e^{cV}\) eventually, since \(n=mV\), \(t^{3/2}=o(m)\) and \(|G|\ge c n\). For \(S\ge C_0m\) repeat the singleton bound of §3 with probability at least \(e^{-2n/S}/S\), choosing \(C_0\) sufficiently large. This proves the claimed exponential lower bound for all \(S\le e^{c_2 V}\) with a sufficiently small positive \(c_2\). At \(\theta=H\), OL (1) and \(0\le-\log H\le2 z(m)\) imply \(\log(1/H)=o(V)\), so dropping \(\theta^2\) from the denominator still gives exponential growth. The fixed threshold comparison does not require OL.

A simple abstract warning illustrates the remaining distinction. Multiplying two exact positive integrals by the same positive random factor of mean one and huge variance leaves their ratio unchanged. At exact centering that example has zero signed variance, whereas (4)–(6) exclude this mechanism here. But one can also add a rare, large signed perturbation on exceptional samples while leaving most ratios unchanged. Thus a lower bound on this second moment does not prove failure with high probability of the normalized estimate. The next question is whether the physical contrast can instead be sampled by avoiding the common unfinished short join.
