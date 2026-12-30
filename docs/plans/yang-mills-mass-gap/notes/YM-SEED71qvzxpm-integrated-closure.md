# YM-SEED71qvzxpm. Conditional particle ratios after integrating a full Wilson slab

## Result

Use the ordinary SU(2) transfer T, \(V=(2m)^3,\ \log m\asymp t\to\infty\), \(t=\beta\), and \(H=\operatorname{Tr}T^{2m}/(\operatorname{Tr}T^m)^2\). Let
\[
      1\le b\le t^{1/2000},\qquad l=m-b,\qquad J=V/b^{33/10}.
\]
Run two **independent** open-cylinder particle systems of length l, with arbitrary dependence within each final population, as specified in §1. Given their final fields evaluate every closing kernel \(T^b\) exactly and use **all pairs** of particles for the two ways to close the rings. Under PK's conditional algorithm with two independent short trajectories retained, the resulting ratio R is unbiased for H. Yet for some positive \(c_0,c_1,c_2\), if either population has size at most \(e^{c_0 J}\), then
\[
             E_{\rm short}\min(1,R/H)
                 \le C e^{-c_1 J}+C e^{-c_2 V t^{-1/250}}.         \tag{1}
\]
In particular at fixed b one needs log population at least of order V even with exact closure, for this test to have a positive chance of fixed relative accuracy. For fixed b this order is sufficient using PE on the open cylinders, granting the exact kernel evaluations. The bound applies even if the other independent cylinder integral is supplied exactly. The first population need not be a list of independent open samples or have distinct trajectories.

The proof uses the one-slice estimate PL and the curvature comparison PG. There are **no** unweighted terminal temporal links to test, and the proof never approximates the conditional continuation kernel. It does not cover a jointly resampled pair of populations with shared ancestor indices, or general estimators of H. It gives a sampling-cost conclusion and no smallness result for the physical excited-state count.

**Conjectured** paper argument. **Source-claims** PL (6), (9), PG (2), PK (2), PI §6 and PE. The PI proposed using the typical size of one retained path weight to pass from a product guide to a dependent population. Here the upper cap is charged under the joined experiment, and the regularity conditions concern only individual ordinary paths.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 2fe621a66 "$N" | grep -E 'SEED71qvzx(p[eghikl]|os)-'
~~~

## 1. A general positive observation model

Let \(M(x)=e^{-t S(x)/2}\) be the spatial magnetic half weight of PL. Use the probability P of one open cylinder with both endpoint magnetic factors included in full. Before normalizing, the marginal on the spatial slices along the path is
\[
            M(x_0)\prod_{i=0}^{l-1}T(x_i,x_{i+1})M(x_l).
\]
Internal temporal links may be included with the corresponding conditional laws. Denote its normalizer by W, its first and last spatial arrays by \(x,y\), and the entire trajectory by X. Write \(\bar x,\bar y,\bar X\) for the second cylinder. Define the positive factors
\[
 \begin{split}
   a(X)&=T^b(y,x)/(M(x)M(y)),\\
   w_0(X,\bar X)&=a(X)a(\bar X),\\
   w_1(X,\bar X)&=T^b(y,\bar x)T^b(\bar y,x)/
                           (M(x)M(y)M(\bar x)M(\bar y)).
 \end{split}
\]
The factors divide out exactly the extra magnetic halves in the open laws. Thus \(\int w_i\,dP\,dP=Z_i/W^2\), \(Z_0=(\operatorname{Tr}T^m)^2,\ Z_1=\operatorname{Tr}T^{2m}\).

Take one random positive-weight population with law \(\mathcal L\), output \(D>0\) and records \(X_1,\ldots,X_S\). We require only
\[
             E_{\mathcal L} D\, S^{-1}\sum_j f(X_j)=W E_P f        \tag{2}
\]
for every bounded measurable f. Use ordinary independent copies of such systems for the two cylinders, allowing different proposals and sizes. Their estimates are
\(\widehat Z_i=D\bar D\,\operatorname{avg}_{j,k}w_i(X_j,\bar X_k)\).
Both are positive and unbiased for \(Z_i\). If an exact cylinder integral is given, replace its random measure by \(W P\). Let \(\mathcal L_i\) be the joint law of the outputs multiplied by \(\widehat Z_i/Z_i\). The ratio \(R=\widehat Z_1/\widehat Z_0\) satisfies
\[
            E_{\mathcal L_0}R=H,\qquad
            E_{\mathcal L_0}\min(1,R/H)=
                             \int\min(d\mathcal L_0,d\mathcal L_1).
\]
This is an abstract change of law. For an open multinomial particle scan with a final uniform-weight resampling, (2) holds by PE §1. Under \(\mathcal L_0\) the two systems can be generated independently by retaining the corresponding portions of two ordinary short rings as in PK §1. Indeed the terminal correction for orientation zero factors into a function of each path. The retained paths before applying the common data-generation mechanism have laws P tilted by a. No joined system is needed for estimating R in this experiment.

## 2. The one-cylinder laws

It suffices to distinguish the two marginals of the first system. For this purpose there is one simple representation using marks that are subsequently erased. Bias \(\mathcal L\) by \(D/W\) and choose a uniform index j. Call this joint law \(\mathcal L_*\). The selected path has exactly law P. Weight this law by either \(dP_0/dP\) or \(dP_1/dP\) evaluated at the selected path, where \(P_i\) here denotes the law of the first cylinder under closure i. Erasing j gives the desired population marginal of \(\mathcal L_i\). This follows by integrating the second independent random measure by (2), and then summing over j. The path densities are
\[
       \frac{dP_0}{dP}=\frac{W}{Z_m^{\rm ring}}
                      \frac{T^b(y,x)}{M(x)M(y)},\qquad
       \frac{dP_1}{dP}=\frac{W}{Z_{2m}^{\rm ring}}
                      \frac{T^{m+b}(y,x)}{M(x)M(y)},                \tag{3}
\]
where \(Z_j^{\rm ring}=\operatorname{Tr}T^j\). In the joined case the complementary arc has length \(2m-l=m+b\).

Put \(k=m+b\) and define
\[
   g(X)=\frac{\sqrt{\rho_k(x)\rho_k(y)}}{M(x)M(y)},\qquad
   P_g=g P/(E_P g).
\]
This auxiliary law is for comparison only. Its endpoints are independent conditional on the spatial slice z halfway through the open interval (use time \(\lfloor l/2\rfloor\)). Hence PG (2) at \(\delta=1/10\) applies to the projection of \(P_0\) and \(P_g\) onto \((z,x,y)\). The middle slice misses the small boxes across the b-step gap. There is a measurable event E of that triple with
\[
                         P_0(E^c)+P_g(E)\le C e^{-cJ}.             \tag{4}
\]
Indeed use a likelihood test, since the common mass is bounded by affinity. This does not assert that a prescribed PC count has the same tail under every guide. One may use raw trajectories, or tree coordinates determined separately on each slice. In the latter case one first draws the spatial frames independently when raw coordinates are needed. Gauge-invariant weights and the temporal integrals give the same triple laws after projection.

Positive definiteness gives
\[
         \frac{dP_1}{dP}\le C_t g,\qquad
         C_t=W Z_k^{\rm ring}/Z_{2m}^{\rm ring},\qquad
         C_t E_P g\le M_k^{\rm th}/M_{2m}^{\rm th}.                \tag{5}
\]
Here \(M_j^{\rm th}=Z_j^{\rm ring}/\|T\|^j\) distinguishes the thermal trace from the magnetic half weight. For the last inequality
\(W E_Pg=\langle\sqrt{\rho_k},T^l\sqrt{\rho_k}\rangle\le\|T\|^l\)
and \(k+l=2m\). By PL (6), the log of the last upper bound in (5) is \(O(Vt^{-1/200}\log t)=o(J)\).

Let \(d=t^{-1/500}\) and \(a_t=A_t+B_t\) from PL (9). Under either marked law, separately, both x and y have the one-slice law at period m or \(2m\), respectively. The cross-period conclusion of PL (9) and a union bound imply
\[
                 P_i(|\log g-a_t|>C dV)\le C e^{-c d^2 V}.        \tag{6}
\]
No independence of x and y is needed. Note that \(dV=o(J)\) since \(33/20000<1/500\).

## 3. Distinguishing the unmarked systems

Use the following event on the first population, without looking at its retained index,
\[
       \mathcal E=\{\,\exists j: X_j\in E,\quad
                                     \log g(X_j)\ge a_t-CdV\,\}.
\]
Under the short experiment the marked path proves
\[
                \mathcal L_0(\mathcal E^c)
                           \le C e^{-cJ}+C e^{-c d^2 V}
\]
by (4) and (6). Under the joined experiment discard outcomes with marked \(\log g>a_t+CdV\), which costs at most \(C e^{-c d^2V}\). On the remaining outcomes the density in (3) against \(\mathcal L_*\) is at most \(C_t e^{a_t+CdV}\) by (5). Under \(\mathcal L_*\) a uniform index has law P. Therefore
\[
 \begin{split}
   \mathcal L_*(\mathcal E)
      &\le S\,P(E,\log g\ge a_t-CdV)\\
      &\le S e^{-a_t+CdV}(E_P g) P_g(E),\\
   \mathcal L_1(\mathcal E)
      &\le C e^{-c d^2V}+S e^{2CdV+o(J)}P_g(E).
 \end{split}
\]
This proves (1) by the test on the first population. Exchange cylinders if only the second one is small. In particular the exponential cap on the density is used **only for the joined mark**. There is no assertion of concentration for all records simultaneously, or under the auxiliary tilted law. A different selection probability for the terminal index may invalidate the union bound. A final equal-weight resampling is part of the stated construction.

For fixed b one can strengthen (1) to \(Ce^{-c_b V}\) by using PL (1) and its fixed-tolerance cross-period argument with \(b/(m-h)\) in place of \(1/(m-h)\). Choose that tolerance small enough relative to the exponent in (4). The fixed-b conclusion uses no power accounting from PL §7.

## 4. An upper bound with given integrated kernels

Here are details of sufficiency in population size. They do not bound the cost of an exact evaluation of \(T^b\). In fact the crude upper is uniform in b in the indicated range. Put \(\lambda=\|T\|\) and \(Z_s=\|M\|_2^2\). Then
\[
       \lambda\ge e^{-CV}J(t)^{V-1} Z_s,\qquad
       0<T^b(x,y)/(M(x)M(y))\le e^{CV}\lambda^b/Z_s .             \tag{7}
\]
To see the first estimate use a common spatial tree on all slices and put \(r=2V+1\). The event that every spatial chord is within \(c/\sqrt t\) of the identity in tree gauge has Haar mass at least \(e^{-CV}t^{-3r/2}\). On this set the magnetic half weights are at least \(e^{-CV}\). For any two such fields, require all V temporal links near the identity to the same accuracy. Every electric factor then has bounded log cost. The Rayleigh quotient on the indicator of the spatial event is at least \(e^{-CV}t^{-3(r+V)/2}\). One may choose any deterministic tree for this argument because the transfer kernel is separately gauge invariant. Also \(Z_s\le J(t)^{r-O(m^2)}\). On the unwrapped spatial cube take the tree of lowest-coordinate predecessors. Each nontree positive edge from x in direction i, with \(x+e_i\) inside the cube, has an earlier nonzero coordinate \(j<i\) at x. Use the square shifted back along the lowest such j. Its two j-edges are tree edges and the parallel i-edge has smaller starting-coordinate sum. Integrating in reverse order gives one J per pivot. Drop all other faces and wrap edges for the upper bound. Since \(\log t=o(m)\), this pays the first estimate of (7).

For the second estimate at \(b=1\), keep only the temporal tree factors, giving \(T(x,y)\le M(x)M(y)J(t)^{V-1}\). At \(b\ge2\) sandwich \(T^{b-2}\) by two such rows, obtaining the bound \(J(t)^{2(V-1)}Z_s\lambda^{b-2}\) on the ratio. Apply the first estimate. Thus \(W\le Z_s\lambda^l\) and \(Z_i\ge\lambda^{2m}\) imply
\[
                           w_i W^2/Z_i\le e^{CV}                  \tag{8}
\]
for both orientations.

Use PE's spatial-tree open scan on each cylinder with the final unweighted resampling. The single-cylinder open deletion bound in PI (16) applies unchanged with fictitious closing period \(l+1\), since this period is comparable to m, all sides are at least three and the PE counting and R552ch comparison hold at either parity. It bounds the second-moment contribution of each collision set I for the open mass by \(W^2 e^{CV |I|}\), with the empty set contributing \(W^2\). Include the final resampling as an extra group with constant weight. If a group has no variables or weights it can be omitted except for the final resampling.

For the squared cross estimate, apply PE (3) separately to both populations with terminal test \(w_i\otimes w_i\) on the two independent pairs. When neither population has a collision, its contribution before the Bernoulli mixing probability is exactly \(Z_i^2\). Otherwise use (8) twice and then the open deletion bounds. If both populations have S records, for \(n\le C mV\) groups on each cylinder this gives
\[
 \frac{\operatorname{Var}(\widehat Z_i)}{Z_i^2}
    \le e^{C'V}\left[(1+e^{CV}/S)^{2n}-1\right].
\]
Indeed a specified nonempty pair of collision sets with a total of j hits has probability at most \(S^{-j}\), and all the weights including the terminal tests are positive. Consequently \(\log S=O(V)\) with a large enough constant gives vanishing relative variance for both unconditioned partition estimates. The change of measure as in PK (7) gives \(E_{\mathcal L_0}|R/H-1|\to0\). With one exact cylinder use its normalized integral in (8) and just one expansion. This proves the sufficiency assertion in the stated units.

The lower and upper concern the specified conditional estimate. The proof of (1) works for general random positive measures satisfying (2) because the second cylinder can be integrated out of the first system's likelihood. If a single genealogy is used for the two cylinders, it can carry information about the two short crossed joins simultaneously. The single-cylinder density (3) on a marked output history has not been justified for such a system. Neither bound gives a value for the physical H.
