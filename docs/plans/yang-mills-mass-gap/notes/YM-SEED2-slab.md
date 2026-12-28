# YM-SEED2. One-box Wilson tests with an ordinary mean boundary error

## Result

The physical seed can be approached using the ordinary law of **one** Wilson torus. Here are two sufficient tests. The cell side s may grow with the cutoff.

* On a grid of \(4\times 8^3\) cells, eight deterministic types of partial boundary suffice. One version asks for mean total variation at most \(1/40000\) for each type. There are also relative entropy, bounded Hellinger and mixed versions.
* On a grid of \(64\times128^3\) cells, use the GLUE8s good-boundary influence \(1/1088\) for all partial boundaries. It suffices that the **single-cell** probability of a bad environment be at most \(2^{-31}\). No joint rarity assumption or conditional rarity assumption is needed in this test.

Each gives \(K_t<1/18\) with \(t=4s\) or \(64s\), respectively. These are fixed aspect ratios on the full gauge field. Both conclusions use the thermal trace, including all electric sectors. The estimates control errors for a fixed number of physical cells. They do not give uniform decay to arbitrary distances at a fixed cell size by the same exploration.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the earlier results cited below. No measurement or new formal verification. The two physical premises in the result are open.

## Evidence and attribution

R13 supplies the opposite-slice information bound, the prefix observation and its parity warning. R52 and R135 cover product trials, R181 uses triangular discrimination. GLUE8s §6 supplies the partial pins and adaptive radius-two exploration, and GLUE8L gives a checked rare-environment covariance theorem with joint rarity. Here we target the finite full trace through a product approximation in affinity. The fixed-size estimate can retain an additive probability floor. For the return use R134, R134L and SEED1.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 76a75868f:"$N/YM-R13-boundary-information.md" | head -34
git show 76a75868f:"$N/YM-R135-unweighted-entropy.md" | sed -n '99,139p'
git show 76a75868f:"$N/YM-R181-binary-test.md" | head -63
git show 76a75868f:"$N/YM-GLUE8s-static-domination-suffices.md" | sed -n '136,161p'
git show 76a75868f:"$N/YM-GLUE8L-rare-boundary-values-lean.md" | head -55
git show 8b687c87c:"$N/YM-SEED1-physical-entropy.md" | sed -n '95,121p'
~~~

### 1. The finite interface

Use the positive periodic pure SU(2) Wilson field with time t even and space \((2t)^3\), the actual nonnegative isotropic coupling and probability Haar. Divide every axis into intervals of s lattice units. Use circular maximum distance on the cell indices. A cell contains all outgoing positive links anchored there. A plaquette reads cells at pairwise distances at most one. Define A and B as the full cell layers beginning at time zero and \(t/2\). Each contains its corresponding complete spatial slice X or Y.

Let p be the true joint law of A and B. For any product law q across that split, denote affinity by \(F(p,q)=\int\sqrt{dp\,dq}\) and use \({\rm TV}=\tfrac12\int|dp-dq|\). Then
\[
 1-e^{-K_t/4}\le 1-F(p,q)\le {\rm TV}(p,q),\qquad
 K_t\le 2D_{\rm KL}(p\Vert q).                                      \tag{1}
\]
Indeed projection to X,Y raises affinity by Cauchy–Schwarz. The projected true density relative to product slice Haar is \(T^{t/2}(x,y)^2/Z_t\), squaring the nonnegative kernel pointwise. Pair its square root with the two unit square roots of the projected trial marginals. The result is at most \(\|T\|^{t/2}/\sqrt{Z_t}\), whose fourth power is at most \(Z_{2t}/Z_t^2=e^{-K_t}\). Both traces use the same spatial slice. Use positive densities for the trials below. Jensen gives the entropy conclusion. A sufficient bound is
\[
             1-F(p,q)\le1/73,\qquad
             4\log(73/72)<1/18.                                     \tag{2}
\]
In fact \(\|T\|^t/Z_t\ge F(p,q)^2\), so this also bounds SEED1's full excited weight S by \((73/72)^2-1\).

For a cell Q let \(N_Q\) be its closed radius-one neighborhood and \(D_Q\) its distance-two shell. For \(S\subset N_Q\setminus\{Q\}\) let
\[
 p_{Q,S}(dq\mid\sigma,\xi)
   ={\cal L}(X_Q\mid X_S=\sigma,X_{D_Q}=\xi).
\]
Here \(X_J\) denotes the cell variables of J when J is a cell set. Equivalently integrate \(N_Q\setminus S\) with the given pins, retaining the marginal at Q. In this integration include every plaquette touching an integrated variable and divide by the integral of the same weights. All other plaquettes cancel. Thus the formula is unchanged upon additionally conditioning on any variables outside \(N_Q\cup D_Q\). The **distribution of the pins** in a mean estimate still comes from the original torus.

### 2. The deterministic test

Take \(t=4s\). Order the 512 cells of B by their three spatial parity bits in lexicographic order, then arbitrarily within a color. No distinct cells in a color are neighbors. For the j-th cell Q, write \(H_j\) for the earlier B cells and \(S_j=H_j\cap N_Q\). There are just eight translated masks \(S_j-Q\), each occurring 64 times. A lies outside \(N_Q\). This holds also for the short circular time grid where the two opposite displacements of size two coincide. Take a positive probability kernel \(r_j(\cdot\mid X_{S_j})\) for each cell. The trial
\[
 q=p_A\prod_j r_j(dX_Q\mid X_{S_j})
\]
is normalized by reverse integration and independent across the A,B split. It may have strong dependencies inside B.

For one of the divergences below let \(c_j(d)\) be the true mean of
\(d(p_{Q,S_j}(\cdot\mid X_{S_j},X_{D_Q}),r_j(\cdot\mid X_{S_j}))\).
With \(h(P,R)=1-F(P,R)\), one has
\[
 \begin{split}
 {\rm TV}(p,q)&\le\sum_j c_j({\rm TV}),\\
 D_{\rm KL}(p\Vert q)&\le\sum_j c_j(D_{\rm KL}),\\
 h(p,q)&\le 4\sum_j c_j(h).
 \end{split}                                                        \tag{3}
\]
In particular any one of the following per-type bounds suffices, using translated predictors within each type or the average over that type.

| Local mean | Sufficient upper bound |
|---|---:|
| TV | \(1/40000\) |
| KL in nats | \(1/20000\) |
| \(1-F\) | \(1/150000\) |

For TV and h multiply by 512 and by the corresponding factor in (3), obtaining at most \(1/73\). For KL use \(2\cdot512/20000<1/18\). The choice \(r_j={\cal L}(X_Q\mid X_{S_j})\) makes the local KL exactly \(I(X_Q;X_{D_Q}\mid X_{S_j})\). Another option for h is to normalize the square of the conditional mean of the positive square-root density given \(X_{S_j}\). It maximizes mean affinity by Cauchy–Schwarz at each such pin. The squared norm before this normalization equals the expected pairwise affinity of the two kernels for independent shell draws given the **same** \(X_{S_j}\).

To prove (3), the actual prefix law \(p_j={\cal L}(X_Q\mid A,X_{H_j})\) is a mixture of \(p_{Q,S_j}\) by the separator property. The mixing law uses the full revealed history including A. Convexity in the first argument and the tower property bound the mean prefix divergence by \(c_j\). For TV telescope the trial against the true law, with true prefixes and trial suffixes. For KL use the chain rule. Both arguments charge the true history only.

For the last line, on a true prefix let z be the trial-to-true prefix density ratio and \(x=dr_j/dp_j\) the next increment. Given the prefix, \(E_p x=1\). For \(g(z)=(z-1)^2/(1+z)\),
\[
 g(zx)-g(z)-g'(z)z(x-1)
 =\frac{4z^2(x-1)^2}{(1+z)^2(1+zx)}
 \le\frac{4z}{1+z}(1-\sqrt x)^2.
\]
Use \((1+\sqrt x)^2\le(1+zx)(1+1/z)\). Take true conditional expectations and telescope from \(z=1\). Since \(g(z)\ge(1-\sqrt z)^2\) and \(E_p(1-\sqrt{dq/dp})^2=2h(p,q)\), the claim follows. This avoids changing the weight of exceptional histories to a product of affinities. The same calculation with \(4z/(1+z)\le4\) also allows a different estimate of \(c_j(h)\) per mask, using \(h\le\min({\rm TV},D_{\rm KL}/2,1)\) pointwise.

In particular a good-pin TV diameter \(\delta\) at common \(\sigma\) and mean bad probability z per mask give \(c_j({\rm TV})\le\delta+2z\) with the true conditional predictor. Compare two shell draws given \(\sigma\) and union bound the two bad events. No bound for every possible earlier history follows from this mean. The next approach allows a larger good diameter.

### 3. A finite exploration with a floor

Take a time grid of \(4r\) cells and spatial grid of \((8r)^3\) cells, with \(r\ge2\) (the predictor kernels of §2 are no longer used). For each Q and every partial mask S from §1, suppose good pins with the same \(\sigma\) give TV diameter at most \(\delta\). Define \(E_Q\) on a **single full field** as the event that some mask has bad pins there. Assume only \(\Pr(E_Q)\le z\) under the true law. The union over masks matters since their selection will be adaptive. For \(\delta\le1/1088\),
\[
 {\rm TV}(p,p_A\otimes p_B)\le
 (8r)^3\left[8(4/9)^{2r}+12z\right].                               \tag{4}
\]
Choose \(r=16,\ z\le2^{-31}\). Since \((4/9)^4<1/25\) and \(25^8>2^{37}\), the right side is at most \(1/8192+3/256<1/73\).

**Construction.** Draw the A cells independently in two copies from their correct marginal and mark all of A as infected. Until the following rule stops, use a fixed order to choose the first unrevealed Q at distance exactly two from the current infected set I. Reveal Q in both copies by a maximal coupling of their correct conditional laws given their own revealed values. If different, add Q to I. The revealed set is the same in both copies, and differences among revealed values are confined to I. Each cell is tried at most once. All kernels can be chosen measurably by the common-density minimum and residual product construction, using positivity and compact configuration spaces.

In each branch of this procedure the final field in either copy has the correct marginal given **its own** current pins, even conditional on the joint history up to that point. Indeed this holds at terminal completion by construction, and inductively by integrating the correct single-copy conditional distribution of the next cell, for every fixed joint history. Thus the first A paired with the second B has product law. In particular the posterior of a full-field event when averaged at a trial can be priced under the true law. This assertion does not condition on the subsequent success of that trial.

At termination all remaining cells are either within distance one of I or at distance at least three. No factor meets both sets. The far conditional law is the same in the two copies since no far variable interacts with I. Draw that part identically, and finish the near parts from the proper conditional laws. Therefore any mismatch on B requires I within distance one of B.

**Local recursion.** Let \(p_Q\) be the probability that Q ever belongs to I. For \(Q\notin A\),
\[
           p_Q\le \delta\sum_{J:\ d(J,Q)=2}p_J + 2z.                \tag{5}
\]
At a trial of Q all previously revealed neighbors agree, giving the common pin \(\sigma\). As in §2, mix the local kernel over each conditional shell. Coupling these two mixing laws even independently gives TV at most \(\delta\) plus the two conditional bad probabilities. The trial itself requires some J at distance two to have been infected already. For each copy the sum over possible trial times of the expected indicator of a trial there times the posterior of \(E_Q\) is
\(\Pr(Q\text{ tried and }E_Q)\le z\)
by the marginal property and disjointness of those trial times. This proves (5). It requires no conditional bound by z at a chosen history.

**Propagation.** Put \(x=4/9\) and, for time coordinate \(0\le j<4r\), let \(u_j=x^j+x^{4r-j}+4z\). On A this dominates 1. The shell in (5) contains 98 cells at equal time, 98 at each displacement \(\pm1\), and 125 at each displacement \(\pm2\). Its row sum before multiplication by \(\delta\) is 544. The exponential multiplier is
\[
        98+98(x+x^{-1})+125(x^2+x^{-2})<1088.
\]
For a stencil crossing zero, the periodically folded exponential sum is no larger than the same formula continued beyond the interval. Hence \(u_j\) is a supersolution of (5), since \(544\delta\le1/2\). A positive maximum of \(p_Q-u_j\) away from A would be at most half itself. Sum the bound over the three time layers at distance at most one from B. The coefficient of \(x^{2r}\) is \(2(1+x+x^{-1})<8\). This gives (4) by the coupling inequality.

The same upper bound holds with an additive influence error. It is enough that for any two shells at common \(\sigma\) the TV distance is bounded by \(\delta+b_{Q,S}(\sigma,\xi)+b_{Q,S}(\sigma,\xi')\), where the errors are nonnegative and the true expectation of their maximum over S is at most z at each Q. The proof replaces the event indicator by that maximum. This permits a graded error without a declared exceptional set.

### 4. Two controls and the physical scope

For a finite strong-coupling check take \(s=64,\ \beta\le1/36\) in §2. A conditional link heat bath is a Haar tilt in quaternion coordinates. Vary one incident staple contribution between its two unit vectors along the straight chord. The derivative of the law has TV norm at most half the standard deviation of the log-weight derivative, at most \(\beta\) since the chord has length at most two. Each free link has at most 18 other incidences, so the row sum is at most \(1/2\), also with arbitrary common pinned holes.

For completeness start two conditional systems with the different shell pins in their respective stationary laws. Repeatedly pick the same uniformly random free link and couple the two redraws maximally. The laws of the individual systems remain stationary. If there are n free links, at an update the mismatch probability at a link is bounded by the sum of incident mismatch probabilities times \(\beta\), counting changed pins at one. Average the random-scan recursion over H steps. The averaged mismatch vector satisfies the corresponding simultaneous inequality with additive error at most \(n/H\) per link by telescoping. Pass to a converging subsequence of these finite vectors. The averaged couplings bound TV of a cell by the sum of its averaged link mismatches. Starting in Q, any incidence path to a changed outer anchor has at least s steps. Iterating the limiting inequality s times from a unit upper bound gives at most \(2^{-s}\) per link. Thus the cell diameter is at most \(4s^4 2^{-s}=2^{-38}\) for all the masks. The conditional predictor in §2 passes. This control gives no comparable estimate at running weak coupling.

For the Gaussian Maxwell fluctuation control of SEED1 §6, with zero modes removed, already one oscillator gives \(K_t>1/16\). On any description with that same opposite-slice transfer and thermal normalization, (1) forbids the required product approximation. A nonlocal choice of gauge or removal of modes can change the local factorization. This check does not assume the reduced Gaussian variables have Wilson cell conditionals.

Now take \(s=\ell M\) with one fixed positive integer physical length \(\ell\) and the actual mesh denominator M. Require the applicable test frequently on the original ordered family, using the ordinary auxiliary torus and the very same bare coupling at that regulator. A sufficient nested premise is frequency in the returned outer volumes followed by eventual success at the inner cutoffs for each such volume. The short length is \(L=4\ell\) or \(64\ell\), chosen before these returns. For sufficiently large M the R134 growth estimate applies with \(d=1/18\), giving the conditional selected band for \(u<\log(18/17)/L\) under R134's reconstruction, matching and eventual native even-side assumptions. SEED1 §4 gives the alternate R57 interface at the larger fixed multiplier when the corresponding dyadic hypotheses hold.

This is why the single-cell error in (4) is useful here even though it cannot prove the arbitrary-distance GLUE8s conclusion directly. At fixed s, taking \(r\to\infty\) leaves a growing spatial prefactor on the floor. We use the estimate only at one fixed r. The subsequent length amplification comes entirely from positive thermal traces and exchange of axes. The slow-column example in GLUE8s does not justify dropping joint rarity from that theorem.

## Not done / not checked

**GAP:** No proof that the true local mean costs (3) or the diameter and mean error premises (5) are small at a fixed physical scale along the selected SU(2) trajectory. The local normalized kernels alone do not prescribe the distribution of their pins. A few projected loop tests cannot upper bound the full distances without a residual estimate.

## Resume here

For §2 work on the eight actual partial masks, keeping the common near pins fixed. In particular try to bound the conditional pairwise affinity loss using a local resampling inequality or an explicit tensor projection with a one-sided omitted-weight estimate. Conditional draws of the shells must include the exterior reweighting of the original torus.
