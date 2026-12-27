# YM-GLUE6j. Conditional variance propagation on the original Wilson torus

## Result

A two-row overlap for the conditional law of a **free** source cell gives a local cost \(q\). A true Wilson expectation of products of these costs along paths controls the transfer gap. The paths cannot revisit a cell. A finite-volume sufficient test on a grid with cell counts divisible by three is a conditional 81st moment bound \(\|q\|_{81}\le b<1/79\) as specified in §4. For \(0<b<1/79\) it implies
\[
                   m_{\rm lat}\ge {\log(1/(79b))\over 2s}.         \tag{1}
\]
There is also a weaker direct path hypothesis. Already the uniform version permits log cross ratios through \(2/5\). The two-site obstruction in GLUE6k to the smaller GLUE6h gate does not decide this test.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the transfer identification in GLUE6 §3. Ordinary Wilson, positive finite coupling, paper only. The local estimate at \(11949/5000\) and the running estimate remain open.

## Evidence

I checked the conditional geometry, time return and strong-coupling comparison in GLUE6h at 57f45f1c2. This argument changes the pin sets and the law of source changes.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 57f45f1c2:"$N/YM-GLUE6h-framed-shells.md" | sed -n '29,69p;114,154p'
sed -n '135,165p' "$N/YM-GLUE6-global-transport-clustering.md"
~~~

### 1. A local conditional law with the source weight restored

Use the SU(2) Wilson exponent \(\beta\sum_p w_p\) with \(w_p\) the scalar part of the plaquette quaternion, normalized Haar on positive links grouped by anchor, and the GLUE6h grid of cells. Time width is \(s\ge2\), spatial widths in \([s,2s-1]\), at least five cells per circular dimension. Condition on whole cells \(P\) with their actual random values. In this note **\(C\notin P\)**. Call its links \(X\). Write \(B(C)\) for the cell box of maximum radius one and
\[
 N=B(C)\setminus(P\cup\{C\}),\qquad R=\text{free cells outside }B(C).
\]
Split links of \(N\) into the outermost site layer \(\Sigma\) of the full geometric box, with values \(y\), and remaining links \(I\). Pinned holes are excluded from both. Write \(z\) for the values of \(P\cap B(C)\). Anchor diameter one implies no plaquette joins \(I\) or \(C\) to \(R\), or \(C\) to \(\Sigma\). Let \(K_z(x,y)\) integrate the exponential of terms meeting \(I\) against hidden Haar. Define
\[
 H_z(x)=\beta\sum_{p:\ p\cap C\ne\varnothing,\ p\cap I=\varnothing} w_p,
 \qquad
 p_y(x)=\frac{e^{H_z(x)}K_z(x,y)}
                   {\int e^{H_z(x')}K_z(x',y)\,dx'}.              \tag{2}
\]
Intersections refer to links. After hidden integration the conditional density on \(x,y,R\) is proportional to \(e^{H_z(x)} K_z(x,y) W_P(y,R)\). The normalized law of \(X\) given \(P,\Sigma\) therefore has density (2). The actual marginal on \(y\) can depend on every far pin. All gauges must transport the common data and free links together as in GLUE6h §1. In particular, an \(x\)-only factor discarded in a log cross ratio must be restored here.

### 2. A sharp test uniform over possible separator priors

For each mask and \(z\) set
\[
 \begin{split}
 h(y,y',u)&=\int\frac{p_y(x)p_{y'}(x)}
                           {(1-u)p_y(x)+u p_{y'}(x)}\,dx,\\
 q(z)&=\max_{y,y',\,0\le u\le1}\big[h(y,y',u)^{-1}-1\big].        \tag{3}
 \end{split}
\]
The maximum is finite and measurable by positivity, compactness and continuity. An empty separator gives zero. The cost reads only previously revealed cells in \(B(C)\). For any prior on \(y\), let \(r\) be maximal correlation of \(X,\Sigma\) under that prior and (2), with zero on trivial spaces. Then
\[
                      r^2\le {q\over1+q}.                        \tag{4}
\]

Here is a proof including sharpness for arbitrary priors. On the binary prior of weights \(1-u,u\) with distinct inputs and \(0<u<1\), the centered input space has dimension one. The mean posterior variance of its bit divided by its prior variance is \(h\), by Bayes' rule. Thus \(r^2=1-h\). For any real square-integrable function of \(X\), let \(m_y,v_y\) be its conditional mean and variance. The two norms of conditional expectation on centered spaces coincide by adjunction. Consequently for every pair and every \(0<u<1\),
\[
 u(1-u)(m_y-m_{y'})^2\le q[(1-u)v_y+u v_{y'}].
\]
Dividing and minimizing gives
\(|m_y-m_{y'}|\le\sqrt q(\sqrt{v_y}+\sqrt{v_{y'}})\), including zero variances by a limit. The closed intervals \(m_y\pm\sqrt{qv_y}\) meet pairwise and hence have a common point \(c\) by the real order. All densities are uniformly comparable to Haar at this fixed mesh. The means and variances therefore exist for every \(y\) even if the chosen prior is singular. Under any prior,
\(\operatorname{Var}(m_y)\le E[(m_y-c)^2]\le q E[v_y]\).
Total variance proves (4). Binary priors achieve the supremum, including the trivial zero case by convention. This sharpness does not make the actual Wilson prior an extremizer.

One convenient upper bound, with the log cross ratio \(\Delta_z\) of \(K_z\) at fixed \(z\), is
\[
                       q(z)\le\sinh^2(\Delta_z/4).                \tag{5}
\]
Indeed on each two-input experiment the two conditional expectation operators contract oscillation by \(\tanh(\Delta_z/4)\) in each direction by the likelihood ratio comparison of GLUE6h §2. Both factors in (2) depending only on one argument cancel from that comparison. On the centered binary input their composition acts by \(r^2\), proving (5). The overlap (3) can be much sharper. For binary output with event probabilities \(\eta,\eta^2\) in two rows, the log cross ratio diverges as \(\eta\downarrow0\). Yet the integrand in (3) dominates the lesser density, so \(h\ge1-\eta\) and \(q\le\eta/(1-\eta)\).

### 3. Absorbing a variance and revealing new cells

Take a bounded real test \(f\). Use \(P\) also for the sigma-field of its revealed links. Define the random increment
\[
              A(C,P)=\operatorname{Var}(E[f\mid P,X]\mid P).
\]
When \(f\) is supported on free cells at distance at least two from \(C\), it is a function of \(R\). By the separation in §1,
\[
 g=E[f\mid P,\Sigma]=E[f\mid P,X,N],
 \qquad E[g\mid P,X]=E[f\mid P,X].
\]
In the conditioning on all the neighbors \(N\) denotes all its links. Thus \(A(C,P)\le r^2\operatorname{Var}(g\mid P)\) at the actual prior. Total variance splits the rightmost variance into \(A(C,P)+E[\operatorname{Var}(g\mid P,X)\mid P]\). Absorb the first term using (4).

Order \(N=(Y_1,\ldots,Y_l)\) deterministically by geometry, independently of all values. Put \(P_i=P\cup\{C,Y_1,\ldots,Y_{i-1}\}\). The martingale of predictions of \(f\) revealing these cells after \(C\) ends at \(g\). Conditional orthogonality gives exactly
\[
 \boxed{\quad A(C,P)\le q(z)\sum_{i=1}^l E[A(Y_i,P_i)\mid P].\quad} \tag{6}
\]
In particular the odds in (3) pay for pinning \(C\) before continuing. Using \(r^2\) in place of the odds in (6) without another argument is unjustified.

A path now visits distinct centers, since all old centers remain pinned. Previously revealed siblings also stay pinned. Unrevealed siblings can still act later. Hence the GLUE6h full-box transition matrix does not apply. The first step has at most 80 choices and subsequent steps at most 79 because at least the previous center is excluded. At distance at least \(d\ge2\) from the test, iterate \(n=d-1\) times. Earlier revealed cells remain outside the support. At the end use \(A\le(\operatorname{osc}f)^2/4\). Every cost is measurable before its reveal, and the sigma-fields along a path increase. Taking expectation and applying the tower property gives
\[
 E A(C,P)\le{(\operatorname{osc}f)^2\over4}
               \sum_{\pi:\,|\pi|=n} E_\mu\prod_{j=0}^{n-1} q_j.   \tag{7}
\]
Path length counts transitions and \(q_j\) uses the deterministic mask of that path and the **same** Wilson configuration of law \(\mu\). An empty child list contributes zero. In particular no mixture of two pin assignments is evaluated.

### 4. Sufficient inputs and their locality

The direct hypothesis is a bound \(K_0\lambda^n\), \(0<\lambda<1\), on the path sum in (7), for all starts of the time-band reveal in §5 and required depths, uniform along the time return. Constants preceding the exponential may depend on the fixed spatial torus and cutoff. A sufficient pathwise bound is \(E_\mu\prod q_j\le b^n\) with \(0<b<1/79\), giving \(K_0=80/79,\ \lambda=79b\).

Here is a finite local input implying the latter bound. Choose a coloring separating centers at distances one and two. On grids with cell counts divisible by three the four residues modulo three give \(L=81\) colors. In general greedy coloring gives \(L=625\) since there are at most \(5^4-1\) other centers within two steps. For each allowed mask require
\[
 \sup_\omega\left(E_{\mu}\!\left[q(z)^L\mid
          U_{B(C)^c}=\omega\right]\right)^{1/L}\le b.             \tag{8}
\]
Here all links in \(B(C)\), **including** the links used as \(z\), are sampled under the ordinary conditional Wilson density in the box. This is an auxiliary estimate on a function of the full configuration in (7), after the martingale expectations have been taken. It does not redraw actual path pins during (6). Only a one-site exterior layer is read by the conditional density in (8). Arbitrary masks among the eighty neighbors suffice. More generally one may condition outside a larger radius \(l\ge1\) in cells and separate centers through distance \(2l\), adjusting \(L\) accordingly.

For one color the read boxes are disjoint. Condition outside one box and remove its factor \(q_j^L\) using (8), then repeat. Disjointness makes the other factors measurable under this conditioning even when two boxes interact. Hölder across the colors gives the desired \(b^n\). No independence of the Wilson fields is used. A sufficient two-level estimate is \(q\le Q\) everywhere and conditional probability at most \(\delta\) of \(q>b_0\) in (8), with \(b_0^L+\delta Q^L\le b^L\). This can be demanding.

Marginal first moments alone fail. For example a single Bernoulli tag shared down a path can select \(q=2\) with probability \(1/1000\) and \(q=0\) otherwise. The mean is below \(1/79\) while the product expectation is \(2^n/1000\). These odds are realized for a fair binary symmetric channel with correlation \(\sqrt{2/3}\) or zero, respectively. Indeed for the symmetric pair the overlap in (3) is convex and symmetric in \(u\), minimized at \(1/2\). This is a dependence control, with no assertion that periodic Wilson pins contain such a tag.

### 5. From the band to the spectrum

Reveal the time-zero band of cells in deterministic order. The variance of its conditional predictor is the sum of \(E A(C,P)\) for its \(M_s\) successive cells, each \(P\) containing only the preceding band cells. For a real bounded invariant spatial test translated to slice \(t\ge s\) and period \(p>2(t+s)\) divisible by \(s\), take \(d=\lfloor t/s\rfloor\). The support stays at cell distance at least \(d\) from each start. The initial translate at time zero is measurable in the band. By Cauchy and (7),
\[
 |\operatorname{Cov}_\mu(f_0,f_t)|
 \le {(\operatorname{osc} f)^2\over4}\sqrt{M_s K_0}
                                     \lambda^{(d-1)/2}.           \tag{9}
\]
Use \(K_0\ge1\) for \(d=1\). Take the time period to infinity first, at fixed separation and spatial torus, using multiples of \(3s\) if necessary. The positive Wilson transfer with simple vacuum gives centered spectral moments for a dense class as in GLUE6 §3. Taking \(t\to\infty\) next excludes normalized spectrum above \(\lambda^{1/(2s)}\) off the vacuum. The square root in (9) accounts for the two in (1).

For example \(\Delta_z\le2/5\) gives \(q\le1/99\) by \(\tanh(1/10)\le1/10\). GLUE6h (8) gives \(\Delta_z\le1/32\) when \(\beta\le1/18\) and \(s=32\), valid here since the kernel reads the same local masks even with different revealed sets. Then \(q\le1/16383\) and the elementary Wilson calibration gives \(m_{\rm lat}\ge\log(16383/79)/64\). These are sufficient bounds, with no claim of optimality.

At lattice spacing \(a\) the physical spectral bound is \(\log(1/\lambda)/(2as)\). Fixed slack at bounded physical width suffices on the fitting volumes. The local conditional moment must then survive the cutoff, including rare values and all the indicated exterior conditions. There is no interchange with a fixed physical period cutoff return, and no identification with a different reconstruction here.

## Not done / not checked

**GAP:** neither the path estimate nor (8) is established for the target or the running family. The path version allows exceptional exteriors. The finite version (8) still takes a supremum over the outside of its averaging box, and (3) tests all separator inputs. A poor worst-case pair in (3) need not occur with material probability under the actual conditional law.

## Resume here

Audit the pin filtration in (6)–(8), including disjoint read boxes after taking expectations. Check whether two-row overlap at fixed \(z\) can be bounded by integrating additional interior variables before the comparison. An estimate relying only on the separate unconditional means of the local costs would need a new dependence argument.
