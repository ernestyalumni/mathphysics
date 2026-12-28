# YM-SEED69b. The information in a separated list with the actual nearby readings

## Result

Use the unselected SU(2) Wilson law on sides \(4s,8s,8s,8s\) and set
\[
 M=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\quad s\ge L,\quad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad
 J_*=\min(s,\lfloor\beta^{1/3}\rfloor),\quad
 \ell=\lfloor M^{71/64}\rfloor,\quad d_+=\lfloor M^{9/8}\rfloor .
\]
At distinct centers take the original scalar or vector SEED66 probes \(X_i\) of dimension \(k_i=1,3\), with a fixed allowed bump and
\[
 R_0\le R_i\le M^{1/4},\qquad \sigma_i=R_i^4/(\beta T),\quad
 \tau_i=R_i\sigma_i,\quad H=\sum_i\tau_i^2,\quad S=\sum_i\sigma_i^2 .
\]
Require periodic maximum distance at least \(2\ell\) between centers. Let Y be any joint reading exterior to each center at radius \(d_+\), with the precise convention in §1. Constant Y is allowed. Write \(X=(X_i)_i\) and \(\mu_i=P_{X_i}\). I obtain
\[
 \boxed{\begin{split}
     D_{\rm KL}\left(P_{X,Y}\,\middle\|\,P_Y\otimes\bigotimes_i\mu_i\right)
       &=I(X;Y)+\sum_i I(X_i;X_{<i})\\
       &\le C\left[S+(T/J_*)^2H\right]\\
       &\le C'\left[S+M^{-25/2}\right].
 \end{split}}                                                       \tag{1}
\]
In particular \(S\to0\) suffices for vanishing G of SEED4, without a bounded-H assumption. For two such lists with separation \(2\ell\) throughout their union, take the union as X with Y constant. This proves vanishing between the lists under the single condition on the sum S over their union. No spread in a prescribed direction is needed.

The point is that the parallel square of SEED66 still has an ordinary size of order \(\tau_i\) in the estimates available here. Its additional prediction from nearby probes is smaller. The proof prices their dependence on the actual square, conditional on the actual farther readings.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED65–66b and SEED69. The PI requested the conditioning fields and the joint support checks at every comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED4-first-mask SEED51-prediction SEED63-vector SEED64-spacing SEED65-band SEED66-parallel SEED66b-energy SEED66e-label-bins SEED68-reflection SEED69-common-frame
do
    git show acdd05407:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The two exteriors and the signed terms

Let \(\mathcal H_a^i\) be the sigma-field of positive links with anchors at distance at least a from i, in the coordinate system defining the probe there. We allow the spatial reflection in SEED68 by reflecting the whole experiment to use its original coordinates for that probe. A reversed link can shift its positive anchor by one in the other coordinates. Assume \(\sigma(Y)\subset\bigcap_i\mathcal H_{d_+}^i\). Reading common original anchors at distances at least \(d_++2\) from every center suffices. We use only the original joint probability measure.

Write
\[
 U_i=|X_i|^2/k_i,\quad
 A_i(\mathcal A)= E[U_i\mid\mathcal A]-EU_i,\qquad
 \mathcal C_{\mathcal A}=E[\,\cdot\mid\mathcal A]-E .
\]
The following consequences of the single-probe estimates will be used in ordinary second norm:
\[
 \begin{split}
  \|A_i(\mathcal H_{d_+}^i)\|_2
                     &\le C(\sigma_i+\tau_i T/J_*),\\
  A_i(\mathcal H_\ell^i)&=
          \mathcal C_{\mathcal H_\ell^i}(W_i^2)+E_i,\qquad
              \|E_i\|_2\le C(\sigma_i+\tau_i T/J_*),\\
          \|W_i^2\|_4&\le C\tau_i.                                \tag{2}
 \end{split}
\]
Here \(W_i=F_n(e_D)\) is SEED66's parallel band with \(D=\lfloor2^{-18}\ell\rfloor\) and the original root at i. It is a function of links within \(2D+O(1)\) in that frame, including all the paths to the band. In particular it uses anchors at distance below \(\ell/4\) for large coupling, even in the other coordinate systems. Each \(X_i\) also has support within \(\ell/4\), since its entire time-zero patch with its finite differences and paths has radius \(C_\psi R_i+O(1)\).

To verify (2), SEED65 (2) and the relative-square estimate there apply at \(d_+\) with the original L-cutoff predictor, using only fixed moment orders. As in SEED66b (3), integration against \(U_i\) gives
\[
    A_i(\mathcal H_{d_+}^i)=
          \beta^{-1}\mathcal C_{\mathcal H_{d_+}^i}\mathcal U_n^L
                                             +O_2(\sigma_i).
\]
Indeed the relative Cauchy cost uses the bounded conditional fourth moments in fixed outer norms, and the ordinary variance-derivative coefficient against \(U_i\) is \(1+O(\beta^{-1/2}R_i^4)\). Its departure from one times \(\tau_i\) fits \(\sigma_i\). At \(\ell\), SEED66b (3) and SEED66 §4 give the identical decomposition with the additional centered \(W_i^2\). The comparison from the smaller point cochain to L at fixed orders is allowed since \(\ell^4/(R_i^2T)\gtrsim M^{15/16}\). The last line of (2) is SEED66 §1 at order eight for W.

In both formulas the same ordinary quadratic \(\mathcal U_n^L\) has deterministic matrix norm at most \(C R_i^5\) on a fixed number of point residuals. SEED69 (1) in fourth norm and conditional Jensen give
\[
             \|\beta^{-1}\mathcal C_{\mathcal A}\mathcal U_n^L\|_2
                       \le C R_i^5/(\beta J_*)=C\tau_i T/J_* .
\]
This holds even when the L cochain crosses the smaller exterior. No derivative of an exterior test or of the posterior at that radius is taken.

### 2. The price of revealing the nearby past

Partition the true earlier indices at the i-th step into
\[
       N_i=\{j<i:\operatorname{dist}(i,j)<2d_+\},\qquad
       F_i=\{j<i\}\setminus N_i .
\]
Use the two sigma-fields
\[
       \mathcal F_i=\sigma(Y,X_{F_i})\subset\mathcal H_{d_+}^i,
 \qquad
       \mathcal G_i=\sigma(\mathcal F_i,X_{N_i})
                 =\sigma(Y,X_{<i})\subset\mathcal H_\ell^i .       \tag{3}
\]
These inclusions use the full probe margins in §1. By (2) and the tower property, the first prediction has norm at most \(C(\sigma_i+\tau_i T/J_*)\). For the added prediction, project the second line of (2) onto the difference of the two nested spaces. The difference projection has norm at most one, so
\[
 \|A_i(\mathcal G_i)-A_i(\mathcal F_i)\|_2
   \le C(\sigma_i+\tau_i T/J_*)+
      \|E[W_i^2\mid\mathcal G_i]-E[W_i^2\mid\mathcal F_i]\|_2 .      \tag{4}
\]

The conditional information needed for the last term admits the estimate
\[
       I(W_i^2;X_{N_i}\mid\mathcal F_i)
                         \le C\sum_{j\in N_i}\tau_j^2.              \tag{5}
\]
In fact reveal \(N_i\) in increasing index order, and at j put
\[
       \mathcal A_{ij}=\sigma(\mathcal F_i,X_{N_i\cap\{h<j\}}).
\]
All of \(\mathcal A_{ij}\vee\sigma(W_i^2)\) is contained in \(\mathcal H_\ell^j\). The band is at the **other** center i, every earlier reading in this step is at a center different from j, and Y is exterior to j as well. In particular no enlarged raw exterior about i has been added to the conditioning fields in (3). The conditional information for j is
\[
 I(X_j;W_i^2\mid\mathcal A_{ij})
 \le I(X_j;\mathcal A_{ij}\vee\sigma(W_i^2))
 \le I(X_j;\mathcal H_\ell^j)
 \le C\tau_j^2
\]
by the chain rule, data processing and SEED66. Sum these bounds. The conditional law of a nearby probe may change when the farther past is read. This proof never estimates it by its unconditioned law at each value of the past.

For any scalar Z with a fourth moment and \(\mathcal F\subset\mathcal G\),
\[
 \|E[Z\mid\mathcal G]-E[Z\mid\mathcal F]\|_2^2
                     \le C\|Z\|_4^2 I(Z;\mathcal G\mid\mathcal F)^{1/2}.
                                                                      \tag{6}
\]
To see this, let p,q be the realized conditional laws of Z given \(\mathcal G,\mathcal F\). The squared difference of their means is at most
\(2(\int z^2(dp+dq))h^2\), where \(h^2=\int(\sqrt{dp}-\sqrt{dq})^2\). Use Cauchy after factoring the density difference. Average and use Cauchy once more, conditional Jensen on the second moments, \(h^2\le2\) and \(h^2\le D_{\rm KL}(p\Vert q)\). This yields (6) with no inverse marginal probabilities.

There are at most \(C d_+^4\) nearby centers even by counting all sites. Since \(T\ge M^2,\ \beta\ge M^{12}\),
\[
      \sum_{j\in N_i}\tau_j^2
            \le C M^{9/2} M^{5/2-24-4}=C M^{-21}.
\]
Equations (2),(5),(6) bound the last norm in (4) by
\(C\tau_i M^{-21/4}\le C\sigma_i\).
Together with the far estimate this proves
\[
                \|A_i(\mathcal G_i)\|_2
                          \le C(\sigma_i+\tau_i T/J_*).            \tag{7}
\]
It does not bound the entire raw-exterior prediction at \(\ell\) by that expression. The finite list of newly revealed observations is essential in (5).

### 3. Absolute information and a family of examples

Apply SEED66b (1) with the trivial initial field and the joint field \(\mathcal G_i\) in (3). The deterministic \(c_i\) are bounded above and away from zero, so
\[
     I(X_i;\mathcal G_i)
           \le C\|A_i(\mathcal G_i)\|_2^2+C\sigma_i^2
           \le C\left[\sigma_i^2+(T/J_*)^2\tau_i^2\right].
\]
By the chain rule summing gives the first inequality in (1). This uses the calibrated \(O(\sigma_i^2)\) information error. An \(O(\tau_i\sigma_i)\) error instead would not give the displayed budget.

If \(s\ge M^{13/4}\), then \(T/J_*\le C M^{-1/4}\), so the second term in the sum is bounded by \(C\sigma_i^2\) site by site. Otherwise \(N\le Cs^4\le C M^{13}\) by counting sites and \(H\le C M^{13+5/2-24-4}=C M^{-25/2}\). This proves the second inequality of (1). The preceding bounds also apply to sublists and to both parts of any partition of the centers. Taking Y constant gives the KL from the product of all individual laws. It dominates the mutual information across every such partition by the KL chain rule. The squared posterior sign averaged over two independent true alternatives is at most twice the relevant information by SEED66e (1).

For example take \(R_i\asymp M^{1/4}\), \(T\asymp M^3\) and \(N\asymp M^{111/4}\). The old \(H\asymp M^{1/4}\) diverges, whereas \(S\asymp M^{-1/4}\) vanishes. A spatial grid with order \(M^{37/4}\) sites per axis and pitch \(2\ell\) fits on the first cell's upper time facet when \(s\ge C M^{663/64}\) with a sufficiently large fixed constant. Use margins \(s/4\) on each spatial side. The entire distance-two shell is exterior to those probe centers at \(d_+\), so one can use its raw link reading for Y. This is conditional on fitting that grid. It is not an assumption about the growth of the issued torus.

### 4. Apply the same bound under the eight actual masks

Use the deterministic order of SEED2 §2 with \(t=4s\). In one cell Q take the example above, or any admissible list X inside Q with all spatial centers at distance at least \(d_++4\) from the other spatial cells. Keep the \(\ell/4\) probe margin and use the original anchored readings. Let P read the **full** earlier neighboring cells and D the full distance-two shell. Every earlier neighbor in the target layer is in a different spatial cell. Every shell cell differs by two in some coordinate, including the possible opposite time cell of the four-cycle. Thus \(Y=(P,D)\) satisfies the joint exterior condition for X, including on the upper time facet. This applies to every one of the eight masks, with the actual Wilson distribution of the pins. For example, putting \(r_P=\mathcal L(X\mid P)\) gives
\[
 \begin{split}
  E_{P,D}D_{\rm KL}\big(\mathcal L(X\mid P,D)\Vert r_P\big)
       &= I(X;D\mid P)\le I(X;P,D)\\
       &\le C[S+(T/J_*)^2 H].
 \end{split}
\]
The corresponding mean loss of affinity is at most half this upper bound by Jensen. No comparison uniform in the values of the pins was used.

One can also keep the complete opposite layer A of SEED2 and concatenate lists in all 512 target cells, with the same spatial margins and the required separation. Apply (1) once with Y equal to the whole of A and the sums taken over the concatenation. The opposite layer is at distance at least s from each listed center in time. This prices even the product of the individual probe laws against the joint experiment with A retained. The comparison with the thermal trace in SEED2 (1) needs a complete spatial slice in each reading, which this concatenation does not provide.

## Not done / not checked

**GAP:** The list uses specific time-zero curvature probes, translated to the chosen sites. Even when Y is the whole opposite reading, (1) controls only the indicated observations on the first side. Many omitted coordinates, overlapping probes, all remaining masks, corner terms and the physical spectral comparison are open. Keep the cutoff limit first at each issued index, followed by the prescribed outer returns. No continuum mass gap is inferred.

## Resume here

Identify which local terms in the signed relative-square error can also be bounded at the larger point radius in SEED69. A sharper coefficient alone would still leave the \(S\) cost of the calibrated information remainder.
