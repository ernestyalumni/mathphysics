# YM-SEED19b. Resampling the interior force and the depth needed to reduce its cost

## Result

Hold the SEED19 Poisson field fixed. Averaging over eight classes of interior links gives decreasing upper bounds on its directional force cost at every finite Wilson coupling. One average saves at least (6), with a coefficient tending to \(1/128\) on all bulk tangent components and a term growing linearly with \(\beta\) on components beyond the largest singular direction. A finite convergence estimate has an exponent proportional to the annulus thickness times a two-dimensional area.

In the growing microscopic Wilson window of SEED18b the \(1/7\) test at \(h=H/2\) requires depth at least \((8^{1/4}-1-o(1))h\) even for polynomial acceleration by this operator. Ordinary iteration has a stronger lower bound depending on the initial or intermediate force cost. A Gaussian example tests this dependence.

The finite approximation error can be paid over all doublings in SEED19. Controlling the approximated cost itself on the selected physical family remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19 and the microscopic inputs to SEED18b. The same-family team contributed the link variance, interface bound and polynomial propagation check. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED19-field SEED18-ibp SEED18b-doubling
do
    git show 517cea178:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The preserved conditional mean

Use SEED19 §§1–2, including its simultaneous noisy Y links, exact prefix and label in \(\mathcal D\), and \([z]=\tfrac12\int_0^T E[\sigma^2 z]\,dt\). In the ordinary periodic Wilson field at \(\beta\ge0\), \(R=\partial_{j-h}\) and \(S_*=\partial_{j-l}\) are full positive-link skins, \(2\le h<l\le D\). Depth inside R is the minimum anchor distance in lattice steps to its eight facets. R has depth zero, \(S_*\) has depth \(d=l-h\). The intervening links have depths \(1,\ldots,d-1\). Take \(S=S_*\) except at \(l=D\), where \(S=\bar X=(B_X,A)\) is the actual projection of \(S_*=X\).

Write \(K^-=-\beta\nabla_R\mathcal A^-\) for the force from faces touching R and reaching inward. Keep \(v_0\), the negative gradient of the mean-zero Poisson solution for \(F_h\) under the R marginal given \(\mathcal D\). Set
\[
 g=v_0(K^--E[K^-\mid R]),\qquad
 M_*=E[g\mid\mathcal D,R,S_*],\qquad
 M=E[g\mid\mathcal D,R,S].
\]
Then \(B_{h,l}=[|M|^2]\) by SEED19 (1)–(3). The mean of g given \(\mathcal D,R\) is zero. Only depth one of the interior enters g. At \(d=1\), \(g=M_*\) and no resampling is needed. Take \(d\ge2\) below.

Condition on \(\mathcal D,R,S_*\). The intervening law is ordinary Wilson with both full skins pinned. No endpoint likelihood or bin restricts its variables by anchor separation. Color a positive link by direction and parity of the sum of its three transverse anchor coordinates. This is well-defined on the even torus and no two links of a color share a square. Let \(P_c\) integrate all intervening links of color c conditional on the others. Each is an orthogonal projection with product single-link conditional law. Define
\[
       P=\tfrac18\sum_c P_c,\qquad g_n=P^n g,\qquad A_n=[|g_n|^2].
\]
The squared norm is taken after averaging. A single random trajectory has a different squared norm. At every step \(E[g_n\mid\mathcal D,R,S_*]=M_*\), hence \(E[g_n\mid\mathcal D,R,S]=M\). Since \(0\preceq P\preceq I\),
\[
 \begin{split}
 A_n-A_{n+1}
    &=[g_n\cdot(I-P^2)g_n]\\
    &=\tfrac18\sum_c [|(I-P_c)g_n|^2]
       +\tfrac18\sum_c [|P_c g_n-Pg_n|^2].                         \tag{1}
 \end{split}
\]
Both terms are nonnegative. For every real polynomial p with \(p(1)=1\),
\[
 [|p(P)g|^2]=B_{h,l}+\Delta_*+
                         [|p(P)(g-M_*)|^2],\qquad
          \Delta_*=[|M_*-M|^2].                                    \tag{2}
\]
At the compressed endpoint \(\Delta_*\) is half the bracket of the squared difference of \(M_*\) at two independent full X values conditional on \(\mathcal D,R,\bar X\). The means at these values require their own conditional integrations. Simply keeping \(A_n\) gives an upper bound. In the doublings of SEED19 (19) every \(l<D\), so \(\Delta_*=0\).

### 2. An explicit subtraction at every coupling

For a bulk tangent link e of R let u be the parallel positive link translated one step inward. Require both endpoints of e to be at least three steps from every transverse rim of that facet. Denote this set of e by J. With side \(L=s+2(j-h)\) of R and coordinates \(0,\ldots,L-1\), the transverse coordinates allowed at the two endpoints are \(3,\ldots,L-4\). Thus for \(L\ge8\)
\[
                         |J|=24(L-7)(L-6)^2.
\]
All the translated u are distinct and strictly intervening. Write \(v_e\) for the column block of \(v_0\) at e, mapping its three tangent components to the output vector.

Only one square containing u touches R, the outward square in the plane of the normal and e. Every other square at u stays away from R by the rim restriction and \(d\ge2\). The two connecting normal links on a positive facet have anchors one step inside. At a negative facet both connectors lie in R, but each has an interior tip incident to just this one R link. All other links reaching that tip have anchors strictly inside. A gauge rotation at the tip preserves the law and fixes Y. It acts transitively on that connector with all other R links fixed. It preserves the R marginal, \(F_h\), and the metric. Uniqueness in SEED19 (2) forces the derivative of the solution on each connector to vanish. This uses the field before the farther reading.

For each color c condition on the complement of its intervening links. In the quaternion coordinates of the latter, g has the affine form
\[
                g=g_{\rm off}+\beta\sum_{u\in c} D_u U_u .          \tag{3}
\]
There is no cross term because a square has at most one link of that color. For a translated u as above the marked face has real part \(p\cdot U_u\) for a unit staple p. As e varies with the other factors fixed, p is an isometric copy of its quaternion, allowing inversion and multiplication by fixed units. The derivative from e is an isometry onto \(p^\perp\). By the connector observation,
\[
                 D_u p=0,\qquad D_u D_u^*=v_e v_e^* .
\]
In the conditional tilt \(\exp(\beta b\cdot U_u)\), b is the sum of six unit staples, so \(|b-p|\le5\).

Put \(k=|b|\), \(\kappa=\beta k\), \(t=\widehat b\cdot U_u\), \(w=E(1-t^2)\), with an arbitrary unit axis at zero field. Here t is a scalar coordinate local to this calculation. Its density is proportional to \(\sqrt{1-t^2}e^{\kappa t}\). With \(N=3t-\kappa(1-t^2)\), integration by parts gives \(E[fN]=E[(1-t^2)f']\). Taking \(f=1,t,N\) gives \(EN=0\),
\[
       3=4w+\kappa E[t(1-t^2)]\le(4+\kappa)w,\qquad
       E[N^2]\le(3+2\kappa)w .
\]
Hence the axial variance is at least \(w/(3+2\kappa)\) by Cauchy, and each transverse variance equals \(w/3\). Let \(c_0=p\cdot\widehat b\). On a unit direction a perpendicular to p, \(|a\cdot\widehat b|^2\le1-c_0^2\), so
\[
 \operatorname{Var}(a\cdot U_u)
   \ge\frac{3+2\beta k c_0^2}{(4+\beta k)(3+2\beta k)}
   \ge\frac{3}{12+67\beta+48\beta^2}=:r_\beta .                     \tag{4}
\]
Indeed \(k^2\le24+2kc_0\). Writing \(D_0=12+67\beta+48\beta^2\), the denominator in the first quotient is at most \(D_0-\beta+4\beta^2 k c_0\). Completing a square gives \(4\beta^2 k c_0-(2/3)D_0\beta k c_0^2\le6\beta^3 k/D_0\le3\beta/4\). This proves (4), including the zero-field case. On directions transverse to the tilt the lower bound \(u_\beta=1/(4+6\beta)\ge r_\beta\) holds.

Conditional independence in (3) gives variance equal to the sum of \(\beta^2\operatorname{tr}(D_u\operatorname{Cov}(U_u)D_u^*)\) over that color. In \(p^\perp\) at most one direction loses the transverse bound, namely the projected tilt axis. The other two directions have zero covariance with it by axial symmetry. Its squared image under \(D_u\) is bounded by \(\|v_e\|_{\rm op}^2\) for a unit choice. Thus, writing
\[
        V_e=\|v_e\|_{\rm HS}^2,\qquad T_e=V_e-\|v_e\|_{\rm op}^2,
                                                                        \tag{5}
\]
equation (1) at zero gives
\[
         A_0-A_1\ \ge\
            \frac{\beta^2}{8}\sum_{e\in J}
                  [\,r_\beta V_e+(u_\beta-r_\beta)T_e\,].           \tag{6}
\]
The coefficients of \(V_e\) and \(T_e\) are asymptotic to \(1/128\) and \(\beta/48\) respectively at large \(\beta\). This is an integrated subtraction under the true law. It does not assume that the field is spread over J or across several singular directions.

### 3. A finite cost for approximating the projected force

There is a uniform estimate at fixed geometry even with arbitrary full endpoint values. Write \(N=L-2,\ w=d-1\). After translation the intervening anchors are
\[
                 [0,N)^4\setminus[w,N-w)^4
\]
in integer coordinates. Define
\[
       \gamma=\frac{\exp(-336\beta dN^2)}{8192N^2}.
\]
For \(d\ge2\) we have
\[
        0\le A_n-\Delta_*-B_{h,l}
                    \le (1-\gamma)^{2n}(A_0-\Delta_*-B_{h,l}).      \tag{7}
\]

**Conditional path comparison.** In the intervening law order the links into \(m'\) batches, each a subset of one color. Let \(m_c\) count the batches of color c and use a local constant \(M_{\rm cut}\) to bound the number of faces with intervening links on both sides of any batch cut. Take independent draws x,y from that conditional law. Form the successive hybrids from x by changing batches to y in order. At any cut each hybrid has density relative to the original law bounded by \(e^{4\beta M_{\rm cut}}\). In fact exchanging the paired coordinates in the two copies preserves the product reference Haar. Only crossing faces change their sum of log weights, by at most \(4\beta\) per pair. Integrating out the complementary hybrid proves the assertion.

For successive hybrids and a scalar function f subtract from each value the original conditional mean given the common complement of the changing batch. The expected squared difference is at most \(4e^{4\beta M_{\rm cut}}\) times the original expected conditional variance at that batch, by the two marginal comparisons and the squared triangle inequality. Telescope the difference of f at x and y and apply Cauchy. The quantity \(\tfrac12 E|f(x)-f(y)|^2\) is the variance. Thus
\[
 \operatorname{Var} f
 \le 2m'e^{4\beta M_{\rm cut}}\sum_{\rm batches} E\operatorname{Var}_{\rm batch} f
 \le 16m'(\max_c m_c)e^{4\beta M_{\rm cut}}\langle f,(I-P)f\rangle .
\]
The last step follows because enlarging the resampled set to its whole color increases the expected conditional variance.

**Counting the cuts.** Assign an anchor to the first coordinate i in one of the two end strips of width w, with the sign of that strip. This partitions the anchors into eight boxes. Sweep the boxes consecutively, within each box by planes in one coordinate other than i, then by colors in a plane. Thus \(m'\le64N,\ m_c\le8N\). A crossing face has at least two intervening links. Its base must be inside the N cube since a base below it in any coordinate can have only one positive link anchored back inside, and a base above it has none. Use the unwrapped cube, which is separated from its periodic copies by more than one step.

If two intervening anchors belong to different boxes, opposite ends of the same axis cannot meet. For different first-strip axes \(i<j'\), the i coordinate of the face base is \(w-1\) or \(N-w-1\). The face contains direction i. Its \(j'\) coordinate lies in either end strip or that strip shifted down one step. Counting axis pairs, i coordinates, orientations, \(j'\) coordinates and the remaining base coordinates gives at most \(6\cdot2\cdot3\cdot2(w+1)N^2\) faces. A crossing within one box can only occur in the active box. A free anchor on the current plane must occur since the plane index changes by at most one on a face. For a cut between planes take the last completed one. This leaves two base values in the sweep coordinate, at most \(w+1\) in the strip coordinate, and six possible face orientations, giving \(12(w+1)N^2\) more. Consequently \(M_{\rm cut}\le84dN^2\).

These counts yield the gap \(\gamma\) for P conditional on the two skins. Positivity, iteration on the centered subspace and (2) prove (7). All constants are independent of the noisy data. One can also use a polynomial trial in (2). With \(T_n\) the first-kind Chebyshev polynomial, take
\[
        p_n(x)=
        \frac{T_n(2x/(1-\gamma)-1)}
             {T_n((1+\gamma)/(1-\gamma))}.
\]
For this trial replace \((1-\gamma)^{2n}\) in (7) by
\(\operatorname{sech}^2(n\operatorname{arcosh}((1+\gamma)/(1-\gamma)))\)
and \(A_n\) by \([|p_n(P)g|^2]\), using the spectral interval \([0,1-\gamma]\) on centered functions. This is a signed combination of conditional expectations. Monotone subtraction (1) is for powers of P.

### 4. A limit on how shallow the resampling can be

Let \(1\le w<d\) now denote the depth of a test skin \(J_w=R_{h+w}\) from R. It is a full skin. For any polynomial p of degree strictly below w with \(p(1)=1\),
\[
  E[p(P)g\mid\mathcal D,R,J_w]=E[g\mid\mathcal D,R,J_w].
                                                                        \tag{8}
\]
Indeed after k applications the dependence of the resulting function on interior links reaches at most depth \(1+k\). This starts with (3). In each color update only variables in the current support need to be integrated, since that color has product conditional law. Each replacement density reads at most one layer farther. In passing from power k to \(k+1\le w-1\), only variables strictly before \(J_w\) need to be resampled. This restricted update, with the other variables left alone, preserves conditional means given \(\mathcal D,R,J_w\). It uses the true one-link conditionals since the fixed pins and likelihoods lie outside the updated variables. The equality follows by iteration and linearity. Degenerate choices like \(w=1\) use just the identity.

The field in g also fits \(F_h\) when tested against \(J_w\). Thus by (8) and SEED19 (6), for \(W_h>0\),
\[
 [|p(P)g|^2]\ \ge\ B_{h,h+w}
             \ \ge\ W_h\frac{r_w}{1-r_w},
       \qquad r_w=W_{h+w}/W_h .                                     \tag{9}
\]
In this step the marginal on the nearer skin averages over the original, unselected farther reading. No switch of masks or of the history weights occurs.

Take the actual regime in SEED18b (1)–(3), fixed \(b\ge2\), \(T=\infty\), even \(H\to\infty,\ h=H/2,\ l=H,\ s\ge(10H^{10})^4,\ \beta\ge(10H^{10})^{80}\). Here \(\Delta_*=0\) and
\[
           r_w=(1+w/h)^{-4}(1+O_b(h^{-1})) .
\]
For any polynomial test of degree n with \(p(1)=1\) attaining \([|p(P)g|^2]\le(1/7+o(1))W_h\) it is necessary that
\[
                 \liminf n/h\ \ge\ 8^{1/4}-1 .                     \tag{10}
\]
Otherwise choose a fixed fraction below \(8^{1/4}-1\) with \(w=\lfloor\text{fraction}\cdot h\rfloor>n\) along a subsequence. Then \(r_w\) tends to a number strictly above \(1/8\), contradicting (9). This is a depth condition on a particular way of upper bounding the price, even in a window where the Wilson information itself is already known to fall by a factor close to sixteen.

**Stronger test for ordinary powers.** Choose an integer \(0\le r<w\) and a positive \(b'\) with \(B_{h,h+w}\ge b'W_h\). For \(n\ge w\), \(A_n\le\tau W_h\) with \(0<\tau<b'\) requires
\[
 n-r\ \ge\
 \frac{(w-r)^2}{
     \log\!\left(2\frac{\sqrt{b'}+\sqrt{A_r/W_h}}
                         {\sqrt{b'}-\sqrt{\tau}}\right)} .           \tag{11}
\]
To see this put \(m'=n-r\) and write
\[
 x^{m'}=\sum_{a=0}^{m'} p_a T_a(2x-1),\qquad
 p_a=\Pr(|\operatorname{Bin}(2m',1/2)-m'|=a).
\]
This is the cosine expansion of \(\cos^{2m'}(\theta/2)\) at \(2x-1=\cos\theta\). Apply it to \(g_r\). All terms with \(a<w-r\) have the same projection (8), since \(x^r T_a(2x-1)\) has value one at one. Each remaining term has norm at most \(\sqrt{A_r}\) by the spectral theorem. Their total coefficient is \(\delta\le2e^{-(w-r)^2/m'}\), by the binomial Chernoff bound (use \(\cosh u\le e^{u^2/2}\) for each centered fair sign). The triangle inequality on projection gives
\[
        \sqrt{A_n}\ge(1-\delta)\sqrt{b'W_h}-\delta\sqrt{A_r},
\]
which proves (11). In the above Wilson window \(w=\lfloor h/2\rfloor\) gives \(r_w/(1-r_w)\to16/65\), so \(b'=1/5,\ \tau=1/7\) work for all sufficiently large h. Taking \(r=\lfloor w/2\rfloor\), a bounded \(A_r/W_h\) would force order at least \(h^2\) steps. A polynomial upper would force at least order \(h^2/\log h\). Neither size bound on \(A_r/W_h\) is assumed for Wilson in (10).

### 5. Why the price ratio in (11) matters

Here is a local Gaussian check at one history. Use ordinary squared means in place of brackets. Let R be a scalar standard normal, \(F_h=R\) and \(v_0=-1\) for its weighted Poisson fit. An earlier standardized Gaussian with regression \(cR\), \(0<c<1\), simply scales all the squared costs by \(c^2\). The earlier noise is independent of the following innovations. For integers \(w\ge2,\ d=2w\) put \(\rho=w^{-1/(w-1)}\) and
\[
 X_1=wR+\epsilon_1,\qquad
 X_{a+1}=\rho X_a+\sqrt{1-\rho^2}\epsilon_{a+1}
                      \quad(1\le a<d)
\]
with independent standard normal innovations independent of R. Conditional on R the centered chain has unit marginal variance. The R score from this chain is \(w\epsilon_1\), so \(g=-w\epsilon_1\). Its projection given R and \(X_a\) has squared norm \(w^2\rho^{2(a-1)}\). Thus \(A_0=w^2,\ B_{h,h+w}=1,\ B_{h,h+d}=O(w^{-2})\) and \(W_h=1\).

Hold R and \(X_d\) fixed. Average eight conditional updates on residue classes modulo eight of the intervening indices. On coordinates centered conditionally on these endpoints the update is linear, with nonnegative matrix entries. At the first site the conditional mean coefficient to its neighbor is \(\rho\). At internal sites each neighbor coefficient is \(\rho/(1+\rho^2)\), with the pinned last neighbor removed in the final row. Hence every row of the averaged matrix sums to at most
\[
               \lambda=\tfrac78+\tfrac18\frac{2\rho}{1+\rho^2}.
\]
All conditional coordinate norms are at most one. Iterating the matrix on the vector of coordinate functions bounds the norm of each evolved coordinate by \(\lambda^n\), so
\[
         A_n\le B_{h,h+d}+w^2\lambda^{2n},\qquad
         1-\lambda\sim\frac{\log^2 w}{16w^2}.
\]
For any fixed \(C>16\), \(n=\lceil Cw^2/\log w\rceil\) therefore suffices to go below \(1/7\) for large w. Together with (11) at \(r=0\) this rules out a universal quadratic lower bound from positivity, these locality properties and polynomial initial cost alone. This control has a different spectrum from the Wilson problem.

### 6. Paying the approximation error across scales

For the SEED19 doubling list \(h_q\to h_{q+1}=2h_q<D\), use one P per annulus, preserving the original joint law. Write \(A_{q,n},B_q,\gamma_q\) for the corresponding costs \(A_n,B_{h_q,h_{q+1}}\) and bound in (7). At fixed cutoff a crude explicit bound is
\[
 A_{q,0}\le12\beta^2 |R| e^{12\beta|R|} W_{h_q}.
\]
Indeed the raw force has squared norm at most \(36\beta^2|R|\). Centering it given R only decreases its conditional second moment. Use the field energy bound from SEED19 §1. The quantities are finite also at \(T=\infty\). For example take integer depth
\[
 n_q\ge \frac{\log\{s(1+A_{q,0})\}}{2\gamma_q}.
\]
One can replace \(A_{q,0}\) on the right by any upper bound. This choice is independent of each realized farther reading. Equation (7) gives \(0\le A_{q,n_q}-B_q\le1/s\). Since \(x\mapsto(x-c)_+\) is increasing and 1-Lipschitz and \(\sum_{q<K}(h_{q+1}/s)^3\le8/7\), we obtain
\[
 \begin{split}
 0&\le \sum_{q<K}(h_{q+1}/s)^3
     \{(A_{q,n_q}-W_{h_q}/7)_+-(B_q-W_{h_q}/7)_+\}\\
  &\le 8/(7s).                                                       \tag{12}
 \end{split}
\]
The depth can be enormous. This is a finite approximation theorem, without any assertion of practical numerical cost.

## Not done / not checked

**GAP:** For the running family one still needs, for example,
\[
       \sum_{q<K}(h_{q+1}/s)^3
       \left(A_{q,0}-\sum_{n<n_q}(A_{q,n}-A_{q,n+1})
                            -W_{h_q}/7\right)_+=o(1) .              \tag{13}
\]
Here each subtraction is precisely (1) under that same history law. The first one admits (6). Only the error of replacing the exact projected costs by finite averages has been paid in (12). This does not establish (13) or a depth bound of practical size. The explicit lower bound (10) uses the microscopic window and cannot be transferred to a physical width without new inputs.

Apply SEED19 (19)–(20) with the same early list and rounded labels throughout, at the same \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), coupling and fit, cutoff first at each issued outer index and then the prescribed outer returns. The starting bound and observation tail still have their own conditions. This concerns one term of SEED16 (15) and implies no continuum mass gap.

## Resume here

A concrete target is an upper estimate on the low spectral weight of \(g-M_*\) for the color update using the same \(v_0\) as in (3), together with an estimate of the total loss in (1) reaching the threshold in (13). A bound on mixing alone certifies approximation accuracy. It leaves the invariant part \(M_*\) untouched.
