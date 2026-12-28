# YM-SEED71ob. A uniform estimate at the very bottom of the covariant spectrum

## Result

Use the same raw corrected Wilson law and bottom connection as SEED71oa, with depth \(1\le H<s\) and walk order \(R=n-1\ge0\). Let \(\beta\ge1\) and set \(\Lambda=C_0\beta n^{3/2}\) with a sufficiently large absolute constant. For almost every actual \(\mathcal H_0\), with absolute constants and no growth restriction on s beyond the geometry,
\[
 \boxed{\quad
   0<u\le u_*:=c_0/\Lambda
       \quad\Longrightarrow\quad
   \frac{M_R(u)}{s^3}\le C\beta\,\exp(-c u^{-3/2}) .
 \quad}                                                           \tag{1}
\]
In fact the estimate holds for arbitrary fixed additional **nonbottom** links in the positive conditional specification. It controls the joint curvature and random spectral projector without separating their distributions. The contribution of this band to the conditional omitted first moment per site is bounded by \(C\beta\exp(-c\Lambda^{3/2})\), uniformly down to the Dirichlet floor.

The cutoff \(u_*\) in (1) is smaller than the error floor in SEED71oa. The intervening frequencies still need a bound. Section 5 gives the resulting interval and the scale of the unpaid estimate.

## Labels

**Conjectured** pending independent review. **Source-claims** for the action and spectral target of SEED71n–oa. The PI suggested the two private loop variables and the use of the log-Hessian bound for their displacement. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71n-compensation SEED71nb-fixed-orders SEED71oa-low-modes
do
    git show 629c464f6:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The one-link Hessian

Let \(C=[0,s-1]^3\) be the bottom vertex cube at time \(2s-H\). All its internal spatial links are free in F and untouched by the chart and the visible observations at \(\mathcal H_0\). Use the original Wilson law conditioned on that history, delete the time step of SEED71m, and apply the normalized weight of SEED71n (3) with \(g=f_R\). Write \(D_U\) for the adjoint Dirichlet Laplacian, \(T=I-D_U/12\). The additional action is
\[
   \frac{\beta}2\sum_{\sigma}\sum_{l=0}^R
               d_l\langle F_\sigma,T^l F_\sigma\rangle,\qquad
   F_\sigma(x)=\operatorname{Im}U_{x,\sigma},\qquad
                       0<d_l\le C(l+1)^{-1/2}
\]
with curvature zero on missing faces. For an internal spatial edge e vary only \(U_e\) along any unit-speed great circle. At fixed all other links the log of its conditional density with respect to probability Haar has second derivative bounded in absolute value by \(\Lambda\).

To prove the bound expand each power in paths of the scalar lazy walk with stay probability \(1/2\), probability \(1/12\) for each oriented step, and killing on exit. Each path carries its adjoint transport. Every traversal of e, in either direction, contributes first and second derivative bounds 2 and 4 by orthogonality and unit speed. The endpoint curvature factors have bounded first and second derivatives and each depends on e only at a bounded set of bases. For a path let N count its traversals of e plus the two possible endpoint incidences. The product rule bounds the second derivative of its scalar contraction by \(C N^2\).

Summed over all starting sites with walk weights, the endpoint part of this second moment costs a constant by the row and column sums. At a fixed step the total weight traversing e is at most a constant. After such a traversal the probability of another one j steps later is at most \(C j^{-3/2}\) for \(j\ge1\). Indeed the free walk return bound is obtained by integrating the Fourier multiplier \((1-\lambda/12)^{j-1}\) on the three-dimensional torus, with \(\lambda=\sum_i(2-2\cos k_i)\). Killing only decreases the scalar weights. Summing over the earlier step and the lag gives at most \(C(l+1)\) for the second moment. Consequently \(\sum_{l\le R} d_l(l+1)\le C n^{3/2}\) pays the correction. The retained Wilson faces add at most \(6\beta\). This proof is uniform over the other link values. A change to vertical frames is unnecessary.

### 2. Local incompatibility of two loops

For any unit linear coordinate a of a quaternion q with such a conditional log-Hessian bound, and \(0<r\le c\Lambda^{-1/2}\),
\[
                  \Pr(|a\cdot q|\le r\mid{\rm others})
                                       \le C r\sqrt{\Lambda}.      \tag{2}
\]
Write \(q=\sin(t)a+\cos(t)b\) with \(b\in S^2\) perpendicular to a. At fixed b the density in t has the additional factor \(\cos^2 t\). At any \(|t|\le1/4\), go a distance \(c'/\sqrt\Lambda\) in the direction of nonnegative log-density derivative. On this interval the second derivative of the logarithm is at least \(-\Lambda-C\), including the Haar factor. The density integral on that interval therefore bounds the density at t times \(c''/\sqrt\Lambda\) from below. This gives (2) by normalization and averaging over b. No condition on the size of the first derivative is required.

At an interior site choose the positive 12 and 13 faces. They have distinct private edges, one per face. Denote the two holonomies based there by \(U_1,U_2\), and write \(v_j=\operatorname{Im}U_j\). Conditional on all links except its private edge each \(U_i\) is an orthogonal transformation of that variable, and the other holonomy is known. Apply (2) in an imaginary direction perpendicular to the other vector. With \(r=\epsilon/\sqrt\Lambda\) for a small absolute \(\epsilon\), except with probability at most \(2C\epsilon\) **both** distances of \(v_i\) to the line of the other vector exceed r. Each failure probability is first bounded with all but one edge fixed and then averaged with both private edges free. The zero-vector cases have conditional probability zero by the positive densities. Thus success probability can be made at least \(3/4\) given all links off the two private edges, even if their joint conditional law couples them.

At success, for every imaginary quaternion a,
\[
 \begin{split}
  \sum_{i=1}^2|(I-\operatorname{Ad}_{U_i})a|^2
       &=4\sum_i |v_i\times a|^2\\
       &\ge 4\,\frac{|v_1\times v_2|^2}{|v_1|^2+|v_2|^2}|a|^2
        \ge 2r^2 |a|^2 .                                          \tag{3}
 \end{split}
\]
Indeed the smallest eigenvalue for the two cross products is at least the determinant over trace of the two-vector Gram. Both perpendicular tests matter. The cross product squared dominates \(r^2\max_i |v_i|^2\), avoiding a second loss of \(\Lambda\).

### 3. Good boxes

In an axis box of side lengths in \([b,2b]\) choose at least \(c b^3\) sites with disjoint such pairs of faces, all their edges internal, using spacing three for sufficiently large integer b. Even conditional on nonbottom data, the probability that fewer than half these sites succeed is at most \(C e^{-c b^3}\). In fact earlier success indicators reveal no private edge of the next pair. The conditional lower bound \(3/4\) survives by the tower property. Multiply the conditional bounds \(E[e^{-t{\bf1}_{\rm success}}\mid{\rm past}]\le1-\tfrac34(1-e^{-t})\) and take small positive t. This uses no independence of disjoint regions under the polynomial action.

On every box Q meeting this count, let \(E_Q(\psi)\) be the sum of internal squared differences with adjoint transport. Telescoping around each successful loop and using (3) gives
\[
       \sum_{\rm successful}|\psi(x)|^2\le C\Lambda E_Q(\psi).
\]
The scalar field \(|\psi|\) has ordinary difference energy at most \(E_Q(\psi)\). The scalar sum of squared deviations from its mean is at most \(C b^2 E_Q(\psi)\), by tensorizing the one-dimensional inequality obtained by telescoping along intervals. The mean squared times volume is bounded by a constant times this deviation sum plus the sum on the successful sites since their fraction is bounded below. Thus
\[
           \sum_{x\in Q}|\psi(x)|^2\le
                         C_1(\Lambda+b^2) E_Q(\psi).               \tag{4}
\]
Only internal bonds were used. On a union of good boxes the Dirichlet restriction of \(D_U\) has the same lower spectral bound by summing (4) and retaining the nonnegative remaining terms.

### 4. Filtering on a neighborhood of each site

For \(u\) below the scalar Dirichlet floor of SEED71n (2) the projector is zero. Otherwise take \(b=\lfloor b_0/\sqrt u\rfloor\) with \(b_0>0\) small enough that \(b\le s\) and \(C_1 b_0^2\le1/8\). Choose \(c_0\) in (1) sufficiently small that \(C_1\Lambda u\le1/8\) and b is large enough for §3. Partition each axis into integer intervals of lengths from b through \(2b\) by distributing the remainder. Any union of good boxes has Dirichlet lower bound \(4u\).

Let \(d=\lceil a_0 u^{-2}\rceil\) for a sufficiently small fixed \(a_0>0\) and use the polynomial
\[
 P_d(x)=
 \frac{T_d((12+4u-2x)/(12-4u))}
      {T_d((12+4u-2u)/(12-4u))},
                  \qquad T_d(\cos z)=\cos(dz) .
\]
On \([0,u]\) it is at least one. On \([4u,12]\) it is bounded by \(2e^{-c d\sqrt u}\) by the hyperbolic cosine formula and \(\operatorname{arcosh}(1+c'u)\ge c''\sqrt u\). On \([0,12]\) its magnitude is at most \(2e^{C d\sqrt u}\). We pay this larger price explicitly on the bad neighborhoods.

For each site x take the union of the boxes intersecting the graph ball of radius d about x within C. This union has size at most \(C(d+b+1)^3\). By finite propagation the value \((P_d(D_U)F_\sigma)(x)\) equals the same evaluation using the Dirichlet restriction to that union and the restricted field. Indeed a path contributing to a degree-d power starting at x stays in the ball, and the diagonal remains 6 under restriction. The chance of any bad box in this neighborhood is at most \(C(d+b+1)^3 e^{-c b^3}\) by §3. Since \(|F_\sigma|\le1\), the conditional expected square of the evaluation at x is at most
\[
 C(d+b+1)^3
       \left[e^{-c d\sqrt u}
            +(d+b+1)^3 e^{-c_2 b^3+C_2 d\sqrt u}\right].          \tag{5}
\]
Use the restricted spectral bound \(4u\) on the good event and the full interval bound otherwise. The field can depend arbitrarily on the connection in this step. Decrease \(a_0\) so that \(C_2 a_0 < c_2 b_0^3/16\). Then \(b\ge b_0/(2\sqrt u)\) and the rounding in d adds only \(C_2\sqrt u\) in the exponent. Both terms are at most \(Ce^{-c u^{-3/2}}\), absorbing polynomial factors. These bounds apply also when the ball contains the entire cube.

Finally \(\|1_{D_U\le u}F_\sigma\|_2^2\le\|P_d(D_U)F_\sigma\|_2^2\) by spectral calculus, with no absolute-value comparison of matrix entries. Sum (5) over sites and orientations, multiply by \(\beta\), and remove the extra conditioning to prove (1). One can use a common version over all u by right continuity of the spectral masses.

### 5. Price and remaining interval

For \(f,f_R\) in SEED71n, \(0\le f-f_R\le x^{-1/2}\) on the spectrum. Dyadically summing (1) downward from \(u_*\) gives
\[
      \frac1{2s^3}\int_{(0,u_*]}(f-f_R)(x)\,dM_R(x)
                       \le C\beta e^{-c\Lambda^{3/2}} .             \tag{6}
\]
For example each next band gains a factor \(2^{3/2}\) in the negative exponent versus only \(\sqrt2\) in the multiplier. The estimate includes arbitrarily small allowed eigenvalues, even on very large boxes.

Under the additional hypotheses of SEED71oa put \(\eta_n=\beta^{-1/3}+n^{10}/\beta+n^2\beta/s\). For \(u_*<\tau\le12\), the full expected conditional log price of the omitted positive action per site is at most
\[
 C_H\left(\beta e^{-c\Lambda^{3/2}}+n^{-1/2}
                                    +\eta_n/\sqrt\tau\right)
        +\frac1{2s^3}E\int_{(u_*,\tau)}(f-f_R)(x)\,dM_R(x).        \tag{7}
\]
Apply Jensen once to the full conditional integral, with (6) and SEED71oa (10) on disjoint bands. For example take \(\tau=\eta_n\) when it tends to zero. Charging the remaining interval just by the SEED71oa floor can still cost \(C_H\eta_n\sqrt{\Lambda}\), an upper budget which fails to vanish even with \(n\) growing slowly and \(\beta/s\) tiny. There is no divergence claim for the true cost.

## Not done / not checked

**GAP:** The middle term expressed as an integral in (7) is unpaid. This low-edge estimate excludes a large contribution from the longest spectral scales of the truncated reference. It does not remove the lower-frequency part of the shell response or give a signed upper bound. Keep \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), first the cutoff at fixed issued index, then the original outer returns. No spectrum of the physical transfer is estimated here.

## Resume here

The next comparison needs improved bounds on a band above the local holonomy scale, or a direct conditional log estimate. The useful quantity is the weighted integral in (7), which may require less than a uniform power law for the cumulative mass.
