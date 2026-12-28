# YM-SEED71qva. A simultaneous signed bound across raw shell intervals

## Result

Use one active index j as in SEED71c. Work directly on either actual observation
\[
    X=(B,D_\partial),\quad M=54s^2,\qquad\text{or}\qquad
    X=(B,D),\quad M=73s^3.
\]
Here M counts **all** observed longitudinal lines through the cell. In each case \(m=E[S\mid X]\) is the full-shell prediction by SEED71d. The original chart is \(B=(P,W,[K])\). No auxiliary observation is added.

Take N disjoint intervals of steps of common length h in \([0,s]\) along j. They can meet at endpoints. Use the transverse rotations in §1 and put \(b=1+6\beta,\ a=h/b\). Let \(\mathcal V_l\) be the space of square-integrable functions of X whose dependence under the rotations in interval l has trigonometric degree at most k in each of the M rail angles, in the sense of §1. Everything outside this interval can enter arbitrarily. In particular \(\mathcal V_l\) contains every function omitting the transverse links strictly inside that interval.

For \(\mathcal V\) the **closed sum** of these N spaces there is an absolute C such that
\[
 \boxed{\quad
  \|P_{\mathcal V}m\|_2^2\le C N M^2 e^{-a/5},
      \qquad 0\le k\le a/1024,\qquad a\ge C\log(2M).
      \quad}                                                      \tag{1}
\]
The norm is under the ordinary Wilson pins. For any decomposition \(g=\sum_l g_l,\ g_l\in\mathcal V_l\), the cost in testing \(E[Sg]\) uses only \(\|g\|_2\). This preserves cancellations among large terms without ranking intervals by reveal order.

At physical s, logarithmically growing \(\beta\), and any fixed \(p>0\), take \(h=\lceil C_p b\log s\rceil\) and \(N=\lfloor s/h\rfloor\). With the constant large enough, \(\|P_{\mathcal V}m\|_2\le s^{-p}\), while k can grow proportionally to \(\log s\). The remaining term is precisely \(\|(1-P_{\mathcal V})m\|_2^2\). Section 5 gives a sufficient approximation criterion for the actual signed log odds.

## Labels

**Conjectured** pending independent review. **Source-claims** for one-bit geometry and disintegration from SEED71c,d,qs. Author-side readers checked the complete line sets, interval action, contour argument and product projection. One supplied the translated arc comparison in §3. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71c-sign SEED71d-blanket SEED71h-longitudinal SEED71qs-axial-ramps SEED71qv-signed-polynomials
do
    git show d21e16072:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The visible function spaces

For interval l let \(R_l\) consist of **all** the transverse shell links strictly inside it. On each rail start with a fixed unit imaginary axis at its left endpoint and use SEED71qs (3), resetting the axis at the start of each interval. Take all h steps private. At fixed raw rails use the group
\[
       \mathcal A=\{q\in(\mathbb Z/(2h))^M:
                        q_i\equiv q_j\pmod 2\text{ for all }i,j\}.
\]
Write \(p(q)\) for its common parity. At distance t along rail i use the site rotation
\(\exp(-n_{i,t}\pi q_i t/h)\) about the transported axis. All other internal sites have rotation 1. As in SEED71qs (4) extend with the constant site sign \((-1)^{p(q)}\) from the right endpoint to level \(4s\), and identity elsewhere.

Denote by \(\Gamma_{l,q}\) the operation on X applying those site rotations to \(R_l\) alone, with the raw rails and everything else held fixed. This operation need not preserve the Wilson law. For a function g of X require for almost every X that
\[
 q\longmapsto g(\Gamma_{l,q}X)
    \text{ belongs to }
 \mathcal T_k=\operatorname{span}
   \left\{\exp\left(\frac{\mathrm i\pi}{h}
                 \sum_{i=1}^M a_i q_i\right): |a_i|\le k,\ a_i\in\mathbb Z\right\}
                  \ \text{on }\mathcal A .                        \tag{3}
\]
For real tests take the real subspace. This defines \(\mathcal V_l\). Use the **same** polynomial on both common parity grids. Multiplying every coefficient by a concealed parity character would change the test class. At fixed rail links the rotation is an invertible product Haar change on the transverse links. All laws of X under these finitely many operations are equivalent at finite regulator by strict positivity of the full Wilson density. Thus the definition does not depend on null-set conventions.

### 2. Independent auxiliary rotations and the exact posterior

Take \(q_l\) independently uniform in \(\mathcal A\) for the N intervals. Now apply the associated site gauges to the **whole field**, including the rails. In each interval use the axes, phase differences and first-phase residue of SEED71qs §1 as data D, and let \(z_{li}\in\mathbb Z/(2h)\) give the common phase increment. The product reference has independent uniform discrete coordinates after recording D and the links off the interval rails. Each full gauge keeps D fixed and adds \(q_l\) to the coordinates of its own interval. It preserves all other intervals' rail links, because it is constant central there. At any shared endpoint its value is central too. Thus the gauges commute at the fixed axes, and the combined map preserves the Wilson law by SEED71qs §2.

The transformed field is independent of the shifts. Record H consisting of D and every transformed off-rail link, and let w be the original z tuple. With \(S'\) the transformed sign,
\[
         S=S'\prod_{l=1}^N(-1)^{p(q_l)} .
\]
Indeed each full gauge acts centrally on the two contact components with opposite signs, preserving B. The sign \(S'\) is known at H. The entire longitudinal crossing list of the **chosen** observation is among the rails by SEED71c §3 or SEED71d §2. Other observed edges outside the open transverse levels stay fixed, since the return seam is outside the shell arc. The transformed transverse list at interval l is exactly the rotation of \(R_l\) from §1. In particular the \(54s^2\) list would be insufficient if working on all D.

At fixed \((H,w)\) and variable q one recovers original X by using w for the rails, and applying the inverse transverse rotations separately on the recorded transverse tuples. Thus any \(g\in\mathcal V_l\) becomes a function of all shifts whose dependence on \(q_l\), with the rest fixed, lies in \(\mathcal T_k\). All combinations of shifts have positive posterior mass. To justify (3) at this conditioning, take the intersection of the full-measure conditions over the finite choices of shifts. The transformation with all shifts zero already gives the desired common representative.

The posterior of the shifts at \((H,w)\) is the uniform prior times the Wilson density evaluated at \(z'=w+q\), then normalized. It **factors over intervals**. A face involving two moving j links uses them at the same j step. Thus no action factor contains moving variables from distinct intervals. Within one interval color the rails by transverse parity. Given the opposite color, the weight factors over these sites. The one-rail dependence is
\[
       v(x)=\exp(\rho\cos(x-\phi)),\qquad
           x=\pi q_i/h,\qquad 0\le\rho\le 6\beta h,                \tag{4}
\]
since each of the h steps involves six plaquettes, none containing another moving step of the same rail. The tilt can depend on all the fixed variables.

### 3. Relative quadrature for a strongly tilted circle

For a trigonometric polynomial u of degree at most k, put \(J(u)=\int v|u|^2\,dx/(2\pi)\) and \(J_p(u)\) its h-point grid average at \(x=\pi q/h\) with parity p. Uniformly in (4) we claim
\[
        |J_p(u)-J(u)|\le C e^{-a/8} J(u)                            \tag{5}
\]
for \(a\ge 8,\ k\le a/1024\).

Set \(t=1/(4b)\) and \(V=\log v\). At each real x choose a sign \(\sigma\) with \(\sigma V'(x)\ge0\). For \(k\ge1\) interpolate \(e^{ikz}u(z)\) as a polynomial in \(e^{iz}\) at the \(2k+1\) points
\[
                  x_j=x+\sigma j t/(2k),\qquad 0\le j\le2k .
\]
On this arc \(V(x_j)\ge V(x)-\rho t^2/2\) by the real second derivative bound. At \(z=x\pm\mathrm i t\) numerator chord lengths of the Lagrange factors are at most \(3t\). Denominator distances between nodes i and j are at least \(t|i-j|/(\pi k)\). Hence after undoing the factor \(e^{ikz}\) the sum of absolute interpolation coefficients is bounded by
\[
       e^{kt}(3\pi k)^{2k}\frac{2^{2k}}{(2k)!}
                \le e^{kt}100^{2k}.
\]
For each fixed \(\sigma\) their absolute values are independent of x by simultaneous rotation. Use weighted Cauchy on the interpolation formula and integrate in x separately for the two signs. For each node the real translation and the arc comparison bound its integral by \(e^{\rho t^2/2} J(u)\). Consequently
\[
   \int v(x)|u(x\pm\mathrm i t)|^2\,\frac{dx}{2\pi}
            \le 2 e^{2kt+\rho t^2/2}100^{4k} J(u).
\]
The same bound holds for constants directly.

For a nonzero Fourier coefficient at frequency \(rh\), shift the contour of \(v(z)u(z)\overline{u(\bar z)}\) by t with the decaying sign. We have \(|v(x\pm\mathrm i t)|\le v(x)e^{\rho(\cosh t-1)}\). Cauchy on the two shifted polynomials bounds the coefficient by
\[
     2J(u)\exp[-|r|ht+\rho(\cosh t-1)+\rho t^2/2
                                       +2kt+4k\log100].
\]
These coefficients sum absolutely over nonzero integer r. At \(|r|=1\) the exponent is at most \(-a/8\) by \(ht=a/4,\ \rho\le bh,\ \cosh t-1\le0.51t^2\) and the bound on k. The other multiples give a geometric tail. The two grids use the same multiples with factors of modulus one, proving (5).

Polarizing (5) as an operator bound relative to the continuous positive form shows that changing parity changes the bilinear form by at most \(C e^{-a/8}\) times the product of the two norms at the starting grid, once a is sufficiently large. In particular the linear functional of integration on the changed grid with weight v, divided by the **starting** grid mass, has a Riesz representative within \(C e^{-a/8}\) of the constant 1 in the starting normalized weighted norm.

### 4. One interval and the closed sum

Condition on \((H,w)\). In one interval let \(J_{pq}\) denote integration at parity p on the black rails and q on the white ones against the product grid probabilities times the Wilson weight of the interval, without normalization. The true posterior uses \(J_{00}+J_{11}\) divided by its mass.

At fixed opposite color, the change of grid on the active color has a product of the one-variable representatives just proved. Its distance from 1 in the starting conditional second norm is at most
\[
              (1+C e^{-a/8})^M-1\le C'M e^{-a/8}
\]
by tensor expansion and \(a\ge C\log(2M)\) with a sufficiently large constant. This holds for all polynomials of the indicated degrees including arbitrary mixed terms, by product representation and linearity.

Change black from \(J_{00}\) to \(J_{10}\) and white from \(J_{11}\) to \(J_{10}\), evaluating the same polynomial on the intermediate grid. Apply Cauchy over the unchanged color as in SEED71qv §3. For \(g\in\mathcal T_k\) this gives
\[
   |J_{00}(g)-J_{11}(g)|
     \le C M e^{-a/8}
           \sum_{p=0,1}\sqrt{J_{pp}(1)J_{pp}(|g|^2)} .
\]
After normalization, the projection of \((-1)^{p(q_l)}\) onto \(\mathcal T_k\) in the true conditional law of interval l has norm at most \(C M e^{-a/8}\).

Let \(P_l\) now be this test-space projection in factor l tensored with the identity on all other factors. These projections commute by §2. The projection onto the sum of their ranges is \(P_*=1-\prod_l(1-P_l)\le\sum_l P_l\). Consequently
\[
          \|P_* S\|_{2\mid H,w}^2
                       \le C N M^2 e^{-a/4}.
\]
Any sum of tests from the visible spaces lifts into that range. Conditional Cauchy and then ordinary Cauchy give
\[
       |E[Sg]|\le C\sqrt N M e^{-a/8}\|g\|_2
                       \quad(g\in\textstyle\sum_l\mathcal V_l).
\]
By continuity and \(E[Sg]=E[mg]\) this proves (1), with slack in the exponent. Unused leftover steps beyond the N intervals are unrestricted in every test. No shorter interval was priced at length h.

### 5. A signed approximation target

The true log odds \(\Lambda=\log[(1+m)/(1-m)]\) are bounded by \(108\beta s^2\) by SEED71d (5). For every \(g\in\mathcal V\),
\[
   2E m^2\le E[m\Lambda]
    \le C\sqrt N M e^{-a/8}\|g\|_2+ E|\Lambda-g| .                \tag{6}
\]
The first inequality follows from \(m=\tanh(\Lambda/2)\).
 One can also use the log odds clipped to \([-2,2]\), since outside this interval \(2|m|\ge2m^2\). Thus a vanishing mean absolute approximation error with polynomial second norm at a compatible interval length suffices. A particular case takes sums of arbitrary functions of the raw longitudinal links, B, and the transverse links outside at least one open interval per summand. This permits complete readings of the other intervals even if they share endpoints or are used jointly.

## Not done / not checked

**GAP:** No upper bound is established here on the remaining simultaneous component of m or on the approximation error for the signed log odds in (6). Products of terms that separately omit an interval can use every interval. The precise remaining component is in the norm of the true visible law. A continuum gap does not follow.

## Resume here

Estimate a contribution to that remaining component in the true Wilson integral. A term using all intervals requires a bound beyond the sum theorem.
