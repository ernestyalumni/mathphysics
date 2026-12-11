# From one seed to arbitrary periodic boxes at fixed coupling

**Conjectured under the program's paper-proof standard.** Assume the periodic isotropic SU(2) Wilson hypotheses and the one-scale seed of YM-R119, at a *fixed* bare coupling and integer lattice side \(t\). Write \(\kappa(t)\le\kappa_0\le1/80\), \(\theta=40\kappa_0\le1/2\), and let \(\omega\) be the limit on dyadic tori given by YM-R119, Theorem 3. Let \(x\) be any four integer periods, \(m=\min_i x_i\ge64t\). For bounded local \(f\), with coordinate extent at most \(m/4\) in each direction and read with the same embedding in each box,
\[
       |\langle f\rangle_x-\omega(f)|
          \ \le\ 4\,000\,000\,\|f\|_\infty\,\theta^{m/(4t)}. \tag{1}
\]
The constant is deliberately loose. The bound is independent of the largest period, and includes odd periods. The assertion is about periodic states of a single lattice theory. It implies convergence for all rectangular periodic thermodynamic sequences with diverging minimum side, to the same state already constructed by YM-R119. That state's existing clustering and area-law conclusions then apply to this limit. The argument does not address other boundary conditions, a change of bare coupling, or uniqueness of continuum theories.

## Three scalar estimates

Let \(D_i\) double a side, \(g(X)=\log Z(X)\), \(p_i(X)=2g(X)-g(D_iX)\). For each fixed choice of the other sides, \(Z(k)=\sum_a\lambda_a^k\) is the ordinary trace of powers of **one** nonnegative operator, including all multiplicities. The following estimates also hold with any subset of the sides frozen, including at non-dyadic integers.

1. \(p_i\ge0\), \(p_i(D_iX)\le p_i(X)\). The first is the unnormalized Schatten norm comparison. The second follows from convexity of \(g(k)\): \(3g(2k)\le2g(k)+g(4k)\). For \(i\ne j\) the exact exchange identity gives \(p_i(D_jX)=2p_i(X)+p_j(X)-p_j(D_iX)\le2p_i(X)+p_j(X)\). Thus one doubling increases the maximum cost *over active coordinates* by at most a factor of three. No bound on a frozen direction is needed.
2. If \(p_i(X)\le1/9\), then \(p_i(D_iX)\le p_i(X)^2\), using the sharper one-direction collision estimate \((29/50)p_i(X)^2\) of YM-R56. This step uses the cost before doubling the same direction.
3. Suppose all \(d\) active coordinates have length \(h\), and \(E=\max_{\rm active}p_i(X)\). Freeze one of them, \(j\), at an arbitrary integer \(b\in[2h,4h]\), keeping the remaining active coordinates equal to \(h\). Their new maximum cost is at most \(13E\). Indeed for \(i\ne j\) both \(Z(X)\) and \(Z(D_iX)\) are ordinary traces in coordinate \(j\). The unnormalized power sum has \(g(v)/v\) nonincreasing in its period \(v\). At the new period,
\[
 p_i(X_{j=b}) \le {b\over h}
  \left[p_i(X)+\tfrac12p_j(D_iX)+\tfrac14p_j(D_jD_iX)\right]
 \le 4(1+3/2+3/4)E=13E. \tag{2}
\]
The first comparison uses \(g_X(b)/b\le g_X(h)/h\) in the positive term and \(g_{D_iX}(b)/b\ge g_{D_iX}(4h)/(4h)\) in the subtracted term. Expanding the latter cost at \(h,2h,4h\) gives the bracket. The seed is needed later for absolute smallness; (2) does not claim the sharp pure factor \(b/h\) for the single cost.

For fixed frozen periods \(F\), denote the active cube maximum by \(E_F(h)\). If \(27E_F(h)\le1/9\), then
\[
 E_F(2h)\le 9^{d-1}E_F(h)^2\le729E_F(h)^2. \tag{3}
\]
For a given \(i\), first double each of the other \(d-1\) active sides; step 1 puts its cost at most \(3^{d-1}E_F(h)\). Double \(i\) last and use step 2. This order can be chosen separately for each output cost, because the partition function depends only on the final shape.

## The observable comparison

Fix other periods, possibly off-grid, and a direction in which the support has extent \(s\le h\). For time period \(b\ge2h\), let \(K_f\) denote the insertion between the outer slices of the support, as in YM-R119, Lemma 1. Its matrix elements have norm bound \(\|K_f\|\le\lambda_0^s\|f\|_\infty\) from pointwise positivity. Its vacuum term \(\bar f=\langle\psi_0,K_f\psi_0\rangle/\lambda_0^s\) is the same for all periods being compared, as the other three sides are fixed. Set \(u_h=\sum_{j>0}(\lambda_j/\lambda_0)^h\). Then \(u_h\le e^{p(h)}-1\), since \(u_{2h}\le u_h\). For \(p(h)\le1/5\) the top eigenvalue is simple. In the periodic trace the excited numerator is bounded in absolute value by \(\|f\|_\infty u_{b-s}\), after dividing out \(\lambda_0^b\). The denominator \(1+u_b\) is at least one. Hence
\[
 |\langle f\rangle_b-\bar f|
 \le \|f\|_\infty(u_{b-s}+u_b)\le 2\|f\|_\infty u_h.
\]
For any two periods \(b,b'\ge2h\), with all other sides the same,
\[
 |\langle f\rangle_b-\langle f\rangle_{b'}|
 \le 4\|f\|_\infty(e^{p(h)}-1)\le8\|f\|_\infty p(h).
 \tag{4}
\]
The transfer formula always has a positive length of empty corridor. The vacuum vector may change when a different axis or different transverse sides are used at the next comparison. The triangle inequality only compares the two expectations of each individual step.

## Growth of the boxes

Choose \(s\) to be the largest dyadic multiple of \(t\) with \(2s\le m\). Then \(m/4<s\le m/2\) and \(s/t\ge32\). Start at the periodic cube \(C(2s)\) with all four directions active and baseline \(h=s\). At every stage the actual lengths of active directions are \(2h\); frozen lengths already have their desired final values; the remaining target lengths are at least \(2h\). The support satisfies the hypothesis of (4) at every step. By the second, sharpened bound of YM-R119, Lemma 2, on the active cube \(C(s)\),
\[
 E_0=E_\varnothing(s)\le\theta^{s/t}/40\le 2^{-32}/40.
\]

- If all active targets are at least \(4h\), move every active side from \(2h\) to \(4h\), one at a time. Then change the baseline to \(2h\). To compare any one of these moves via (4), its cost at period \(h\) and the actual transverse sides is at most \(3^{2(d-1)}E_F(h)\le729E_F(h)\), by at most two doublings in each of the other active directions, starting from their length \(h\). The frozen sides stay fixed. Equation (3) bounds the new active cube maximum.
- Otherwise choose an active target \(b\in[2h,4h)\). Change its side from \(2h\) to \(b\) and freeze it. The same comparison applies; if \(b=2h\), the change of the observable is zero. While there are active sides left, (2) bounds their new cube maximum at the unchanged baseline \(h\). After the last freeze the box is \(x\).

For any finite target the process terminates. Within a stage with fixed frozen set, (3) reduces the maximum by at least a factor two per advance whenever \(729E_F(h)\le1/2\). At the start of the stage following \(j\) freezes its maximum is at most \(13^jE_0\), \(0\le j\le3\). This inductively justifies every smallness condition: \(729\cdot13^3\,2^{-32}/40<1/5\), and \(27\cdot13^3\,2^{-32}/40<1/9\).

A full advance has at most four single-side comparisons and the stage ends with one freeze comparison. Summing (4) over the advances with weights \(1,1/2,\ldots\), plus the last freeze, costs at most \(9\cdot8\cdot729\,13^jE_0\|f\|_\infty\) in stage \(j\). This bound stays finite when one side is arbitrarily long. The difference between \(\langle f\rangle_{C(2s)}\) and \(\omega(f)\) is at most \(24\|f\|_\infty\theta^{s/t}\) by YM-R119, Theorem 3. The total coefficient of \(\theta^{s/t}\) is at most \(24+(9\cdot8\cdot729/40)(1+13+13^2+13^3)<4\,000\,000\). Since \(s>m/4\), (1) follows. If \(\theta=0\), the initial and subsequent costs vanish exactly; the same conclusion follows without dividing by \(\theta\).

## Consequences and limits

YM-R120, item 5, admits one off-grid side of comparable size; its comparison with a vacuum on a fixed transverse slice remains valid. Here the other sides can be frozen at arbitrary periods, because their transfer cost is never requested after freezing. Repeated contraction concerns only the still active directions. This proves a statement about all periodic rectangular **states**, and leaves the sharp cost factor \(b/h\) in YM-R120 open. In particular it does not assert an aspect-independent purity bound in a deliberately short direction with unlimited transverse volume.

The fixed-coupling seed itself, the identification of a physical seed on the original mesh–volume filter, and uniqueness among general Gibbs or continuum states remain open. Extending (1) to the continuum observable hierarchy would require its operator normalizations, the ordering of limits, and the physical support geometry. The estimate above concerns bounded lattice observables.
