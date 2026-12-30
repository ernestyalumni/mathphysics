# YM-SEED71qvzxoy. A positive one-cut estimator of the physical excited count threshold

## Result

Keep the original four-dimensional periodic SU(2) Wilson law and the raw link convention of SEED71qvzxot (OT). Use the same spatial box \((2m)^3\) at both time periods, \(t=\beta\ge1\), \(V=(2m)^3\), \(N=3V\), even \(m\ge6\). Let \(Z_j=\operatorname{Tr}T^j\),
\[
      H= Z_{2m}/Z_m^2,\qquad \zeta=1-H,\qquad K_m=-\log H,\qquad
      S_m=Z_m/\|T\|^m-1,\qquad D=N t^{-3/2}.
\]
The physical regime here is \(\log m\asymp t\to\infty\). OX uses normalized odd operators. To test the thermal threshold directly one can instead use a single exchange cut and an observable that just counts switched links. For any fixed \(A>0\), \(m^{-A}\le\epsilon\le1/4,\ 0<\delta\le1/4\), one can estimate H with additive error \(\epsilon\), with failure probability at most \(\delta\), using
\[
           O_A\big(D\log(2+t)\,\epsilon^{-2}\log(1/\delta)\big)       \tag{1}
\]
independent equilibrium samples from specified positive ensembles. No reciprocal of \(\zeta\) or H enters. A sample is one whole field with flags, not one link update. The cost to generate a sample is open. Section 4 gives a version with explicit finite constants independent of the geometric estimate, paying N in place of D.

The deterministic signed integral in §3 is also a sufficient test. For example a limiting upper bound \(\log(18/17)\) on the truncated log ratio with vanishing tail error implies
\(\limsup S_m\le17-12\sqrt2<.030\) and \(\limsup K_m\le\log(18/17)<.061\) by OT §1. No such physical bound is asserted.

**Conjectured** paper proof under the program convention. **Source-claims** for the transfer and OS (1). Related local work includes R13 on the half-cylinder exchange ratio, R15 and R66 on staged joins, R461 and R465 on local center signs, and OT on two variable cuts. The present family uses independently selectable link identifications at only one cut and integrates their **total count**. The signed response retains the full kernel of the original spatial box.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3b211b717 "$N" | grep -E 'SEED71qvzx(o[s-x]-)|R(13-replica|15-|66-|461-|465-)'
~~~

## 1. The one-cut field

Write \(\rho=T^m/Z_m\), and \(S_J\) for the swap between replicas on raw spatial link subset J. Define
\[
    c_J=\operatorname{Tr}[(\rho\otimes\rho)S_J]
             =\operatorname{Tr}[(\operatorname{Tr}_{J^c}\rho)^2].
\]
The second identity follows by tracing separately on J and its complement in product bases, or by finite-rank approximation in trace norm. Thus \(0\le c_J\le1,\ c_\varnothing=1,\ c_{\rm all}=H\). The physical subspace is embedded in the raw product space before taking the partial trace. Do not gauge fix a different tensor product for each J.

Take two time-m cylinders. Integrate their initial spatial arrays and use their J-exchanged arrays at the terminal ends. Keep the two sets of time links and every interior link. Give half magnetic weight to each copy of a boundary slice on each side, including the **exchanged** terminal arrays. The integrand \(h_J(U)>0\) integrates to \(Z_m^2 c_J\) against common product Haar dU. The all-exchanged closing describes a single ordinary time-\(2m\) ring. Each link flag changes only finitely many plaquettes near this one join. Spatial half weights there cannot in general be dropped.

With \(n=|J|\) put
\[
 F(x)=\sum_J e^{xn}c_J,\quad
 G(x)=\sum_J e^{xn}c_{J^c}=e^{Nx}F(-x),\quad f=\log F,\quad g=\log G .
\]
The positive samplers use weights \(h_J e^{xn}\) and \(h_{J^c}e^{xn}\) respectively. The latter may use the same code with field \(-x\) and count \(N-n\). For \(x\le0\), \(F\ge G\) since
\[
 F-G=2\operatorname{Tr}\left[
   \Pi_-(\rho\otimes\rho)\prod_{i=1}^N(I+e^x S_{\{i\}})\right]\ge0 .
\]
The commuting single-link factors are positive semidefinite. The other operator is positive as it is the restriction of the positive pair to its odd sector, extended by zero. In particular \(f(0)=g(0)\).

## 2. Size on the physical sequence

There is a constant C with
\[
                      f(0)\le C D .                                 \tag{2}
\]
Indeed by OU §1, \(c_J\) and \(c_{J^c}\) are at most \((C_1 t^{-3/2})^r\) for r disjoint mixed faces, since a positive state of unit trace has purity at most its operator norm. The count in OT §3 applies. For clarity, a mixed face is a spatial elementary plaquette whose four flags are not constant. Join mixed faces sharing a vertex. A component of j faces has at least \(\max(1,j/C_2)\) disjoint witnesses, by bounded incidence. Different components have disjoint vertices. The specified mixed set of b faces permits at most \(2\cdot64^b\) flag arrays by deleting at most six raw-link graph adjacencies per face from a connected graph. At fixed root the number of connected sets of size j is bounded by \(C_3^j\) by a tree tour. Therefore one component costs in total at most
\[
 N\sum_{j\ge1}(64 C_3)^j(C_1t^{-3/2})^{\max(1,j/C_2)}
                       =O(D)
\]
for all sufficiently large t. Exponentiate this sum, dropping compatibility and retaining the factor two for the global flag choice. This gives (2).

There is a relative version for the odd difference. If r faces have ordered fresh transitions as in OW, then
\[
                  |c_J-c_{J^c}|\le \zeta (C_4t^{-3/2})^r.          \tag{3}
\]
Here and below the zero-witness case costs exactly one in the majorant. To see this put \(L=T^{m/2}\otimes T^{m/2}\), \(\Omega=\Pi_-L/Z_m\). The difference is \(2\operatorname{Tr}(\Omega^2 S_J)\). Write this as the correlation of the signed kernel and the same kernel exchanged on just its X argument, with factor two. Use the weighted involution inequality of OW §3 at X only. The tilted expectation under \(2|\Omega|^2/\zeta\) is at most \(2^{3r/2}(2/\zeta)^{1/m}\) by one marked factor in OW §1. Independent gauge integration at fresh transitions in the reciprocal weight gives \(J_0(t/2)^r\). The uniform spectral floor of OW §2 absorbs the extra factor into the base when \(r\ge1\). The case \(r=0\) follows by the unit norm of the swap. No pointwise ordering of each pair \(c_J,c_{J^c}\) is required.

## 3. A signed mean at fixed coupling

At field x let \(\mu_F,\mu_G\) be the two expected counts, and let \(\chi\) be the sum of their variances. Then
\[
 L_B=f(-B)-g(-B)=\int_{-B}^0(\mu_G-\mu_F)\,dx\ge0,\qquad
 \chi=f''+g'',\quad |\partial_x(\mu_G-\mu_F)|\le\chi .              \tag{4}
\]
For any \(B>0\) we have
\[
 |e^{-L_B}-H|\le (1+e^{-B})^N-1 .
\]
Indeed both \(F(-B)-1\) and \(G(-B)-H\) are between zero and that last number. Subtract H after dividing by \(F(-B)\ge1\). Even the error relative to \(\zeta\) tends to zero for \(B-\log N\to+\infty\), by (3) at \(r=0\) applied to the terms of \(F-G\), and division by F. Choose \(B=\log(16N/\epsilon)\) for absolute error below \(\epsilon/4\).

For \(a>0\), integration by parts gives
\[
 \int_{-B}^0(a-x)\chi(x)\,dx
   =aN-(a+B)(f'+g')(-B)+2f(0)-f(-B)-g(-B)
   \le aN+2f(0)+L_B .                                             \tag{5}
\]
This uses \(f'(0)+g'(0)=N\), nonnegative expected counts and \(f(-B)\ge0\). In particular \(a=D/N\) makes the right side \(O(D)+L_B\). Even when H is very small, the error analysis below charges the extra \(L_B\) against the larger contrast being tested.

## 4. Independent stratified estimator

Take \(U\ge\max(1,aN+2f(0))\), a known upper estimate, and
\[
                 \eta=\epsilon^2/(4096 U).
\]
Start at zero, subdivide toward \(-B\) so that \(a-x\) grows by the factor \(1+\eta\) at each cell, clipping the last. On a cell I of length l draw x uniformly, then one independent equilibrium count from each ensemble at that x. Sum \(l(n_G-n_F)\) over cells with independent randomness. The resulting \(\widehat L\) has mean \(L_B\).

The conditional variance contribution on I is \(l\int_I\chi\). The conditional mean ranges over an interval of length at most \(l\int_I\chi\) by (4), so its variance is at most the square of that number. Since \(l\le\eta\min_I(a-x)\), the full bound is
\[
     \operatorname{Var}\widehat L
       \le \eta(U+L_B)+\eta^2(U+L_B)^2 .                            \tag{6}
\]
By Chebyshev, except with probability below \(1/8\),
\(|\widehat L-L_B|\le\epsilon(1+L_B)/8\).
Indeed the failure probability is at most \(64/4096+64\epsilon^2/4096^2\), since \(U\ge1\). Then \(e^{-\max(0,\widehat L)}\) differs from \(e^{-L_B}\) by at most \(\epsilon/2\). For \(L_B\le1\) use Lipschitz constant one. For \(L_B>1\) the entire intervening segment lies above \(L_B/2\), and \((1+L_B)e^{-L_B/2}\le2\). Add the truncation error of §3. Take the median of independent estimates, using an odd number at least \(8\log(1/\delta)\). The binomial tail bound gives failure probability below \(\delta\).

Each repetition uses
\(2\lceil\log(1+B/a)/\log(1+\eta)\rceil\)
samples. With \(a=D/N\), (2) permits \(U=C'D\) for large t, giving (1). This form requires a valid C'. For a completely explicit finite prescription one can instead set \(a=1,\ U=3N\), since \(F(0)\le2^N\). This gives \(O_A(N\log(2+t)\epsilon^{-2}\log(1/\delta))\) samples on the matched scale. For known upper bounds on individual sample total variation errors, uniformly conditional on preceding history and the requested x, their sum is an additive failure allowance by sequential coupling. This last allowance has to be paid for actual approximate draws.

An observed lower confidence endpoint for H above \(17/18\) would test one finite geometry only. For a sequence the deterministic premise remains the signed bound in (4), or an equivalent estimate on the actual Wilson laws. The variance proof does not license treating consecutive states of a Monte Carlo chain as independent.
