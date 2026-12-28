# YM-SEED71qi. Replacing a list of Wilson links by sparse separators

## Result

Use SEED71qh at the genuine one-bit cut \(\mathcal C=(B,D_{\partial,k})\), after the prescribed levels with spacing d have been supplied. Thus \(s\ge\beta\), \(2\le k\le s/2\), \(r=\lfloor\beta^{1/4}/16\rfloor\), \(2\le d\le r/16\). Let \(H_0\) include these readings and any fixed deterministic subset of the earlier restoration list. Select N still unobserved eligible tangents \(V_i\) of SEED71qh, with pairwise periodic maximum distances between tails at least \(10r\). Keep all facet margins there. Use \(A=S\), or the fixed decoder T with its additional support exclusion for every selected box.

Write \(W_i\) for all raw positive links anchored at maximum distance \(3r\) from the tail of \(V_i\). Let \(J_\alpha\) include each index with probability \(\alpha\) independently, independently of the field. Define for any extra reading Z, including its disclosed indices,
\[
 {\cal G}(Z)=E\big(E[A\mid H_0,Z]-E[A\mid H_0]\big)^2,\qquad
                       \epsilon=d^{15}/\sqrt\beta .
\]
For every fixed \(p>1\) and \(0<\alpha\le1\), I obtain
\[
 \boxed{\displaystyle
 {\cal G}(V_1,\ldots,V_N)
 \le {\cal G}(J_\alpha,W_{J_\alpha})
                       + C_p N\epsilon^p/\alpha^{p-1}.}             \tag{1}
\]
This is an upper comparison of joint signed gains. Each selected W is a richer, auxiliary observation of the original field. The argument pays its entire joint gain on the right.

In particular let \(N\le\beta^K\), \(d\le\beta^\zeta\) with \(0<\zeta<1/30\), and \(\alpha=\beta^{-a}\) for \(0<a<1/2-15\zeta\). For every fixed \(M<\infty\) the additive error is \(O_{K,\zeta,a,M}(\beta^{-M})\). This holds also if the random set is replaced by a uniform subset of fixed size
\[
            \min(N,\lceil 2\alpha N+C_M\log(2\beta)\rceil).
                                                                    \tag{2}
\]
For example at \(d=\lfloor\beta^{1/40}\rfloor\), one can take \(a=1/16\). The comparison applies with N any fixed power of \(\beta\) when the separated geometry fits. It avoids a linear charge of \(N\epsilon\) for the original observations. The sizes in (2) count separators, each of which has \(O(r^3)\) raw links.

## Labels

**Conjectured** pending independent review. **Source-claims** for the actual histories, score, fixed-order moments and pole bound. The PI requested an aggregate test retaining all earlier gains and the same-reference Hellinger comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71f-restoration SEED71qg-fixed-moments SEED71qh-early-levels
do
    git show 9326e4db9:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The exact conditional law at one site

Fix i and make any deterministic assignment of all **other** sites to absence, observation of \(V_j\), or observation of \(W_j\). Call the resulting history including \(H_0\) simply H. The same argument allows functions of \(H_0,W_j\) instead of \(W_j\). Write \(I_i\) for the links anchored at distance strictly less than \(3r\) from the i-th tail. Plaquette anchors differ pairwise by at most one in maximum distance. Thus no factor meets both \(I_i\) and the exterior of \(I_i\cup W_i\).

Inside this lift \(H_0\) reads only a deterministic subset \(H_0^i\) of raw tangent and longitudinal links on the plane. To check the assertion, SEED71qh §1 places the target cell, the original P components and their frame chart outside the box. Every local inward normal on a low facet is the sole pivot at its endpoint. No relative product in the restoration list uses it. The pivot itself is unobserved. The other corner products and all unrelated facets are remote. Thus all nonlocal readings in \(H_0\) miss the interior. A is exterior to this box and the other selected sites have disjoint boxes. The extra support condition for T applies to the raw label map, including its framing paths, and T otherwise uses just the original cut. Repeated readings in \(H_0\) and \(W_i\) are harmless.

After fixing \(W_i,H_0^i\), the interior conditional density is proportional to the product of the action factors meeting \(I_i\) on the remaining interior links. The other factors are independent of those links. Conditioning further on observations supported on the complementary variables preserves this kernel. In particular
\[
   {\cal L}(V_i\mid H,W_i,A)={\cal L}(V_i\mid H,W_i)
                           ={\cal L}(V_i\mid H_0^i,W_i).           \tag{3}
\]
A function of \(H_0,W_j\) with \(j\ne i\) is, at fixed \(H_0\), just a function of exterior variables here. All these assertions are for regular conditional laws under the actual periodic field. In particular the right side of (3) uses the **same** prescribed inside pins for every assignment.

### 2. One common forecast before and after the separator

Use the pinned stereographic chart X of SEED71qh for \(V_i\). Let \(P_w,P\) denote its laws given \(H,W_i=w\) and given H respectively, and let \(\gamma=N(\sqrt v B,vI_3)\) be its Gaussian reference in that note. The restricted operator, the moving cochains and all pinned terms and detours in B use only the fixed pattern and local supplied readings of \(H_0\). In particular the reference is unchanged on adding \(W_i\).

Indeed the moving cochains are based at distances at most \(r/8\) and extend at most \(2r\) plus a bounded incidence margin. The root shift is at most d, and the plane detours and all frame paths stay within distance \(3r\) strictly, for large enough \(\beta\). Thus the same integration by parts fixes the extra data at H and \(W_i\). Use \(R_i\) equal to R in SEED71qh §4, constructed at this site with the original \(H_0\) and the full field. Conditional logarithmic Sobolev as in (11) there yields
\[
               2D(P_w\|\gamma)\le E[|R_i|^2\mid H,W_i=w].
\]
The bound also holds for P at H. Both conditional second moments have \(L^p\) norm at most \(C_p\epsilon\), uniformly in the assignment. This needs the pole argument of SEED71qh (12) at the enlarged history. The regular terms are bounded by conditional Jensen from the ordinary \(2p\) moments. For the pole the extra observations miss the link, so the same conditional Haar peak \(C\beta^{3/2}\) follows by mixture given all other links. The cap probability still averages to at most \(C e^{-c\beta/d}\), and the fixed moment strictly between two and three gives the stated conditional bound. Taking a high unconditional moment of the full chart would be invalid.

In the convention \(h^2(P,Q)=\int(\sqrt{dP}-\sqrt{dQ})^2\), use the triangle inequality through \(\gamma\) and \(h^2\le D\). We have
\[
                 \|h^2(P_{W_i},P)\|_{L^p(H,W_i)}
                                            \le C_p\epsilon .     \tag{4}
\]
The same estimate holds in the original group coordinates, since the chart is a common invertible change outside a null set.

### 3. A gain relative to the separator gain

Given H let \(b(w)=E[A\mid H,W_i=w]-E[A\mid H]\). Write \(p_w,p_0\) for densities of \(P_w,P\) in the same coordinates. The i-th gain from X at H equals
\[
       \int\frac{(E[b(W_i)p_{W_i}(x)\mid H])^2}{p_0(x)}\,dx
\]
by (3). Subtract \(p_0\) inside that expectation since \(E[b(W_i)\mid H]=0\). Factor the resulting difference of densities into the difference and sum of their square roots. At each x, \(E[(\sqrt{p_{W_i}}+\sqrt{p_0})^2\mid H]\le4p_0\). Cauchy therefore gives the bound
\[
         4E[b(W_i)^2 h^2(P_{W_i},P)\mid H].                         \tag{5}
\]
The actual denominator was used before any averaging over H.

Let \(g_i^V,g_i^W\) be the expected squared gains for \(V_i,W_i\) respectively on top of this assignment, so \(g_i^W=E b(W_i)^2\). By (4), (5), Hölder and \(|b|\le2\),
\[
                   g_i^V\le C_p\epsilon (g_i^W)^{1-1/p}.           \tag{6}
\]
This uses no smallness of the separator posterior. The same inequality is valid after averaging over any field-independent randomized assignment of the other sites, by concavity.

### 4. Interpolating the entire observation list

For \(x,y\ge0,\ x+y\le1\), assign each of the N sites independently to V, W or absence with probabilities \(x,y,1-x-y\). Assignments are disclosed. Let \(F(x,y)\) be the expected squared posterior of A given \(H_0\) and the assigned readings. This is a finite polynomial in the probabilities, since the conditional law at a deterministic assignment is fixed.

Differentiate one probability factor at a time. The derivative in x replaces absence by V at the differentiated site, leaving the other assignments unchanged in law. By projection orthogonality the change is the gain \(g_i^V\) averaged over those other assignments. The same holds for W. Consequently
\[
    F_x=\sum_i g_i^V,\qquad F_y=\sum_i g_i^W,\qquad
          F_x\le C_p\epsilon N^{1/p} F_y^{1-1/p}.                 \tag{7}
\]
In particular both derivatives are nonnegative, including on the boundary by polynomial continuation. On \(x=1-t,\ y=\alpha t,\ 0\le t\le1\),
\[
     -\frac{d}{dt}F(1-t,\alpha t)
                 \le C_p\epsilon N^{1/p}F_y^{1-1/p}-\alpha F_y
                 \le C_p' N\epsilon^p/\alpha^{p-1},
\]
by maximizing over \(F_y\ge0\). Integrate and subtract \(E[E(A\mid H_0)^2]\) from both endpoints. This proves (1).

For the polynomial-size assertion the error is at most
\(C_p\beta^{K-a-p(1/2-15\zeta-a)}\). Choose p fixed after \(K,M,\zeta,a\) to absorb the desired power. To pass to (2), generate the Bernoulli subset as an independent binomial count of initial entries of a uniform permutation. The binomial moment at \(\log 2\) is \((1+\alpha)^N\le e^{\alpha N}\), giving a tail at most \(\beta^{-M}\) beyond (2) for large enough \(C_M\). Expected posterior squares increase under inclusion and are at most one. This proves the fixed-size version. For a given A some deterministic subset of that size also works by averaging.

### 5. Budgets kept at the original endpoints

Write \(m_0=E[A\mid H_0]\), \(m_c=E[A\mid{\cal C}]\) and \(m_f\) for the terminal posterior given the complete restored shell and the same base. Suppose the selected list is read next. Denote by \({\cal R}_{\rm after}\) the **actual** squared gain from all remaining rows after observing the selected original V list. Then
\[
 E m_f^2\le E m_c^2+E(m_0-m_c)^2+
       {\cal G}(J_\alpha,W_{J_\alpha})
           + C_p N\epsilon^p/\alpha^{p-1}+{\cal R}_{\rm after}.    \tag{8}
\]
Indeed the identity before (1) replaces the two middle comparison terms by \({\cal G}(V_1,\ldots,V_N)\). This uses orthogonality on the original reveal path. No later update is computed at a history with added separator pins. The initial supplied levels, including any earlier restoration data in \(H_0\), are charged in \(E(m_0-m_c)^2\). For S the first term is at most \(u^2\) in SEED71f and \(m_f\) is the full sign posterior by sufficiency. For T retain its initial and terminal errors in SEED71f (4)–(5).

## Not done / not checked

**GAP:** The sparse separator gain on the right is not bounded here beyond the universal sign budget. The comparison does not say that arbitrary sparse exterior pins are harmless. For N of the full physical order the fixed-p error need not tend to zero. Summing the comparison independently over many lists can lose its advantage. The theorem is for separated observations and a deterministic initial history pattern, with fixed physical side at each issued index before the prescribed outer returns. No full sign or continuum gap follows.

## Resume here

Compress the selected separator to a finite label describing its actual one-link forecast. The comparison should keep the true other-site labels throughout the interpolation and pay a local forecast error summed over N.
