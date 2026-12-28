# YM-SEED50. The common middle reading and the Wilson corner channel

## Result

At a middle skin the two adjacent crossing orbits share an exact reading I. With n sites per direction on the previous cube, the graph for I has
\[
                         16n^3-6n^2+1
\]
group arguments after a tree choice, before root conjugation. This is the whole common sigma field up to completion. Given I the direct Wilson coupling between the remaining readings has just \(6n^2\) plaquette factors. Neither side message is discarded. The area of the common part still has order \(n^3\).

Section 4 applies the split to the two actual centered Gram factors of SEED49b. It retains both spectral tail prices. In particular an estimate of the corner contribution alone cannot certify the physical test.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED39, SEED41 and SEED49b. The PI's review of SEED49b supplied the centered product error and the two-filter inequality. Two author-side readers checked the split graph, corner factors, conditional correlation and Gram comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED39-cycles SEED41-annuli SEED49-normalized-annuli SEED49b-two-sided
do
    git show dcda8bac5:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Split the lower vertices

Work on the ordinary periodic SU(2) Wilson field of SEED49. Take a middle skin \(S_i\), \(1\le i<s\). Translate \(D_{i-1}\) to \([1,n]^4\) and \(D_i\) to \([0,n+1]^4\), \(n=s+2i-2\). Denote by R the orbit of the exterior paths of the inner crossing and by L the orbit of the interior paths of the outer crossing. In SEED39 notation these are \([R_{i-1}]\) and \([L_i]\). By SEED39 §4, L is equivalent to the orbit of all tangential links t of the middle cube.

The inner crossing graph has lower vertices x in \([1,n]^4\) with at least one coordinate 1 and upper grids \(P_a=\{x+e_a:x_a=n,\ x\in[1,n]^4\}\). At each lower x make a separate copy \((x,a)\) for each \(x_a=1\). A type-1 edge based on the lower facet a uses these copies at both lower endpoints. Keep the upper endpoints unchanged. The graph remains connected. Each lower grid is connected to every upper grid of a different direction by its last steps, and each upper grid is connected. There are \(8n^3\) vertices and the original \(24n^3-6n^2\) edges. This gives the stated cycle count.

Define the normal links
\[
                     u_{xa}=U_a(x-e_a),\qquad x_a=1 .
\]
Use forward orientation on the type-1 edge from x to \(x+e_b,\ b\ne a\), reversing the listed product if needed. The exterior transport is
\[
       u_{xa}^{-1}\,U_b(x-e_a)\,U_a(x+e_b-e_a).
\]
At a lower terminal the last factor is \(u_{x+e_b,a}\). At an upper terminal (\(x_b=n\)) the last factor is tangential to the upper b facet. Remove the first normal and any last **lower** normal, keeping the upper turn. Denote the resulting split list by T, also retaining all type-2 and type-3 exterior transports. Those upper transports are tangential. The split vertex \((x,a)\) is now physically \(x-e_a\). All these split vertices and upper vertices are distinct. Thus \(I=[T]\) is a function of L. It is also a function of R. Indeed splitting the orbit list for R allows a gauge at each copy, so the removed normals act just by independent vertex rotations on the split list.

Each edge of T has a private tangent. For type 1 use \(U_b(x-e_a)\), starting on a lower face with other coordinates in \([1,n]\). This is distinct from every upper turn. On the upper grids use the type-2 tangents, and for type 3 one of the two upper rim steps beyond the grid. The steps used by different type-3 edges are distinct. Thus the edge list has full support and product Haar as its reference image from independent tangential links. The true Wilson density need not factor there.

### 2. Keep the exact conditional law

Write \(\mathcal R(T,u)\) for the R orbit obtained by reattaching the lower normals on T and identifying the copies of x. The surplus of the original R cycle count over the split count is
\[
                 4n^3-[n^4-(n-1)^4]=6n^2-4n+1.
\]
Indeed common right multiplication of the \(u_{xa}\) at x is invisible to the orbit. One may keep all the u coordinates with this redundancy.

For \(x_a=x_b=1,\ a<b\), define the tangential turn
\[
      Q_{xab}(t)=U_b(x-e_a-e_b)^{-1}U_a(x-e_a-e_b)
\]
from \(x-e_a\) to \(x-e_b\). The other route is \(u_{xa}u_{xb}^{-1}\). These turns require L beyond the split list. At fixed t the conditional law of u is proportional to
\[
  F(\mathcal R(T,u))
    \exp\left(\beta\sum_{x,a<b:\,x_a=x_b=1}
           Q_{xab}(t)\cdot(u_{xa}u_{xb}^{-1})\right)\prod du_{xa}.
                                                                    \tag{1}
\]
Here \(F\) integrates **all** inner positive anchors of \(D_{i-1}\) with their own action and the factors crossing that cut. By SEED39 (1) it depends only on the exterior path list. Gauge averaging on the inner variables makes it a function on R. All factors exterior to \(D_i\), including the outer crossing after integration, use L alone as far as the middle is concerned. The outgoing leaves of this skin do not enter (1).

To check the remaining plaquettes directly, a normal \(u_{xa}\) in directions a,b occurs at base \(x-e_a\) or \(x-e_a-e_b\). The first always crosses the inner cut because x is an inner anchor. The second crosses unless \(x_b=1\), when it is exactly the square of the two routes above. It is counted once for each unordered pair and each choice of the other two coordinates, giving \(N_c=6n^2\). All factors use the fundamental quaternion dot product and the constant action offsets cancel under normalization.

For precision in conditioning, first choose a measurable tangential representative at each L. The conditional R law obtained by (1) is independent of the choice by a gauge change of the normal variables. Now put T in a fixed representative of I by rotations at the split and upper vertices. Use the same split rotations on the left of each u and on both ends of Q. This leaves the R orbit and every dot product unchanged. The rotations may be chosen from the tangential data alone by a tree gauge and a choice of common conjugation. For example align the first nonzero imaginary part and then the first independent perpendicular component, completing unused axes measurably. This handles even degenerate lists. In these frames T depends only on I, and the rotated turns, denoted by Q, are functions of L.

Consequently at fixed I the joint sampling law of L and the reattached u is a product of two finite measures tilted by the exponential in (1). The u measure is \(F(\mathcal R(T,u))\,du\) with T now fixed. The other measure is the true conditional law of L given I **divided by the u integral in (1)** in these frames. The division is crucial. All factors are positive and bounded above and below at fixed regulator by compactness of the field and the finite Wilson action. In particular this is a representation of the true pair, with R read from the u side. A product-Haar assumption on the physical middle skin would give a different pair.

### 3. What remains after the common projection

Let P be conditional expectation onto I in the true middle space. On the orthogonal complements in the R and L subspaces the conditional correlation is bounded by
\[
     |\langle f,g\rangle|\le \rho\|f\|\|g\|,\qquad
     f=f(R),\ g=g(L),\quad Pf=Pg=0,\qquad
                      \rho=\tanh(\beta N_c).                       \tag{2}
\]
At fixed I the log cross-ratio of the two-sided density in (1) has absolute value at most \(4\beta N_c\), by taking the dot product of the two differences on each term. This holds in both directions and is independent of the side measures. For two probability rows whose likelihood ratio lies between a and b with \(b/a\le e^\Delta\), their TV is at most \((1-a)(b-1)/(b-a)\le\tanh(\Delta/4)\). Use the chord bound on the positive part above one and maximize at \(a=e^{-\Delta/2}, b=e^{\Delta/2}\), with identical rows trivial. Thus each conditional map contracts oscillation by at most \(\rho\). The round trip contracts it by \(\rho^2\). This is a compact positive semidefinite operator on the conditional probability space since the density relative to the conditional marginals is bounded. Every nonzero eigenvalue has a bounded eigenfunction. Applying the oscillation estimate to nonconstant real eigenfunctions gives the squared norm bound on centered functions. The result for complex functions follows from the same spectral bound. Integrate over I and apply Cauchy–Schwarz. Since R is read from u, (2) follows.

In particular the intersection of the two completed sigma fields is exactly I. Subtract the I projection of any bounded common function and apply (2) to that residual twice. Its norm vanishes since \(\rho<1\) at each finite size. The norm bound before removing I equals one even on centered functions, since the common reading has nonconstant loop traces. At growing \(\beta n^2\) the numerical estimate on the complement is weak.

### 4. Actual filtered alignment with both tails

Use the SEED49b annular product with \(S_i\) included strictly between the two ends. Write \(P_R,P_L\) for conditional expectation onto the indicated readings in the true middle law. The exact incoming product is unchanged on multiplying by \(P_R\) on its right. The exact outgoing product is unchanged on multiplying by \(P_L\) on its left. Indeed the conditional distribution of the inner region given the middle depends only on its exterior paths by SEED39 (1), and the analogous statement holds on the outer side. The output and input orbit projections respectively reduce these paths to R and L. At a shared vertex, averaging the raw middle argument acts on the path endpoints by the vertex gauge, so this statement also holds for the neighboring step itself.

In the centered constant repairs of SEED49b (6), insert these **same true conditional projections** at that interface. Keep constants on the full spaces. Call the two resulting centered products A and C in order, so \(A=A P_R,\ C=P_L C\). Set
\[
 D=A^*A,\qquad E=CC^*,\qquad
 D_\alpha=D^2(D+\alpha I_{\rm op})^{-1},\quad
 E_\gamma=E^2(E+\gamma I_{\rm op})^{-1},\qquad \alpha,\gamma>0 .
\]
These finite positive contractions act on the same true middle space. The filters retain the indicated ranges. At total normalized error \(\eta=\sum_j\eta_j\) of SEED49b,
\[
       G\le 3\zeta+\operatorname{tr}(DE),\qquad
       \zeta=\prod_j(1+4\eta_j)-1\le e^{4\eta}-1 .                  \tag{3}
\]
For clarity, expand the two constant-removing factors on each step error. Taking absolute values inside the kernel gives four terms bounded by compositions of positive constant projections or identities with the original absolute error operator. This costs \(4\eta_j\) and bounds the absolute repaired operator by \(1+4\eta_j\) in norm. The inserted conditional expectations are positive contractions. The product telescope therefore costs at most \(\zeta\) in integrated absolute mass, including at the extra insertions. Clipping the signed end kernel \(1+\operatorname{ker}(AC)\) to its positive part gives mass at least one and second moment at most \(1+\|AC\|_{\rm HS}^2\). The slope and harmonic-mean comparison of SEED49b (8) gives (3) since \(\|AC\|_{\rm HS}^2=\operatorname{tr}(DE)\).

With \(P^\perp=I_{\rm op}-P\), put
\[
 \begin{split}
  T_I&=\operatorname{tr}(P D_\alpha P E_\gamma P),\\
  d_\perp&=\operatorname{tr}(P^\perp D_\alpha),\qquad
  e_\perp=\operatorname{tr}(P^\perp E_\gamma).
 \end{split}
\]
Then
\[
 \boxed{\ G\le 3\zeta+
    \left(\sqrt{T_I}+\rho\sqrt{d_\perp e_\perp}\right)^2
         +\alpha\operatorname{tr}E+\gamma\operatorname{tr}D_\alpha .\ } \tag{4}
\]
First separate \(\operatorname{tr}((D-D_\alpha)E)\) and \(\operatorname{tr}(D_\alpha(E-E_\gamma))\). The scalar filter remainder is bounded by its parameter, giving the two final terms. Next split
\(\sqrt{D_\alpha}\sqrt{E_\gamma}\) by inserting \(P+P^\perp\). The squared Hilbert–Schmidt norm of the first part is \(T_I\). For the second use orthonormal bases on the two sides. Each matrix element is the inner product of an R and an L vector after removing I. Apply (2), square and sum. The Hilbert–Schmidt triangle inequality gives (4). It does not assume a favorable sign of the cross term.

One may replace \(e_\perp\) by \(\operatorname{tr}((P_{I,Q}-P)E_\gamma)\), where \(P_{I,Q}\) conditions on I and the rotated turns of §2. Indeed the posterior of u given L uses only these arguments. Thus the complementary L vector can be projected there before (2). The signed middle matrix can also use (1) directly, retaining cancellations. The test still needs both trace tails. For example a full right side below \(13\cdot10^{-6}\) suffices at \(\epsilon=1/150000\) for the SEED49 first mask.

## Not done / not checked

**GAP:** Neither the common alignment nor the conditional remainder and the two tails are bounded at the required size. The large common reading prevents a strict uniform angle on the full centered interface spaces by geometry alone. This does not prove that the transported Gram factors occupy those directions. At fixed physical width keep the issued coupling and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at the given outer index and then the same outer returns. No further mask or continuum conclusion follows.

## Resume here

Test actual occupancy of the shared upper tangent data by two-sided Wilson probes. Separate growing short lattice distances from distances comparable to s.
