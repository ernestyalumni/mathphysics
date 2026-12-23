# YM-GLUE6a. Cubic memory of one ordered Wilson sweep

## Result

For the eight-stage sweep below, the global gauge quotient coefficient with round geodesic link distance has order exactly \(\beta^3\) at small positive Wilson coupling, uniformly on large even tori.
Independent gauges on refreshed stars remove both lower orders, including the conditional normalizers.
A three-square observable has a surviving center coefficient \(\beta^3/64+O(\beta^4)\).
The resulting multiround upper bound is \((C\beta^3)^T\) with an explicit, very large \(C\).
A separate signed transport test works at arbitrary coupling. Its required inequality at \(\beta=11949/5000\) remains open.

## Labels

**Conjectured** pending independent paper review for the new estimates and witness. **Source-claims** for the implication from uniform quotient contraction to lattice clustering and a transfer gap in YM-GLUE6. No numerical evidence or continuum inference.

## Evidence

From the repository root I read the schedule in YM-GLUE4 `1, the two product costs in YM-GLUE5 `2, and the global metric, extension and transfer steps in YM-GLUE6 ``1–6. The source commands print the text to the terminal. This note contains the calculation.

```sh
H=docs/plans/yang-mills-mass-gap
N=$H/notes
git show 236776ce2:"$N/YM-GLUE6-global-transport-clustering.md"
head -110 "$N/YM-GLUE4-averaged-gluing.md"
head -90 "$N/YM-GLUE5-static-domination.md"
git merge-base --is-ancestor 236776ce2 HEAD
```

### 1. Fixed sweep and selected draws

Use unit quaternions, normalized Haar measure and \(w_p=\operatorname{Re}\prod_{\partial p}U\), with inversion against orientation. The exponent is \(\beta\sum_p w_p\). Use even periods and the order
\[
 (0,0),(0,1),(1,0),(1,1),(2,0),(2,1),(3,0),(3,1).
\]
The second entry is the sum of the four anchor coordinates modulo two. Update each indicated positive link by its exact heat bath. Each plaquette sees four distinct stages. Its first two edges are opposite, as are its last two. **Every earliest edge has parity zero and every latest edge has parity one.** Use the unit-sphere geodesic \(b\) on \(S^3\), of diameter \(\pi\), and GLUE6's global cost \(d_b\). Write \(\rho_T\) for the supremum of its output Wasserstein distance divided by the geodesic length of a one-link input change. We take all even periods at least \(32T+24\) unless a fixed period threshold is specified.

Fix the changed link \(l\) and use its anchor as origin for distances. A draw is a node, with arrows from the last writers of the other three edges of each incident plaquette. Include the starting values as initial writers. Select all first-round nodes with anchor at maximum distance at most three, and all their descendants through round \(T\). This selects all children of the initial writer of \(l\). A redraw of a link does not read its previous value. Unselected draws have a common autonomous law. Share their seeds and denote the required common outcomes by \(c\). Conditional on these, the density of the selected outcomes \(y\) is the product
\[
 p_\beta(y)=\prod_{e}
 \frac{\exp(\beta H_e(y_e))}{Z_e},\qquad
 H_e(x)=\sum_{p\ni e}w_p(x,\text{current pins}),\qquad
 Z_e=\int\exp(\beta H_e(x))\,dx .                         \tag{1}
\]
Here \(e\) indexes update events. Dependence on the fixed start and \(c\) is suppressed. Forward closure makes the product normalized even when conditioning on the entire unselected history. The selected anchors lie within \(3+8T\), all necessary ancestors within \(3+16T\), and endpoints within \(4+16T\). The stated periods suffice. Only finitely many start classes and neighboring links are involved.

Joint coupling of the selected outcomes is permitted. To realize it with any fixed measurable independent-seed sampler, sample the seeds of each selected event from their regular conditional distributions given its pins and realized outcome, separately in each history. The marginal disintegration follows by generating the events in time order. Unselected seeds stay shared. No coupling must be adapted to this order.

### 2. Averaging the output of one sweep

For now \(T=1\), so every selected outcome is terminal. Let \(n\) be their number, bounded above by \(N=4(23)^4\) from radius eleven. Average \(p_\beta\) under independent Haar site gauges on **new** links at all vertices of distance at most two. Write this operator as \(G\). The entire star of each such vertex was selected. The old links and \(c\) do not move. Thus \(Gp_\beta\) gives exactly the same conditional expectation as \(p_\beta\) for every gauge-invariant terminal test. In a primal coupling one can lift from the averaged law by conditional disintegration along these rotations, at unchanged global quotient cost.

Let a dot denote a unit-speed change of the initial value at \(l\). I claim
\[
                 G\dot p_\beta=O(\beta^3).                 \tag{2}
\]
The assertion concerns signed densities. Positivity bounds taken separately on the affected heat baths would lose the cancellation.

At an event on the \(k\)-th edge of a plaquette, its numerator insertion uses the first \(k\) new edges and the remaining old edges. Call the first \(k\) its prefix. The first-order coefficient of (1) is the sum of these insertions, since each \(H_e\) is centered under integration of its active variable. The second-order coefficient is
\[
 \tfrac12(\textstyle\sum_e H_e(y_e))^2
          -\tfrac12\sum_e\int H_e(x)^2\,dx .               \tag{3}
\]
In a normalization pair the common integration variable \(x\) is held fixed under \(G\). The two prefixes then have lengths \(k-1\) for their respective local ranks \(k\), since the dummy edge is not a new link.

The center sign at a vertex of \(G\) kills a term with odd incidence of new edges there, counted with multiplicities. A differentiated insertion comes from a square through \(l\), with \(l\) still old. Its nonempty prefix is proper. For a single such insertion the odd set is nonempty. In a numerator pair the partner must touch an odd vertex, hence its whole square is within distance two. Every new edge there is selected. A normalization partner already shares the active edge, so the same inclusion holds. This justifies full comparisons of the odd sets even with arbitrary common outcomes far away.

Here is the complete pair check before differentiation, retaining only pairs that can read old \(l\).

* An empty prefix in a normalization pair requires the other prefix to be empty too. Such a term is independent of the output. Full prefixes occur only in numerator pairs and cannot match a proper nonempty prefix.
* Lengths one and three have the two endpoints of the first edge and of the missing last edge respectively. Equal sets force the same edge. A one with a three is impossible by the two parities. For two ones the only new edge is Haar randomized, and the result is independent of the output. For two threes there is only one common old edge. In an orientation with this edge traversed backwards, both new paths run between its endpoints. Their common left and right Haar rotations absorb the old edge, so the result is independent of its value. In a normalization pair of threes the missing edge is the dummy variable and neither factor reads the old start.
* Length two gives the four vertices of the square, which identify that square. Both prefixes are the same opposite pair. These two disjoint new edges become independent Haar variables. Hence their averaged product of insertions is independent of the output, also with a dummy variable held fixed.

If an empty prefix is differentiated, the partner in (3) is a normalization partner, already covered. All differentiations commute with the averages. The surviving derivative at second order is therefore constant in \(y\). Its integral is zero by normalization at every start, proving (2).

### 3. Uniform real remainder and iteration

At fixed history, \(H_e\) is bounded by six. Only at most eighteen events see \(l\) before its overwrite, once each, and \(|\dot H_e|\le1\) there. Write \(L=\log p_\beta\) and
\[
 \dot p_\beta=\beta p_\beta A,\qquad
 A=\sum_{e\text{ seeing }l}(\dot H_e(y_e)-E_e\dot H_e),
\]
where \(E_e\) is the normalized one-link conditional in (1). Primes below are real \(\beta\) derivatives at fixed arguments. Then
\[
 |L'|\le12n,\quad |L''|\le36n,\quad
 |A|\le36,\quad |A'|\le108,\quad |A''|\le1296.
\]
Indeed \(L''\) is minus a sum of variances, \(A'\) uses covariances bounded by six, and each second expectation derivative is
\(E_e[(\dot H_e-E_e\dot H_e)(H_e-E_eH_e)^2]\), bounded by \(2\cdot36\). Thus
\[
 \|(p_\beta A)''\|_1\le
 M(n)=36(144n^2+36n)+24n\cdot108+1296 .
\]
By (2), \(G(p_\beta A)\) and its first derivative vanish at zero. Taylor's integral remainder and Haar averaging give
\(\|G\dot p_\beta\|_1\le\beta^3 M(n)/2\).
Integrate along a shortest input geodesic. Couple the averaged output densities by their common mass, then lift. Any mismatch costs at most \(n\pi\). Uniformly over the common history,
\[
 \rho_1\le C\beta^3,\qquad C=\pi N M(N)/4,\qquad
 \rho_T\le (C\beta^3)^T .                                  \tag{4}
\]
The last step applies the one-round Lipschitz contraction on the full quotient \(T\) times as in GLUE6 `2. On the compact metric quotient, transport with the pseudometric equals transport of the pushforwards by disintegration, and Lipschitz duality applies. The one-round bound needs only its own period threshold for this iteration.

For scale, a simpler estimate without gauge cancellation gives a useful larger elementary window. A single pin variation at unit speed has conditional score of variance at most \(\beta^2\). Thus geodesic transport per partner is at most \(k=\pi\beta/2\) times its input distance by total variation. Couple each update conditionally and charge each child to all current parents at rate \(k\). During a writer's lifetime each of its eighteen partners redraws at most once. Any live terminal dependence has at least \(T\) steps, since each edge of the genealogy advances at most eight stages, and a surviving last writer must occur after stage \(8(T-1)\). The initial writer survives at most to stage eight. Counting all path lengths gives
\[
 \rho_T\le\frac{(9\pi\beta)^T}{1-9\pi\beta}
 \quad(9\pi\beta<1).                                       \tag{5}
\]
Neither estimate is offered as a competitive strong-coupling threshold. The gain in (4) is the exponent at zero.

### 4. A surviving three-square term

Use the all-center starts \(U_e=s_e\,1\) with independent fair signs. Choose a direction-one link \(b_*\) of odd anchor parity. Take \(Q\) in directions \(0,1\) with this edge and its translate by \(+\hat 0\). In directions \(1,2\) take \(D\) between \(b_*\) and \(a=b_*+\hat 2\), then \(P\) between \(a\) and \(a+\hat 2\). Here translates denote links. The rank of \(b_*\) is four in \(Q\) and two in \(D\). The rank of \(a\) is one in both \(D,P\). Write \(L_*= \partial D\mathbin{\triangle}\partial P\) and \(s_{L_*}=\prod_{e\in L_*}s_e\). For the terminal plaquette observable I obtain
\[
     E_s[s_{L_*}\,P_{\rm sweep} w_Q(s)]
                 =\beta^3/64+O(\beta^4).                  \tag{6}
\]
The signs are a device for exhibiting a worst start. There is no Gibbs average in (6).

Use the full one-sweep density (1) over the torus without conditioning. At each degree count one underlying square for each exponent insertion, including dummy insertions in normalizers. Through degree three the reciprocal normalizer contributes only the negative quadratic pair in (3), since the field is odd in its active variable. A surviving term must have old edge parity \(L_*\) by the sign average and new edge parity \(\partial Q\) by independent terminal Haar signs. Two dummy occurrences cancel mod two. Thus the boundary of the underlying multiset over \(\mathbb F_2\) equals the boundary of \(Q+D+P\).

Here is a local uniqueness check that avoids assuming a classification of small lattice surfaces. Project to each of the \(0,1\) and \(1,2\) planes, dropping collapsed cells. This commutes with boundary mod two. A closed two-chain in a projected torus is zero or the whole torus, since neighboring faces have the same coefficient. Our difference has at most six faces. Thus any contributing multiset of at most three must project to precisely the three prescribed squares, one lift each. Each of the two direction-two edges of each prescribed \(1,2\) square occurs just once in the prescribed boundary, at its actual transverse location. Its projected edge cannot come from the other square or the \(0,1\) square. This forces both lifts \(D,P\), after which the actual boundary fixes \(Q\) too.

For each square record the prefix of new edges, excluding a dummy. All three unshared \(Q\) edges must be new. Both direction-two edges of \(D\) and all unshared \(P\) edges must be old. Thus \(Q\) has length three or four, \(D\) has length zero, one or two, and \(P\) has length zero or one. The parity on \(a,b_*\) leaves precisely
\[
   (k_Q,k_D,k_P)=(4,0,0),\ (4,1,1),\ (3,2,1).
\]
The first is the negative normalizer cross term at \(a\) with a full \(Q\) insertion. It cancels the second after integrating the new \(a\), absent from the test and \(Q\). The coefficient magnitudes are one by the two cross orders in the square, or the six orders in the cube. For the third, neither shared edge can be a dummy for the two squares sharing it, since one prefix contains it. Hence it is a pure numerator product with coefficient one.

Remove the old signs against \(s_{L_*}\). Let \(A_*,B_*\) be the new links on \(a,b_*\) and \(C_*\) the other three new links of \(Q\) composed into a path parallel to \(b_*\). They are independent Haar. With \(\langle u,v\rangle=\operatorname{Re}(u\bar v)\), the remaining product is
\[
 \langle B_*,C_*\rangle\langle 1,C_*\rangle
 \langle B_*,A_*\rangle\langle 1,A_*\rangle .
\]
Integrating \(C_*,A_*\) gives \(\langle B_*,1\rangle^2/16\), then \(1/64\), by \(E[XX^\top]=I_4/4\). The remainder is uniform since the backward support of the test is fixed at one sweep, with smooth normalized kernels on a compact domain.

The test \(w_Q\) is invariant and one-Lipschitz for \(d_b\), by aligning and telescoping. Pair the signs in (6) across a flip of any fixed edge of \(L_*\), for example \(b_*\). Some such pair differs in expectation by at least twice the absolute coefficient. The input cost is \(\pi\), hence
\[
             \liminf_{\beta\downarrow0}\rho_1/\beta^3
                    \ge 1/(32\pi).                       \tag{7}
\]
This witnesses the quotient order. With the raw sum metric even the mean of a single parity-zero direction-zero output sees an old staple to first order. At identity starts its real mean is \(6\beta/4+O(\beta^2)\) and flipping a single partner changes that by \(2\beta/4+O(\beta^2)\), by the same Haar moment. That raw test does not descend to the quotient.

### 5. Signed current test at the issued coupling

Here is a different sufficient test aimed at several rounds. It retains the full normalizers of (1). Split the selected outcomes into transient \(z\) and terminal \(y\) coordinates. A link whose last writer is unselected stays common at the end. Let \(m\) be the number of selected terminal links. Use \(G_T\) for a Haar average over any site set with all incident terminal links selected, possibly empty. Work with a unit tangent of the initial link, and allow a smooth tangent field \(V\) on the selected history, depending also on the initial data, tangent and shared inputs. In left-invariant orthonormal frames take the sum of the derivatives of its coefficients in the corresponding frame directions for divergence. These frames preserve product Haar. Define
\[
 \begin{split}
 r_V &= \dot p_\beta+\operatorname{div}(p_\beta V),\\
 B_V &= \int p_\beta\sum_{i\ {\rm terminal}} |V_i|\,dz\,dy
       +\frac{\pi m}{2}\int
          \left|G_T\int r_V\,dz\right|\,dy .                \tag{8}
 \end{split}
\]
All unweighted integrals use normalized product Haar. Each terminal \(V_i\) in the **cost** can first have a common infinitesimal gauge motion subtracted, with measurable history-dependent generators at the allowed sites (integrable cost for a finite bound). Indeed an invariant test has zero directional derivative along that motion. The divergence still uses the full field. Transient currents integrate out exactly in (8). They can help only if replacing its last norm by a larger, more local one such as \(\int |r_V|\,dz\,dy\).

For the chosen class, start and tangent take the expectation of (8) over the actual shared draws. With the same rule for all classes a sufficient finite test is
\[
 \boxed{\quad
 \max_{\text{class}}\ \sup_{\text{local start, unit tangent}}
       E_c B_V <1,\qquad \beta=11949/5000 .
 \quad}                                                    \tag{9}
\]
The left side always bounds \(\rho_T\). For proof take a smooth invariant one-Lipschitz terminal test, conditioned on \(c\) and remaining unselected outcomes. Its derivative in each terminal coordinate has norm at most one. Integration by parts in (8) expresses its expectation derivative as the pairing with \(r_V\) plus the expectation of its directional derivative along \(V\). The residual has mass zero. The test ignores \(z\), is unchanged by \(G_T\), and has conditional oscillation at most \(\pi m\), proving the bound. Smooth tests suffice by independent small right convolutions on all terminal links followed by gauge averaging. Both operations preserve the sum-metric Lipschitz bound, and gauge invariance restores the quotient bound. The unselected law is fixed along the geodesic. Integrate the derivative and use transport duality as in (4). This also yields a coupling bound with shared outside seeds by applying duality on each conditional fiber, then integrating. For that version use the restricted gauge group of \(G_T\) on the fiber and its quotient cost, which dominates the full cost. Conditional optimal plans can be selected measurably by compactness and continuous dependence of the two marginal densities on their parameters, or approximated by finite partitions with vanishing metric error.

One finite class of trial rules consists of rational quaternion-coordinate polynomials in left frames including the unit input direction. Constant zero and \(G_1=G\) recover the signed estimate used in (4). For nonzero fields the identity
\[
 r_V/p_\beta=\beta A+\operatorname{div}V+
                              V\cdot\nabla\log p_\beta
\]
makes explicit what must cancel. The log derivative includes **every** later normalizer reading a moved coordinate. Directional derivatives through input pins of a factor subtract the same derivative averaged in its active variable. The term from moving its actual active output itself has no normalizer derivative. Thus fitting the field to the numerator alone would test the wrong law.

For a specified \(T\) and polynomial trial (including polynomial gauge generators, or no subtraction), strict success of (9) can be certified by finite real enclosures if it holds with slack. For example, parametrize Haar by angles in \([0,\pi]^2\times[0,2\pi]\) with density \(\sin^2 u\sin v/(2\pi^2)\). Use the ordinary two-sphere for the left-frame input direction. Bound integrals by interval ranges times cell volumes, taking the maximum over boxes for the outer supremum. Include the finitely many common ancestors with their own product of normalized factors. All \(Z_e\ge e^{-6\beta}\). Sines, exponentials and their derivatives on these bounded intervals admit convergent Taylor enclosures with factorial remainders. Absolute values and norms are continuous, and all nested products, integrals and quotients have finite depth. Uniform convergence under refinement follows by compactness with the denominator floor. Continuous gauge generators with certified uniformly converging enclosures also work. Mere measurability permits the inequality but does not imply grid convergence. A lower bound above one at a specific input only rejects that choice of bound and field. This is a finite precision criterion with no estimate of practical cost. It avoids dividing a grid error by a vanishing input displacement.

## Not done / not checked

**GAP:** neither (4) nor (5) gives contraction at \(11949/5000\). No trial field has been shown to pass (9) there. The cubic order is local to zero, and (7) gives no lower bound at that target by extrapolation. The common-seed restriction, the selected stars and the residual norm can all lose information compared with unrestricted quotient transport. No physical-scale rate, continuum measure or continuum spectral conclusion follows. No simulation, code validation or independent paper review was performed in this packet.

## Resume here

Check (3) and the three allowed prefix triples in (6) first. For (9) try fields on a single affected star with simultaneous changes to initially common draws, projecting pure terminal gauge velocities out of the cost. Compare the residual **after** integrating overwritten variables with the history norm. A large history score alone cannot rule out the smaller test.
