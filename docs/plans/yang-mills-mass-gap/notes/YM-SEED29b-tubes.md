# YM-SEED29b. Shortest Wilson tubes and the curl of the endpoint response

## Result

For the actual Wilson prefix with a nonempty late list well inside the flat facets, the endpoint force of SEED29 has relative squared tangential curl
\[
                            \gamma=7+O_{\rm geom}(\beta)
                           \qquad(\beta\downarrow0).              \tag{1}
\]
The force itself has root mean square of order \(\beta^{4h}\) at fixed separation h. Thus gauge covariance, the observation construction and a wide flat margin do not by themselves imply the small relative curl in SEED29 (13). This is a strong-coupling calculation at fixed geometry. Its constants may depend on the whole geometry and label alphabet. It gives no such obstruction at growing \(\beta\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the mask and definition of the prediction in SEED14, SEED15, SEED28 and SEED29. A parallel same-family calculation suggested the shortest-tube test. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED14-late SEED15-walls SEED28-bochner SEED29-parallel
do
    git show a001ac6ab:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Geometry and exact conditioning

Use the SEED28 SU(2) torus and skins \(Y=\partial_{\lceil3s/4\rceil}\), \(R=\partial_{\lceil3s/4\rceil-h}\) at integer \(2\le h<D-1\). Fix the SEED14 §2 wall and stem prefix \(B_Y\), with the late list of SEED15 §1 including the terminal jumps. Keep the label C of Y. The only quantitative restriction on the label used here is a fixed upper bound on its alphabet size. Use \(T=\infty\). Fix a large finite geometry with at least one late hole. Require every endpoint of a hole to lie more than \(10h+10\) lattice steps from the facet rims, with \(s>20h+20\). For example choose sufficiently large tile parameter H with \(2\le h\le H\) and the sizes and margins in SEED15 (1). Only its geometric construction is used. We now let \(\beta\) decrease with that geometry held fixed.

Let \(p'\) run through the unit tangential squares on Y with at least one late link, and let p be the translate on R. Each p and every tangent neighbor sharing its edge is entirely in the core of SEED28. Use the unnormalized fundamental character \(\chi(W)=\operatorname{Tr}(W)=2\operatorname{Re}W\), and write
\[
      G_p=\nabla_R\chi(U_p),\qquad
      C_p=\chi(U_{p'})-E_0[\chi(U_{p'})\mid B_Y,C(Y)] .
\]
The subscript zero means product Haar, with the same reading maps even if the label map varies with \(\beta\). The endpoint change in tail frames is
\[
 \begin{split}
 N&=E_\beta[K_R\mid R,Y]-E_\beta[K_R\mid R,B_Y,C(Y)]\\
  &=(\beta/4)^{4h}\sum_p C_p G_p+O_{\rm geom}(\beta^{4h+1}) .        \tag{2}
 \end{split}
\]
The error in this finite expansion is uniform on histories of positive conditional support up to null sets.

### 2. The connected expansion at fixed pins

Let \(Z(R,Y)\) integrate the product of normalized face weights
\[
    w_t(W)=\frac{e^{t\chi(W)/2}}{\int e^{t\chi(V)/2}\,dV}
            =1+t\chi(W)/2+O(t^2)
\]
over the other links with independent probability Haar. Use a separate variable \(t_f\) on each face and finally set them all equal to \(\beta\). As the removed constants have no pin derivative, \(\nabla_R\log Z(R,Y)=E_\beta[K_R\mid R,Y]\). By the tower identity, subtracting the conditional expectation of this derivative given \(R,B_Y,C(Y)\) gives N. Any derivative term independent of the late holes disappears exactly.

The expansion at zero is uniform with its first pin derivatives. There are finitely many faces and links, the integrands have convergent local power series, and Z is uniformly near one. A monomial of \(\log Z\) can contribute only if its face support is connected by shared **integrated** links. Indeed, set the other variables to zero. If two groups of faces use disjoint integrated links, that restricted integral factors, even if the groups share pins. The logarithm then has no mixed coefficient. A surviving support must touch both a late Y hole and an R link. Through degree \(4h\) it stays within \(4h+1\) steps in each coordinate of the hole by face adjacency. Thus the only relevant parts of R and Y are two parallel flat patches. There is no route to another facet or around a period within that many steps.

In those patches, integrate the normal spike pins before counting faces. More precisely, the free tip of a pinned positive normal link has no other incident pin, by the margin, the common positive orientation and \(h\ge2\). A gauge transformation at the tip changes that link arbitrarily and leaves all other pins fixed. The integral is independent of its value, even with different face parameters, so it equals the average over that link and its pin derivative vanishes. One can perform these integrations on the union of all protected patches before expanding. The same adjacency bound holds with the additional integrated links. This includes the spike pointing into the gap at the R end on a positive facet or at the Y end on a negative one. All normal links in a relevant cut are now integrated.

### 3. Counting and normalizing the first surviving term

A connected face support joining the two tangential planes must contain normal plaquettes across every one of the h unit cuts between them. In each coefficient of Z project the occupied plaquettes of a given cut to their transverse edges, counting each face once irrespective of Taylor order. The normal links are the vertices of that graph. A vertex of degree one kills the integral. Indeed its Haar variable is in just one face, and each strictly positive Taylor order of the normalized weight has zero mean over any one of its links. The same argument applies separately to every factor of a product of coefficients of \(Z-1\) in the log expansion, since these are ordinary products of integrals.

A nonempty such graph must contain a cycle, hence at least four edges. Its shortest cycles are elementary squares. These graphs lie in the flat patch with no identifications. The total degree is at least \(4h\), and at equality each cut has just one elementary square of transverse edges with all weights of degree one. There are no other faces, repetitions or split factors on any given cut. Every intermediate tangential plane is integrated. An edge of one square absent from the next would occur just once on that plane, killing the integral. Even for the same two squares, assigning their cuts to different factors in the logarithm would leave unpaired edges. Thus the surviving support forms one straight tube in a single Z coefficient, with coefficient one from the log series.

For a fixed cut write its two oriented boundary loops as products of four links \(A_i,B_i\) with compatible cyclic order. Reversing any plaquette inside a character preserves its value. Integrating the four normal transports \(g_i\) gives
\[
 \int\prod_{i=1}^4\chi(A_i g_{i+1}B_i^{-1}g_i^{-1})
                         \prod_i dg_i
       =2^{-4}\chi(A_1\cdots A_4)\chi(B_1\cdots B_4),
                     \qquad g_5=g_1 .
\]
Indeed each g appears once in the fundamental and once in its dual, so its two matrix indices each pair with a Kronecker delta and the Haar prefactor is \(1/2\). With the four linear weights \(\beta/2\) this gives \((\beta/4)^4\) per cut. The remaining intermediate characters pair by \(\int\chi(W)^2\,dW=1\). Thus the linked term across h cuts is
\[
                    (\beta/4)^{4h}\chi(U_p)\chi(U_{p'}).
\]
There is just one tube per relevant square p. Differentiating at R gives the indicated \(G_p\). At fixed geometry the full density relative to product Haar lies uniformly in \(1+O_{\rm geom}(\beta)\). Conditional densities relative to their Haar disintegrations have the same property by dividing by the conditional mean density. This includes a rare label bin since the comparison is multiplicative. Product Haar makes R independent of all Y readings. Replacing the conditional average of the leading Y character by the one defining \(C_p\) therefore proves (2).

### 4. The curl includes the neighboring squares

For any R tangential square t in the core calculation use the map \(D_t\) of SEED29 (3). The first derivative of the unnormalized trace and the four orthogonal summands in \(D_p\) give
\[
    G_p=-2D_p^*\operatorname{Im} U_p,\qquad
    D_p D_p^*=4I,\qquad |G_p|^2=16|\operatorname{Im}U_p|^2 .
\]
For each t sharing just one edge with p, \(D_tD_p^*\) is orthogonal since it is the product on that edge of two signed orthogonal frame maps. For any other t distinct from p the composition vanishes. In the three-dimensional facet every edge belongs to four tangential squares. Hence p has twelve distinct neighbors, all included by the margin. Pointwise,
\[
      \sum_t |D_tG_p|^2=4(16+12)|\operatorname{Im}U_p|^2
                       =7|G_p|^2 .                                 \tag{3}
\]
Retaining only the square p would give four in place of seven.

At product Haar the off-diagonal terms vanish. For \(p\ne q\) in
\(E_0\langle D_t G_p,D_t G_q\rangle\), one of p and q differs from t, say p. Choose an edge of p outside t and q, possible since two distinct unit squares share at most one edge. Its Haar average kills \(G_p\) in the summands on t by linearity of the differentiated trace in that link. The other factors are unchanged. The bare inner products \(E_0\langle G_p,G_q\rangle\) vanish the same way. No independence of \(C_p,C_q\) is required, since they are both functions of Y.

In particular the leading denominator after division by \((\beta/4)^{8h}\) is
\[
                12\sum_p E_0 C_p^2 ,
\]
using \(E_0|\operatorname{Im}U_p|^2=3/4\). It is bounded below away from zero at fixed alphabet size. Given \(B_Y\), a square with a hole has Haar product, by integrating any one missing link. Its trace has a bounded density, say at most d. Given the early reading, a prediction using a label with at most M values lies in a set of at most M points. The union of intervals of radius \(1/(4dM)\) about them has probability at most \(1/2\), giving a uniform positive squared error for each such square.

Finally the leading force is supported on core edges. Squaring (2), using the same bounded frame maps and the uniform density comparison, makes the errors after division \(O_{\rm geom}(\beta)\) in both traces. Equations (2) and (3) prove (1) for the quotient with the original Wilson expectations.

## Not done / not checked

**GAP:** The expansion controls no fixed positive interval uniformly in the geometry. It does not disprove small curl for large \(\beta\) on the issued family or give a lower bound on prediction at macroscopic distance. In the physical test the cutoff goes first at fixed issued outer index, then the same outer returns. The limit here takes \(\beta\) downward at fixed size. Neither a mass-gap claim nor its negation follows.

## Resume here

Seek a width-dependent comparison for the neighboring cross terms in SEED29 (3) under the true endpoint law. At small coupling the shortest tubes make different plaquette gradients orthogonal on average. In the Gaussian tile the long-wavelength transverse modes make the relative curl small. A positive Wilson argument must explain which correlations actually survive in the running regime.
