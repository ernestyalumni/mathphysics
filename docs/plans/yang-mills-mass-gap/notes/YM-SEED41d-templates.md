# YM-SEED41d. A persistent signal with all Wilson crossings kept

## Result

Keep the genuine raw links on all the nested skins of SEED41 and **every** Wilson plaquette coupling different skins. Change the effective potentials on individual skins. For these modified laws one can have all of the following at once.

1. The two sides of every middle skin use the same links. All crossing paths obey the actual identities at edges and corners. The common normalized chain and all its intermediate fractional Wilson refinements exist.
2. The individual plaquettes within the annulus have bounded \(E\exp(\beta P_f/2)\), uniformly for \(1\le\beta\le(3-\zeta)\log s\) for any fixed \(0<\zeta<3\) and sufficiently large s.
3. The binary prediction of the **original two end readings** tends to one. This part holds uniformly over \(\beta\ge1\).

This is a control on what the crossing factors can prove. The single-skin changes are nonlocal within those skins. Section 5 shows that a simultaneous face bound on the original Wilson law rules out the particular construction. No assertion of persistent end prediction for the unmodified field is made.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry in SEED39, the crossing estimates in SEED41c and normalized face domination as used in SEED41e. An author-side reader checked the shared-link layout and the relative gauges. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED39-cycles SEED39b-flow SEED41-annuli SEED41c-holonomy SEED41e-odds
do
    git show f4ef57f93:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. What is changed

Use \(S_j=\partial_j,\ 0\le j\le s\) on the \(4s,8s,8s,8s\) torus. After integrating the two ends outside this list, the ordinary joint law is proportional to
\[
 \prod_{j=0}^s \rho_j(dS_j)
 \prod_{j=0}^{s-1} W_j(S_j,S_{j+1}),\qquad
 W_j=\prod_{f\text{ crossing }D_j}\exp(-\beta P_f),\quad
 P_f=1-\operatorname{ReTr}U_f/2.                                  \tag{1}
\]
Here \(D_j=[-j,s-1+j]^4\). The effective one-skin factors include the within-skin plaquettes and, at the ends, the two open-region integrals. Every face involving two skins touches consecutive skins only. The original \(\rho_j\) have positive gauge-invariant densities. We replace **all** the \(\rho_j\), including the end messages, by specified gauge-invariant probabilities and keep every \(W_j\) exactly. This gives a well-defined common law of the raw skins. All conditional crossing refinements such as SEED39b (1) can be inserted simultaneously since their integrals reproduce the retained factors. Any extension by the original outside conditional laws is immaterial here. The face claims refer to faces entirely on the listed skins.

### 2. Compatible center data

In the positive time facet of each \(D_j\), at time \(s-1+j\), use the same spatial patch with coordinates in \([1,s-2]^3\). Within it select \(n\asymp s^3\) vertex-disjoint elementary spatial 12-squares, for example on a grid of spacing three with an extra unit margin. Take
\[
                    k=\lceil(\log s)^2\rceil,\qquad
                    M=\lfloor n/k\rfloor .
\]
Partition \(Mk\) of the squares into M packets of size k, with the same partition and a fixed marked edge on each square throughout the list of skins. For a label \(u\in\{1,\ldots,M\}\), the center template on skin j sets precisely the marked links of packet u to \(-1\) and every other link of that skin to \(+1\). As a preliminary probability \(\rho_j^0\) choose a uniform label and then apply independent Haar site gauges on that skin.

A marked link sits strictly inside the spatial extent of each time facet. The only crossings reading it are the outward time square at the same spatial edge and, when present, the one arriving from the preceding layer. The corresponding path on the inside is that spatial edge transported by the two outward links. The outside path is the spatial edge on the next facet. In the templates the outward links are identity. Thus at equal labels every crossing sign agrees, including every unused edge of the crossing graph. At unequal labels the two differing packets give \(2k\) edge-disjoint frustrated squares in the upper time grid of SEED39 §4. An orientation reversal leaves a center element unchanged.

The gauges used to sample different \(\rho_j^0\) are initially independent. At each crossing vertex only the relative gauge \(g_j(v)^{-1}g_{j+1}(v)\) enters the integral of the crossing factors. At a fixed v the relative gauges on successive cuts are independent Haar in the reference integral. This follows by retaining the first gauge and using successive increments along the open chain, adjoining unused independent gauges if necessary. There is no circular identification of the skin indices. Distinct vertices have independent reference gauges. Consequently, **after** averaging over the gauges, the label weight is
\[
  M^{-(s+1)}\prod_{j=0}^{s-1} Z_\beta(A_j(u_j),B_j(u_{j+1})),       \tag{2}
\]
before normalizing, with \(Z_\beta\) from SEED41c (1). Both path lists at a middle skin still come from its one configuration. Independence of relative gauges in the reference integral does not assert independence of the two physical readings.

Divide each factor in (2) by its all-aligned value. Diagonal entries are one and every off-diagonal entry is at most
\[
                     h=\exp(-2k c_\beta)
\]
by SEED41c (6). Write \(p_{\rm ch}\) for the probability of at least one change in the label sequence. The total aligned contribution to the rescaled label sum, dropping the common prior factor, is M. The total sum is at most \(M(1+(M-1)h)^s\) by the row bounds. Hence
\[
     p_{\rm ch}\le (1+(M-1)h)^s-1 .                               \tag{3}
\]
Conditional on no change the common label is uniform. There is a numerical \(b>0\) with \(c_\beta\ge b\beta\) for every \(\beta\ge1\). Indeed the explicit continuous positive function in SEED41c (6) divided by \(\beta\) has a strictly positive limit at infinity by \(1-\tanh z\sim 2e^{-2z}\). Thus \(e^\beta p_{\rm ch}\to0\) uniformly for \(\beta\ge1\), since \(k\) grows as \((\log s)^2\) and \(M=O(s^3)\).

### 3. Positive densities and binary prediction

To avoid any singular reference measures, let N be the total number of crossing faces and put
\[
       \tau=\frac{e^{-s-2\beta}}{(1+\beta)(1+N)},\qquad
       q=\frac{e^{-2\beta N-s-2\beta}}{s+1}.
\]
Before applying the gauges, perturb every template link independently by a smooth probability supported in the ball of group angle \(\tau\) about identity. Mix the resulting gauge-averaged probability on each skin with product Haar of weight q. This defines each new \(\rho_j\), with smooth strictly positive density. The probabilities of choosing the Haar component are defined before reweighting by (1).

The probability of any Haar component in the final law is bounded by \((s+1)q e^{2\beta N}=e^{-s-2\beta}\), since \(e^{-2\beta N}\le\prod W_j\le1\). Given no such component, compare the enlarged law on labels, gauges and perturbations to the preliminary law tilted by the **unperturbed** crossings, with independent perturbations added afterward. The total log weight changes by at most \(4\beta N\tau\), by bi-invariance and the triangle inequality on each face. After normalization the density ratio lies in \([\exp(-8\beta N\tau),\exp(8\beta N\tau)]\). This comparison takes place on the enlarged space. Total variation between the singular and smooth raw skin laws is not being approximated.

A reading on any one skin recovers its label on the template component by the signs of the real parts of the selected square holonomies. Each differs in angle from its center value by at most \(4\tau\), and no other marked edge belongs to that square. Use two independent copies and a fair selector. The first observed label equals the selected last label if both paths have constant labels and use template components. Choosing the matching candidate then succeeds whenever the two labels differ. The probability of error is at most
\[
       2p_{\rm ch}+1/M+O(e^{-s-2\beta}) .                           \tag{4}
\]
This follows by comparison on the two enlarged paths and uniformity of the two independent constant labels before perturbation. Assign any decision on unreadable configurations or ties. For a predictor taking signs, squared error is four times the error probability. Orthogonal projection therefore gives \(1-G(S_0;S_s)\) at most four times (4). Only the endpoints are observed. Their orbit readings already suffice for this conclusion.

### 4. What individual plaquettes see

On the no-change component of the unperturbed law, every crossing has the all-positive spin law of SEED41c §3, independently of the common label. For an edge e of its graph put \(t=g_x\cdot g_y\). Then
\[
            E\exp[\beta(1-t)/2]\le J(\beta/2)/J(\beta)\le 2^{3/2}. \tag{5}
\]
Here is a direct proof for the all-positive spin graph, which need not be a rectangular torus. Remove that edge and integrate the other spins at fixed x and y spins. The remaining weight is a power series \(\sum_{m\ge0} a_m t^m\) with \(a_m\ge0\). Expand each other \(\exp(\beta g_v\cdot g_w)\) in powers, omitting the constant normalization. At an integrated vertex odd moments vanish. Each even sphere moment is a sum of pairings of coordinate indices with a positive common coefficient, by taking Gaussian moments and dividing by the corresponding radial moment. Contracting gives closed traces equal to four, arcs at one external spin equal to one, and arcs between the external spins equal to t. Absolute convergence follows also by setting the two external spins equal in the resulting nonnegative coefficient sums, or by the bounded exponential series before integration.

Every moment of t under the single-edge law \(e^{ut}\) times its Haar reference, normalized at \(u\ge0\), is nondecreasing in u. For an odd power this is the nonnegative covariance of two increasing functions of t by differentiation. For an even power fold to \(|t|\), whose tilt is \(\cosh(u|t|)\) with increasing log derivative \(|t|\tanh(u|t|)\). Thus softening the normalized edge decreases its integral against the remaining series. Undoing the normalization proves (5), using SEED41c (2).

For a fixed within-skin plaquette at most four labels can put any marked edge in it. Its unperturbed exponential moment conditional on no change is at most \(1+4e^\beta/M\). Every face always costs at most \(e^\beta\) in this moment. Including (3), the Haar components, the density comparison and the possible change of each individual face by \(4\tau\), gives uniformly over faces inside the annulus
\[
 E e^{\beta P_f/2}
   \le e^{8\beta N\tau+2\beta\tau}
          \left(\max(2^{3/2},1+4e^\beta/M)+e^\beta p_{\rm ch}\right)
                   +e^{-s-\beta}.                                \tag{6}
\]
This proves the stated one-face comparison since \(M\asymp s^3/(\log s)^2\). It does not assert such a bound at arbitrary faster growth of \(\beta\).

### 5. How the true Wilson law excludes these packets

Fix a single skin and ask if some packet has \(P_f\ge1\) on **every** one of its k selected squares. This event occurs with probability tending to one in the modified law, even without requiring label agreement between skins. Under the original homogeneous Wilson law, SEED41e (3) and the union bound give
\[
                 \Pr(\text{such a packet})
             \le M\exp[-(\beta-3\log2)k/2].                        \tag{7}
\]
Thus for \(\beta\ge3\log2+\epsilon\) with fixed \(\epsilon>0\), the same event has probability tending to zero. This distinguishes joint control from individual moments throughout the common range of (6) and (7). It does not rule out every other possible mechanism of information transmission. In particular no lower bound on actual Wilson G follows from the modified calculation.

## Not done / not checked

**GAP:** The full single-skin potentials and their normalization are indispensable inputs to the actual end test. This example keeps the common raw geometry, genuine crossing factors, local gauge symmetry and individual moment bounds in the indicated range, but modifies those potentials. The estimate (7) is an original-law exclusion of a specific event, without an upper bound on the surviving prediction at fixed physical width.

## Resume here

Use the actual joint action moments to delete exceptional histories in SEED41 (6). The remaining problem is to bound a compatible centered product on ordinary, low-action histories. Packet detection alone would miss a signal encoded in weak coherent fluctuations.
