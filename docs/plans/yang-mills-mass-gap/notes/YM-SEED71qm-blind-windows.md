# YM-SEED71qm. A signed estimate for many observation windows on the cut

## Result

Keep the ordinary Wilson law, \(B=(P,W,[K])\), sign S and \(\mathcal C=(B,D_{\partial,k})\) of SEED71f. Let \(M=54s^2\) be the number of longitudinal rails through the cut. Write x for the j coordinate. Use \(r=\lfloor\beta^{1/4}/16\rfloor\), sufficiently large \(\beta\), \(s\ge\beta,\ 2\le k\le s/2\). Take any deterministic list of anchor windows of maximum radius \(3r\), with centers mutually at periodic maximum distance at least \(10r\), and \(6r\le x\le k-6r\).

One may jointly read the following data Y in addition to \(\mathcal C\).

* All gauge-invariant functions of the raw links anchored in the windows, including invariance at boundary vertices.
* At the same time, all gauge-invariant functions of the transverse links at every intermediate level. This includes the orbit of the entire collection of erased transverse links under site gauges, with no spatial thinning.
* Independent public randomness and any postprocessing of these data together with the cut.

More generally any gauge-invariant joint reading of the union of the two supports works. Put
\[
 f(z)=(1+z)/(1-z)^3-1,\qquad
 U(m)=\tanh\!\left(M\operatorname{artanh}
                  f(e^{-m/(1+6\beta)})\right)
\]
when the argument of \(\operatorname{artanh}\) is less than one, and \(U=1\) otherwise. Then
\[
               \boxed{|E[S\mid\mathcal C,Y]|\le U(3k/10)}
                         \qquad\text{almost surely}.              \tag{1}
\]
In particular \(k=\lceil 15(1+6\beta)\log s\rceil\le s/2\) gives \(O(s^{-5/2})\) bias and \(O(s^{-5})\) **total** squared posterior, independently of the number of windows.

There is a local version Z of the SEED71qk experiment for which **all** the flags, proposals, indices, threshold bits and public seeds jointly satisfy (1). It still gives the same comparison and rate when the earlier raw readings \(H_0\) are also supplied. Equation (6) below keeps the cost of adding \(H_0\) to the blind experiment. Small bias with the earlier raw data withheld does not imply small bias at \(H_0\).

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71c–f and 71qh–qk with the retained-pivot amendment. The PI highlighted the need for gauge invariance even at fixed public thresholds. Author-side checks covered the rail packing, the frame and envelope construction and the staggered-gap version. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71c-sign SEED71d-blanket SEED71f-restoration SEED71qh-early-levels SEED71qh2-retained-normals SEED71qi-sparse-separators SEED71qj-forecast-labels SEED71qk-threshold-bits
do
    git show 8b92897df:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Private edges need not be consecutive

Take the rails of SEED71d §2 from 0 to k and temporarily remove them from the sufficient cut. Write E for the remaining raw edges of that cut. Allow a joint reading Y before postprocessing, such that at fixed independent seeds it

1. is invariant under the disconnecting center flip of SEED71c (3) for \(P\cup E\),
2. is invariant under arbitrary independent site gauges at all internal rail vertices, and
3. omits a deterministic set of \(m_i\) longitudinal edges on rail i for each i.

The third condition means that Y is measurable off those raw edges. Postprocessing with **all** of \(\mathcal C\) is permitted at the end. These conditions permit joint readings of raw links far beyond the windows, for instance the simultaneous gauge orbit of every lattice edge except the designated omissions. Orbits here are measurable observations since the fields and acting groups are finite products of compact groups with continuous action.

Given \(B,E,Y\) and the seeds the sign is fair by the first condition and Wilson gauge invariance. Indeed the pin graph without the rails cannot connect the two slabs, and this center action flips K while keeping all of B fixed. Add the full length-k rail products in fixed order. At rail i condition temporarily on all links except its \(m_i\) omitted edges. This fixes the previous data, products and S. No two selected links of this straight run share a plaquette. The conditional measure on them is a product of translated linear tilts with field lengths at most \(6\beta\). Intervening fixed group elements do not change Fourier operator norm bounds. As in SEED71c (6) and 71f (1), in representation dimension \(l\ge2\) the product's coefficient has norm at most
\[
                  e^{-(l-1)m_i/(1+6\beta)} .
\]
Integrating back to either sign at the actual previous readings preserves this estimate. Absolute Fourier inversion bounds the deviation of each product density from Haar by \(f_i=f(e^{-m_i/(1+6\beta)})\). Thus the two sign likelihoods have ratio between \((1-f_i)/(1+f_i)\) and its reciprocal when \(f_i<1\). No independence between rails has been used.

The second condition now matters. Internal site rotations preserve all the above data and every whole-run product. They act transitively on the first \(k-1\) raw links of each run given the product. Averaging over those rotations gives independent probability Haar on the first links, conditional also on S. Hence restoring the complete raw cut gives the same sign posterior as the products. The posterior odds calculation proves
\[
       |E[S\mid\mathcal C,Y,\text{seeds}]|
                 \le \tanh\!\left(\sum_{i=1}^M
                                       \operatorname{artanh} f_i\right).
                                                                    \tag{2}
\]
Use the trivial bound one if any \(f_i\ge1\). The bound survives discarding any of the extra data or postprocessing them with the cut by conditional Jensen.

A rail meeting two windows has their centers within \(6r\) of one another in all transverse coordinates. Thus their j centers are separated by at least \(10r\). With the two end margins, the number meeting that rail is at most \(k/(10r)\), also when the interval of possible centers is empty. Each window removes at most \(6r+1\le7r\) available edges. Transverse links remove none. This leaves at least \(3k/10\) private edges on every rail and proves (1). In particular
\[
    E(E[S\mid\mathcal C,Y]-E[S\mid\mathcal C])^2\le U(3k/10)^2,
    \qquad I(S;Y\mid\mathcal C)\le(\log2)U(3k/10)^2,              \tag{3}
\]
using the fair sign at B and SEED71c (4).

There is also a mean bound at the original shorter cut. When \(r\ge2\) the count gives \(m_i\ge k/3\). Given the removed-rail baseline, Y and seeds, the sign is fair. The conditional KL to Haar for each added product, averaged at its actual previous readings and sign, is at most \(f(e^{-2m_i/(1+6\beta)})\) by the squared Fourier estimate of SEED71c (6). This includes the incremental sign information. Summing and restoring the internal gauges gives
\[
  \Pi(\mathcal C,Y):=E[E(S\mid\mathcal C,Y)^2]
              \le 2M f(e^{-2k/(3(1+6\beta))}) .
\]
The estimate follows for postprocessed observations by projection. At \(k=\lceil5(1+6\beta)\log s\rceil\) this is \(O(s^{-4/3})\), also usable for the first term of (6).

### 2. Localizing the entire forecast experiment

Use the separated tangents \(V_i\), local separators \(W_i\) and deterministic initial reading pattern of SEED71qi. Impose both j margins as in (1), the transverse margins of SEED71qh, and spacing d and parameter gates of SEED71qk. Let \(H_0\) consist of the cut, the supplied tangents on multiples of d, and any deterministic subset of other earlier restorations disjoint from the tested links. It is a variable on the original field, even when not disclosed.

Let \(L_i\) denote all raw \(H_0\) entries strictly inside the radius-\(3r\) window, with all radius-\(3r\) raw entries supplied by \(W_i\) in the local kernel. By the two margins, nonlocal prefix maps and relative normal products miss the entire interior, and all local low sole pivots are erased. The Markov split of SEED71qi (3) applies. Given \(H_0,(W_i)_i,S\), the tested links are independent, with laws computed by integrating the Wilson factors meeting each interior given \(L_i,W_i\). This assertion uses the actual \(H_0\) in the conditional calculation. It follows by product factorization on the disjoint interiors after the separators and all fixed raw readings are pinned. Use these positive finite integrals as the versions of the kernels, also when varying the boundary in the construction below.

**Resolving the root conjugation.** The framed quaternion of SEED71qj §1 transforms by conjugation at its plane root. With a,b the two transverse in-facet axes, take the two rooted squares with step orders
\[
                 (a,b,-a,-b),\qquad (-a,-b,a,b).
\]
Their edges are on the supplied preceding multiple of d and strictly within the window, with the same root as in SEED71qh. The two squares have disjoint edges. Their imaginary vectors are noncollinear almost surely, since each has a private Haar edge under the reference and the finite Wilson law is absolutely continuous. Gram–Schmidt in the displayed order and the oriented cross product give a frame \(E_i\in SO(3)\). It transforms by left multiplication by the root adjoint rotation. Replace the framed quaternion \((t,z)\) by \((t,E_i^{\mathsf T}z)\). This is invariant under arbitrary site gauges and is an invertible change on the tested link given \(H_0\). Use a constant transcript on the invariant null degeneracy set.

Let \(p_w\) denote the local Wilson density in these coordinates at \(L_i,W_i=w\), suppressing i. It is unchanged by jointly transforming the interior pins and boundary, by Haar substitution in the defining integral. This includes gauges at all boundary endpoints. Rotate the SEED71qh shift by the same change of basis, and let \(\gamma_i\) be the resulting common Gaussian pulled back to the group. Its deterministic cochains, pinned frames and detours use only \(L_i\). Thus \(\gamma_i\) is also invariant, and
\[
        \|h^2(P_{W_i},\gamma_i)\|_{L^p}\le C_p\,d^{15}/\sqrt\beta
                       \quad (1<p<\infty),                       \tag{4}
\]
by SEED71qi §2. All moments here are under the original field. The Haar density, positive cap and stereographic map respect this rotation.

**Flags and envelopes.** Modify the first flag test in SEED71qk §3 to
\(h^2(P_{W_i},\gamma_i)>b\), using its \(b=\beta^\eta d^{15}/\sqrt\beta\). Keep the second test \(P_{W_i}({\cal D}_{\rm in}^c)>e\) and its cap and constants. Here \(h^2\) is the integrated square of the difference of square roots. By (4) and the SEED60 (1) cap tail as in 71qk, each flag has probability at most \(\beta^{-K_0}\) for any fixed prescribed \(K_0\ge2\), with the corresponding auxiliary accuracy and cap size. This changes the original mixture-based flag, whose locality was not assumed.

At fixed \(L_i\) take pointwise extrema over **all** unflagged w in the compact separator space. Densities are jointly continuous in w and the group argument by positive finite integration. Both unflagged conditions are closed in w. These extrema are measurable, for example by compact projection of closed threshold sets on the nondegenerate local chart, and are unchanged by gauges because the corresponding set of w is carried bijectively to the new one. Use a constant ordinary experiment for an empty fiber. Add e to the upper envelope on the cap and use the same off-cap bounds as in 71qk. Any member of this nonempty family may serve as the center in its leverage proof, since all members are within squared Hellinger distance \(4b\) of one another through \(\gamma_i\). The center is needed only for the estimate. Thus (7)–(8) of 71qk apply directly with the same dimension, exponent and selection rate up to constants. Changing to the canonical coordinates preserves the analytic mixture bounds.

Use fresh public uniforms in these canonical coordinates. Sampling from the normalized envelope test can use a fixed measurable sampler from the density, so the sample, threshold and bit at fixed seeds are unchanged by gauges. Use the same convention for the public Haar proposal sequence, marks and first success indices at flagged sites. The whole uncapped experiment Z, including flags, public inputs and any encoding, is now built from invariant data within the windows and field-independent randomness. Specifically Z records the independent seed tape, flag list, sent bits and indices. When withholding \(H_0\), withhold the sampled test coordinates and padding choices as well. At \(H_0\) these are reproducible from the tape. In particular (1)–(3) apply to Z without disclosing \(H_0\).

### 3. Reattaching the initial readings

For any experiment J let \(\Pi(J)=E[E(S\mid J)^2]\). Now disclose \(H_0\). The framed coordinates are invertible at this reading. Conditional on \(H_0\), the latent separator vector and S, the local kernels remain the independent channels from §2. The flag list is a function of \(H_0,(W_i)_i\). Hence in the proof of SEED71qk §5, conditioning on this list and all other outputs still leaves the original site kernel unchanged at a fixed latent value. The same bit inequality (4) there applies under each resulting prior. The rejected-proposal indices at flagged sites still reproduce the exact kernel from fresh seeds. Consequently
\[
       \Pi(H_0,V_1,\ldots,V_n)\le\Pi(H_0,Z),                     \tag{5}
\]
where n is the number tested. For the uncapped protocol the expected transmitted length still obeys SEED71qk (3), with \(N=n,\ K=K_0\). Evaluation of the local tests requires the corresponding local inputs. Giving Z alone in (1) is a mathematical disclosure of the output, whether or not it can be decoded from a short string without \(H_0\).

Let \(Y\) include Z and optionally any of the invariant observations in the result. Let \({\cal R}_{\rm after}\) denote the original squared gain from restoring the rest of the list after \(H_0,V_1,\ldots,V_n\). Orthogonality, sufficiency and (5) give
\[
\boxed{\displaystyle
 E m_f^2\le U(3k/10)^2+
       E\big(E[S\mid H_0,Y]-E[S\mid\mathcal C,Y]\big)^2
                       +{\cal R}_{\rm after},\qquad
                  m_f=E[S\mid B,D].}                           \tag{6}
\]
In particular the initial levels are charged **after** Y here. Conditioning on Y can increase their gain. If desired include in Y the simultaneous orbit of all earlier transverse restorations, including the levels initially supplied, before reattaching their raw representatives. For a relative normal product one may read the orbit of its two original links. All such observations use transverse edges only. No statement for a decoder sign that depends on hidden projective data is used.

### 4. A raw staggered variant

There is also a version for actual raw pins. In the larger raw reading find one segment of each rail such that deleting all these segments disconnects the P slabs in the pinned graph. Its internal vertices must miss P, Q, and every remaining observed edge. Suppose the added invariant readings preserve the corresponding disconnecting center flip and all internal rotations and omit \(m_i\) edges of the i-th **segment**. Then (2) holds with these counts. The proof uses products of the indicated segments, including any intervening nonprivate factors, and restores just their own internal gauges.

For example take \(k=2h\le s/2\) and split rails into groups A and B, each with neighboring lines. Retain extra raw transverse rungs only between B lines at \(1\le x<h\) and only between A lines at \(h\le x<2h\). Use actual sufficient-shell tangents, for instance within two half-squares of the high time facet. Take the segments \([0,h]\) for A and \([h,2h]\) for B. Upon removal the additional edges on the B side attach only to the lower fragment, and those on the A side only to the upper fragment. At the common level h no transverse connection joins the fragments. All other raw cut readings stay outside the open cut apart from longitudinal runs. The shell and P do not bypass this interval around the circle by SEED71c §3. Thus the graph and incidence conditions hold, giving \(U(h)\) in the absence of other disclosures. One may read raw rungs at **every** intermediate level. This does not allow arbitrary rungs between groups.

## Not done / not checked

**GAP:** The new estimate charges all local messages jointly at the blind cut. It leaves the reattachment term in (6) and the later true gain open. Even independent fair bits can each have zero sign gain alone and jointly determine their parity. Gauge invariance of a local density up to conjugation would not suffice for (1) at fixed public seeds. The resolved frames and local flags are part of this construction. At fixed physical side \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and \(\beta\) asymptotic to a positive multiple of \(\log(1/a_{\rm lat})\), the stated k fits eventually. All comparisons are at finite cutoff before the other ordered returns. No full sign or continuum gap follows.

## Resume here

Test the orientation information in the earlier raw readings **conditional on the invariant output**. Any use of a shorter private segment must retain the graph disconnection and its internal gauge symmetry.
