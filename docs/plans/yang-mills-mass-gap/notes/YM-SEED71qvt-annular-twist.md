# YM-SEED71qvt. The annular sign ratio and the cost of preserving projective data

## Result

Let \(\mathbb P\) be the ordinary Wilson law of SEED71c with one active spatial direction j. Consider any of these readings Z and target bits \(\tau\).

* For the terminal shell use \(Z=(B,D),\ \tau=S\).
* For the intermediate shell use \(Z=X_b,\ \tau=S\).
* For the annulus use \(Z=(Q_a,Q_b),\ \tau=\sigma_a\sigma_b\) of SEED71qvs.

Take radii in \([s/4,s/2]\), with \(b-a\ge2\) for the annulus. Then \(m=E[\tau\mid Z]\) is respectively \(m_f,m_b,\widehat H_{ab}\). Vanishing of \(E m^2\) at either of the latter two readings suffices for terminal sign suppression by SEED71qvs (2) and the exact version of (6).

For joint laws \(\mathcal L\) of two full fields U,V require
\[
            Z(U)=Z(V),\qquad \tau(U)=-\tau(V)
                         \quad\mathcal L\text{-almost surely}.
\]
The first sign is free. Charge only the marginal laws,
\[
             C(\mathcal L)=\tfrac12[D(\mathcal L_U\Vert\mathbb P)
                                      +D(\mathcal L_V\Vert\mathbb P)] .
\]
Then
\[
 \boxed{\quad C_*=\inf_{\mathcal L} C(\mathcal L)
          =-\log E_{\mathbb P}\sqrt{1-m^2},\qquad
       \tfrac12 E m^2\le 1-e^{-C_*}\le E m^2.\quad}                 \tag{1}
\]
Section 1 gives the normalized ratio, including cancellation of both cap factors for the annulus.

Let \(\mathcal D\) be the sum of squared projective link distances in the comparison region after the best endpoint-compatible alignment of §3. At large \(\beta,s\) there are absolute positive \(c_0,c,C\) such that
\[
 \boxed{\qquad c\beta s^2\ \le\
     \inf_{\mathcal L:\ E_{\mathcal L}\mathcal D\le c_0s^2}
                C(\mathcal L)\ \le\ C\beta s^2 .\qquad}             \tag{2}
\]
This includes arbitrary changes of center signs preserving the projective data in that alignment. In particular a vanishing cost in (1) requires a change of the hidden projective field. The lower bound in (2) uses the distance restriction.

## Labels

**Conjectured** pending independent review. **Source-claims** for the boundary chart, radial geometry, site action and ordinary face estimate. A proof reader proposed the raw twist and disjoint prism paths. The PI supplied the cap cancellation and emphasized the distinction between fixed-sign and free-sign costs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71c-sign SEED71qvc-radial-response SEED71qvq-common-surface SEED71qvr-charged-trace SEED71qvs-signed-bridges
do
    git show b0873b7b9:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Conditional ratios

For \(0\le i<s\) let T negate the j links at step \(x_j=i\) with transverse anchors in \([-d,s-1+d]^3\). Use \(0\le d\le s-1\) for the terminal observation, \(0\le d<b\) for the intermediate shell and \(a\le d<b\) for the annulus. The pins P are untouched. On the chart graph G this agrees with the site center change across the step, so B is fixed and S reversed. No outer reading changes. On the inner annular layer this also agrees with the site change across the step with return beyond the observed region. Hence \(Q_a\) is fixed and \(\sigma_a\) reverses. In every case
\[
                         (Z,\tau)\circ T=(Z,-\tau).
\]
Only the \(6(s+2d)^2\) faces crossing the transverse boundary at that step change sign. Write \(\mathcal F\) for these faces, \(\Lambda\) for the law of \((Z,\tau)\) and \(F(q,t)=(q,-t)\). Haar invariance gives
\[
 \frac{d F_\#\Lambda}{d\Lambda}(Z,\tau)
      = E_{\mathbb P}\!\left[e^{-2\beta\sum_{f\in\mathcal F}\Re U_f}
                                               \mid Z,\tau\right]
      =\frac{1-\tau m(Z)}{1+\tau m(Z)} .                           \tag{3}
\]
This is identical for all the allowed i,d. Both bit probabilities are strictly positive almost surely at finite cutoff.

For the annulus disintegrate product Haar given B. The raw layers \(x_a,x_b\) excluding duplicate P links are independent Haar at this reference. Assign each face to one of the regions with anchor levels in \([0,a],[a,b],[b,\infty)\), using a fixed rule on boundary ties. The extreme anchor levels in each face differ by at most one. With P fixed, integrate all remaining links in each region using chart-conditioned Haar inside. This gives weight
\[
           Z_{\rm in}(B,x_a)\,Z_{\rm ann}(B,x_a,x_b)\,
                              Z_{\rm out}(B,x_b).
\]
The cap factors are invariant under the site actions on their own endpoints by a change of variables in each cap. The annular factor is invariant under simultaneous actions. Each action fixes P and preserves the chart disintegration. Versions obtained by compact averaging suffice.

Take sections \(x_a^*,x_b^*\) at sign \(+1\), by successive coordinate minima on the compact raw orbits and then the fixed site change if needed. At the reference the two lifts given B and the two orbits are independent orbit Haar by invariance. Integrating out the common rotation leaves one relative rotation \(\gamma\) with normalized Haar on the group of SEED71qvs §1. Thus
\[
 \widehat H_{ab}(Q_a,Q_b)=
 \frac{\int\chi(\gamma) Z_{\rm ann}(B,x_a^*,\gamma x_b^*)\,d\gamma}
      {\int Z_{\rm ann}(B,x_a^*,\gamma x_b^*)\,d\gamma}.            \tag{4}
\]
The actual quotient law used in (1) is the pushforward of the product-Haar reference including its B marginal, multiplied by both cap factors and the denominator of (4), then normalized. The cancellation is only in the ratio.

### 2. Free signs and marginal entropy

If the first projected law is \(\nu\), the second is \(F_\#\nu\). Hence
\[
        C(\mathcal L)\ge\tfrac12\{D(\nu\Vert\Lambda)
                                   +D(\nu\Vert F_\#\Lambda)\}.
\]
At finite entropy equality is attained in the unrestricted problem by drawing \((q,t)\) from \(\nu\), then drawing full fields independently from the original conditional laws at \((q,t)\) and \((q,-t)\). The entropy chain rule applies to each marginal separately.

Completing the logarithm gives the entropy of \(\nu\) relative to the normalized geometric mean of \(\Lambda,F_\#\Lambda\), minus the log of their affinity. The two bit contributions to that affinity are both \(\sqrt{1-m(q)^2}/2\) against the ordinary Z marginal. This proves (1) using \(x/2\le1-\sqrt{1-x}\le x\) for \(0\le x\le1\). At the optimum the common Z law has density proportional to \(\sqrt{1-m^2}\) relative to its original law, and the initial sign is fair. Fixing the first sign positive with the same unconditioned entropy references would add \(\log 2\), since it restricts the geometric mean to a half-mass set.

### 3. Endpoint-compatible alignment

Denote the two other spatial coordinates by y,z. For each \(y\in\{0,\ldots,s-1\}\) take a prism with third coordinate \(0\le z\le s-1\). The disk of unit squares in the \((x_j,t_{\rm time})\) plane is one of these.

* For \(X_b\) take \([-b,s-1+b]\times[-b,0]\). For the terminal observation take \([-2s,2s]\times[-2s,0]\).
* For the two shells take the belt between the polygonal paths at a,b in SEED71qvs §2, closed by the two pin segments at time zero. Equivalently remove the unit squares of the rectangle for a from the rectangle for b and keep the edges and vertices of retained squares.

Take the product with the z interval in the unit cubical subdivision. The side walls are the boundary polygon times that interval. The prisms for different y use disjoint faces. Let E be their union of edge sets.

Use site rotations g satisfying
\[
                       V_e=g_x (TU)_e g_{x'}^{-1}                   \tag{5}
\]
on the endpoint data below, for \(e=(x,x')\). In particular (5) holds on all wall edges.

* For the two direct sign readings require (5) on G, P and the outer raw shell. The full charts of TU and V coincide since their B and S coincide. By SEED71 §4 the G links can be matched by site rotations equal to identity at every contact. Extend by identity off G. The outer shell misses all free G vertices at these radii for large s. At time zero, edges along the central part lie in G, including the positive j leads. Extensions to either side use P for the radial rectangle. For the terminal rectangle the negative extension uses D for \(-2s\le x_j<-s\) and P for \(-s\le x_j<0\). The positive extension uses P up to \(2s\), and z edges at \(x_j=2s\) are in D. The two extreme j walls and the lower time wall use the observed shell. In particular the plane at time \(-2s\) belongs to the opposite time cell.
* For the annulus require (5) on both raw layer graphs and P. After T, orbit equality gives a matching rotation per layer, of the same character on both since the endpoint sign products of TU and V agree. Normalize each negative pin sign to \(+1\) by a global center change if needed. The two actions now agree on P. The two layer graphs have disjoint vertex sets off P since anchors incident to one vertex have distances differing by at most one. Thus the actions extend to one g. Each bent path and its z edges are on the corresponding layer, with the two closing strips at time zero in P.

These alignments are feasible almost surely for finite marginal entropies. Use a fixed allowed T and define
\[
       \mathcal D(U,V)=\min_{g\ {\rm satisfying}\ (5)}
         \sum_{e=(x,x')\in E}\min_{\epsilon=\pm1}
                         |V_e-\epsilon g_x U_e g_{x'}^{-1}|^2 .
\]
The constrained minimum is measurable by adding integer multiples of the summed squared errors in (5) to the objective and taking the increasing limit of unconstrained minima, using compactness and continuity in g. This is a distance cost with specified wall alignment.

### 4. A simultaneous cost across the prisms

For an allowed g use a nearest sign \(z_e\) at each edge in E, with corresponding chord error \(d_e\). At any wall edge it is exactly the edge sign of T, and \(d_e=0\). On the boundary of each disk these signs multiply to \(-1\). In the two direct cases only the time-zero crossing is changed. For the belt only the inner long crossing is changed. In both cases the signs are constant in z on corresponding edges, and all z signs on the wall are positive.

Mark a face f if its edge signs multiply to \(-1\). Each wall face is unmarked. At each cube the number of marked faces is even. At either end section the number is odd by multiplying signs around the disk. In the dual graph of cubes with one terminal for each z end the marked faces therefore contain a simple path between the terminals. This path has at least s faces. Choose one such path for each y, for a total of \(n\ge s^2\) distinct faces. This requires no probabilistic hypothesis on the selection of signs or paths.

At every marked face the unit quaternion triangle inequality gives
\[
           2\le |1-U_f|+|1-V_f|+\sum_{e\in f} d_e .
\]
Indeed the four-link product in V is within the last sum of the negative conjugate of \(U_f\). Write \(c_f(U)=1-\Re U_f\). Sum squares by Cauchy and use the bound of six incidences per edge, taking g minimizing \(\mathcal D\). For the union A of chosen paths we get
\[
             4n\le12\sum_{f\in A}[c_f(U)+c_f(V)]
                                    +36\mathcal D(U,V).             \tag{6}
\]
Thus when \(\mathcal D\le s^2/18\), one field pays at least \(n/12\) on some such A.

Let \(\mathcal B\) be the single-field event that this occurs for at least one set of paths. For each fixed set, SEED41e (3) bounds its probability by \(2^{3n/2}e^{-\beta n/24}\). There are at most \((C s^2)^s C^n\) choices at total length n. The first edge of each path has \(O(s^2)\) choices, each further step has at most five, and length compositions cost at most \(2^n\). Thus
\[
                  \mathbb P(\mathcal B)\le e^{-c\beta s^2}          \tag{7}
\]
at sufficiently large regulators. Under the mean constraint in (2) with \(c_0=1/36\), Markov and (6) give
\(\mathcal L_U(\mathcal B)+\mathcal L_V(\mathcal B)\ge1/2\).
For either marginal \(\nu\), binary data processing gives
\[
             D(\nu\Vert\mathbb P)\ge
          \nu(\mathcal B)\log(1/\mathbb P(\mathcal B))-\log 2.
\]
This proves the lower bound of (2) without any conditional independence of the fields. For the upper bound draw U from \(\mathbb P\) and set \(V=TU\). This has \(\mathcal D=0\), with \(D(T_\#\mathbb P\Vert\mathbb P)\le2\beta|\mathcal F|\) directly from the raw ratio. This completes (2).

### 5. Consequence for the hidden comparison

The excess over (1) for any admissible pair is exactly the KL divergence of its first projected law from the normalized geometric mean in §2, plus half the sum of the two marginal conditional KL divergences against the original conditional field laws given their own reading and bit. This follows by retaining both chain-rule remainders. In particular (2) charges any alignment restriction even if its implementation keeps the two observable marginals optimal.

For a further direct implication, under any admissible sequence with \(C(\mathcal L)=o(\beta s^2)\), (7) and binary data processing force
\[
                \Pr_{\mathcal L}(\mathcal D\le s^2/18)=o(1).
\]
No estimate here bounds the cost of a change on the required larger scale.

## Not done / not checked

**GAP:** The normalized signed partition ratio in (4) on a physical annulus is uncontrolled. So is the unrestricted cost for the actual terminal sign in (1). Suppression of this sign alone would still leave the other selector terms and the continuum construction open.

## Resume here

A sufficient upper estimate in the terminal case would be an opposite-sign pairing with both marginal KL divergences vanishing. Such a construction must move the projective field and can leave the projection law free, subject to the precise entropy penalty in §5. The data-processing comparison does not permit fixing a cheap new distribution of boundary pairs without paying this penalty.
