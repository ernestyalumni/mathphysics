# YM-SEED71qvzxpz. A positive decomposition of the thermal deficit at full coupling

## Result

For the ordinary SU(2) Wilson transfer, the loss \(1-\sqrt{Z_{2m}/Z_m^2}\) is a sum of nonnegative terms, one for each successive measurement on a spatial slice. Each term is a conditional fluctuation of a probability density in a positive two-path integral. A one-half estimate transfers ordinary high-confidence events to that integral with arbitrary earlier pins. Under the box estimates of PU, the cost of adding a fixed local graph with an empty surrounding box is \(O_\gamma(t^{-\gamma})\) for every fixed \(\gamma<4/3\), uniformly in how much of the slice outside the box was already read. The full sum retains all sectors and multiplicities.

Section 7 treats neighboring pins by a separate argument. Fixing prescribed products along a partition of every straight spatial row into lengths of order \(t\log m\) changes the weighted spectral list by at most any fixed inverse power of m relative to the full trace, for a sufficiently large length constant. The bound holds even for identity products on every time layer. Averaging over symmetry images permits simultaneous momentum and center-sector comparisons.

## Labels

**Conjectured** paper derivation pending independent review. The algebra of §§1–3 uses only the ordinary positive transfer. The local rate uses the **Source-claims** of PU §§12–16 for boxes in the fully coupled ordinary law, with the changes in §§4–5 below. Section 7 uses R98 §1 and the feature map of PY §1. The second Codex session had suggested a different sequential decomposition of an affinity with the product of the two single-cut marginals. Here the quantity decomposed is the square root of the actual purity.

## Evidence

From the repository root these commands locate the pin, the original reflection readings and the box inputs. The pin is an ancestor of this worktree.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git merge-base --is-ancestor b86f7c3f7 HEAD
git show b86f7c3f7:"$N"/YM-SEED71qvzxpu-weak-seam-window.md | nl -ba | sed -n '44,61p;192,219p;574,586p;661,681p;776,835p;892,921p;996,1014p'
~~~

The arguments are analytical. No field measurement or simulation was made.

## Not done / not checked

**GAP:** Adjacent later measurements can lack the empty box. The separated estimates also lose a factor equal to the number of measurements. Neither the full physical sum nor the continuum gap is controlled.

## 1. An exact identity with the Wilson normalization

Use probability Haar and the price \(1-\operatorname{Re}U_f\) with coefficient t, spatial side \(2m\), even return time m with \(\log m\asymp t\), and \(Z_j=\operatorname{Tr}T^j\). The derivation applies at any even return length \(n\ge m\) on the same spatial box. Set
\[
      A=T^{n/2}/\sqrt{Z_n},\qquad
      \rho=A^2,\quad H_n=\operatorname{Tr}\rho^2,\quad
      S_n=Z_n/\|T\|^n-1.
\]
The half kernel is real and strictly positive. In the ordinary n-ring let X be a whole spatial slice. Measure its raw spatial links in groups, or more generally refine a sequence of readings until X is known. Disintegrate the raw product Haar measure by each prefix v, writing \(dx=dv\,dx_v\). Here \(dv\) is the pushforward of the raw reference, and conditional reference measures are used for later readings. The operator and two numbers below are densities with respect to \(dv\),
\[
     K_v(y,z)=\int A(y,x)A(x,z)\,dx_v,\qquad
     L_v=\operatorname{Tr}K_v,\qquad a_v=\|K_v\|_2.
\]
Throughout, the index 2 denotes Hilbert–Schmidt norm on operators. Positivity as an operator follows by the integral of outer products. Also \(0<a_v\le L_v\), and \(L_v\,dv\) is the true n-ring prefix law. For a new reading s write \(ds\) for its reference conditional on v. Then \(\int K_{vs}\,ds=K_v\). Consequently
\[
  D_j=\int dv\,\left(\int ds\,a_{vs}-a_v\right)\ge0,\qquad
  \boxed{\displaystyle\sum_j D_j=1-\sqrt{H_n}.}                    \tag{1}
\]
The empty prefix gives \(K=\rho\). The final operators have rank one so their norms integrate to one. It also suffices to end on a slice known up to site gauge, since the half kernel is invariant there. In particular revealing a forest alone as the initial group costs exactly zero, by transitivity of site rotations on its link assignments. One may skip it by using tree gauge.

Here is the conditional quantity in each term. Put
\[
    Q_v(dy\,dz)=K_v(y,z)^2\,dy\,dz/a_v^2,\qquad
    p_s(y,z)=K_{vs}(y,z)/K_v(y,z).
\]
These are a probability and a conditional probability density, respectively. All expectations on the right of (2) use \(Q_v\). Then
\[
   D_j=\int dv\,a_v\int ds\,
      \left(\sqrt{\mathbb E p_s^2}-\mathbb E p_s\right)
     =\int dv\,a_v\int ds\,
      \frac{\operatorname{Var}(p_s)}
           {\sqrt{\mathbb E p_s^2}+\mathbb E p_s}.                \tag{2}
\]
Indeed the square root equals \(a_{vs}/a_v\), and the mean integrates to one. The zero-over-zero value is zero. This is an equality with a positive integrand, with no independent-marginal comparison loss. The weight \(a_v\) must be kept. It can be bounded above by \(L_v\), but replacing it everywhere by \(L_v\) need not give equality.

## 2. Absolute scalar tests

Let \(0<\tau<1\). If
\[
             \sum_j D_j\le 1-\frac{\sqrt{1+\tau^2}}{1+\tau}
                                                                    \tag{3}
\]
at length m, then \(S_m\le\tau\). Indeed (3) forces \(H_m>1/2\). Since \(H_m\le1/(1+S_m)\), first \(S_m<1\). The sum of squares of the excited weights in top units is at most \(S_m^2\), and \((1+x^2)/(1+x)^2\) is decreasing on \([0,1]\). This proves the assertion for the program's \(\tau=.030\) as well.

There is an exact count identity if several lengths are used. Write \(D(n)=\sum_j D_j(n)\), allowing different orders at each n. Since \(z(n)=\log(1+S_n)\) decreases and \(\log H_n=z(2n)-2z(n)\),
\[
      \boxed{\displaystyle
          z(m)=\sum_{i\ge0}2^{-i}\big[-\log(1-D(2^i m))\big].}    \tag{4}
\]
For the sum through \(i=k-1\) the omitted part is \(2^{-k} z(2^k m)\). Thus the partial sum is a lower bound and division by \(1-2^{-k}\) gives an upper bound. This refinement keeps the absolute normalization at every length. It is the repeated power-sum identity applied to (1).

## 3. A one-half bound for the extra measure

Fix one prefix v as a variable, before the next s. Sample v with mass \(a_v\,dv\) and then \(y,z\) from \(Q_v\). For each of the two factors \(K_v(y,z)\) in the square take the corresponding path of n steps with ends \(y,z\), constrained at its central cut only by v. Conditional on the displayed data the paths are independent. Denote this **subprobability** by \(\mathcal M\). Its mass is at most one. On one path \(p_s(y,z)\) is the conditional density of the new reading. A box in the first path disjoint from the endpoints and all the pins has its usual Wilson conditional law given the exterior. This follows by cancellation in the density, since the only extra factor relative to the two constrained path weights is \(1/a_v\) and the constraint identifying their readings involves only v. Take boxes whose full set of varied links is invisible to v.

Let B be any event on one half of the first path, including its adjacent central slice and its outer endpoint. It may depend on v. Write \(K_v^B\) for the first kernel with this event on that half, and \(K_v^{B,B}\) for the kernel with the event and its time reflection imposed on the two halves. Then
\[
 \begin{split}
    \mathcal M(B)
       &=\int dv\,\langle K_v^B,K_v\rangle_{\rm HS}/a_v\\
       &\le\int dv\,\|K_v^B\|_2
        \le\int dv\,\sqrt{L_v\operatorname{Tr}K_v^{B,B}}
        \le \sqrt{\mathbb P_n(B)} .                               \tag{5}
 \end{split}
\]
Here \(\mathbb P_n\) is the ordinary n-ring law. To check the second inequality, view the two half kernels as Hilbert–Schmidt maps on the central fiber with measure \(dx_v\). Their squared norms are \(L_v\) for the unaffected half and \(\operatorname{Tr} K_v^{B,B}\) for the restricted half. For a path event, each entry of the restricted map integrates its internal paths before squaring. Its Hilbert–Schmidt square thus uses two independent reflected interiors at fixed ends, as required. The trace integrated in v is the ordinary probability of both events, bounded by the one-event probability. This proves (5) on either half. No factor \(L_v/a_v\) appears, even for an unlikely prefix. The proof would not justify (5) directly for an event coupling both halves.

## 4. Local density comparison with the new weight

Take the fixed coupling t on the ordinary torus of the program. Let the next measurement be all the raw links in a **fixed connected spatial graph** of p edges at the center of the first path. Assume that the prefix observes only links outside the four-dimensional box of radius \(32R\) about this graph, or functions of those exterior links. It suffices that the prefix ignore all links varied inside that box. The radius \(R=\lfloor t^\alpha\rfloor\) is chosen by PU (41) for a fixed \(0<\gamma<4/3\). The spatial and temporal lengths are much larger than the box. All uses of high confidence mean exceptional mass at most \(O_F(t^{-F})\) for an arbitrary fixed F, with constants allowed to depend on F. Use the statement for each prescribed graph separately. The choice of graph here is fixed in advance. A graph chosen from exponentially many locations after seeing the pins would require an additional estimate. There is no union over a physical volume in the following argument.

Here is the needed form of the box comparison. There exists a common probability density \(\nu(s)\) against product Haar on the p links. Conditional on \(v,y,z\) we can split the true density as
\[
       p_s=g_s+b_s,\qquad g_s,b_s\ge0,\qquad
       (1-\delta)(1-e)\nu(s)\le g_s\le (1+\delta)(1-e)\nu(s),
       \qquad e=\int b_s\,ds ,                                   \tag{6}
\]
where
\[
       \delta=O_F(t^{-\gamma/2}),\qquad
       \int dv\, a_v\,\mathbb E_{Q_v} e=O_F(t^{-F}).
\]
The comparison may depend on the graph and the choice of box. It is uniform in the number and nature of the earlier exterior readings. We detail why the ordinary-law hypotheses in PU can be replaced here. Merely assuming the forward relative entropy inequality PU (60) would not prove (6).

### 4.1. Which events transfer

In both the larger and smaller cubes divide the plaquettes into the two time halves, counting a spatial plaquette on the middle slice just once. Every price is measurable on its own half. PU (4) and (5) of the present note give high confidence under \(\mathcal M\) that all scaled face chords are \(O_F(\sqrt{\log t})\) and that each cube's total scaled squared chord sum is \(O(R^4)\). In the sum bound apply the ordinary exponential estimate on each half separately and then (5). Conditional Markov estimates on bad exterior pins use only the unnormalized mass bound. For example, if an event has \(\mathcal M\)-mass at most \(\zeta^2\), the exteriors where its conditional probability exceeds \(\zeta\) have \(\mathcal M\)-mass at most \(\zeta\). This observation applies at every fixed cutoff stage. We never divide an error by the mass of \(\mathcal M\).

The signed reflected readings of PU §5.1 need particular care. A spatial reflection need not preserve an arbitrary earlier prefix. We use reflection **only on the ordinary n-ring**. For a source at or above the middle time choose temporal offsets in \([r,2r]\) going forward, with all transport paths in that half. For one below the middle use the backward offsets, reflecting the ordinary time convention as well if necessary. The spatial reflection preserves these choices, including for a temporal plaquette with the spatial coordinate as the reflection normal. Time reversal can shift the plaquette base by one step. Use the base of the reversed edge and the corresponding orientation, so the represented face is unchanged. The sources in question are far from the outer ends. The base and every transport path for either spatial measurement belong to a single time half.

On the ordinary ring the individual normalized raw vector readings have the smallness from PU §§12.1, 13.1, 13.4 and 15.1–2, prior to imposing any pins. To be explicit, PU §5.1 compares the two readings to a vector and its negative in a common frame with high confidence. The conditional iid reflection and signed-coordinate argument there then bound the norm of a single reading. These bounds are \(O_F(R^{-1+\epsilon})\) for the preliminary radius \(r_0=\lfloor\sqrt R\rfloor\) and \(O_F(r^{-2}R^\sigma)\) for the final radius \(r=\lfloor R^\rho\rfloor\), with the strict choices in PU (41). The same applies to the neighboring plane used to handle the one-step shift. For each such reading the norm event transfers to \(\mathcal M\) by (5). Use higher original confidence exponents for the square root and the polynomial number of stencils. Neither the harmonic part of a pinned field nor the joint event on the two time halves has been transferred by (5).

### 4.2. Reconstructing the pinned bounds

Given the exterior of the larger cube in the first path the local Gibbs measure is exactly the fully pinned Wilson measure used in PU §14.1. The complete central graph is free. Apply the distributed temporal gauge of PU (52)–(53), with the high-confidence face and energy bounds just obtained. The following are the steps where the law of the pins could matter.

* At typical pins the good completion gives the same interior bounds for the harmonic part by the pinned equations. The conditional integration by parts in PU (22), (35) applies to centered linear readings with bounded second norm and first norm \(O(R)\). The error in the directional derivative is \(O_L(R^3/\sqrt t)=o(1)\), using the convention that \(O_L\) allows fixed powers of \(1+\log t\). This gives the same conditional fixed moments and comparison of the preliminary raw readings with the harmonic field. Combine with their transferred smallness in §4.1 and the neighboring-plane recovery of PU §5.1. This proves PU (42) under the new pin law. The estimate is on the harmonic component in the larger frame.
* At these pins the column and rectangle tests normalized by the square root of their size again satisfy the two norm bounds. Repeating the conditional moment estimate gives PU (43), including rectangles straddling the center. This use of conditional moments avoids treating such a rectangle as a one-half event. The loop comparisons, change to the smaller distributed gauge, and column estimates in PU §15.1 are deterministic on these events. They give (61) there and the bounds needed for the smaller cutoff.
* Pass to conditioning on the smaller boundary only **after** obtaining the preceding high-confidence estimates. The conditions on the resulting smaller fields are measurable there and in the smaller interior. Use conditional Markov as above. In this pinned law PU (47), (49) apply by the same summation of vertical prefixes and the same-color cancellation. With the final signed weights scaled by \(r^2\), the first derivative costs \(O_L(r^2 R^{1+2\epsilon}/\sqrt t)=o(1)\). Comparison with the transferred final raw readings gives PU (54) in the smaller frame. All the required harmonic bounds can be taken on the fixed graph's fillings. These comparisons condition on good pins only for the local Gibbs estimates, never for the ordinary reflection.

Thus the remaining change of variables uses exactly the inputs of PU §§15–16. For a single plaquette the retained radial density is within relative error (62) of the common truncated Gaussian radius law. For a connected graph use the common corrected Gaussian of PU (65)–(67) and §16.3, before its final Haar admixture. For fixed p the strict inequalities give relative error \(O_F(t^{-\gamma/2})\) on each normalized retained part. Gauge averaging at the interior vertices preserves the conditional law and lifts this comparison to the raw links, including their relative orientations. A tree uses just product Haar. Put all exceptional exteriors and discarded interiors into the omitted positive measure. It has the asserted small total mass. Mixing the retained submeasures at fixed \(v,y,z\) preserves the relative comparison to the same density, proving (6).

## 5. Pricing this increment

Regardless of the cutoff, \(p_s\le C_p(1+t)^{3p/2}\). In fact, conditional on every other link, each free link has density proportional to \(\exp(t b\cdot x)\), \(|b|\le6\), on the unit three-sphere. Its peak is \(1/J(t|b|)\le C(1+t)^{3/2}\) by integration in a cap at the maximum. The same bound holds when conditioning on fewer links by taking mixtures. Exposing the p edges successively proves the joint bound. This uses no small-field assumption and does not depend on the prior exterior data.

For fixed v, consider \(q_s=g_s+e\nu(s)\) as a random function of \(y,z\). Then \(\int q_s\,ds=1\) and \(|q_s-\nu(s)|\le\delta\nu(s)\). Write \(\|\cdot\|_{2,v}\) for \(L^2(Q_v)\). By the variance formula in (2),
\[
  \int \|q_s\|_{2,v}\,ds-1\le C\delta^2 .
\]
Use \(p_s\le q_s+b_s\) and Cauchy–Schwarz on probability Haar to get
\[
      \int\|b_s\|_{2,v}\,ds
        \le [C_p(1+t)^{3p/2}\mathbb E_{Q_v} e]^{1/2}.
\]
Integrating with \(a_v\,dv\) and applying Cauchy again gives
\[
              \boxed{\displaystyle D_j\le C_{\gamma,p}t^{-\gamma}.} \tag{7}
\]
Choose \(F>3p/2+2\gamma\) in (6). This is why the claim uses fixed p. The pointwise density bound would be too expensive here for a graph growing as a power of t.

Any coarsening of the new reading costs at most this amount by the triangle inequality in (1). If some links of the fixed graph have been read earlier, and all the **other** earlier data are exterior, move those graph links immediately before the new ones. The cost of the last refinement is independent of the order of the same preceding data. It is bounded by the total cost of revealing the graph together, since each intermediate increment is nonnegative. This argument requires that the joint earlier data admit this separation into local and exterior readings.

## 6. An exact single-length test and other measurements

For a nested discrete positive operator measurement replace \(K_v\) by
\(\sqrt{\rho}\,E_v\sqrt{\rho}\),
where the positive effects sum over children to the parent and the root effect is identity. Use counting measure on each group. Suppose the final effects have rank at most one. More generally one may use the preceding continuous disintegrations. For \(2\le q\le\infty\) let
\[
         D_{j,q}=\int dv\left(\int ds\,\|K_{vs}\|_q-\|K_v\|_q\right).
\]
The triangle inequality and rank-one endpoint give
\[
       D_{j,q}\ge0,\qquad
       \sum_j D_{j,q}=1-\|\rho\|_q,\qquad
       \boxed{\displaystyle
          S_m\le .030\ \Longleftrightarrow\
                 \sum_j D_{j,\infty}\le 3/103\quad(n=m).}          \tag{8}
\]
For \(q<\infty\), \(\|\rho\|_q^{q/(q-1)}\le\|\rho\|\le\|\rho\|_q\), by the unit trace and positivity. For integer q the raw pin version of \(\|K_v\|_q^q\) is a positive path integral of q consecutive lengths n with the same prefix at the center of each length and normalization \(Z_n^q\). Equation (2) concerns the particular q equal to two. Its kernel ratios should not be used for a general quantum effect.

There is a useful relation for an entire group of successive refinements. Denote its total gains at q and at two by \(D_q,D_2\), writing v and \(vs\) for the endpoints of the group. Let \(a_v=\|K_v\|_2\), \(l_v=\|K_v\|_q\), and ignore zero operators. Then
\[
 \int dv\,ds\, a_{vs}
  \left\|\frac{K_{vs}}{a_{vs}}-\frac{K_v}{a_v}\right\|_2^2=2D_2,
       \qquad
       D_q\le D_2+\sqrt{2 D_2}.                                   \tag{9}
\]
The equality follows by expanding the square and integrating \(K_{vs}\) to \(K_v\). For the inequality, the absolute change in \(l/a\) is bounded by the displayed Hilbert–Schmidt distance by the reverse triangle inequality and \(q\ge2\). Integrate with mass \(a_{vs}\), of total at most one, use Cauchy–Schwarz and charge the change in the mass itself by \(D_2\), since \(l_v/a_v\le1\). Thus a run of J fixed graphs with each added outside the preceding boxes as in §4 costs \(O(\sqrt{Jt^{-\gamma}}+Jt^{-\gamma})\) even for (8). The loss of a square root is taken **once** on their combined cost. The same argument applies to any such run following an arbitrary initial exterior record. The premise requires that the preceding data for each step are exterior to its own large box.

### 6.1. Electric records of the original state

The following are separate examples of (8) on the original physical space. The sign and frequency inputs are at earlier pins on this branch.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git merge-base --is-ancestor 711c3d1da HEAD
git merge-base --is-ancestor d22283ad5 HEAD
git show 711c3d1da:"$N"/YM-SEED71qvzxpx-winding-operators.md | sed -n '543,571p'
git show d22283ad5:"$N"/YM-SEED71qvzxpy-sparse-electric-spin-lists.md | sed -n '253,305p'
~~~

First measure the three global center bits g, then every electric sign X on the spatial slice. By PX (28) under PX (21) the second step has \(D_{j,q}\le e^{-ct}\) uniformly for \(2\le q\le\infty\). Indeed the comparison terms \(K_g/N_g\) sum in norm to \(\|K_g\|_q\) within each sector, and the trace-norm error bounds all the q-norm errors. The **first** step still costs
\[
              \sum_g\|\rho P_g\|_q-\|\rho\|_q .
\]
In particular at \(q=\infty\) it counts just the largest weight in each sector other than the top sector, in units of the full trace. Ties can be resolved by designating any maximizing sector as top. Further refinements inside sectors are needed to count all other states.

In a separate variant, after measuring the center bits, measure the dimensions on the chords of PY §7 with independent random signs modulo the prime used there, keeping only the character y of the selected frequency subspace \(\mathcal R\). In other words take effects
\[
   E_y=\frac1{|\mathcal R|}\sum_{u\in\mathcal R}
                 \overline{y(u)}\prod_{e\in K}
                             \cos(2\pi u_e N_e/q_0),
\]
where \(q_0\) is the prime. Character orthogonality shows these effects are positive and sum to identity. They commute with the sector projections. For any fixed \(b>0\) the choice in PY (16) gives
\[
       \sum_y\left\|\sqrt\rho
          \left(E_y-\frac{I}{|\mathcal R|}\right)
                \sqrt\rho\right\|_1\le e^{-bV}.                    \tag{10}
\]
To verify this, write \(T=A_0 A_0^*\), \(B_0=A_0^*A_0\) with the analytic factor of PY §1. At length m the sandwiched trace norm for an insertion J is
\[
 \left\|\sqrt\rho J\sqrt\rho\right\|_1
 =\frac{\|B_0^{(m-1)/2} A_0^* J A_0 B_0^{(m-1)/2}\|_1}{Z_m}
 \le\frac{\|A_0^* J A_0\|_m}{\|B_0\|_m}
\]
by polar decomposition and Hölder. Apply PY (14), (16) to the nonzero modes and sum over y. The bound also pays the sum over the center projections by orthogonality and commutation. Thus this measurement adds at most \(e^{-bV}\) to any of the objectives. It has \(\exp[V\log t+O(V)]\) possible character labels because the kernel of the linear tests has codimension \(O(V/\log t)\) inside the \(2V+1\) frequency coordinates. The labels need not by themselves distinguish different spin dimensions.

These electric examples are suggested by the second Codex review. They are alternative measurement orders to the raw spatial one. Their bounds cannot simply be added to the local spatial-increment bounds, since the measurements need not commute.

## 7. Adjacent pins and long products

Here is a case without an empty box. The second Codex reviewer proposed the row test using the following explicit input.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git merge-base --is-ancestor 94a916530 HEAD
git show 94a916530:"$N"/YM-R98-time-columns-hamiltonian.md | nl -ba | sed -n '17,28p'
~~~

### 7.1. Uniform smoothing of an ordered product

Consider an ordered link product in the central slice with at least l specified links, each appearing just once, in either orientation, and no plaquette containing two specified links. Assume all previous readings ignore these specified links. In a path of (2) condition on every other raw link, including temporal rungs. The specified links are independent with densities proportional to \(e^{t b_e\cdot x_e}\) on the quaternion sphere, \(|b_e|\le6\). The two endpoint magnetic halves at the central cut together give the full face coefficient. The same calculation works for a homogeneous ring with a plane twist, since it can only change staple signs.

Under the conditional law each factor has a translate of a central density, also after inversion. In representation dimension d the multiplier has operator norm \(I_d(u)/I_1(u)\) with \(0<u\le6t\), or zero on nonconstant labels at \(u=0\). By R98 §1 it is at most \(\exp[-(d-1)/(1+6t)]\). Intervening specified group constants cost one in operator norm. Consequently the density of the product, against probability Haar, is in \(1\pm\delta_l\), where
\[
       \delta_l=\sum_{d\ge2}d^2 e^{-l(d-1)/(1+6t)}
                      \le C e^{-l/(1+6t)}
               \quad\text{if }l\ge1+6t .                          \tag{11}
\]
Indeed the Fourier series has this absolute nonconstant bound by multiplication of the matrices, the factor d in inversion and the trace bound d times operator norm. The last sum is bounded by a geometric series with quadratic coefficients. The mixture over the other links retains the same bounds, including at fixed \(v,y,z\). The Haar reference of the new reading is uniform. Formula (2) therefore gives \(D_j\le C\delta_l^2\) for \(\delta_l\le1/2\).

For example one may record **all** the straight winding holonomies in one direction, even after revealing every transverse link in the slice. The previous row products do not constrain the next row's links. The total additional cost is \(O(m^2 e^{-4m/(1+6t)})\). This gives a bound even with adjacent rows.

### 7.2. Conditional subdivision

Suppose the total P on a free straight segment has already been read, and both contiguous children have length at least l. With all other links fixed the child products are independent **before** imposing P. If \(f_1,f_2\) are their densities, then given P the first child has density
\[
          f_1(x) f_2(x^{-1}P)/(f_1*f_2)(P)
\]
against conditional Haar. This lies in \(1\pm C\delta_l\) by (11) for small \(\delta_l\), uniformly even at prescribed P. The other child is determined. In a nested subdivision the already revealed ancestor products impose no further condition given P and the off-segment links. Thus this bound survives mixing over the latter links in (2).

Partition rows by balanced subdivision until the terminal lengths lie in \([l,2l)\). If the initial full row length is \(2m\ge l\), splitting every length at least \(2l\) into its two integer halves does this. The combined loss for a prescribed family of edge-disjoint rows is at most \(C(V/l)\delta_l^2\), including the first full products, where \(V=(2m)^3\). With \(l=\lceil C_a(1+6t)\log m\rceil\) the loss is at most \(m^{-a}\) for any fixed a by choosing \(C_a\) large. This also follows by revealing just the terminal products in any order, since (1) telescopes to the cost of the same final information. A family can use all three directions at once if the initial readings ignore all those links.

### 7.3. Fixing a complete array of products on every time layer

The conditional density bound also compares the **full thermal count** to one in a constrained positive transfer. Prescribe a family of b edge-disjoint straight segments on a spatial slice, each of length at least l, with no repeated links on a segment. Different segments can touch the same plaquette. The whole family can be the terminal segments of §7.2 on every row of all three directions, with \(b\le3V/l\).

Let g be an arbitrary assignment of their product values. Write \(\nu_g\) for the probability Haar disintegration on the slice with those products fixed. For each segment use independent Haar on all but its final edge and solve for the final edge. Take \(T_g\) to have kernel \(T(x,y)\) on \(L^2(\nu_g)\), including the ordinary temporal gauge integrals. Its positivity follows directly from the Gram representation of PY §1 restricted to the slice, with the same positive continuous kernel. It is trace class since the squared feature norms are integrable on the compact pin space. One need not identify the pinned space with the physical subspace.

For \(j\ge3\), the ratio \(\operatorname{Tr}T_g^j/Z_j\) is exactly the joint density of the b products on all j slices at the repeated value g, relative to independent Haar on the products. This is the cyclic kernel integral disintegrated on every slice. To bound the joint density, expose the products in any order. The links of the next segment are still unconstrained by every previous observation. Given all other raw variables its links are independent as in §7.1. In particular the estimate is valid when previous observations include adjacent **temporal** slices. Integrating out the other links shows that each conditional density costs between \(1-\delta_l\) and \(1+\delta_l\). The continuous disintegration, or continuity of the finite integral in g and full support of Haar, gives the comparison at every prescribed value. For \(\delta_l\le1/2\),
\[
    \left|\log\frac{\operatorname{Tr} T_g^j}{Z_j}\right|
                 \le 2jb\delta_l,\qquad
    \left|\log\frac{\|T_g\|}{\|T\|}\right|\le 2b\delta_l .          \tag{12}
\]
The second statement follows by taking j-th roots and sending j to infinity on the same spatial lattice. Thus
\[
       \boxed{\displaystyle
         |\log(1+S_m(T_g))-\log(1+S_m(T))|\le4mb\delta_l .}        \tag{13}
\]
This is at most \(m^{-a}\) for the preceding l with an enlarged fixed \(C_a\). No short-time pressure estimate is used. In particular one may set every terminal product to identity on every layer. Every straight full-row winding product is then identity. One can choose the same subdivision in all parallel rows, so loops formed from the resulting bare coarse spatial edges are flat as well. The unsolved thermal information persists in the unconstrained interiors.

With a center twist at the closing step the same joint density argument compares the two twisted path integrals within factors \(e^{\pm 2jb\delta_l}\). In the constrained integral the final kernel is \(T(x,Cy)\), where C denotes the full plane shift on the raw **unrestricted** arrays. One cannot assume this shift acts within the fixed pin space. At \(j=m\), dividing by the respective untwisted traces gives absolute error at most \(e^{4mb\delta_l}-1\) for each twist ratio, using the original ratio in \([0,1]\) by kernel positivity and trace duality. Their finite Fourier combinations therefore recover the original sector probabilities to this absolute accuracy, without requiring sector projections on the pinned space.

### 7.4. All eigenvalues and their multiplicities

There is a stronger comparison using a common feature space. It also gives genuine symmetry sectors when the pin measure is invariant. Permit any fixed mixture \(\nu\) of the preceding slice measures, using the same upper bound b and length floor l. Mixture components can use different segment partitions. Put \(\delta=e^{2b\delta_l}-1\). We use the same unrestricted kernel T on both spaces and write \(T_\nu\) on \(L^2(\nu)\).

For fixed spatial slices x and y, disintegrate the two-step kernel on its middle slice. Conditional on all other links and the temporal rungs the same six-staple calculation applies. Hence, with \(dv\) denoting product Haar,
\[
 \left|\int T(x,v)T(v,y)\,(d\nu(v)-dv)\right|
                       \le\delta\, T^2(x,y).                      \tag{14}
\]
It holds at arbitrary endpoints. Both temporal sides are present. The pointwise comparison and the positive averaging over pins avoid any need to define a delta function as a bounded operator on the original Hilbert space.

Let \(\phi_x\) denote the full row \(M(x)\Phi(x,\cdot)\) of PY §1, so \(T(x,y)=\langle\phi_x,\phi_y\rangle\). On the common feature space put
\[
           B=\int|\phi_x\rangle\langle\phi_x|\,dx,\qquad
           B_\nu=\int|\phi_x\rangle\langle\phi_x|\,d\nu(x).
\]
Their nonzero spectra are those of T and \(T_\nu\), respectively. For any even integer \(j\ge4\),
\[
 \boxed{\displaystyle
      \|B_\nu-B\|_j\le
         \sqrt{\delta(2+\delta)}\,\|B\|_j .}                      \tag{15}
\]
Indeed the j-th power of the norm on the left is the trace of the j-th power of the self-adjoint difference. Expanding the trace gives the ordinary cycle of kernels T with signed measure \(d\nu-dx\) on **every** slice. All integrals are finite by the bounded row norms. Hold the even slices fixed and perform the odd integrals first. Equation (14) gains \(\delta^{j/2}\) in absolute value, leaving kernels \(T^2\) between even slices. Replace the remaining signed measures by \(d\nu+dx\). In this last positive integral restore the odd Haar slices to split each \(T^2\) back into two T factors. Now integrate the even slices first. Equation (14) bounds their positive sums by \(2+\delta\) times the corresponding Haar integrals. The final bound is \([\delta(2+\delta)]^{j/2} Z_j\), proving (15).

With \(\epsilon=\sqrt{\delta(2+\delta)}\), the power telescope gives
\[
   \|B_\nu^m-B^m\|_1 \le [(1+\epsilon)^m-1]Z_m,\qquad
   \|B_\nu-B\|\le\epsilon\|T\|.
\]
For the second bound take the limit in (15). In particular the sum of absolute errors of the sorted m-th powers, with multiplicities, is at most the first right side by the min–max comparison of PX §14.2. Enlarging the coefficient of \((1+6t)\log m\) in l gives any prescribed inverse power of m in relative error. This statement also applies to the single identity pin.

### 7.5. Symmetric pins

To retain genuine sectors the second Codex reviewer proposed averaging over images of the pin space. Use the finite group of spatial translations and all parallel translates of the three center-plane flips. A translated partition is still of the required kind, and a plane flip changes the product values only by signs. Take the uniform image mixture for \(\nu\). Both row maps intertwine the action on the spatial links with the action on the Gaussian features by permuting coordinates and changing signs as in PY §1. Every plane flip is well defined on the mixture. The product of two parallel flips is a site gauge transformation on the intervening strip, so it acts trivially on the nonzero spectral spaces, whose eigenfunctions are restrictions of gauge-invariant kernel sections or integrals of them. Equivalently the two row maps identify their positive spectral spaces with subspaces of the common feature space where these plane differences act trivially. There the translations and the three independent center flips commute.

Restrict (15)'s powered trace comparison to the joint blocks on that common space. The sum of the block trace norms is the full trace norm. Therefore one can sort within every momentum and center sector separately and **add** the absolute eigenvalue-list errors with the same total bound. No extra factor counting sectors is needed. In the identity example the mixture allows center sheets and translated subdivisions. It differs from imposing the same single assignment without the mixture.

The reviewer also suggested an alternative when a **single** assignment g must be kept. On the closed span of the feature rows, plane differences act trivially because the gauge-averaged rows are invariant under site rotations. This span contains the support of every \(B_g\), including singular pins. Let \(\Pi_\alpha\) be the simultaneous projections for the center and momentum labels there. With \(A_g\) the row map to \(L^2(\nu_g)\), form separate positive operators
\[
                  T_{g,\alpha}=A_g\Pi_\alpha A_g^* .
\]
For center alone the kernel for character \(\chi\) is the restriction of \(8^{-1}\sum_C\chi(C)T(x,Cy)\), where C runs over the eight plane choices. This kernel may have signs. The operator has the nonzero spectrum of \(\Pi_\alpha B_g\Pi_\alpha\). To compare **all** these operators, replace \(B_g\) by its block diagonal part \(\sum_\alpha \Pi_\alpha B_g\Pi_\alpha\) before taking powers. The block diagonal map is an average of unitary conjugations by independent block signs. It fixes B and contracts the Schatten norm of \(B_g-B\). Hence (15) still applies, and the power telescope proves the same total error on the sector lists. These operators on one pin space need not have orthogonal ranges. They are separate representations of the sectors, with no assertion that their powers sum to \(T_g^m\).

### 7.6. What the imposed products reveal

There is an independent powered check suggested by the second reviewer. Write \(s=2mb\delta_l\). Each of the three terms in
\[
  \|B_\nu^{m/2}-B^{m/2}\|_2^2
      =\operatorname{Tr} B_\nu^m+\operatorname{Tr} B^m
                   -2\operatorname{Tr}(B_\nu^{m/2}B^{m/2})
\]
uses ordinary positive kernel measures, the last with just half the slices restricted. The same product conditioning bounds its right side by
\((e^s+1-2e^{-s})Z_m\).
Factoring the difference of squares in the order \(D(D-E)+(D-E)E\) and applying Hilbert–Schmidt Hölder gives
\[
 \|B_\nu^m-B^m\|_1/Z_m
           \le (e^{s/2}+1)\sqrt{e^s+1-2e^{-s}} .
\]
This gives a smaller powered error for small s than directly telescoping (15).

There are two further consequences of (15) for a **single** fiber \(\nu_g\).

1. Write \(A_0\) for the feature map to the unrestricted slice with rows \(\phi_x\), and \(A_g\) for the same map to the conditional slice. Every eigenfunction of T with positive eigenvalue has a continuous representative. If \(B\psi_i=\lambda_i\psi_i\) in an orthonormal list of positive modes, these representatives are \(A_0\psi_i/\sqrt{\lambda_i}\). Restrict them to the prescribed products by using \(A_g\psi_i/\sqrt{\lambda_i}\). On all modes with \(\lambda_i\ge u\|T\|\), \(u>0\), the operator norm of the Gram difference from identity is at most \(\epsilon/u\). Indeed one compresses \(B_g-B\) to these modes and multiplies on both sides by the inverse square root of B there. In particular for any unit superposition in this band the density of the products under the squared wave function is uniformly within \(\epsilon/u\) of one. This includes superpositions of different center sectors. The restriction uses the conditional probability measure on a fiber. The fiber itself has zero mass for the original Haar measure when any product is fixed.
2. For a purification of the full thermal density, the unnormalized state of the reference after observing these products has density, up to the polar identification and transpose,
\[
       \sigma_g=B^{(m-1)/2} B_g B^{(m-1)/2}/Z_m .
\]
This follows by integrating the kernel sections over the given products, or by inserting the preceding eigenfunctions with their thermal square roots. Polar identification can be done on the support of B since the displayed outer powers kill its kernel. Consequently
\[
        \left\|\sigma_g-B^m/Z_m\right\|_1
              \le\|B_g-B\|_m/\|B\|_m\le\epsilon,
\]
uniformly in g by (15). This is Hölder with the two outer factors in exponent \(2m/(m-1)\). Integrating yields the same bound for the trace-norm error from giving the observer independent Haar products and the original reference state. No restriction on individual eigenstate probabilities enters here.

### 7.7. Why the uniform product estimate stops at this scale

The uniform mixing calculation has a matching length requirement for one straight segment. Put every off-segment link and rung at identity in the ordinary integral. Each free link then has central density proportional to \(e^{6t\operatorname{Re}x}\), independently of the others. The expectation of the normalized fundamental character of the l-link product is \(r^l\), with \(r=\mathbb E\operatorname{Re}x\ge1-C/t\). For this bound take \(u=1-\operatorname{Re}x\) and use the Haar density proportional to \(\sqrt{u(2-u)}\) on \([0,2]\). The numerator for \(\mathbb E u\) is at most \(C t^{-5/2}\) by scaling and the denominator at least \(c t^{-3/2}\) from the interval \([0,1/t]\). Thus the expectation is at least \(e^{-C'l/t}\) for large t, whereas the Haar expectation is zero. Since the test is bounded by one, a uniform density error at most \(m^{-a}\) requires \(l\ge c_a t\log m\). The conditional means are continuous in the raw pins, so taking essential suprema does not remove the example. This limits the **uniform conditional** argument. It gives no lower bound on the typical fluctuation in (2).

## 8. Scope of the remaining sum

Even after the comparisons above, many of the \(O(V)\) spatial refinements can be adjacent to a previous pin. A small total for separated observations does not bound their contribution. In the electric versions a large number of outcomes may cost very little while a final refinement carries the full remaining deficit. The trace over all states is present throughout.

## Resume here

A concrete next target in (2) is to control the conditional density fluctuation for shorter subdivisions after revealing the long products of §7. One may allow the common density in (6) to depend on v, since the variance in (2) conditions on v. A useful estimate would have to be summable over the slice. For example, with a number of blocks proportional to V the mean cost must be of order \(1/V\) with a sufficiently small coefficient for (3). The local polynomial suppression (7) is far larger at the matched scales. There is no inferred value of the physical excited weight.
