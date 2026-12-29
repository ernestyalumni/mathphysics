# YM-SEED71qvzj. A correlated Gaussian basis for the unsmoothed Wilson slice

## Result

Consider the ordinary isotropic SU(2) Wilson transfer T on a periodic spatial slice of side \(2m\). Use unit quaternions, probability Haar, and the two half magnetic weights as in SEED71qvzf (3). Put \(N=(2m)^3,\ m\ge\beta\to\infty\). There is an explicit orthogonal projection P on the full slice, depending on \(m,\beta\) only, such that
\[
\begin{split}
 \log\operatorname{rank}P &\le C N\beta^{-1/12}\log^2\beta=o(N),\\
 \frac{\operatorname{Tr}((I-P)T^h)}{Z_h}&\le \eta=C/\log\beta
                     \qquad\text{for every integer } h\ge m .        \tag{1}
\end{split}
\]
The same construction works with \(1/\log\beta\) replaced by any fixed positive tolerance in the trace fraction, with one fewer logarithm in the rank estimate and a tolerance-dependent constant. The projection uses a **single positive trial function** multiplied by ordinary harmonics on retained links and a jointly truncated Hermite basis on the other coordinates. The local precision and center of the Gaussian are specified below. It requires neither a thermal marginal density nor the eigenbasis of T.

Let \(C_m=T^m,\ M=P C_m P,\ K(A)=2\log\operatorname{Tr}A-\log\operatorname{Tr}A^2\). For sufficiently large parameters,
\[
              |K_m-K(M)|\le -2\log(1-\eta)-\log(1-2\eta).          \tag{2}
\]
The same right side bounds the **absolute variation** of the log purity along the first filtering step in §6. The normalized signed response on the remaining finite space still has to be estimated. The gain over SEED71qvzh is capture of the actual unsmoothed trace. This concerns the choice of basis. A density bound alone, for example the stronger decay power proposed for \(K_m/N\) in R354 (2), does not specify such a basis.

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer, SEED60 strip bounds, and the two-sided cochain and chart estimates below. Author-side readers checked the geometry, common-cut differential, gauges and total degree count. No measurement or implementation.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 414c077e4 "$N" | grep -E '/YM-(R(137-|266-|354-)|SEED(60-|69-|71q(b-|d-|h-|-|vz[fhi]-)))'
~~~

### 1. Retained links and coordinates

Use the names a,b,j for the spatial axes and normal for time. Set
\[
 r=\lfloor\beta^{1/4}\rfloor,\quad R=\lfloor r/1000\rfloor,\quad
 G=\lceil\beta^{1/6}\rceil,\quad d=\lceil\beta^{1/12}\rceil,\quad
 \delta=\beta^{-1/2}.
\]
All lifts below fit in their periods. The following choices can be made deterministically, e.g. starting at zero and distributing integer remainders evenly.

* Mark base levels on the j circle with consecutive cyclic distances between d and \(2d\). Retain all j links and both a,b tangential directions at every base level.
* Partition each of the three spatial circles into intervals of length between R and \(2R\), dropping the last G sites of each interval. Products of the shortened intervals are the cores. Retain every link based in the gaps. A core's active set U consists of all its remaining positive links, of directions a,b. Tails of active links in different cores have periodic maximum distance at least G.
* In each j column take the open forest on the consecutive sites from each base through the site just before the next base. Gauge its links to identity. There is one j link outside the forest per column per gap between base levels. The residual retained link variables y have count
\[
                       p\le C N(1/d+G/R)\le C N\beta^{-1/12}.       \tag{3}
\]
Indeed the spatial grid removes at most the sum of three axis fractions. Deleting forest variables costs nothing. At fixed forest inputs, the remaining links undergo endpoint rotations preserving their product Haar measure. The kernel is separately gauge invariant in the two ends, so its range is constant in the original forest inputs after the change. No long tree derivative is needed.

Work first with raw links. For each core choose one root with transverse coordinates near its center on a nearby base level. Use signed coordinate paths from the root in the order a,b,j,normal throughout its local lift, with product \(g_x\) to a vertex x. Plane paths use only retained links. For any link l from x to z put \(L_l=g_x U_l g_z^{-1}\), \(A_l'=\delta^{-1}\operatorname{Im}L_l\), in this core's frame. For active links set
\[
               X_e=\frac{2\operatorname{Im}L_e}{\delta(1+\operatorname{Re}L_e)} .
\]
The map in a core is product stereographic at fixed retained links, with Haar density proportional to \(\prod_e\delta^3(1+\delta^2 |X_e|^2/4)^{-3}\) relative to \(dX\). Denote the normalized density by \(\rho\). The omitted poles are Haar null.

### 2. A precision and a center on each core

We recall the extension in SEED71q §2 and SEED71qb §2. Use \(\mathrm d_1\) for link curl, \(K_0=\mathrm d_1^*\mathrm d_1\). For each active e let \(a_e\) be the two-sided extension with **unit** tangential value at e and zero on every other tangential link of the cut. In a half with normal bonds directed inward, for a unit entry of direction i at zero, tangential frequency k, write
\[
 q_l=e^{ik_l}-1,\quad \lambda=|q|^2,\quad
 0<\alpha<1,\quad \alpha+\alpha^{-1}=2+\lambda .
\]
The tangential value at depth h is \(\alpha^h{\bf e}_i\) and the normal value on bond \(h,h+1\) is \((\alpha-1)\alpha^h\bar q_i/\lambda\). Reverse orientation on the opposite side when needed. Values at zero frequency are immaterial. Translate to e and multiply by a smooth cutoff in bond midpoints about e, equal to one through r, zero past \(2r\), with derivatives of order l bounded by \(C_l/r^l\).

Put \(\lambda_{ef}=(K_0 a_e)(f)\) on the cut and \(D=(\lambda_{ef})_{e,f\in U}\), extended by the identity factor in color. The stencil within this core is on the cutoff plateau. Thus D is the restriction of the translation invariant symbol
\[
              [\lambda+2(1-\alpha)](I-qq^*/\lambda).
\]
The plane term alone dominates \(|q_j|^2\) on vectors with zero j component. Extend by zero outside U and use the sine inequality along j. Every string ends at a missing level in at most \(2d\) steps, so
\[
     c d^{-2} I\preceq D\preceq14 I,\qquad
     |\lambda_{ef}|\le C(1+\operatorname{dist}(e,f))^{-4}.         \tag{4}
\]
For the second bound use the plane symbol away from the cutoff, as in SEED71qd §4. The \((1-\alpha)\) part has order one near zero. On the annulus the commutator contains a first cutoff difference times at most an inverse cube. In particular the absolute row sums are bounded. Keeping the base levels and j links matters. If an entire spatial vertex star were active, its site gradient would be a null vector of the symbol.

For f off U on the cut let \(\widehat A_f\) be \(A_f'\) for retained f. For an active f of **another** core, replace its raw link by the detour along j to the preceding base, across there and back. Use the endpoint frames of the **current** core. All inputs of the replacement are retained. Define
\[
             B_e=-\sum_{f\ {\rm on\ cut},\ f\notin U}
                           \lambda_{ef}\widehat A_f,\qquad
             z=D^{1/2}(X-D^{-1} B).                               \tag{5}
\]
The sum is local with zero coefficients outside the cutoff stencil. D is deterministic, and B depends only on y in forest gauge.

Our coordinates are product Haar y and product standard normal z. Pullback from this probability space multiplies by
\(v=\prod_{\rm cores}(\gamma_B(X)/\rho(X))^{1/2}\)
where \(\gamma_B\) is the density of \(N(D^{-1}B,D^{-1})\) with respect to Lebesgue measure. This is an isometry onto the subspace constant on the discarded forest. Its image of 1 is positive almost everywhere and normalized. Under a raw site gauge the local framed variables rotate by the common root conjugation in each core. B and z rotate with them. The density ratio v is unchanged. For active derivatives all forest gauges are fixed, and the Euclidean gradient energy in z is invariant under these orthogonal changes. Thus we may estimate that energy in raw variables before forest fixing. For retained derivatives we work directly in the forest section.

### 3. A simultaneous tangent estimate for the whole slice

Use a periodic Wilson field of time period \(h\ge m\) in the original law. Let \(S\) sum all unscaled face prices. In each of three colors i define the parallel score \(Z_{e,i}=\delta^{-1}D_{a_e,i} S\). At a positive link f from x the left generator of \(D_{a_e,i}\) has coefficient \(a_e(f)g_x^{-1} i g_x\). The path to x avoids that link or ends in its inverse, so the summand is Haar divergence free. In the cut only e moves. The scaled generator \(\delta D_{a_e,i}\) acts there by the ith column of the chart matrix \(M_e\) on \(X_e\). No other chart, B, or endpoint frame in the cut moves. Write \(M_U\) for the direct sum of these matrices in U. Define
\[
              R_U=DX-B+\nabla_X\log\rho-M_U^{-\mathsf T}Z_U .
\]
For every active e we have
\[
  \|(R_U)_e\|_{L^2}
       \le C(r^{-1/2}+\delta r^{3/2}+\sqrt d/G)
       \le C\beta^{-1/8}.                                        \tag{6}
\]

Here are details using just fixed-order strip bounds. No simultaneous coupling of all the interiors is needed.

1. The scaled face chords have bounded moments of every fixed order. Each framed link chord within the stencil has fixed-order norm \(C_p\delta\sqrt r\). Indeed the paths compare by at most three exchanges across straight runs of length \(O(r)\), and SEED60 (1) holds for arbitrary periods. For active links the same proof gives \(\Pr(\operatorname{Re} L_e<0)\le C e^{-c\beta/r}\) by a union over these strips.
2. For the cochain in §2,
\[
  \|a_e\|_1\le Cr,\quad\|a_e\|_2\le C,\quad
  \|\mathrm d_1 a_e\|_1\le C\log(2r),\quad
  \sum_{f\ {\rm off\ cut}} |(K_0a_e)(f)|\le C/r.
\]
These are SEED71q (4) with unit boundary amplitude. The coefficients are inverse cubes with same-side inverse-fourth differences. The extension is harmonic off the cut. The cutoff commutator has size \(O(r^{-5})\) on bulk stencils and \(O(r^{-4})\) on \(O(r^3)\) interface stencils. These facts give the displayed counts.
3. In the derivative of each face a direct signed incidence uses a color rotated by a prefix of at most four framed links. The real trace kills the base commutator. Replacing every rotation by identity has second norm cost at most \(C\|a_e\|_1\delta\sqrt r\) by fourth moments. Replacing the scaled imaginary face by \(\mathrm d_1 A'\) costs \(C\delta r\) per face by the quadratic four-link product error, hence \(C\delta r\log(2r)\) after pairing with the curl. Summation by parts leaves \(K_0a_e\). Off the cut its pairing costs \(C/\sqrt r\). On the cut outside the core every detour has width one and length at most \(2d\), so \(\|A_f'-\widehat A_f\|_2\le C\sqrt d\). By (4) the absolute row sum there over other active cores is \(O(1/G)\). This proves (6) with \(DA'-B-Z_U\) in place of \(R_U\).
4. On the positive hemisphere the stereographic error \(X_e-A_e'\) is at most \(C\delta^{-1}|1-L_e|^3\). On the complement the Haar moment of \(X_e\) of any fixed order strictly between two and three is polynomial in \(\beta\). The single-link conditional density relative to Haar is bounded by \(C(1+\beta)^{3/2}\), by the six-staple spherical tilt, and the frame paths avoid this link. Hölder with the bad-hemisphere probability therefore gives \(\|X_e-A_e'\|_2\le C\delta^2 r^{3/2}\). Use the absolute row sum in (4). The Haar log derivative is bounded by \(C\delta\) per link. The stereographic differential is \( (1+\delta^2|X_e|^2/4)\) times an orthogonal map after the indicated generator scaling. Its inverse differs from identity by at most \(C\min(1,\delta |X_e|)\), with fourth norm \(C\delta\sqrt r\). SEED69 (5) and the second counting norm of \(a_e\) bound \(\|Z_e\|_4\) by a constant. The resulting errors fit (6).

### 4. The mean Hermite number and the two sides of the cut

For a kernel row let
\(\phi_h(u)=T^{(h-2)/2}T(u,\cdot)\), with the power defined spectrally. Its feature Gram kernel is \(T^h\). It is smooth in the input u, with \(\|\phi_h(u)\|^2=T^h(u,u)\). Take its inverse image in the coordinates of §2, namely \(\Psi_h=\phi_h/v\) as a function of y and z with values in the original feature Hilbert space. This formula differentiates the endpoint of a smooth kernel, also for **odd** h.

Let \({\cal N}\) denote the total Hermite number operator on z, acting as zero on y. On product standard Gaussian its quadratic form is the integral of squared Euclidean gradient. With operators on the new space interpreted by the isometry of §2,
\[
 \frac{\operatorname{Tr}({\cal N}T^h)}{Z_h}
 =\frac1{Z_h}\int \sum_U\|\nabla_{z_U}\Psi_h\|^2
 \le \tfrac14\sum_U E_h\,R_U^{\mathsf T}D^{-1}R_U
 \le C N\beta^{-1/12}.                                           \tag{7}
\]
The trace denotes the positive form trace. The last power is \(d^2\beta^{-1/4}=O(\beta^{-1/12})\).

To verify the inequality, differentiate the feature inner product in its two separate arguments and then identify them. At fixed pins the two cut-end log derivatives in X each receive the subtraction
\[
                  -\nabla_X\log v=(DX-B+\nabla\log\rho)/2 .
\]
The square-root factors cancel against the measure on the diagonal. In each open half add the interior part of the scaled parallel variation to its direct endpoint action variation. This changes the integrated pairing by zero. Indeed the normal-last paths in that half stay on that side, the two collars with their incident faces are disjoint before identifying the two ends, and the coefficient matrix \(M_U^{-\mathsf T}\) depends only on the endpoint. Interior Haar integration by parts first against the other direct derivative and then against its corrected version is legitimate. This uses only local disjointness of the **two ends**, even when variations of nearby e overlap within one end. On identifying the ends, each receives half the spatial action and the two corrected vectors sum to \(R_U\). At fixed y the derivative in z applies \(D^{-1/2}\). The cross term is bounded by one quarter of the squared sum in this metric since the squared difference is nonnegative. This proves (7).

All operations first apply on bounded chart subsets at fixed sizes. On the diagonal the direct scores are bounded at fixed parameters, the inverse distortion is bounded, and X has a second moment by §3. The Gaussian gradient integral is finite. Smooth cutoffs in z tending to one thus justify the Gaussian quadratic form by closure. Equivalently one can integrate the first derivatives against Hermite polynomials with cutoffs and use Parseval.

### 5. Paying for every retained variable

The retained variables are continuous. Use the sum \({\cal L}_y\) of their positive round Laplacians, at **fixed z**, in the forest section. There is a fixed integer b such that
\[
           \operatorname{Tr}({\cal L}_y T^h)/Z_h\le C p\beta^b.     \tag{8}
\]
Here and below the exponent is independent of the period. The following loose count suffices.

A unit retained derivative of any word used in (5) or the frames costs \(Cr\) by length, including any repeated links. Thus \(|\partial B_e|\le C\sqrt\beta r\) by (4). At fixed z the derivative of X is \(D^{-1}\partial B\). A core has \(O(r^3)\) rows, so this costs at most \(C d^2 r^{3/2}\sqrt\beta r\) per entry. The linear part of the map in z is deterministic. Each pin affects only the bounded-radius \(O(r)\) neighborhood in lattice distance, hence at most \(Cr^3\) active entries. This locality is in forest coordinates, where retained variables are independent under base Haar. The original gauge that led to the section is never differentiated. The inverse stereographic derivative is bounded by \(C\delta\). Endpoint rotations add \(Cr\). In the Jacobian, the Gaussian log density at the transformed X is constant at fixed z. Only the Haar factor varies with X and its log gradient costs \(C\delta\) per row. These estimates are uniform in z.

Finally a raw unit input derivative of the feature has norm at most \(3\beta\|\phi_h\|\), by the mixed endpoint identity and the two endpoint log weight bounds of \(3\beta\). Apply the chain rule to \(\phi_h/v\), sum the preceding polynomial costs and integrate its squared norm. For example \(b=12\) suffices in (8). This argument controls the inverse chart even near the coordinate pole. A bound that differentiates the forward chart there would require more care.

In the product coordinates keep simultaneously
\[
            {\cal N}\le L_*=\lceil N\beta^{-1/12}\log\beta\rceil,
       \qquad {\cal L}_y\le p\beta^{b+1}.
\]
Use the resulting projection P back on the raw space. The two operators commute in the product coordinates. Equations (7) and (8) and the union bound on spectral labels give (1). The total retained Casimir cutoff is important because m has no upper bound in terms of \(\beta\). The active rank is at most \(\binom{6N+L_*}{L_*}\). The remaining rank is at most
\[
      \left[e\sum_{\ell\ge0}(\ell+1)^2
              \exp(-\ell(\ell+2)/\beta^{b+1})\right]^p
       \le \exp(C p\log\beta)
\]
by exponential counting. This proves the asserted rank bound. For a fixed tolerance enlarge the coefficient in \(L_*\) by a sufficiently large fixed factor in place of \(\log\beta\). The basis can be listed by the two integer tests. In raw coordinates every element has the same trial factor v.

### 6. The signed response after removing the high modes

For \(h=m,2m\) write \(Z_h=\operatorname{Tr}T^h\). Put \(Q=I-P\). In the second trace,
\[
 0\le Z_{2m}-\operatorname{Tr}M^2
    =\|Q C_m\|_{\rm HS}^2+\|P C_m Q\|_{\rm HS}^2
    \le 2\operatorname{Tr}(Q T^{2m}).
\]
The first trace loses at most \(\eta Z_m\). In fact along
\[
        C_m^{1/2}(P+e^{-s}Q)C_m^{1/2},\qquad 0\le s<\infty,
\]
each trace is nonincreasing by positive order, with endpoint traces those of M. The variation of their log contrast is bounded by the two logarithmic changes added with multiplicities. This proves (2) and the absolute variation statement. Also for every integer \(q\ge1\),
\[
         \|M\|_{S_q}\ge (1-\eta)\|C_m\|_{S_q}.
\]
Indeed pair \(C_m^{1/2}P C_m^{1/2}\) against \(C_m^{q-1}\) by trace Hölder and apply (1) at \(h=qm\). Take the norm limit for infinity. For \(q=2\) this sharpens the second trace loss. Each of the two log changes with multiplicity lies between zero and \(-2\log(1-\eta)\). Thus the absolute endpoint error in (2) is at most \(-2\log(1-\eta)\), and the variation at most \(-4\log(1-\eta)\). Taking \(h\to\infty\) in (1) gives the same squared projection guarantee for the Perron vector, by simplicity of the top eigenvalue of the strictly positive transfer.

One can also use (7)–(8) directly without a tolerance. For the probability operator \(\rho_h=T^h/Z_h\) in the new coordinates, the entropy bound against the trial Gibbs operator of energy \(L=(\log\beta/12){\cal N}+\beta^{-b}{\cal L}_y\) gives
\[
 K(T^h)\le -\operatorname{Tr}\rho_h\log\rho_h
 \le \operatorname{Tr}(\rho_h L)+\log\operatorname{Tr} e^{-L}
 \le C N\beta^{-1/12}\log\beta.
\]
Indeed the first inequality is scalar Jensen on the eigenvalue probabilities. For the second, diagonalize in the trial basis, which can only increase entropy by concavity, and use the scalar Gibbs inequality. The Gaussian partition costs at most \(-6N\log(1-\beta^{-1/12})\), and the retained variables cost \(O(p\log\beta)\). This is an entropy density estimate. The total upper bound grows.

Here is an explicit finite remainder for SEED71qvzi (8). Choose any nonnegative diagonal A in the retained basis with the constant label as its only zero, for instance the sum of both degree costs. Put
\[
 M_s=e^{-sA/2}M e^{-sA/2},\qquad
 {\cal D}(s)=2\left(
 \frac{\operatorname{Tr}(A M_s)}{\operatorname{Tr} M_s}
 -
 \frac{\operatorname{Tr}(A M_s^2)}{\operatorname{Tr} M_s^2}
                     \right).
\]
The zero label represents v, and \(\langle v,C_m v\rangle>0\) by positivity. Thus
\[
   \left|K_m-\int_0^\infty{\cal D}(s)\,ds\right|
                 \le-2\log(1-\eta)-\log(1-2\eta).                 \tag{9}
\]
This follows by differentiation and the rank-one endpoint. Together with SEED71qvzi (8), (9) compares the **total signed integrals** with their respective endpoint errors. It gives no pointwise identification of smoothing parameters or comparison of partial integrals. To test a threshold one can directly evaluate \(K(M)\) or use the positive residuals of SEED71qvzh §7 within this finite space. In the latter use the transfer M itself with power one, or justify any replacement by powers of a shorter projected transfer separately.

## Not done / not checked

**GAP.** The compressed dimension can still be exponential in a growing power of the side length. Equation (1) counts external modes. Computing the entries of M still requires an interacting Wilson integral. Neither an efficient interior contraction nor a bound below 0.061 on the full contrast has been obtained. The note does not establish a gap, control a continuum limit or infer a rate for a particular bare trajectory from a density bound.

## Resume here

The remaining signed task in this basis concerns the retained Hermite excitations and the low-resolution link degrees together. Removing both by taking the zero label alone would require a separate overlap estimate. A small omitted **fraction outside P** does not supply that estimate.
