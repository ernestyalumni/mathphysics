# YM-R71. A full periodic SU(2) cover bound after grouping temporal links

## Result

On the spatial three-torus of side \(2t\), compare periodic time \(t\) with \(2t\), using the same bare action in both boxes. Give the three temporal plaquette orientations Wilson coupling \(\beta>0\), and the three spatial orientations coupling \(\lambda\). There is an absolute \(c>0\) such that, whenever \(\beta=O(\log t)\) and \(|\lambda|\le c/(1+\beta)\), the complete time-direction cover cost
\[
       \kappa=2\log Z_t-\log Z_{2t}
\]
tends to zero. All transfer sectors and all spatial volumes prescribed above enter the estimate. In particular nonzero **fixed** \(\lambda\) are allowed at fixed \(\beta\) if sufficiently small. At increasing temporal coupling the proved window shrinks. The isotropic running sequence requires \(\lambda=\beta\).

## Labels

**Conjectured** under the program's review convention. This is a finite-volume paper proof submitted for independent review. **Reproduced** refers to the exact finite-group control below. The result concerns a family of anisotropic lattice actions. No isotropic continuum gap or comparison of continuum limits is claimed.

## Evidence

### A product integral with a gauge projection at each cut

Use normalized Haar measures and the unshifted Wilson weight \(e^{\beta\tau(U)}\), where \(\tau=\operatorname{tr}_{\mathbf2}/2\). Put \(a_0=\int e^{\beta\tau(g)}\,dg\) and \(k_\beta(g)=e^{\beta\tau(g)}/a_0\). Let \(H=L^2(G^{E})\) for the spatial edge set \(E\), \(G=\mathrm{SU}(2)\). Let \(K\) be the tensor product of the one-link convolution operators with density \(k_\beta\). The spatial vertex gauge projection \(P\) averages the action of independent group elements at each spatial site, and \(V\) multiplies by \(e^{\lambda\sum_p\tau(U_p)}\). Gauge invariance of the action and centrality of \(k_\beta\) give \(PK=KP,\ PV=VP\). Integration of the temporal links in the Wilson integral therefore gives
\[
   Z_n/a_0^{n|E|}=\operatorname{Tr}_H[(VK)^n P].
\]
This is the normalized, unsymmetrized convention for the periodic transfer in the YM-G02 rectangular construction. The symmetric and unsymmetric products have identical cyclic traces. Constants from shifting the plaquette action cancel between the boxes as well.

Choose slab lengths \(w_0,\ldots,w_{m-1}\) summing to \(t\). The double torus uses the very same list twice. Since \(P^2=P\), exactly one independent gauge projection can be inserted at the end of **each** slab:
\[
 \operatorname{Tr}_H [(VK)^tP]
   =\operatorname{Tr}_H\prod_{b=0}^{m-1}[(VK)^{w_b}P].
\]
The common spatial edges have identical labels on both boxes. The resulting integral can be written with independent underlying variables.

1. At each cut choose spatial links \(x_{b,e}\) with independent normalized Haar prior. For each slab choose independent normalized Haar \(g_{b,v}\) at each spatial vertex. For \(e=(v,w)\) the endpoints of its open path in slab \(b\) are \(x=x_{b,e}\) and \(y=g_{b,v}x_{b+1,e}g_{b,w}^{-1}\), with cut indices periodic.
2. Let \(p_w=k_\beta^{*w}\). For fixed endpoints the mass of the \(w_b\) electric steps is \(p_{w_b}(x^{-1}y)>0\). Divide the open link path measure by this density to obtain a probability bridge. With endpoints and gauges fixed, the bridges are independent over different slab-edge pairs. Each bridge needs only its own two endpoints and an independent auxiliary random variable: for fixed length, the conditional densities are Borel on a finite product of compact Lie groups, and can for example be sampled successively from transition densities proportional to \(k_\beta(u^{-1}u')p_r({u'}^{-1}y)\). Equivalently, disjoint factors below factor directly by conditional integration followed by their disjoint endpoint Haar integrals.
3. For each slab-edge pair introduce a mark \(f_{b,e}=p_{w_b}(x^{-1}y)-1\). For each slab-square pair introduce
\[
       f_{b,p}=\exp\left(\lambda\sum_{s=0}^{w_b-1}\tau(U_p(s))\right)-1 .
\]
The left slice is included in each slab and the right cut is excluded. The four paths around \(p\) supply the magnetic factor. The normalized Wilson integral is exactly \(\mathbb E\prod_i(1+f_i)\) over the independent Haar and bridge variables just described. No gauge fixing of a noncontractible temporal loop, integral over a single shared holonomy, or division by the volume of a stabilizer is needed.

### Uniform bounds on the marks

The one-link eigenvalues for dimension \(d\ge1\) are \(\rho_{d-1}=I_d(\beta)/I_1(\beta)\). The Haar character expansion of \(p_w\) has coefficients \(d\rho_{d-1}^w\). The integration-by-parts estimate in YM-R16 gives \(\rho_{d-1}\le e^{-(d-1)\alpha}\), \(\alpha=\operatorname{asinh}(3/(2\beta))\). Since \(|\chi_d|\le d\),
\[
 \|p_w-1\|_\infty\le\sum_{j\ge1}(j+1)^2e^{-jw\alpha}
   = (1+q)/(1-q)^3-1,\qquad q=e^{-w\alpha}.
\]
This sum is at most \(10q\) for \(0\le q\le1/4\). Set
\[
 D=256,\quad \delta=\frac1{100(D+1)^2},\quad
 \ell=\left\lceil \frac{\log(32/\delta)}{\alpha}\right\rceil,\quad
 m=\lfloor t/\ell\rfloor.
 \tag{1}
\]
For \(m\ge4\) take \(m-1\) slabs of length \(\ell\) and a final slab of length \(t-(m-1)\ell\), in \([\ell,2\ell)\). For
\[
                    |\lambda|\le \log(1+\delta)/(2\ell)                    \tag{2}
\]
every electric and magnetic mark has absolute value at most \(\delta\). These bounds apply pointwise before integrating. In particular they hold at all temporal gauge holonomies.

Make a graph of the marks by joining any pair that uses a common independent variable. A cut link belongs to at most ten marks (one electric and four square marks on either side of the cut). A vertex gauge variable belongs to six electric and twelve square marks. A bridge variable belongs to at most four square marks. A square mark can read eight cut links, four vertex gauges and four independent bridge variables. Its degree is at most \(8(10-1)+4(18-1)+4(4-1)=152\). An electric mark reads two cut links and two vertex gauges. Thus \(D\) bounds the maximum degree, independent of \(\ell,t,\beta\). Marks in different slabs can be adjacent only across a common cut.

### A finite zero-free disk with a volume bound

For any subset \(B\) of the marks define the polynomial \(Z(B;z)=\mathbb E\prod_{i\in B}(1+zf_i)\). The case of an empty subset is one. Expanding, the expectation on a subset factors over the connected components of its induced graph. A nonempty connected subset \(C\) has weight \(w(C)=z^{|C|}\mathbb E\prod_{i\in C}f_i\). Thus the polynomial sums products of these weights over families of disjoint, nonadjacent connected subsets. Fix \(x\in B\). Splitting according to the unique component containing \(x\), or its absence, gives the exact recurrence
\[
 Z(B;z)=Z(B\setminus\{x\};z)+
    \sum_{\substack{x\in C\subset B\\ C\text{ connected}}}
       w(C) Z(B\setminus N[C];z).                                         \tag{3}
\]
Here \(N[C]\) includes \(C\) and its neighbors.

For \(|z|\le2\) put \(a=1/(D+1)\). Induct on \(|B|\) to show every ratio \(Z(B;z)/Z(B\setminus\{x\};z)\) exists and differs from one by at most \(a/2\). For ratios on smaller sets the inverse absolute value is at most \(1/(1-a/2)\le e^a\). Deleting the remaining neighbors one at a time therefore bounds the quotient in each term of (3), after division by \(Z(B\setminus\{x\};z)\), by \(e^{a(D+1)|C|}=e^{|C|}\). There are at most \(D^{2(k-1)}\) connected sets of size \(k\) through a specified vertex: a deterministic traversal of a spanning tree is a walk of that length and recovers its vertex set. Hence the full departure of the ratio from one is at most
\[
 \sum_{k\ge1}D^{2(k-1)}(2e\delta)^k
    =\frac{2e\delta}{1-2e\delta D^2}<a/2 .
\]
This proves the induction, including nonvanishing on the closed disk. The logarithm with value zero at \(z=0\) is a sum of logs of the successive ratios. Each has absolute value at most \(-\log(1-a/2)\le a\), so on \(|z|\le2\),
\[
                   |\log Z(B;z)|\le |B|,\qquad
             |[z^k]\log Z(B;z)|\le |B|\,2^{-k}.                          \tag{4}
\]
This disk is in the common parameter that multiplies the local marks. It is obtained after exact integration inside each slab.

### Exact cancellation below one mark per time slab

Give every mark in slab \(b\) the same parameter \(z_b\). On the double both copies of slab \(b\) carry that identical parameter. Setting it to zero cuts both copies. After integrating its vertex gauges and conditional bridges at fixed left and right cut configurations, the slab has an integral kernel \(T_b(x,y;z_b)\). Setting \(z_b=0\) makes this kernel identically one. On the independent normalized Haar boundary space this is the rank-one projection onto constants. Assemble the ordered product \(T=T_0\cdots T_{m-1}\). The short and double partition polynomials are its cyclic integrals for one and two repetitions of the same labeled list. If any one slab parameter is zero, the two cyclic integrals obey the exact identity
\[
             Z_{\mathrm{double}}=Z_{\mathrm{short}}^2.
\]
Indeed cutting at the constant kernel separates the neighboring endpoints into independent Haar variables. On the double there are two such cuts, giving two independent copies of the short integral, including at complex values of the other parameters. Equivalently \(T\) has rank at most one and \(\operatorname{Tr}(T^2)=(\operatorname{Tr}T)^2\). The integral proof avoids assumptions on traces of complex marked kernels.

At the origin both partition polynomials are one, so the formal series \(2\log Z_{\mathrm{short}}-\log Z_{\mathrm{double}}\) vanishes when any \(z_b=0\). Every nonzero monomial thus contains every slab variable with positive exponent. Upon specializing all \(z_b=z\), all coefficients of degree less than \(m\) vanish exactly. This argument includes supports crossing the chosen seam, repeated labels, disconnected contributions to the unnormalized integrals and irregular slab lengths. It uses two repetitions of the **identical** list on the double. The graph bound is used only for the analytic tail, not for this cancellation.

There are \(M=6(2t)^3m\) marks in the short torus and \(2M\) in the double. Per-step scalars cancel. From (4), at \(z=1\),
\[
                   0\le \kappa \le 8M\,2^{-m}.                            \tag{5}
\]
The lower bound follows from the nonnegative spectrum of \(V^{1/2}KV^{1/2}\) on the gauge-invariant space. The upper bound sums the absolute coefficient tails of the two log polynomials. Since \(\operatorname{asinh}(x)\ge x/\sqrt{1+x^2}\) for \(x>0\), (1) gives \(\ell\le C(1+\beta)\) for an absolute \(C\). Thus (2) holds for \(|\lambda|\le c/(1+\beta)\) for sufficiently small absolute \(c>0\). At \(\beta=O(\log t)\), \(m\) grows at least on the order of \(t/\log t\), so (5) tends to zero faster than any inverse power of \(t\).



An explicit finite example is \(t=65536,\ \beta=5,\ \lambda=2^{-31}\). Take slabs of length 80 with the remainder absorbed into the last slab. Here \(e^{-\alpha}=\sqrt{1+(3/10)^2}-3/10<3/4\). Thus \(q<(3/4)^{80}\) in the electric bound. The magnetic bound is at most \(x/(1-x)\) with \(x=160/2^{31}\), by the positive exponential series. Both bounds are below \(\delta\). Taking \(m=819\) in (5) gives \(\kappa<2^{-750}<1/45\). The replay checks the rational comparisons.

### Finite control

On one spatial square with group \(\mathbb Z_2\), retain all four temporal walls and the spatial square weight. The check in `ledger/evidence/YM-R71/slabs.py` sums all sixteen link states and their conditional bridge weights on each slab. It assembles the coarse kernels using irregular lengths and verifies their partition traces against the independently reduced one-step flux transfer for the short and doubled circles. It also expands the marked partition and its formal logarithm with rational coefficients. With the spatial term set to zero the first winding coefficient is \(2u^{4t}\) at order \(4m\), where \(u\) is the temporal \(\tanh\) weight. At spatial weight 1/3 with slab lengths (2,3,2,2,3), the first surviving coefficient occurs at degree five, exactly the bound above. Its value is 11175723008/6731656365763916015625. This tests the four required wall edges, the two independent short copies, and the cyclic sheet identification. Run `python3 -B slabs.py` from the evidence directory and compare with `control.txt`.

A second standard-library program, `replica_check.py`, uses two spatial holonomies with a commutator weight in the non-Abelian group of permutations of three letters. The 36 link-state pairs have 11 simultaneous-conjugation orbits. The irregular-block trace matches the fine projected transfer, whereas omitting the interface gauge integral changes its value. The first four short-log coefficients are nonzero, yet their cover differences vanish. The degree-five defect equals an independent computation on the antisymmetric pair of replicas. Exact output is in `replica-control.txt`.

## Not done / not checked

At the isotropic coupling the magnetic mark bound becomes \(e^{2\ell\beta}-1\), far above the convergence criterion. Blocking in time is enough to make long electric paths close to Haar. It also sums the spatial action over that same time interval. The resulting competition is the obstacle to transferring this argument to the original trajectory. The finite group replay checks the identities in a reduced model. Independent review of the analytic estimates and a comparison with the physical isotropic family are separate obligations.

## Resume here

At the actual running coupling, construct a positive reference law for a temporal slab that also absorbs substantial spatial Wilson action. For that law, identify the degrees of freedom shared by neighboring slabs and bound the residual factors attached to their interfaces. Equations (3) and (4) give a quantitative target once a bounded-degree, small-residual representation is available. Establishing such a reference law is the open step.
