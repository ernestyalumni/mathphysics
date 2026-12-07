# YM-R71. A full periodic SU(2) cover bound after grouping temporal links

## Result

On the spatial three-torus of side \(2t\), compare periodic time \(t\) with \(2t\), using the same bare action in both boxes. Give the three temporal plaquette orientations Wilson coupling \(\beta>0\), and the three spatial orientations coupling \(\lambda\). With the constants \(D,\delta,\ell=\ell(\beta)\) of (1), let \(m=\lfloor t/\ell\rfloor\). If \(m\ge4\) and \(|\lambda|\le\log(1+\delta)/(2\ell)\), the complete time-direction cover cost
\[
       \kappa=2\log Z_t-\log Z_{2t}
\]
satisfies \(0\le\kappa\le8M2^{-m}=384\,t^3m\,2^{-m}\), where \(M=6(2t)^3m\). All transfer sectors and all spatial volumes prescribed above enter the estimate. Since \(\ell\le(1+\log(32/\delta))(1+\beta)\), the window contains \(|\lambda|\le c/(1+\beta)\) with the absolute constant \(c=\log(1+\delta)/(2(1+\log(32/\delta)))=3.7533\times10^{-9}\) (to the digits shown); the rational value \(c=1/270800900\) also suffices. Hence \(\kappa\to0\) whenever \((1+\beta)\log t=o(t)\) and \(|\lambda|\le c/(1+\beta)\), in particular at \(\beta=O(\log t)\). Nonzero **fixed** \(\lambda\) are allowed at fixed \(\beta\). Throughout the window \(|\lambda|\beta<3\log(1+\delta)/(4\log(32/\delta))<5.93\times10^{-9}\), so the bare coupling \(g_0^2=4/\sqrt{\beta|\lambda|}\) exceeds \(5.19\times10^4\) at every anisotropy. The isotropic line \(\lambda=\beta\) meets the window only for \(0<\beta\le\log(1+\delta)/4\approx3.785\times10^{-8}\). The isotropic running sequence requires \(\lambda=\beta\) at growing \(\beta\). The estimate concerns the time direction of anisotropic boxes and is not the program's seed, which asks for the cost in all four axis directions at the regulator's own isotropic coupling.

## Labels

**Conjectured** under the program's review convention. This is a finite-volume paper proof. Two reviews, [the first](YM-R71-claude-review.md) and [the second](YM-R71-claude-review-b.md), rederived every step and found no error; both reviewers belong to one model family, different from the author's, and their information independence is recorded in [YM-R71fix](YM-R71fix-review-closure.md). No step is kernel-checked. **Reproduced** refers to the exact finite-group controls below and to the exact rational checks of every numerical constant. The result concerns a family of anisotropic lattice actions. No isotropic continuum gap or comparison of continuum limits is claimed.

## Evidence

### A product integral with a gauge projection at each cut

Use normalized Haar measures and the unshifted Wilson weight \(e^{\beta\tau(U)}\), where \(\tau=\operatorname{tr}_{\mathbf2}/2\). Put \(a_0=\int e^{\beta\tau(g)}\,dg\) and \(k_\beta(g)=e^{\beta\tau(g)}/a_0\). Let \(H=L^2(G^{E})\) for the spatial edge set \(E\), \(G=\mathrm{SU}(2)\). Let \(K\) be the tensor product of the one-link convolution operators with density \(k_\beta\). The spatial vertex gauge projection \(P\) averages the action of independent group elements at each spatial site, and \(V\) multiplies by \(e^{\lambda\sum_p\tau(U_p)}\). Gauge invariance of the action and centrality of \(k_\beta\) give \(PK=KP,\ PV=VP\). Integration of the temporal links in the Wilson integral therefore gives
\[
   Z_n/a_0^{n|E|}=\operatorname{Tr}_H[(VK)^n P].
\]
This is the normalized, unsymmetrized convention for the periodic transfer in the YM-G02 rectangular construction. The symmetric and unsymmetric products have identical cyclic traces. Constants from shifting the plaquette action cancel between the boxes as well, because the double has exactly twice as many plaquettes and links.

Choose slab lengths \(w_0,\ldots,w_{m-1}\) summing to \(t\). The double torus uses the very same list twice. Since \(P^2=P\), exactly one independent gauge projection can be inserted at the end of **each** slab:
\[
 \operatorname{Tr}_H [(VK)^tP]
   =\operatorname{Tr}_H\prod_{b=0}^{m-1}[(VK)^{w_b}P].
\]
The projection at every cut is a convenience, not a necessity. The unprojected slab kernels are gauge covariant and therefore commute with \(P\), so one projection per period gives the same multivariate polynomial in the slab parameters below; omitting every projection changes the trace. Both reviews checked this in exact finite models.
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

Make a graph of the marks by joining any pair that uses a common independent variable. A cut link belongs to at most ten marks (one electric and four square marks on either side of the cut). A vertex gauge variable belongs to six electric and twelve square marks. A bridge variable belongs to at most four square marks. A square mark can read eight cut links, four vertex gauges and four independent bridge variables. Its degree is at most \(8(10-1)+4(18-1)+4(4-1)=152\). An electric mark reads two cut links and two vertex gauges. Thus \(D\) bounds the maximum degree, independent of \(\ell,t,\beta\). Marks in different slabs can be adjacent only across a common cut. Exact enumeration of the graph on cubic tori, done independently in both reviews, gives maximal degree 86 for square marks and 40 for electric marks, for every side and slab number tested; the bound 152 suffices.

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

The induction has a large margin. With \(e<2.7183\) the departure above is \(4.473\times10^{-4}\) times \(a/2\). Using the actual deletion cost \((1-a/2)^{-(D+1)}=(514/513)^{257}<1.65\) in place of \(e\), the departure is at most \(\theta_2=5.164\times10^{-7}\), so both bounds of (4) hold with \(|B|\) replaced by \(\eta|B|\), \(\eta=\theta_2/(1-\theta_2)<5.17\times10^{-7}\). The same induction closes on every disk \(|z|\le R\) with \(R\le60\) (departure \(8.34\times10^{-4}<a/2\) at \(R=60\)) and fails at \(R=61\). These constants are used only in the remark after (5).

### Exact cancellation below one mark per time slab

Give every mark in slab \(b\) the same parameter \(z_b\). On the double both copies of slab \(b\) carry that identical parameter: the double is the cyclic list of widths \((w_0,\ldots,w_{m-1},w_0,\ldots,w_{m-1})\) with parameters \((z_0,\ldots,z_{m-1},z_0,\ldots,z_{m-1})\). Setting \(z_b\) to zero cuts both copies. After integrating its vertex gauges and conditional bridges at fixed left and right cut configurations, the slab has an integral kernel \(T_b(x,y;z_b)\). Setting \(z_b=0\) makes this kernel identically one. On the independent normalized Haar boundary space this is the rank-one projection onto constants. Assemble the ordered product \(T=T_0\cdots T_{m-1}\). The short and double partition polynomials are its cyclic integrals for one and two repetitions of the same labeled list. If any one slab parameter is zero, the two cyclic integrals obey the exact identity
\[
             Z_{\mathrm{double}}=Z_{\mathrm{short}}^2.
\]
Indeed cutting at the constant kernel separates the neighboring endpoints into independent Haar variables. On the double there are two such cuts, giving two independent copies of the short integral, including at complex values of the other parameters. Equivalently \(T\) has rank at most one and \(\operatorname{Tr}(T^2)=(\operatorname{Tr}T)^2\). The integral proof avoids assumptions on traces of complex marked kernels.

At the origin both partition polynomials are one, so the formal series \(2\log Z_{\mathrm{short}}-\log Z_{\mathrm{double}}\) vanishes when any \(z_b=0\). Every nonzero monomial thus contains every slab variable with positive exponent. Upon specializing all \(z_b=z\), all coefficients of degree less than \(m\) vanish exactly. This argument includes supports crossing the chosen seam, repeated labels, disconnected contributions to the unnormalized integrals and irregular slab lengths. It uses two repetitions of the **identical** list on the double. The graph bound is used only for the analytic tail, not for this cancellation.

Both hypotheses are necessary for the argument, and each fails in an exact finite model while \(Z_{\mathrm{double}}\) at \(z=1\) is unchanged. If the two copies of a slab carry independent parameters, cutting one copy leaves an open chain of \(2m-1\) slabs and the factorization fails: in the \(\mathbb Z_2\) model of the first review \(Z_{\mathrm{double}}/Z_{\mathrm{short}}^2\) then differs from one by 0.09 to 0.53 percent, and in the \(Q_8\) and binary tetrahedral models of the second review it fails for every slab. If the second copy repeats the list reversed, or with two slabs interchanged, the cancellation already fails at degree two. A slab straddling the seam between the copies breaks it at degree one. Moving the seam inside an identical cyclic list changes nothing.

For \(0\le z\le1\) each factor \(1+zf_i=(1-z)+z(1+f_i)\) is positive, so \(Z(B;z)>0\) there. The analytic logarithm of the preceding section is therefore the real logarithm on \([0,1]\), and its Taylor series, which converges on \(|z|\le2\), is the formal logarithm used here. At \(z=1\) it gives \(\kappa\).

There are \(M=6(2t)^3m\) marks in the short torus and \(2M\) in the double. Per-step scalars cancel. From (4), at \(z=1\),
\[
                   0\le \kappa \le 8M\,2^{-m}.                            \tag{5}
\]
The lower bound follows from the nonnegative spectrum of \(V^{1/2}KV^{1/2}\) on the gauge-invariant space. The upper bound sums the absolute coefficient tails of the two log series: \(2\log Z_{\mathrm{short}}\) and \(\log Z_{\mathrm{double}}\) each contribute at most \(2M2^{-k}\) at degree \(k\ge m\).

Write \(L=\log(32/\delta)\), so \(19.16905<L<19.16906\). Since \(\operatorname{asinh}(x)\ge x/\sqrt{1+x^2}\) for \(x>0\), \(1/\alpha\le1+2\beta/3\), and (1) gives
\[
  \ell\le L(1+2\beta/3)+1\le(1+L)(1+\beta).
\]
Thus (2) holds whenever \(|\lambda|\le c/(1+\beta)\) with \(c=\log(1+\delta)/(2(1+L))\), which lies in \((3.75334,3.75335)\times10^{-9}\). Since \(L<96/5\) gives \(\ell<(101/5)(1+\beta)\) and \(\log(1+\delta)\ge\delta-\delta^2/2\), the rational \(c=\delta/41=1/270800900\) is also admissible. The bound (5) tends to zero whenever \((1+\beta)\log t=o(t)\), since then \(m\ge t/((1+L)(1+\beta))-1\) eventually exceeds any multiple of \(\log t\). At \(\beta=O(\log t)\), \(m\) grows at least on the order of \(t/\log t\), so (5) tends to zero faster than any inverse power of \(t\).

*Remark (sharper constants).* With the constants after (4), the same argument gives \(\kappa\le8\eta M2^{-m}\), and on the disk \(|z|\le60\) it gives \(\kappa\le4\eta_{60}M\,60^{-m}\cdot60/59\) with \(\eta_{60}<8.35\times10^{-4}\). At \(\beta=5\), where (1) gives \(\ell=65\), the paper bound (5) first certifies \(\kappa<1/45\) at \(t=3640\) (\(m=56\)); the two sharper forms do so at \(t=2080\) and \(t=390\). The window at \(\beta=5\) is \(|\lambda|\le\log(1+\delta)/130\), at least \(1.1646\times10^{-9}\).



An explicit finite example is \(t=65536,\ \beta=5,\ \lambda=2^{-31}\). Take slabs of length 80 with the remainder absorbed into the last slab, so \(m=819\) and the last slab has length 96. Recipe (1) would give \(\ell=65\) at \(\beta=5\); length 80 is admissible because the disk uses only \(|f_i|\le\delta\), which is checked directly for widths 80 to 96. Here \(e^{-\alpha}=\sqrt{1+(3/10)^2}-3/10<3/4\), since \(109/100<(21/20)^2\). Thus \(q<(3/4)^{80}\) in the electric bound, which is then below \(2.68\times10^{-3}\delta\). The magnetic bound is at most \(x/(1-x)\) with \(x=160/2^{31}\), by the positive exponential series; it is below \(0.493\,\delta\). Both bounds are below \(\delta\). In (5), \(8M=384\,t^3m=3\cdot819\cdot2^{55}<2^{67}\), so \(\kappa<2^{-752}<1/45\). The replay `slabs.py` checks the rational comparisons, and `ledger/evidence/YM-R71fix/endpoints.txt` records an independent exact check of every constant in this note.

### Comparison with other windows

[R67b](YM-R67b-electric-bridge-window.md) treats the same family of actions (all temporal orientations at \(\beta\), all spatial orientations at \(\gamma\)) and controls the time-direction cost for \(\gamma=o(1/\sqrt{Ft(1+\beta)})\), \(F=3(2t)^3\), of order \(t^{-2}(\log t)^{-1/2}\) at \(\beta\propto\log t\). The window here does not shrink with the volume: the exact cancellation below degree \(m\) removes the extensive part, which R67b's variance interpolation carries in its exponent. At accessible sizes R67b is stronger. Its example \(t=128,\ \beta=5,\ \gamma=2^{-21}\) gives \(\kappa<1/80\), whereas here \(m=1\) at \(t=128\) and no estimate results; (5) first certifies \(\kappa<1/45\) at \(\beta=5\) from \(t=3640\). [R16](YM-R16-sheet-seed.md), [R18](YM-R18-anisotropic-window.md) and [R19](YM-R19-conditioned-window.md) concern another family, with one strong orientation and five weak ones, two of them temporal, so neither result contains the other. On the isotropic line the window here is \(0<\beta\le3.785\times10^{-8}\), inside R19's isotropic strong-coupling interval \(0\le\beta\le\log(301/300)/2\approx1.66\times10^{-3}\). The disk (4) is in the mark parameter \(z\), not in a coupling, so it does not supply the zero-free hypothesis of [R20](YM-R20-fisher-zero-criterion.md).

### The boundary of the window

Since \(\ell\ge L/\alpha\) and \(\beta\alpha=\beta\operatorname{asinh}(3/(2\beta))<3/2\), every point of (2) satisfies
\[
 |\lambda|\,\beta\le\frac{\log(1+\delta)\,\beta\alpha}{2L}<\frac{3\log(1+\delta)}{4L}<5.93\times10^{-9},
\]
and the supremum is approached as \(\beta\to\infty\). With the anisotropic Wilson convention \(\beta=4\xi/g_0^2\), \(\lambda=4/(\xi g_0^2)\), one has \(\beta\lambda=16/g_0^4\), so the window lies in \(g_0^2>5.19\times10^4\) for every anisotropy \(\xi\). It is a strong-bare-coupling statement; its large-\(\beta\) part is the Hamiltonian limit at fixed large \(g_0^2\). The limit is structural, not a matter of constants. Small electric marks need \(4\rho_1^{w}\le\delta\), and \(\rho_1\ge1-3/(2\beta)\) by YM-R16, so \(w\gtrsim(2\beta/3)\log(4/\delta)\). Small magnetic marks need \(|\lambda|w\le\log(1+\delta)\). Hence any criterion that uses only pointwise smallness of the marks forces \(|\lambda|\beta\lesssim\delta/\log(1/\delta)\), whereas the isotropic running sequence has \(\lambda\beta=\beta^2\to\infty\).

### Finite control

On one spatial square with group \(\mathbb Z_2\), retain all four temporal walls and the spatial square weight. The check in `ledger/evidence/YM-R71/slabs.py` sums all sixteen link states and their conditional bridge weights on each slab. It assembles the coarse kernels using irregular lengths and verifies their partition traces against the independently reduced one-step flux transfer for the short and doubled circles. It also expands the marked partition and its formal logarithm with rational coefficients. With the spatial term set to zero the first winding coefficient is \(2u^{4t}\) at order \(4m\), where \(u\) is the temporal \(\tanh\) weight. At spatial weight 1/3 with slab lengths (2,3,2,2,3), the first surviving coefficient occurs at degree five, exactly the bound above. This sharpness presumes widths of at least two: a slab of width one has a rank-one first-order kernel, since its magnetic mark reads only the left cut, and with such a slab the degree-\(m\) coefficient vanishes identically (second review, \(Q_8\) with widths (1,3,2,4,1)). The theorem uses only the vanishing below degree \(m\). Its value is 11175723008/6731656365763916015625. This tests the four required wall edges, the two independent short copies, and the cyclic sheet identification. Run `python3 -B slabs.py` from the evidence directory and compare with `control.txt`.

A second standard-library program, `replica_check.py`, uses two spatial holonomies with a commutator weight in the non-Abelian group of permutations of three letters. The 36 link-state pairs have 11 simultaneous-conjugation orbits. The irregular-block trace matches the fine projected transfer, whereas omitting the interface gauge integral changes its value. The first four short-log coefficients are nonzero, yet their cover differences vanish. The degree-five defect equals an independent computation on the antisymmetric pair of replicas. Exact output is in `replica-control.txt`.

## Not done / not checked

At the isotropic coupling the magnetic mark bound becomes \(e^{2\ell\beta}-1\), far above the convergence criterion. Blocking in time is enough to make long electric paths close to Haar. It also sums the spatial action over that same time interval. The resulting competition, quantified in the section on the boundary of the window, is the obstacle to transferring this argument to the original trajectory. The finite group replays check the identities in reduced models only. No step is kernel-checked.

The program's seed asks for the cost in each of the four axis directions, at the regulator's own isotropic coupling, frequently along the regulator sequence at one fixed physical length. This note bounds only the time-direction cost of anisotropic boxes, which are not regulators of the construction. A paper argument for the three spatial directions of the same boxes is given in [YM-R71fix](YM-R71fix-review-closure.md); it does not touch the isotropic question, which remains open.

## Resume here

At the actual running coupling, construct a positive reference law for a temporal slab that also absorbs substantial spatial Wilson action. For that law, identify the degrees of freedom shared by neighboring slabs and bound the residual factors attached to their interfaces. Equations (3) and (4) give a quantitative target once a bounded-degree, small-residual representation is available. Establishing such a reference law is the open step.
