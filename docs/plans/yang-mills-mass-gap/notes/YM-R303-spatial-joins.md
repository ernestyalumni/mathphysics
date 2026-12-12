# YM-R303 | Spatial slabs with several heat joins on the same field

## Result

Consider a periodic three-dimensional spatial lattice with integral sides \(n_i\ge3\), \(V=\prod_i n_i\). Put an ordinary spatial \(SU(2)\) link field at each vertex of a finite graph of layers. An ordinary edge of the graph represents a Wilson time step with its own temporal links. Other edges are individually site-projected spatial heat kernels. Repeated edges are allowed. A layer can occur in several different heat factors. The same layer field is used in all of them. Count incidences with multiplicity, including both ends of a loop. Step couplings, selected steps, heat times and additional magnetic couplings are spatially uniform for each given layer or graph edge. Only the cube pattern below varies in space.

Soften ordinary plaquette coefficients by a pattern on spatial cubes, with a separate entry for every chosen time step. The precise distribution over faces and edges is in Section 1. For a deterministic pattern \(\gamma=(\gamma_c)_c\) with entries in \([0,1]\), let \(Z(\gamma)\) be the full positive integral. Write \([v]\) for repeating the vector \(v\) of step entries on every spatial cube. Then
\[
              \boxed{\quad
            \log Z(\gamma)\le \frac1V\sum_c\log Z([\gamma_c]).
                     \quad}                                        \tag{1}
\]
In particular let \(S\) be the sum of the unscaled prices on any deterministic set of ordinary time steps with common coupling \(t\), and \(M_c\) the portion on spatial cube \(c\). For any set of cubes \(D\) and \(0\le u\le1\),
\[
              \log\mathbb E\exp\!\left(ut\sum_{c\in D} M_c\right)
                  \le\frac{|D|}V\log\mathbb E e^{utS}.              \tag{2}
\]
The expectation uses the same unmodified positive joins on both sides. This gives YM-R290 (15) and YM-R292 (16), including a single layer in the latter, as well as the separate-boundary version with individual \(B(x,\mathbf1)\) factors. In YM-R292 (15) the single layer means an entire ordinary step \(L_j\) with its two magnetic halves. Additional constant magnetic terms are never softened. These pressure estimates only use \(u\le1/2\).

## Labels

**conjectured**. Paper verification of the spatial repetition argument, using positive exponential tensors, site integration and Schatten Hölder. This is a version of the chessboard estimate with a specified slab decomposition. No measurement, formal replay or estimate of the partition function at a physical scale.

## Evidence

### 1. Products and allocations

At layer \(\alpha\) denote the link on \(e=(i,j)\) by \(x^\alpha_e\). Use probability Haar on all original links. Write \(p(z)=1-\operatorname{ReTr}(z)/2\) and \(P(x)=\sum_f p(U_f(x))\) over spatial plaquettes. An ordinary oriented step \(a=(\alpha,\beta)\) has its own site variables \(g_i^a\) with probability Haar and price
\[
 L_a=\tfrac12[P(x^\alpha)+P(x^\beta)]
     +\sum_{e=(i,j)}p\big((x^\alpha_e)^{-1}
                                g_i^a x^\beta_e(g_j^a)^{-1}\big).
\]
Each step may have its own coupling \(t_a\ge0\). Assign to \(M_{a,c}\) a quarter of each of the six magnetic face prices of \(c\) at **each** incident layer and a quarter of each of the twelve electric prices based on its spatial edges. Each magnetic face belongs to two cubes, each spatial edge to four, so \(\sum_c M_{a,c}=L_a\). Replace the step weight by
\[
                    \exp\{-t_a\sum_c(1-\gamma_{a,c})M_{a,c}\}.
\]
Thus two steps that meet at a layer still own separate halves of its magnetic weight. One may also keep additional spatial magnetic factors of constant nonnegative coupling. For (2) sum \(L_a\) and \(M_{a,c}\) over the selected steps.

For a heat edge \(a=(\alpha,\beta)\) introduce **new** site spins \(g_i^a\) with probability Haar. Its factor is a product over \(e=(i,j)\) of
\[
 k_{\tau_a}(x^\alpha_e,g_i^a x^\beta_e(g_j^a)^{-1})
             =k_{\tau_a}(g_i^a,x^\alpha_e g_j^a (x^\beta_e)^{-1}),  \tag{3}
\]
where \(0<\tau_a\le\infty\) and \(k_\infty=1\). Use the round heat on a unit quaternion. Identity (3) follows from right translation by \(g_j^a(x^\beta_e)^{-1}\) and symmetry. The ordinary electric factor has the identical rearrangement with \(k(u,v)=\exp(-s(1-u\cdot v))\), where \(s\) includes its assigned coefficient. A heat edge may instead end on a fixed identity spatial field. There are no ordinary steps at a fixed field. Constants independent of \(\gamma\) cancel in (1).

### 2. A positive operator for a prescribed slab

Choose the first spatial direction. A plane state \(\xi\) contains all transverse spatial links at every dynamical layer and all the site variables of the ordinary and heat edges. Use product probability Haar for this state. All planes carry copies of the same space. The links crossing from plane \(j\) to \(j+1\) are a tuple \(h=(h_i^\alpha)\), one group element per dynamical layer and transverse site. Acting on the far plane \(\eta\), this tuple operates on its transverse links by site gauge rotation and on each edge spin by
\[
             g_i^a\longmapsto h_i^\alpha g_i^a(h_i^\beta)^{-1}.
\]
At a fixed identity field use \(h_i^\beta=1\). This is a measure-preserving product action on the plane. In particular two heat edges incident to one layer transform with the **same** \(h_i^\alpha\). Their separate spin coordinates remain distinct.

First set every crossing link to the identity. The crossing kernel \(D_j(\xi,\eta)\) is a product of the following one-coordinate kernels.
* For every transverse link it is a positive exponential tensor \(\exp(-s(1-u\cdot v))\) with the sum \(s\ge0\) of its magnetic coefficients in this slab.
* For every ordinary edge spin it is the same type of exponential tensor with its electric coefficient. For each heat edge spin it is its own \(k_{\tau_a}\).

Indeed a magnetic plaquette containing the slicing direction compares two copies of a transverse link after transport by its two crossing links. For the electric and heat comparisons use (3). All cubes incident to a crossing face or a spatial edge running in the slicing direction belong to this slab. Thus no crossed coefficient needs data from another slab. The exponential kernels are positive semidefinite by the power series of \(\exp(su\cdot v)\) in tensor powers. The heat kernels are positive semidefinite by the semigroup property. Their product on the plane is positive semidefinite, with the constant kernel allowed.

Each comparison is invariant under simultaneous action on both planes, since the two occurrences of each individual coordinate undergo the same pair of left and right rotations. In particular \(D_j\) commutes with the orthogonal projection \(\Pi\) obtained by averaging the plane action. With the actual crossing links restored the kernel is \(D_j(\xi,h\cdot\eta)\). Thus integration over the crossing links gives \(D_j\Pi=\Pi D_j\Pi\), including the shared rotations for multiple edges.

The remaining factors within a slab can be assigned as one common multiplication \(b_j\) on each of its two boundary planes.
* For cube terms keep the entire allocation of a cube in its own slab. Its two transverse magnetic faces at any fixed layer have the same coefficient and pattern. The two groups of four transverse spatial edges carry identical electric assignments across the planes. Adding these terms over cubes of the slab gives identical within-plane functions after translation.
* Split every other internal term uniformly between its two incident slabs. In particular the transverse heat interactions are divided this way by their positive square roots before integrating the spins. Fixed magnetic factors have the same rule for internal faces. The heat kernel is strictly positive on the compact connected group at each positive time. In exponent notation, if \(W_j\) denotes the sum of within-plane prices assigned by cubes of slab \(j\) at one end, and \(D\) denotes the remaining whole within-plane price (including negative log heat factors), then \(b_j=\exp(-W_j-D/2)\). The preceding slab supplies \(W_{j-1}+D/2\) on the shared plane.

Consequently the slab operator is
\[
                      K_j=M_{b_j}\Pi D_j\Pi M_{b_j}.               \tag{4}
\]
It is positive semidefinite and Hilbert–Schmidt, by the continuous bounded kernels and multipliers on the compact plane at positive heat times. This proof does not take a fractional power of a site-integrated kernel. The positive operator in (4) is in the spatial slicing direction. It says nothing about the operator sign of a switched join acting in the time direction.

### 3. Three applications of the trace inequality

Integrating the cyclic product gives \(Z(\gamma)={\rm Tr}(K_1\cdots K_{n_1})\) by the plane description. Products of two Hilbert–Schmidt operators are trace class, and the kernel formula follows by their trace pairing and bounded kernel integration. Let \(\gamma^{[j]}\) copy slab \(j\)'s entire pattern, including its time-step entries, to each first-direction slab. By the allocation above \(Z(\gamma^{[j]})={\rm Tr}(K_j^{n_1})\). The constants from exponential factors are retained in the kernels. Schatten Hölder and positivity give
\[
       Z(\gamma)\le \prod_{j=1}^{n_1}
           ({\rm Tr}\,K_j^{n_1})^{1/n_1}
              =\prod_{j=1}^{n_1} Z(\gamma^{[j]})^{1/n_1}.
\]
For each factor repeat this argument along direction two. Its prior repetition in the first direction is preserved because the entire new slab is copied. A third repetition gives a constant pattern determined by one original cube, with weight \(1/(n_1n_2n_3)\). This proves (1). For (2) take the entries of \(\gamma\) equal to \(u\) on \(D\) and the chosen time steps, zero elsewhere. Subtract \(\log Z(0)\).

### 4. An endpoint convention

For the positive intensities used in YM-R292 all nonconstant heat kernels have times bounded away from zero. In YM-R290 an endpoint can merge a matched pair of fields. The preceding inequalities extend by a limit if the zero-time heat edges form a matching of distinct dynamical layer fields (no loops, no shared endpoints, no fixed fields) and all other heat factors have positive limiting times or are constant. Conditional on the site spins, each matching factor on every spatial link is then a separate approximate identity composed with a fixed rotation. Its integral in the replaced link variable is one. Integrating one endpoint field for each pair gives convergence for every remaining continuous integrand by uniform continuity on compact sets. The limit is positive since all remaining Wilson weights and positive-time heat kernels are positive. Pass to this limit in the finitely many traces of (1). No product of two delta constraints on the same endpoint was used. A heat loop shrinking to zero on an otherwise free layer would instead give the trace of heat on the invariant subspace. This grows without bound, as continuous class functions of even one plaquette already span an infinite dimensional space.

## Not done / not checked

GAP: the estimate compares an inhomogeneous positive pattern with fully repeated patterns. It does not estimate the latter absolutely, prove a sign for a connected covariance, or give a physical seed or mass gap.

## Resume here

Use (2) first at a single ordinary layer of a joined graph, then on the whole prefix. Retain the actual common spatial torus when changing any one heat coupling.
