# The three electric holonomies survive in the weak-coupling Ising gauge seed

**Conjectured under the program's paper-proof standard.** For the periodic four-dimensional \(\mathbb Z_2\) Wilson action \(\exp(\beta\sum_p U_p)\), take \(B=(n,2n,2n,2n)\), \(D=(2n,2n,2n,2n)\), \(n\ge2\), at the same coupling. With normalized link Haar measures let \(\kappa=2\log Z_B-\log Z_D\). The argument below gives
\[
 \beta\ge \tfrac12\log 800\quad\Longrightarrow\quad
 \kappa\ \ge\ \log 8-\log\!\left(1+(3/197)^2\right).
 \tag{1}
\]
At every fixed \(\beta\ge\log 64\) it further gives \(\lim_{n\to\infty}\kappa=\log8\). Thus suppression of local curvature in a finite gauge group can coexist with an order-one obstruction to the full periodic seed. The first bound uses only surface counting and transfer positivity. The limiting statement adds a convergent low-temperature expansion on the two tori. This control tests a proposed inference from nearly flat plaquettes and a nontrivial center. It does not establish an obstruction for continuous compact U(1) or an estimate for SU(2).

## Partition sums with twists

Use cellular cochains with coefficients in \(\mathbb F_2\). A link assignment \(u\) has negative plaquettes \(du\). A closed background two-cochain \(b\) shifts the negative plaquettes to \(du+b\). Poincaré duality on the cell torus identifies these cochains with closed dual plaquette surfaces \(S\) in a homology class \(h\); their weight relative to the flat height is \(z^{|S|}\), \(z=e^{-2\beta}\). Write \(F_h(X)=\sum_{[S]=h}z^{|S|}\), \(F(X)=\sum_h F_h(X)\). Every allowed curvature has the same number of link preimages. For a connected four-torus with \(v\) vertices there are \(4v\) links, \(6v\) plaquettes, and \(2^{v-1+4}\) flat link assignments, by the vertex coboundaries and \(H^1(T^4;\mathbb F_2)\). Thus
\[
 Z_X(h)=8\left(e^{6\beta}/8\right)^v F_h(X).
 \tag{2}
\]
The untwisted ensemble has \(h=0\). The factor 8 in (2) survives the doubling since \(v_D=2v_B\). A constant shift of the local Wilson action cancels from \(\kappa\).

There are eight temporal twist insertions labeled by \(k\in\mathbb F_2^3\), giving distinct cohomology classes in the four-torus, one of them zero. Define \(r_k=F_{h(k)}(B)/F_0(B)\). In the finite spatial-link Hilbert space they are the Fourier coefficients of the eight nonnegative thermal electric-sector weights \(w_e\). To see this, the single-link temporal kernel has entries \(e^{\beta ss'}\) and eigenvalues \(2\cosh\beta,2\sinh\beta\) in counting normalization. Multiply by the spatial Boltzmann half-weights on both sides and project to gauge-invariant states. The three commuting spatial cut flips preserve this positive transfer; their temporal insertions change the plaquette signs on one seam, giving \(r_k=\sum_e(-1)^{e\cdot k}w_e\). Sector purities are at most one. Hence
\[
 e^{-\kappa}\le\sum_e w_e^2=\tfrac18\sum_k r_k^2
 \le \tfrac18\left(1+\left[\tfrac{F(B)-F_0(B)}{F_0(B)}\right]^2\right).
 \tag{3}
\]
The last step uses positivity of all the surface sums. The complement in (3) includes all 63 nonzero classes and overcounts the seven temporal ones.

## Counting nontrivial surfaces

Sample all closed dual surfaces on \(X\) with positive weights \(z^{|S|}/F(X)\). Connect faces sharing an edge. Every connected component is closed because faces incident to a given edge are in the same component. A surface of nonzero class has a component of nonzero class. Projecting that component onto some coordinate two-torus gives the nonzero fundamental class there (the coordinate projections detect the six coefficients of \(H_2\)). Every projected plaquette must be covered at least once, so the component has at least as many faces as the product of the two shortest periods. This lower bound is \(2n^2\) on \(B\) and \(4n^2\) on \(D\).

The face adjacency graph has maximum degree 20: four edges and at most five other plaquettes at each edge. On the side-two lattice distinct periodic cells are counted with their endpoints and orientations; repeated neighbors can only reduce the degree. The number of connected sets of \(s\) faces containing a fixed face is at most \(20^{2(s-1)}\), by the depth-first traversal of a spanning tree with a fixed ordering. For a specified component \(\gamma\), deleting it injects the permitted configurations into the unrestricted closed-surface ensemble, so its probability is at most \(z^{|\gamma|}\). For \(m=48n^4\), \(u=400z<1\), a union bound now gives
\[
 t_B=1-F_0(B)/F(B)\le\eta_B={m\over400}{u^{2n^2}\over1-u},
 \qquad t_D\le\eta_D={2m\over400}{u^{4n^2}\over1-u}.
 \tag{4}
\]
At \(u\le1/2\), \(\eta_B\le(6/25)n^4\,2^{-2n^2}\le3/200\). The last expression is largest at \(n=2\), as is seen by taking the ratio of successive terms. Therefore \(t_B/(1-t_B)\le3/197\), proving (1).

## Comparing the untwisted surfaces on the two tori

To recover the limiting value of the *full* cost, also cancel the bulk free energy of the small surfaces. The following deletion argument supplies a uniform convergence radius. Give each allowed face the same complex fugacity \(z\); let \(F(A)\) sum weights of closed surfaces contained in an allowed subset \(A\). For \(f\in A\), split off the connected component through \(f\), with \(N[\gamma]\) the component and every adjacent face. Then
\[
 F(A)=F(A-f)+\sum_{f\in\gamma\subset A}z^{|\gamma|}F(A\setminus N[\gamma]).
\]
The sum is over connected closed components. For \(|z|\le r=1/2048\), induction by the cardinality of \(A\) gives \(\lvert F(A)/F(A-f)-1\rvert\le1/16\). Indeed every deletion in the quotient \(F(A\setminus N[\gamma])/F(A-f)\) is on a smaller set and costs at most \(16/15\). There are at most \(21|\gamma|\) deleted faces. Since \((16/15)^{21}<4\), put \(v=r(16/15)^{21}<1/512\); the sum of the absolute ratios is at most \(v/(1-400v)<1/112<1/16\). This proves nonvanishing throughout the disk. Summing the analytic logarithms of the successive deletion ratios yields \(|\log F(X)|\le \#\{\mathrm{faces}\}/15\) there, with the branch normalized at zero.

Set \(K=\lfloor(n-1)/4\rfloor\). The Taylor coefficients at zero of \(2\log F(B)-\log F(D)\) vanish up through degree \(K\). Here are the locality details. Assign independent formal variables to faces first. The coefficient of a monomial in \(\log F\) depends only on its support: all other variables may be set to zero. If the support splits into two subsets sharing no edge, their permitted closed surfaces factor and the mixed coefficient vanishes. Thus only connected supports of at most the total degree contribute. A connected support of \(s\le K\) plaquettes fits in a time interval of width at most \(2s+2<n\), by starting at one face and walking along adjacent faces (for \(K=0\) there is no claim at positive degree). Equivalently lift along a spanning tree from a chosen root: each new face changes its time coordinate by at most one and its vertices extend by at most one. A winding return, or an extra identification between boundary edges of two lifted faces, would require spanning a full short period. Hence each such support in \(B\) lifts in exactly two ways to connected supports in \(D\) with the same boundary-incidence equations. Conversely any such support in \(D\) projects injectively with unchanged incidence to \(B\). Multiplicities of face variables in a monomial carry over along these copies. This pairs the degree coefficients after specialization to the common \(z\).

By Cauchy's coefficient bound and the cancellation, at real \(0\le z\le r/2\),
\[
 |2\log F(B)-\log F(D)|\le {4m\over15}\,
          {(z/r)^{K+1}\over 1-z/r}.
\]
Equation (2) and the substitution \(F_0=F(1-t_X)\) give the explicit estimate
\[
 |\kappa-\log8|\ \le\ {4m\over15}{(z/r)^{K+1}\over 1-z/r}
             -2\log(1-\eta_B)-\log(1-\eta_D).
\]
Both \(\eta\)'s are less than one in the stated range. All terms tend to zero as \(n\to\infty\). The threshold \(\beta\ge\log64\) is simply \(z\le1/4096\); it is a sufficient bound from the counting estimates.

## Scope and prior work

The cochain description, electric Fourier projection and Peierls counting are established methods. Weak-coupling Wilson-loop asymptotics in the four-dimensional Ising theory are studied by S. Chatterjee, *Wilson loops in Ising lattice gauge theory*, arXiv:1811.09770; the general \(\mathbb Z_q\) theory is studied by M. Palö Forsström, J. Lenells and F. Viklund, *Wilson loops in finite Abelian lattice gauge theories*, arXiv:2001.07453. The program's YM-N09 uses the sector-purity inequality. The claim examined here concerns a particular periodic partition-function ratio; no novelty determination is made for the limiting topological constant. A nonzero cost in this finite-group control says nothing about the physical spectral gap of four-dimensional continuous SU(2).
