# YM-R440b. Positive \(SU(2)\) patch mixing at arbitrary positive coupling in a collapsed direction

## Result

For the untruncated Wilson transfer on a periodic spatial lattice with one collapsed direction, the coherent two-site fundamental patch vector in YM-R440 improves the single-rejection thermal objective for every \(t>0,s>0\). The two patch loops are x-direction holonomies on distinct neighboring sites, where the x direction has length one. Use all spins, probability Haar, the whole physical trace and the same sign of the spatial interaction on all faces. The improvement is positive for every integer temporal length \(n\ge1\). The argument also gives an explicit volume-independent lower bound with \(n,t,s\) held fixed.

## Labels

**Conjectured** under the program's review convention. The exact insertion and sign law are a paper argument. They apply to the untruncated Wilson measure. A generic finite character polynomial need not have the same sign structure.

## Evidence

### 1. Remove the two marked electric faces

Use \(A=D^{1/2}W D^{1/2}\), \(W=e^{sM}\), and \(a_1=I_2(t)/I_1(t)\) as in YM-R440. For the two neighboring x-loops set \(e_0=\chi(X_0)\) and \(e_1=\chi(X_1)\), each constant on the other loop. They have electric multiplier \(a_1\). The off-diagonal patch entry \(c_n\) is obtained by inserting \(|e_1\rangle\langle e_0|\) times the exterior identity into \(\operatorname{Tr}A^n\).

By cyclic permutation write the trace using \(W(D W)^{n-1}\) and the marked crossing \(D^{1/2}(|e_1\rangle\langle e_0|\otimes1)D^{1/2}\). On the patch the latter has kernel \(a_1\chi(X_1^-)\chi(X_0^+)\). On the exterior it is the ordinary electric crossing. Before the site gauge average add the temporal gauge links exactly as in YM-R434. They act on the x-loops by conjugation; the two characters are invariant. Thus
\[
   \frac{c_n}{Z_n}
       =a_1\frac{Z_{\rm del}}{Z_n}\,
           \mathbb E_{\rm del}[\chi(X_1^-)\chi(X_0^+)] ,       \tag{1}
\]
where the positive probability measure on the right deletes precisely the two temporal plaquette factors at that crossing, retaining all spatial plaquettes and all other temporal factors. The deleted factors are the probability-Haar-normalized \(f_t(g)=e^{t\operatorname{Re}g}/Z_1(t)\), \(Z_1(t)=\int e^{t\operatorname{Re}g}\,dg\). For \(n=1\) the marked loop variables are on the same slice and at different sites. For \(n=2\) one differently indexed crossing on each of the two sites remains. The deletion does not identify those two indexed crossings.

### 2. Conditional scalar signs

Write \(X_r=a_r+\mathbf v_r\), with real \(a_r\) and imaginary part \(\mathbf v_r\). Hold fixed the \(\mathbf v_r\)'s and all links in other directions. Probability Haar is invariant under reversal of the scalar sign of a quaternion, and the two choices at a fixed \(\mathbf v_r\) have equal Haar conditional weight. Set \(r_r=|a_r|\), \(\sigma_r=\operatorname{sgn}a_r\). The scalar part of a mixed plaquette on an edge joining distinct x-loops is of the form
\[
             a_r a_{r'}+\mathbf v_r\cdot R(V)\mathbf v_{r'} ,
\]
where \(R(V)\) is the adjoint rotation of a single transverse link. The same formula covers the surviving temporal faces. When a transverse spatial direction has length one, an x-transverse commutator contributes \(1-2|\mathbf v_x\times\mathbf v_{\rm tr}|^2\), independent of \(\sigma_x\). Ordinary self-loops in the time direction likewise carry no scalar-sign dependency. All other plaquettes are independent of the x-loop signs.

The conditional signs therefore form a zero-field ferromagnetic Ising system, with coupling \(t r_r r_{r'}\) or \(s r_r r_{r'}\) on each surviving indexed joining face. This is the scalar-sign reduction for conjugation transport, as used in the pinned models discussed in YM-R111r. It is distinct from the unrestricted two-sided transport in the layer reduction of Durhuus and Fröhlich, *Communications in Mathematical Physics* 75 (1980), 103–151. The new attachment here is the identification of the exact thermal off-diagonal with the deleted-face correlation (1).

Take a path from \(X_0^+\) to the minus side of site zero using the \(n-1\) time crossings that remain at that site, then cross to site one through a present spatial x-transverse face. If \(n=1\) it is a one-edge path. All path couplings are positive except on a Haar-null set. In the Ising high-temperature expansion, symmetric difference with the path maps each even subgraph to a subgraph with boundary the two marked vertices. If \(x_e=\tanh J_e\), its relative weight is at least \(\prod_{e\in{\rm path}}x_e\), because \(0<x_e\le1\) on the path. Dividing the sums gives strict positivity of the conditional two-point function and a lower bound by this product. Since \(\chi(X)=2r\,\sigma\), (1) is strictly positive.

### 3. A uniform fixed-parameter lower control

Let \(p_*=\mathbb P_{\rm Haar}(|\operatorname{Re}X|\ge1/2)>0\). The path uses \(n+1\) distinct x-loops. In the deleted Wilson measure, condition on every other link and restrict these \(n+1\) magnitudes to at least \(1/2\). Each such loop meets at most two temporal faces and four spatial faces. Each face exponent lies between minus and plus its coupling. Comparison to independent Haar gives probability at least \(p_*^{n+1}e^{-2(n+1)(2t+4s)}\) of this restriction. Plaquette normalization factors cancel in that comparison. Also \(Z_{\rm del}/Z_n\ge[Z_1(t)e^{-t}]^2\). On this restriction the endpoint prefactor \(4r_r r_{r'}\) is at least one. Consequently
\[
 \frac{c_n}{Z_n}\ \ge\
 a_1[Z_1(t)e^{-t}]^2
 p_*^{n+1}e^{-2(n+1)(2t+4s)}
                    \tanh(s/4)\,\tanh(t/4)^{n-1} >0 .        \tag{2}
\]
The estimate is coarse but independent of the other spatial lengths. The comparison extends to multiple bonds between the sites by selecting one path edge. It requires an undeleted connecting spatial face and positive couplings along the time path.

### 4. Boundary of the sign argument

With length greater than one in the chosen x direction, an axial tree gauge leaves a seam holonomy on each x-line. A seam plaquette joining two x-lines contains \(X_r V_0 X_{r'}^{-1}V_{L_x-1}^{-1}\) and the two transports generally differ. The coefficient of \(a_r a_{r'}\) is then \(\operatorname{Re}(V_0 V_{L_x-1}^{-1})\), which can be negative. Taking the two transports equal to \(1,-1\) gives a negative coefficient persisting on an open set. Scalar-vector mixed terms also appear for generic transports. Uniform conditional ferromagnetism does not transfer through this gauge fixing. A new argument for the transverse link integrals or their distribution would be needed.

## Not done / not checked

GAP: The strict full-spin positive signal concerns a single local insertion, on a lattice with a collapsed direction. It gives no upper clustering bound, full spectral purity estimate or cutoff-uniform continuum argument. Compare an actual non-Abelian finite contraction to (1) and to the derivative (1) of YM-R440. Check a finite regulator separately, since positivity of its transfer does not supply this pointwise conditional sign law.
