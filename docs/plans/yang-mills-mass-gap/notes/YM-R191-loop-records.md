# YM-R191 | Deterministic gauge-invariant records and three spatial signs

## Result

For the ordinary four-dimensional fundamental \(SU(2)\) Wilson measure we can implement the conditional representations of YM-R186 and YM-R188 by **deterministic gauge-invariant functions of the original collar**. There is no extra draw at encoding time. The output alphabet and length distribution are unchanged, and two disjoint records have exactly the original joint law. All screening bounds continue to hold for the full raw slices. This is a measurable construction. It need not be efficient or use only the cells visited in the stochastic implementation.

There is a further reduction. On each collar one can use a table of eight records determined almost surely by traces of contractible loops of length at most 14, together with three signs of traces on spatial winding loops. The table stores the answers for the eight possible signs. It costs at most eight times the original bit budget in the sense specified below. The total information of opposite tables with their signs splits into the information of the tables alone and a term controlled by seven squared conditional correlations of winding signs. Their sum gives another sufficient test. Its frequent version is necessary after a fixed length enlargement.

The length bound on the input loops concerns **each** loop in the tables. The table may depend jointly and nonlocally on a large number of them. We have no small total information bound on these deterministic outputs at physical scale.

## Labels

**conjectured**. Paper proof conditional on the random records of YM-R186 or YM-R188 and their transfer comparisons. The reduction from a randomized channel to an invariant observable uses exact conditioning in a finite positive-density gauge law. It makes no claim about computational cost, numerical precision or the continuity of the resulting functions. No measurement or formal replay.

## Evidence

### 1. Recovering a private uniform variable

Use a closed time collar with the entire periodic spatial section, with at least one temporal step of separation between different collars in the two-record application. Write \(D\) for all retained raw links of the construction before marking, \(C\) for the central field to be reconstructed, and \(B\) for all exterior links including the two outer spatial end slices. Thus \(C\) is a function of \(D\), some links of \(D\) also occur in \(B\), and \(C\) and \(B\) have **disjoint sets of incident vertices**. In YM-R186, \(C\) may include the central crossing. In YM-R188 it is the central spatial slice. We take the geometric parameters sufficiently large for the stated separations and for a cell of side at least three in all spatial directions and height at least two.

The stochastic encoder defines a probability kernel
\[
            K(d,s)=\Pr(\text{record }s\mid D=d)
\]
on a fixed finite or countable set of strings. In both applications its conditional law given the entire path depends only on \(D\). This includes an exceptional symbol if used. In YM-R188 the search probabilities are computed from the retained arguments of the integrated factors. In YM-R186 the level probabilities and deterministic wall and cap labels use only the retained links. Neither needs any of the raw variables integrated out in the open cells.

Fix one spatial plaquette \(p\) at a strictly intermediate time in one of those integrated cells, with all four spatial vertices strictly interior. In YM-R186 choose a time inside one of the two half-cylinders. All four edges are integrated out. If \(P=\operatorname{Re}U_p\), write
\[
             F(d,z)=\Pr(P\le z\mid D=d,B=b).
\]
Use the version obtained by integrating the assigned open-cell density at fixed boundary data. This is independent of \(b\) beyond \(d\). Indeed every integrated variable couples only within the retained boundaries of its cell. For each \(d\) the remaining density is continuous and strictly positive against product Haar. The distribution function in \(z\) is continuous and strictly increasing on \([-1,1]\). Under Haar fix three plaquette factors and integrate the fourth to get an atomless real part with support the whole interval. Strict positivity preserves these properties. Joint measurability follows from the finite integrals.

A site gauge change of \(d\) leaves \(F(d,z)\) unchanged, by changing all integrated links accordingly. The chosen trace itself is also unchanged. It follows that
\[
                      R=F(D,P)
\]
is gauge invariant and uniform on \([0,1]\) given \(D,B\). This is a statement about the **unmarked** law. For disjoint collars the two uniforms are independent given the two retained fields and all links outside the integrated interiors, by the same cell factorization. There is no independence assertion after revealing \(P\).

### 2. Gauge averaging and deterministic sampling

Let \(\mathcal G\) be the product of site groups over the vertices of the collar, extended by identity elsewhere. Define
\[
                \bar K(d,s)=\int_{\mathcal G} K(gd,s)\,dg
\]
with product probability Haar. This is a measurable invariant kernel by right invariance, also under arbitrary global site gauges restricted to the collar. It is defined without knowing any exterior link beyond the retained data. Enumerate the alphabet once. Emit the index of the interval containing \(R\) in the consecutive cumulative partition of \([0,1)\) with lengths \(\bar K(D,s)\). Choose a fixed output for the null endpoint at one. This defines a deterministic gauge-invariant string \(S\) with law \(\bar K\) given \(D,B\). All zero-probability conventions can be fixed invariantly.

For bounded measurable \(f,j\), invariance of the original Wilson law under **each fixed** \(g\) gives
\[
 \begin{aligned}
 \mathbb E[\mathbf1_{\{S=s\}} f(C)j(B)]
   &=\int_{\mathcal G}\mathbb E[K(gD,s) f(C)j(B)]\,dg\\
   &=\int_{\mathcal G}\mathbb E[K(D,s) f(g^{-1}C)j(g^{-1}B)]\,dg .
 \end{aligned}                                                       \tag{1}
\]
The change of variables also acts on any exterior link incident to an outer boundary vertex. Since the incident vertex sets of \(C,B\) are disjoint, the group integrations on these two fields are independent. Thus the law of \((s,C,B)\) for this deterministic record is the old marked law followed by two separate random gauge changes of \(C\) and \(B\), leaving \(s\) untouched. In particular:

* the string probabilities are exactly the original ones, and all length bounds persist;
* at each nonexceptional string, conditional independence is preserved;
* at any exceptional string the conditional information cannot increase by processing each side separately.

The last assertion also follows by conditional Jensen applied to the relative density. In the two-collar setting the conditional uniforms used for the two samplings are independent given the two retained sets and the exterior. Apply (1) with the two independent gauge integrations to obtain exactly the old joint record law and separate Haar rotations of the central fields. In particular a raw-slice reconstruction kernel can be composed with a Haar rotation at the output. Alternatively the two conditional information estimates apply to the opposite record as an exterior observation.

These assertions do not identify the deterministic string on a given path with the string from tracing the original search on that same path. They concern the indicated joint distributions. It would in general be wrong to assume independence of the resulting marks given the entire original path. Probability estimates made using independent coins have already been proved in the stochastic representation.

### 3. Short traces recover the adjoint links

The following finite orbit argument is useful because (1) only needs a measurable invariant output. Work on the collar graph \(T^3\times[0,b]\) with all its elementary square faces, including both full spatial end layers. Here \(T^3\) denotes the periodic spatial lattice. Assume spatial periods greater than 14 for convenience. Use real parts of unit quaternions, or equivalently half the fundamental trace.

At every vertex \(x\) choose the positively based spatial plaquettes in planes \(12,13\), with quaternions \(p_x,q_x\). Their imaginary parts are nonzero and noncollinear almost surely. Indeed each has an edge absent from the other, and conditioning on all other links under Haar gives independent Haar plaquette values. The Wilson law is absolutely continuous. This holds simultaneously at every vertex of the finite box.

Use the oriented orthonormal frame from the first imaginary vector, the orthogonalized second and their cross product. A site gauge transformation rotates this frame covariantly by its adjoint action in \(SO(3)\). In their own frame the coordinates of \(p_x,q_x\) are determined by the real parts of \(p_x,q_x,p_xq_x\), since
\[
         \operatorname{Im}u\cdot\operatorname{Im}v
               =\operatorname{Re}u\,\operatorname{Re}v-\operatorname{Re}(uv).
\]
The three imaginary vectors of \(p_x,q_x,p_xq_x\) form a basis. The last includes the cross product with coefficient one.

For every link \(e=xy\) in the collar take the six additional real parts
\[
              \operatorname{Re}(u_x U_e v_y U_e^{-1}),
        \qquad u_x\in\{p_x,q_x,p_xq_x\},\quad v_y\in\{p_y,q_y\}.
                                                                    \tag{2}
\]
They give the three coordinates of each of the two transported imaginary vectors in the frame at \(x\) by solving a nonsingular three-dimensional linear system of inner products. The rotation carrying the pair at \(y\) to these two vectors is unique, since both frames are oriented. Thus the adjoint action of \(U_e\) in these frames is known. The walks in (2) have length at most \(8+2+4=14\). They are contractible, including the walks that traverse a spatial coordinate seam. The argument works for temporal links too. All steps so far are Borel on the full-measure set of nondegenerate pairs.

### 4. The remaining binary data

Lift every recovered rotation to one of the two unit quaternions by a fixed Borel convention, for instance by requiring the first nonzero coordinate to be positive. Such a convention is obtained on finitely many charts by solving the rotation equations first for a nonzero quaternion component and then the others. The linear rotation in these conventions is conjugation on imaginary quaternions. Specifically let \(\rho_x\in SO(3)\) have the oriented frame vectors as columns and choose lifts \(r_x\) of \(\rho_x\). For \(e:x\to y\), the measurement in (2) transports a vector at \(y\) back to \(x\). It recovers
\[
     A_e=\rho_x^{-1}{\rm Ad}(U_e)\rho_y .
\]
Choose a quaternion lift \(l_e\) of \(A_e\) by the fixed convention. Then \(\widetilde U_e=r_x l_e r_y^{-1}\) has the same adjoint rotation as \(U_e\), hence is \(\pm U_e\). The lifts \(r_x\) cancel along a product except at its endpoints. Thus only the known \(l_e\) are needed for the trace of a closed product. The local frame lifts themselves are not required as data.

Include in the short data the real part of every elementary plaquette in the collar. All are nonzero almost surely by the same Haar argument. Comparing their signs with the computed signs for the edge representatives gives the product of the unknown signs around every elementary square. Include three further bits \(\sigma=(\sigma_1,\sigma_2,\sigma_3)\), the signs of the traces along one fixed spatial winding loop per coordinate, at one specified time in the collar. These are nonzero almost surely, since each straight winding loop uses distinct links. The same comparison fixes the products of the edge signs on these three loops.

Any two solutions of this binary problem differ by a closed one-cochain with trivial periods on the three generators of the first homology of a spatial three-torus times an interval. The ratio is a vertex coboundary. Equivalently integrate the sign ratios along paths from a root. Closedness gives invariance under insertion or deletion of elementary face boundaries and the three periods remove winding dependence. The vertex signs are a gauge transformation. One may use the first consistent edge solution in any fixed ordering to recover an orbit representative measurably. There is no fourth period for a time collar with two ends.

Let \(J\) denote this short list of real traces, including the vertex probes and (2). The data \((J,\sigma)\) determine the entire orbit on a full-probability invariant set. At realizable \(J\) all eight choices of \(\sigma\) occur in the orbit description. To flip a specified sign multiply all spatial links crossing a fixed seam in that direction by the central element \(-1\), at every time. Every elementary face and contractible loop is unchanged. This also extends to a symmetry of the original periodic Wilson law by making the same change at all times outside the collar. The exceptional sets in this section can be given common invariant defaults.

### 5. Tables and the conditional center penalty

Evaluate the deterministic gauge-invariant encoder of section 2 on a representative for each \((J,\sigma)\). Arrange its eight answers in a fixed order as \(T(J)\). This is a function of the short traces alone. The true string is obtained by indexing with the actual three signs. The simple concatenation of eight fixed-width or prefix-free records has the corresponding decoding property at a known size. For YM-R188 the worst length increases by a factor at most eight. For YM-R186 the **expected** length of the entire table is eight times the old expected length, since each sign is part of a uniform triple independent of \(J\) by the seam symmetries. Including the three indices costs three further bits. The short traces themselves need not be transmitted. The count concerns the output only.

Consider two disjoint equal collars about opposite times. Use \(T_X,T_Y\) for the two tables and \(D_X=(T_X,\sigma_X), D_Y=(T_Y,\sigma_Y)\). Each of the three seam symmetries acts **simultaneously** on both sign triples. It fixes both tables. Thus conditional on the table pair, each sign triple is uniform, and the conditional joint distribution is
\[
     \Pr(\sigma_X=x,\sigma_Y=y\mid T_X,T_Y)
                             =\tfrac18\,p(xy\mid T_X,T_Y)
\]
on the group \(H=\{\pm1\}^3\), where \(p\) is the conditional law of the componentwise product. There is no assertion of independent seam changes on the two sides. With \(u\) uniform on \(H\), direct expansion of the information in nats gives
\[
 I(D_X;D_Y)=I(T_X;T_Y)
                +\mathbb E D_{\rm KL}(p(\cdot\mid T_X,T_Y)\Vert u). \tag{3}
\]
All discrete entropies here are finite by the stated length estimates. In particular, even given both tables, there can still be perfectly predictable *relative* signs.

For a nonempty subset \(A\subseteq\{1,2,3\}\) let \(\chi_A(x)=\prod_{i\in A}x_i\). Put
\[
  C_{\rm sign}=\sum_{A\ne\varnothing}
       \mathbb E\left|\mathbb E[\chi_A(\sigma_X)\chi_A(\sigma_Y)
                                     \mid T_X,T_Y]\right|^2 .
\]
By orthogonality of the eight real characters this is precisely the mean chi-squared divergence of \(p\) from \(u\). Since relative entropy is at most chi-squared divergence, and each squared coefficient is at most \(4\operatorname{TV}(p,u)^2\le2D_{\rm KL}(p\Vert u)\), we have
\[
 \frac{C_{\rm sign}}{14}
     \le I(D_X;D_Y)-I(T_X;T_Y)
     \le C_{\rm sign}.                                               \tag{4}
\]
These are conditional correlations. Squaring only the unconditional winding means can lose a dependence on the tables.

### 6. The physical multiplier

Use \(m=LM\) even, spatial periods \(2m\), \(t/\log M\to a>0\). Choose either construction, with fixed \(D>0\) for YM-R188. Write
\[
              J_* = I(T_X;T_Y)+C_{\rm sign}.
\]
By (3)–(4), \(I(S_X;S_Y)\le I(D_X;D_Y)\le J_*\le14 I(D_X;D_Y)\). The first inequality uses that each original string is recovered by indexing. The **string pair** has the joint law of the original construction. Thus its physical comparison gives
\[
                         K_m\le 2J_*+o(1),                          \tag{5}
\]
with zero additional term in the YM-R186 application and \(O(M^{-D})\) in YM-R188. No independence after revealing the other seven entries of each table is needed. Adding information to a conditioning set can destroy a screening property.

The two full tables and their signs are deterministic functions on the respective collars, so their law is generated by separate kernels from the two pairs of outer end slices. Write \(b\) for the end separation in a collar, \(d=m/2-b\). In both constructions \(b=o(m)\). The positive transfer majorant in YM-R183 (17) applies to \(D_X,D_Y\), giving
\[
             J_*\le 28(2m/v-1)^3 K_v(t)
                   \qquad (1\le v\le d),                           \tag{6}
\]
where \(K_v(t)\) uses time \(v\) and spatial periods \(2v\) at the same parameter.

Consequently \(J_*\le1/80\) at frequent hits with one fixed positive integer \(L\) suffices for the six-percent test eventually on those hits by (5). Conversely, take frequent physical hits at \(m_0=L_0M\ge512\). At \(m=3600m_0\), \(v=m/3\), one has \(v\le d\) eventually and \((1699/100)K_v(t)\le 1/400^2\) by YM-R134L and YM-R168. Equation (6) yields \(J_*\le 28\cdot 5^3/[(1699/100)400^2]<1/80\). This is a change of multiplier fixed before the sequence of meshes.

## Not done / not checked

GAP: there is no small absolute upper bound here for either the information of the two short-trace tables or the conditional center penalty. Each depends on a large collection of local loop data. A statement about any one local loop, or any fixed list of such loops, need not control these tables. The map from loops to the record uses exact group averages and conditional distributions on a growing box. It has no asserted computational or continuum limit. The physical seed and mass gap remain open.

## Resume here

Investigate (3) separately in the two sectors. For the sign term, test conditional winding correlations against table-dependent functions and keep the square inside the table expectation. For the first term, control joint dependence of the whole finite output, including the selection of cells in YM-R188.
