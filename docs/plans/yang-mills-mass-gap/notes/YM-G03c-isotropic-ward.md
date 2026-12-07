# YM-G03c. The ordinary plaquette-gradient Ward identity on an isotropic four-dimensional Wilson torus

## Result

On a periodic isotropic four-dimensional SU(2) Wilson lattice of side $L\ge3$, the literal external-source functional in YM-G03 fails the zero-flux gradient Ward identity at **every positive bare coupling**. Sources are right insertions in their original vertex frames, integrated with the original product Haar measure. Put a unit color $X$ on one link and zero on every other link, set $b=dA$ to its ordinary cellular coboundary, and insert $\exp(t b_pX)$ in each affected face. At fixed finite $L$ and $\beta>0$ the resulting positive partition function obeys
$$
Z(t)<Z(0)\quad (t\notin\pi\mathbb Z),\qquad Z(t)=Z(0)\quad(t\in\pi\mathbb Z),\qquad (\log Z)''(0)<0 .
$$
Its leading normalized curvature is $-9\beta^6/512+O_L(\beta^7)$. The calculation below checks that coefficient by two separate Haar representations. At fixed $L$, the magnitude of this curvature grows at least linearly as $\beta\to\infty$, conditional only on the fixed-box partition asymptotic of YM-R83d. No estimate uniform along the joint physical continuum trajectory follows.

## Labels

**Conjectured** under the program convention for the new finite-dimensional operator and asymptotic arguments pending independent review. **Reproduced** for the enumerated integer tensor sums, the closure search and the coefficient. The all-coupling proof uses the exact finite Wilson transfer. The fixed-box asymptotic conclusion separately uses the paper result in YM-R83d. The registered Monte Carlo measurement is a secondary finite-volume check.

## Evidence

### 1. Exact trace with a spatial-link translation

Use the direction of the marked link for Euclidean time, named direction zero. With $A_0(x_*)=1$, all six affected faces are temporal, in one slab. Their coefficients in orientation $(0,j)$ are $+1$ at $x_*$ and $-1$ at $x_*-\hat j$, $j=1,2,3$. Let $g_e(t)$ be the corresponding insertion on the spatial link of that slab, and identity on other links. Let $U,V$ be the lower and upper spatial slices. The temporal thread at spatial vertex $x$ is $a_x$. The plaquette before insertion is $a_x V_e a_y^{-1}U_e^{-1}$, $e=(x,y)$. Replace $V_e$ by $a_x V_e a_y^{-1}$ in the integral. The spatial action and the remaining physical propagation are invariant under this upper-slice gauge transformation. Cyclicity of the fundamental trace leaves the kinetic factor $\exp[\beta\tau(g_e V_e U_e^{-1})]$.

On $\mathcal H=L^2(SU(2)^{3L^3})$, let $P$ be the orthogonal projector onto invariance under the full spatial vertex group. Write $K$ for the product of normalized single-link convolution kernels $e^{\beta\tau}/Z_1$ and $W$ for multiplication by the square root of the spatial Wilson weight. The plain auxiliary transfer is $T=WKW$. Both factors commute with $P$. For $\beta>0$, $K$ is positive and injective: its Peter–Weyl eigenvalue in irreducible dimension $d$ is $I_d(\beta)/I_1(\beta)>0$ on each link. It is trace class at fixed lattice, by the factorial character tail. $W$ and $W^{-1}$ are bounded. Hence $T$ and $\widetilde T=K^{1/2}W^2K^{1/2}$ are positive, injective operators on the physical subspace.

Let $D(t)$ be the product of ordinary **left** translations by $g_e(t)$ on the spatial link arguments (using the inverse convention changes $t$ to $-t$). It is a unitary one-parameter group on $\mathcal H$. Since $K$ is central on each link it commutes with $D(t)$. At the inserted slab the kernel operator is consequently $W K^{1/2}D(t)K^{1/2}W$. All other slabs are unchanged and at least one gauge projection remains. By trace cyclicity and commutation of the plain factors with $P$,
$$
\frac{Z(t)}{Z(0)}=\operatorname{Tr}\bigl(\rho D(t)\bigr),\qquad
\rho=\frac{\widetilde T^{\,L}P}{\operatorname{Tr}(\widetilde T^{\,L}P)} .
$$
This argument retains the original independently averaged vertex frames at the sourced base points. Replacing the source by an ordinary **vertex gauge transformation** of the whole slice would change both ends of a link.

The positive density $\rho$ has support exactly $P\mathcal H$. Thus $1-\operatorname{Re}\operatorname{Tr}(\rho D(t))=\|(D(t)-I)\rho^{1/2}\|_{\rm HS}^2/2$ vanishes exactly when $D(t)$ fixes all physical states pointwise. At $t\in\pi\mathbb Z$, the simultaneous center signs on the six links at $x_*$ are exactly a vertex gauge transformation. At other $t$ consider the fundamental Wilson loop winding once along spatial direction one through $x_*$. The outgoing link receives left multiplication by $h$ at its tail $x_*$; the incoming link receives left multiplication by $h^{-1}$ at its different tail $x_*-\hat 1$. In cyclic order its trace becomes $\tau(h A h^{-1} B)$ instead of $\tau(AB)$, where $h=\exp(tX)$, $B$ is the incoming link and $A$ is the product of the other links. Taking $A=B$ a unit imaginary quaternion perpendicular to $X$ gives $-\cos(2t)$ instead of $-1$. This difference persists on an open set of positive Haar measure. The Wilson word thus supplies a physical vector moved by $D(t)$ whenever $h$ is noncentral. The partition integral itself is real and strictly positive.

For strictness of the second derivative, the $2\pi$-periodic group $D(t)$ has integer spectral weights $p_n=\operatorname{Tr}(\rho E_n)\ge0$ with total mass one. At least one nonzero frequency has positive mass by the preceding test. The partition integral is an even real analytic function of $t$ (conjugate $X$ to $-X$ simultaneously). Fatou's lemma applied to $2[1-\cos(nt)]/t^2$ yields $-Z''(0)/Z(0)\ge\sum_n n^2p_n>0$. In fact equality then follows by dominated convergence, since finiteness of the derivative gives the finite second moment. This proof controls every finite positive $\beta$ without a coupling expansion.

A true change of variables on the single temporal link, $U_0(x_*)\mapsto hU_0(x_*)$, preserves product Haar. Its right insertion agrees with the specified $h$ on outgoing faces. On an incoming face it gives $U_eh^{-1}U_e^{-1}$ at the base, where $e$ joins that base to $x_*$. The literal source drops this parallel transport. The winding word detects that change.

### 2. The full Hessian in the original vertex frames

Write $m=\mathbb E\tau(P_{01})$, $v=\mathbb E|\operatorname{Im}P_{01}|^2$, and $w=\mathbb E(\operatorname{Im}P_{01}\cdot\operatorname{Im}P_{02})$ at the same vertex. Invariance under independent site rotations kills every cross-site block. At a common vertex it contracts color components by the Euclidean inner product divided by three. Permuting coordinate axes sends an oppositely oriented face to its inverse, reversing its imaginary part. Disjoint orientation pairs therefore have zero covariance. Shared-axis entries equal $w$ times the dot product of the two signed vertex-incidence columns for the corresponding oriented edges of the complete graph on four **directions**. Let $B$ be that four-by-six incidence matrix. At each vertex and in each color the negative-action curvature Hessian of $\log Z$ is exactly
$$
-\beta mI+\frac{\beta^2}{3}\big[(v-2w)I+w B^\top B\big].
$$
This follows by differentiating the exponent twice; the mean first derivative vanishes by gauge symmetry. $B^\top B$ has eigenvalues four and zero, each with multiplicity three. Denote the corresponding Hessian eigenvalues by $h_\parallel=-\beta m+\beta^2(v+2w)/3$ and $h_\perp=-\beta m+\beta^2(v-2w)/3$. A single orientation has diagonal $h_0=(h_\parallel+h_\perp)/2$. The three outgoing edits at $x_*$ form a pure parallel vector of squared norm three. Each incoming edit at its separate base contributes $h_0$. Hence the one-link curvature is $3h_\parallel+3h_0=(9h_\parallel+3h_\perp)/2$.

Both $h_\parallel<0$ and $h_0<0$ at every positive coupling. With only the three outgoing temporal plaquette sources, the winding loop in direction one receives one multiplication by $h$; the identity configuration gives $\tau(h)$ rather than one. The support and frequency argument of section 1 gives strict curvature along this pure parallel vector. For a single temporal plaquette its left translation moves a winding Wilson loop, giving the strict second assertion. No sign for $h_\perp$ at arbitrary coupling is assumed. An ordinary coboundary supported in one orientation also exists: choose $A_0(x)$ constant in three coordinates and varying in the spatial coordinate one. Its Hessian per squared source norm equals $h_0$ exactly. This provides a separate test of the direct Ward hypothesis.

### 3. An exactly integrated small-coupling coefficient

Expand each $e^{\beta\tau(P_pg_p)}$ in SU(2) characters. Any nontrivial face label costs at least one power of $\beta$. If one link meets only one face of a nontrivial-label support, its Haar integral vanishes by orthogonality, even in the presence of fixed face insertions. A connected support of at most six ordinary faces without a free link, through a prescribed face of the isotropic torus of side $L\ge3$, is the boundary of an elementary three-cube. There are four such supports. The verifier exhausts the finite cases $L=3,\ldots,15$: select an uncovered link of the partial support and try every new incident face, to depth six. Any connected component containing the source and having no free link contains one of the resulting closed sets. With the six-face budget these sets are already full. For $L\ge15$ the construction of six joined faces and their incident links lies in a lifted coordinate neighborhood of radius at most seven about the initial vertex, with no identifications for $L>15$. The side-fifteen calculation stabilizes the enumeration; the frontier occupied by six faces lies within radius six. Disconnected components with a sourced face cannot enter earlier.

At order six each face on such a cube contributes its fundamental normalized trace once. Orient the surface consistently, reversing the face word and the twist where necessary. Haar integration of each of twelve edges identifies two fundamental indices with factor $1/2$. A remaining index loop at each of eight vertices traces the product of sources based there. Six normalized traces supply another factor $2^{-6}$. With all rotations along one generator, the cube contribution is therefore
$$
2^{-10}\prod_{v\in c}\cos\left(t\sum_{p\subset\partial c,\ {\rm base}(p)=v}\sigma_{c,p}b_p\right).
$$
For general tangent colors, its second derivative replaces each squared signed scalar sum by the squared vector norm; the scalar part of a product of two imaginary quaternions is minus their dot product. Each cube has one base vertex carrying its three lower faces and three distinct bases carrying one upper face each. Thus the leading negative quadratic form per color is $\beta^6 2^{-10}$ times
$$
2\sum_{v,i<j} b_{ij}(v)^2+
 \sum_{v,i<j<k}\bigl[b_{jk}(v)-b_{ik}(v)+b_{ij}(v)\bigr]^2.
$$
The scalar vacuum factor cancels in the normalized Hessian to this order and $Z'(0)=0$. Equivalently the two orientation eigenvalues start at $-2\beta^6/1024$ and $-6\beta^6/1024$. Every finite $L$ has a strictly negative definite full Hessian for all sufficiently small positive $\beta$; the remainder bound here is at fixed $L$. For the unit link coboundary, three of its twelve incident cubes give zero and nine give squared sum two, yielding $-18/1024=-9/512$.

The independent checker evaluates the original six fundamental face words and all pairs of marked imaginary insertions directly. Each edge quaternion occurs homogeneously twice, so averaging the four coordinate basis quaternions gives the exact Haar tensor $\int q_iq_j=\delta_{ij}/4$. Exhaustion of all $4^{12}$ assignments reproduces $1/1024$ without insertions and all fifteen two-face integrals. Several nonzero signed terms cancel for the ordinary coboundary. The integer sums again give $-9/512$.

### 4. Size at weak bare coupling with spatial volume fixed

This paragraph uses the power and regular variation of the fixed-box partition in YM-R83d. Its multiplicative constant cancels. Let $S=\sum_p(1-\tau P_p)$, $W=L^4$, and $I(\beta)=\int e^{-\beta S}dU$ with probability Haar. Removing the normalized kinetic factors from that physical trace gives $I(\beta)\sim C_L\beta^{-\alpha}\log\beta$, $\alpha=(9W-3)/2$. For any $s<1$, the moment generating function of $\beta S$ under its Wilson law is $I((1-s)\beta)/I(\beta)\to(1-s)^{-\alpha}$. Positivity at any fixed $0<s<1$ also supplies uniform exponential integrability, so the first two moments converge to those of $\Gamma(\alpha,1)$.

Transitivity on the $6W$ plaquettes gives $\beta(1-m)\to\alpha/(6W)$. Since each local $q=1-\tau P$ satisfies $0\le q\le S$, one has $\beta\mathbb E q^2\to0$. From $|\operatorname{Im}P|^2=2q-q^2$ one obtains
$$
\frac{h_0}{\beta}\longrightarrow -\frac12-\frac1{6W},\qquad
\liminf_{\beta\to\infty}\frac{-(\log Z)''_{\rm one\,link}(0)}{\beta}
\ge \frac32+\frac1{2W}.
$$
The second statement uses $h_\parallel\le0$ above. No derivative of an unspecified asymptotic remainder was taken.

### Reproduction

In the YM-G03c evidence directory compile the standalone integer checker and compare its output with the archive. The Python checker consumes that output.

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -Werror cube_haar.cpp -o "$BUILD/cube_haar"
"$BUILD/cube_haar" > "$BUILD/cube-tensors.txt"
diff cube-tensors.txt "$BUILD/cube-tensors.txt"
python3 ward_cubes.py "$BUILD/cube-tensors.txt"
~~~

The registered CPU measurement reader uses the existing Wilson heat bath. The independent-chain design predates its first simulation. The estimator uses only $m,v,w$ and is gauge invariant. The transfer argument and rational coefficient above do not depend on these samples.

### Registered finite-volume readout

Forty completed chains at two starting conditions supplied 3,200 bins and 320,000 post-warm-up measurements. The fixed estimator and all raw chain hashes are in the evidence directory. The table gives the one-link Hessian and the registered independent-chain 99% intervals. All four cells passing their controls resolve a negative sign. The remaining cell is descriptive.

| spatial and time side | β | primary | interval | controls |
| ---: | ---: | ---: | --- | --- |
| 4 | 1.0 | −0.01545 | [−0.01634, −0.01455] | passed |
| 4 | 2.0 | −0.85058 | [−0.85576, −0.84540] | passed |
| 4 | 2.4 | −2.46532 | [−2.47196, −2.45868] | descriptive |
| 4 | 3.0 | −4.14743 | [−4.15495, −4.13990] | passed |
| 6 | 2.4 | −2.40054 | [−2.40331, −2.39777] | passed |

At side four and β=2.4 the disjoint-plane symmetry control differed from zero by 6.65 estimated standard errors, exceeding the registered threshold of four. The hot/cold and split-chain primary contrasts passed there. We retained all five cells and made no supplementary sampling decision. The printed intervals quantify sampling variability under the independent-chain analysis. Signs and sizes in the sampled cells supply no bounds on a continuum trajectory.

The chain command is `ward-measures CELL REPLICA`, cells numbered 0 to 4 in table order and replicas 0 to 7. Compile with `cargo build --locked --offline --release` in the evidence directory, redirecting each chain to `cellCELL-repREPLICA.tsv` in the raw directory, and use `python3 ward_reduce.py RAW_DIRECTORY`. The rerun uses one CPU thread. The per-chain half summaries retain the sufficient data for the reported diagnostics.

## Not done / not checked

The source used here is a deterministic right plaquette insertion in independently averaged base frames, precisely the literal source-family prescription. A common tree frame changes the source. Configuration-dependent changes of links and approximate Ward comparisons have different terms. The joint weak-coupling, growing-box, renormalized infrared problem remains open. In particular these results do not bound long-distance physical Wilson correlations or prove a mass gap.
