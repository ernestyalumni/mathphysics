# YM-SEED71qvzc. An area bound for estimating all eight Wilson comparisons

## Result

Fix \(s\ge8\), finite \(\beta\ge0\), \(0<\epsilon,\alpha\le1/2\). Suppose **independent equilibrium draws** from the ordinary periodic SU(2) Wilson law on \((4s,8s,8s,8s)\) are available, with exact link readings. There is an estimator of all eight half triangular discriminations of SEED71qvw (4), with simultaneous absolute error at most \(\epsilon\) and probability at least \(1-\alpha\), using at most
\[
      \boxed{\displaystyle
      \exp(C s^3)\left(\frac{1+\beta}{\epsilon}\right)^C
                       \log(2/\alpha)}                               \tag{1}
\]
draws, with an absolute C. It needs only exposed wall readings from those draws. It uses no conditional resampling, partition functions or training at pinned values. The exponent of \(1+\beta\) is independent of s. The bound also applies when \(\beta\) grows with the cutoff.

The proof fits four continuous marginals separately and evaluates one bounded fraction on held-out observations. Only the occupied cells need be consulted. A separate finite error budget in §6 can use pilot and held-out counts. These are sample bounds. No claim is made about obtaining independent equilibrium fields, numerical precision, feasible machine sizes or the actual values of the comparisons. Even the surface exponential in (1) can be prohibitive.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson conventions, geometry, seed implication and simultaneous face estimate below. The PI checked the energy budget in the seam count. Author-side readers checked the pivot construction, local analytic bound and empirical moments. A reader gave the one-factor stability bound in §1. Three author-side readers also checked the full draft. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED41e-odds SEED71qvw-reciprocal-tensors SEED71qvx-cycle-envelope SEED71qvz-interface-transport
do
    git show d918c44d0:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Four marginals and no lower bound on pin mass

Start with the earlier pins P, target X and distance-two shell D of one mask. Enlarge the interface of SEED71qvz to the following walls. In each exposed cell keep **all** outgoing positive links anchored at sites with at least one cell coordinate equal to zero or \(s-1\). Call the three retained arrays U, V and Y respectively. Each cut used in the definition of the interface crosses only between cells. Each exposed anchor in such a face must be in a boundary layer, because face anchors differ by at most one in every coordinate. Thus the walls contain the interface and have \(O(s^3)\) links.

The original conditional-product comparison projects exactly to the new walls. Indeed by SEED71qvz §1 the true conditional law of X and D given P uses only the original interface in P. It depends only on U, so the projected product is the conditional product at U. The full likelihood ratio already depends only on the original interface, hence is unchanged by this projection.

Take the following **normalized** positive densities with respect to product probability Haar:
\[
         a=p_{UVY},\quad b=p_{UV},\quad c=p_{UY},\quad d=p_U .
\]
Empty arrays have density one. Thus the half triangular discrimination u satisfies
\[
     1-u=2E_a T,\qquad T=\frac{bc}{ad+bc}.                           \tag{2}
\]
For any nonnegative finite estimates \(a',b',c',d'\) use \(T'\) defined by the same formula with \(0/0=0\). A change of a single positive factor f to \(f'\) changes T by at most \(|1-f'/f|\). Indeed up to swapping the fraction and its complement this is the change of \(1/(1+x)\) to \(1/(1+xf'/f)\) for \(x>0\). Subtraction proves the bound. Telescope for positive estimates. If any estimate vanishes, the sum of the four errors is already at least one. Hence
\[
     E_a |T'-T|\le \sum_{f=a,b,c,d} \int |f'-f|.                    \tag{3}
\]
Each integral is in its own coordinates. More generally choose a separate good set \(G_f\) in each marginal. Apply the pointwise bound only where all four are good, paying one on the complement. The right side of (3) then becomes
\[
    \sum_f \left[\int_{G_f}|f'-f|+\Pr_f(G_f^c)\right].               \tag{4}
\]
No consistency, normalization or lower density bound for the fits is required. In particular one need never fit the joint product law directly.

### 2. Forest coordinates for any of the four laws

The exposed graph of f consists of wall links of a subset of whole cells. It is a subgraph of the actual torus with all endpoints included. There are at most \(4\cdot8^3\) cells. Each individual wall graph is connected. Its base sites are connected along the boundary of the lattice cube, and its remaining vertices are heads of included links. There are therefore at most an absolute number of connected components.

Choose a deterministic spanning forest as detailed below and set its links to identity by site rotations with one fixed root per component. Each of the n remaining links records a cycle quaternion based at that root. In the original product Haar law, conditional on the forest, these chords remain product Haar by left and right invariance. Further the continuous Wilson marginal f is gauge invariant by changing variables on integrated links. Its raw density value at any input is exactly its chord density at the transformed input. Consequently the probability and absolute integration errors for an estimate on the chords carry over unchanged to the original input. Each f uses **its own forest**. The fraction (2) is evaluated at one common raw observation after applying each transformation separately.

Here is a forest leaving at most \(C s^2\) chords outside triangular face coordinates.

* For each coordinate normal and each coarse boundary perpendicular to it, take the tangential range \([2,s-3]^3\) in a single transverse cell triple. Keep the last layer of the cell below and the first of the cell above if exposed. A nonempty choice gives a single or double open rectangular slab, using all internal edges, including the normal links across a double slab. These slabs are vertex disjoint. A slab vertex has exactly one boundary coordinate. The positive normal links from the top of a double slab, and those leaving any single slab, end at leaves in the full wall graph. For a head at coordinate 1 in the same cell, its other incident anchors are off the walls. For a head at coordinate 0 of a missing cell, its other incident anchors belong to that missing cell. The tangential margin guarantees these assertions.
* On a slab use ordered coordinate paths from the minimum corner as a tree, placing the normal last. An edge in direction i belongs to the tree if all later coordinates are minimal. For a nontree edge choose the last later coordinate k that is not minimal and take the unit square obtained by stepping back in k. Both k edges are tree edges. The parallel i edge has smaller coordinate sum. In increasing base coordinate sum, the pivot square therefore gives the new chord by multiplication and possibly inversion from its holonomy and earlier data. The squares are distinct. This is an exact triangular Haar change of variables.
* Extend these disjoint trees and leaf edges to a spanning forest of the wall graph. Their previously fixed internal tree paths remain the unique forest paths between their vertices. Edges outside the slabs and leaf list number at most \(C s^2\). Such an edge has an anchor with a boundary coordinate and a second coordinate within a bounded distance of a cell side, including tangential edges leaving a trimmed range. This proves the count.

Denote the pivot faces by \(\mathcal F\), their count by l, and the remaining \(n-l\) chords by seam chords. In particular \(n\le C s^3,\ n-l\le C s^2\). Pivot face traces in forest coordinates are ordinary Wilson traces. They involve only slab chords. Under product chord Haar the pivot holonomies are independent Haar and independent of the seam chords.

### 3. Counting occupied regions up to a small exceptional probability

Put \(B=1+\beta\), \(m=\lceil100\sqrt B\rceil\). Partition \(S^3\) into eight charts by the index and sign of the largest absolute coordinate. The chart map is the normalization of \((\pm1,x_1,x_2,x_3)\) for \(x\in[-1,1]^3\), with the distinguished coordinate permuted into its place. Resolve chart ties and all cell boundaries deterministically. Subdivide each chart axis into m equal intervals. A one-chord cell has diameter at most \(C/\sqrt B\) and Haar mass at least \(c B^{-3/2}\). Indeed the probability area element is
\((2\pi^2)^{-1}(1+|x|^2)^{-2}d^3 x\).
Use product cells for all n chords.

For \(0<\delta\le1/2\) put \(x_0=\log(1/\delta)\). For each marginal there exists a deterministic set of at most
\[
              K\le\exp[C(s^3+x_0+\log B)]                           \tag{5}
\]
product cells of probability at least \(1-\delta\) in total. This set can remain unknown in the estimator.

To prove (5), start with an original **full** field. Write \(c_f=1-\operatorname{ReTr}(U_f)/2\). By SEED41e (3), for any k distinct faces
\(E\exp((\beta/2)\sum c_f)\le 2^{3k/2}\).
Hence except with probability at most \(\delta\) both of the following bounds hold:
\[
   B\sum_{f\in\mathcal F}c_f\le C(s^3+x_0),\qquad
   B\max_{\text{all faces }f} c_f\le C(1+\log s+x_0).                \tag{6}
\]
Use the collective tail on the pivot faces, a union over at most \(C s^4\) faces for the second, and \(c_f\le2\) for the extra unit in B. No condition on the earlier pins is imposed. Consider all cells attained by fields satisfying (6).

Moving within any such product cell keeps the first bound with another absolute constant. The chord of a face from identity is \(\sqrt{2c_f}\), and its change is at most the sum of four link changes. Thus product Haar volume in the l pivot chords alone is at most
\[
   e^{C(s^3+x_0)}
      \left(\int_{S^3}e^{-B(1-u_0)}\,du\right)^l
            \le e^{C(s^3+x_0)}(C B^{-3/2})^l                        \tag{7}
\]
by the triangular change of variables. For the last bound integrate the density proportional to \(\sqrt{1-u_0^2}\) on \([-1,1]\). Dividing by the product-cell lower volume counts at most \(e^{C(s^3+x_0)}\) choices of pivot cells.

For each seam chord, its forest loop at its component root has length at most \(L_0=C s^3\). Sort its coordinate steps by adjacent swaps and cancel inverse steps along each axis. Each of at most \(L_0^2\) swaps costs at most the maximum plaquette chord by bi-invariance, including negatively oriented steps and periodic seams. A closed loop reduces to an **ordered** product of powers of the four straight coordinate holonomies based at that root. Each coordinate run has net displacement a multiple of its period. Thus after canceling it ends at the root again. The word in the four holonomies has length at most \(L_0\). There is no assumption that the holonomies commute.

Use a fixed \(B^{-1/2}\)-net of at most \(C B^{3/2}\) points per holonomy, available by the chart covering. For each root take four net values for **all** seam chords in its component. This gives at most \(C B^C\) global choices by the component count. Substitution costs at most \(L_0/\sqrt B\) per word. By (6) all seam chords in the associated cells therefore lie in individual balls around the net words of radius at most
\[
                   C s^6\sqrt{1+\log s+x_0}/\sqrt B ,
\]
including a cell diameter. Comparing Haar ball volume with cell volume bounds the number of choices per chord by
\(C s^{18}(1+\log s+x_0)^{3/2}\), even if the radius exceeds the diameter of the sphere. The total logarithmic cost of these choices is
\(O(s^2[\log s+\log(1+x_0)])=O(s^3+x_0)\),
by \(\log(1+x_0)\le2\log s+x_0/s^2\). Combine with (7) and the global net count. All cells outside this union have total probability at most \(\delta\) because the preimage of their union in the full field is exceptional.

### 4. Uniform local analytic approximation

Use the affine chart coordinates \(x_i=x_{i,0}+z_i/m\) on each chord cell, with real \(z_i\in[-1,1]^3\) and vector midpoint \(x_{i,0}\). Let \(g_C\) be the chord density restricted to product cell C, expressed against **normalized** product Lebesgue in \(z\in[-1,1]^{3n}\). It is the original chord density times the product of
\[
          J_i(z_i)=\frac{8}{2\pi^2 m^3}
                \left(1+\sum_{j=1}^3 x_{i,j}^2\right)^{-2}.
\]
Its integral is the probability of the cell. We do not divide by that probability. We claim that on the complex polydisk \(\max_{ij}|z_{i,j}|\le2\) the holomorphic extension obeys
\[
                             |g_C|\le A_n=e^{300n}.                 \tag{8}
\]

For real arguments the chord density is at most \((300 B^{3/2})^n\). At fixed other full links a raw link has density proportional to \(e^{\beta b\cdot u}\) in quaternion coordinates, \(|b|\le6\). In a ball of angle \(B^{-1/2}\) about its maximum the density is at least the peak times \(e^{-3}\). The Haar probability there is at least \(8 B^{-3/2}/(3\pi^3)\) by the sine bound on \([0,1]\). This proves the one-link estimate. Condition on the forest first. Each chord variable is its own raw link transformed by fixed rotations there. Conditioning further on any already revealed chords averages the full conditional bound, so the chain rule gives the joint peak. This argument uses the original real density, which is continuous and unchanged by the forest gauge.

For the complex estimate keep all unexposed integration variables real and the forest fixed to identity. Take z in the polydisk and consider the affine chart along \(\operatorname{Re}z+w\operatorname{Im}z\) in the scalar complex variable w. For \(|w|\le m/16\), every chart denominator \(1+\sum_j x_{i,j}^2\) has real part at least \(1-3/64\). Use the positive-real branch of its square root. The complex four-vector after normalization has Euclidean norm at most three. Continue quaternion inversion by negating the three imaginary coordinates and the normalized trace by the scalar component, with no complex conjugation. Each continued face trace is bounded in modulus by \(6^4\) by multiplying the coordinate absolute sums. Its Taylor coefficients in w at zero are real. At \(w=i\) the first-order term therefore costs zero in real part. Terms of order at least two cost at most
\[
                 6^4 (16/m)^2/(1-16/m) \le 400000/m^2 .
\]
This compares to the real chart at \(\operatorname{Re}z\), which always yields real unit quaternions even if a chart edge was crossed. At most \(6n\) faces vary. The integrated density in absolute value is at most \(e^{240n}\) times the real density at those pins, since \(\beta/m^2\le 10^{-4}\). The comparison follows by taking the modulus under the positive integral. Analyticity follows by compactness and the same nonvanishing denominator bound on a neighborhood. Each Jacobian has modulus at most \(2/m^3\), proving (8).

The total-degree d Taylor truncation on the real cube has uniform error at most \(A_n2^{-d}\). Apply the scalar Cauchy estimate to \(g_C(tz)\) on \(|t|\le2\) for each real z in the cube. Its degree-k coefficient is exactly the homogeneous degree-k term of the multivariate expansion. In particular orthogonal projection onto total degree at most d in normalized cube Lebesgue has \(L^2\) error at most \(A_n2^{-d}\). This estimate has no volume factor from a tensor product of one-coordinate interpolation operators.

### 5. Learning the four values

Use a common batch of N independent Wilson draws for all fits. For a marginal with n chords, let
\(D=\binom{3n+d}{d}\) and take the orthonormal tensor Legendre basis of total degree at most d on the rescaled cube. For each product cell C and basis polynomial \(\phi\) the empirical coefficient is
\[
               \frac1N\sum_{i=1}^N
                          \mathbf1_{\{C_i=C\}}\phi(z_i).
\]
Here \(C_i,z_i\) are attained in this marginal's own forest and charts. The estimate has the correct mean for the projection of \(g_C\). Its variance is at most \(A_n/N\) by (8) and the unit Lebesgue norm of the basis function. Interpret n zero as a constant density one with no fit.

Evaluate the empirical polynomial in the cell of a query point. Clip its value below at zero and divide by the **full product of that marginal's Haar Jacobians** to obtain the required raw density estimate. This division is essential when forming (2). The convention for an unvisited cell gives zero. For any deterministic collection G of at most K cells,
\[
         E_{\rm train}\int_G |f'-f|
               \le K\big[A_n2^{-d}+\sqrt{D A_n/N}\big].           \tag{9}
\]
Indeed use orthonormality and the variance sum for the squared random error, then \(L^1\le L^2\) on each normalized cube. Clipping only reduces absolute errors. After change of variables the Jacobians cancel in the integrated loss, and the independent forest coordinates integrate out. No independence of estimated coefficients or fitted marginals is needed.

Take \(\delta=\epsilon/10^5\). Use (5) to fix a deterministic good set per marginal for the proof. Choose d large enough that \(K A_n2^{-d}\le\delta\), and \(N\ge K^2D A_n/\delta^2\) for each marginal, taking maxima across masks. These choices require only
\[
       d\le C(s^3+\log B+\log(1/\delta)),\qquad
       N\le e^{C s^3}(B/\delta)^C
\]
for suitably rounded minimal sufficient choices, since \(D\le 2^{3n+d}\). Equations (4) and (9) now bound the expected absolute difference of \(2E_a T'\) and \(2E_a T\) by \(24\delta\) for each mask.

In an independent batch of H held-out draws report
\[
                   \widehat u=1-\frac{2}{H}\sum_{j=1}^H T'_j ,
\]
clipped to \([0,1]\). Conditionally on training, the held-out average before that clipping differs from its conditional mean by more than \(\epsilon/2\) with probability at most \(2e^{-H\epsilon^2/8}\) by the bounded-variable exponential inequality. Take \(H=\lceil8\epsilon^{-2}\log 1024\rceil\). Markov's inequality on the mean discrepancy and a union over eight masks give joint failure probability below \(1/4\). Repeat on independent batches and take the coordinatewise median over an odd number of repetitions of order \(\log(2/\alpha)\). Failure requires at least half of the batches to fail, giving (1) by the same bounded-variable inequality.

No explicit good-cell search is required. Each query uses only terms in its own cell. The total number of basis polynomials and the number of training and held-out samples in one batch obey the same growth order, allowing even all-pairs cell matching within that batch. This observation counts ideal operations on exact readings. It is not a bit-complexity or sampling algorithm for the Wilson field.

### 6. A separate finite error budget

The following version permits a data-dependent support choice. Before training use an independent pilot to specify, per marginal, a finite list G of K cells and a degree d. For example keep only the cells visited in that pilot. N and H may be fixed from the pilot too. Use new independent training and held-out draws. Let z be the held-out fraction falling outside G for this marginal. For \(0<\eta<1\) put
\[
       b_f= K A_n2^{-d}
              + K\sqrt{D A_n/(N\eta)}
              +z+\sqrt{\log(1/\eta)/(2H)} .                       \tag{10}
\]
Use zero for a known constant density. The integrated absolute error on G plus its true omitted mass is at most \(b_f\) except with probability at most \(2\eta\). For the random error sum the squared coefficient errors over G, apply Markov at its mean upper bound \(KD A_n/N\) divided by \(\eta\), and use Cauchy over cells. The other probability pays the one-sided bounded-mean estimate for the omitted mass. Conditioning on the pilot justifies the deterministic list throughout this proof.

With probability at least \(1-72\eta\) the simultaneous eight errors are each bounded by
\[
                  2\sum_{f=a,b,c,d} b_f
                          +\sqrt{2\log(2/\eta)/H} .                \tag{11}
\]
This follows by (4) and a union over at most 32 density fits and eight held-out averages. The same held-out data may be used for z and those averages. Changing G based on training or tuning the fits on the held-out data is outside this statement. The constants make (11) conservative.

## Not done / not checked

**GAP:** This is an information bound for the actual continuous statistic. It does not provide any independent draws, certify a sampler or show that the eight values are small. A simultaneous upper confidence bound below \(1/150000\) would be statistical evidence at one parameter pair. A deterministic upper estimate there and a proof along the physical sequence would still be required for the proposed analytic route. No hardware claim, measurement, implementation or formal replay.

## Resume here

For deterministic work, (3)–(4) and the chart bound (8) also allow exact or enclosed coefficients from marginal integrations. A useful next bound would control the signed **difference** of the two products in (2) with substantially fewer degrees of freedom than estimating four raw densities separately. This is where the missing cancellation remains.
