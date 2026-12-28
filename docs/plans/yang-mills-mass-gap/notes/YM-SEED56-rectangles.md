# YM-SEED56. A larger Wilson pressure box with an ordinary-tree restriction

## Result

Let \(M=\lfloor\beta^{1/12}\rfloor\). On the ordinary \(4s,8s,8s,8s\) periodic Wilson torus take
\[
               c_0 M\le \ell\le C_0 M^2,\qquad \ell\le s
\]
for sufficiently large \(\beta\). In an \(\ell\)-site cube take the deterministic measurement of SEED54. Its paths from a common root and its distinct faces with chosen orientations are internal. Paths have length at most \(C_0\ell\), and the real weights have counting second norm at most \(C_0\ell^{-2}\). Put
\[
        X=\sum_p e(p)\sqrt\beta\,\operatorname{Im}(g_p U_p g_p^{-1}).
\]
For each fixed finite \(k\ge2\) I get
\[
                        \boxed{\|X\|_k\le C_k/\sqrt\ell .}          \tag{1}
\]
The range extends to order \(\beta^{1/6}\). The proof gives an exponential estimate **on a local event** with an exponentially small exceptional probability. It makes no unrestricted exponential-moment assertion at that larger radius. Only one test is taken in the original law. There is no need to divide a period by \(\ell\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the elementary tree, determinant, Haar and seam facts of R161b §§1–3, the simultaneous face estimate of SEED41e and site reflection positivity of GLUE6ja. Two author-side readers checked the box estimates and seam construction. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in GLUE6ja-static-chessboard-odds R161b-joint-heat SEED41e-odds SEED54-smooth
do
    git show 7379252c0:"$N/YM-$f.md" | grep -n '^##'
done
~~~

### 1. The two tree choices have the same tangent integral

Take an open cube B of side \(p_0\in[\ell,2\ell]\) sites and denote its action by \(S_B=\sum_f(1-\operatorname{Re}U_f)\) in unit quaternions. Use probability Haar. Fix any spanning tree, writing y for the chord logarithms, extended by zero on the tree. Let
\[
 q(y)=\tfrac12\|C_B y\|^2,\quad Q_B=C_B^* C_B,\qquad
 G_B=h_0^{q_B}(2\pi/\beta)^{3q_B/2}(\det Q_B)^{-1/2}
\]
where \(C_B\) is the linearized curl, \(q_B\) the number of chords, and \(h_0\) the Haar chart density at zero. The linear change of tree is integral with integral inverse. Indeed translate the edge cochain by the gradient of its signed sums along the new tree, with sign chosen to kill that tree. Return by doing the same on the old tree. The result agrees because the two cochains with zero values on the old tree differ by a gradient vanishing on that tree. Curl is unchanged. Hence \(G_B\) is independent of tree. For the nonlinear integral the tree reduction is the exact Haar factorization of R161b §1.

We use the ordinary coordinate tree for an upper bound and the modified boundary tree of R161b for a lower bound. In either tree the array of four-coordinate face differences from one is \(C_B y+\mathcal R\), embedding the curl as imaginary vectors. For small chord logarithms,
\[
    \|\mathcal R\|^2\le C\sum_e |y_e|^4,\qquad
               2S_B=\|C_B y+\mathcal R\|^2 .                      \tag{2}
\]
Indeed each four-factor Taylor error is bounded by a constant times the sum of squared incident logarithms. Sum the squares by bounded incidence. All arrays have counting Euclidean norms.

### 2. Local restriction and upper bound

Let \(\mathscr A_B\) require \(\max_e |y_e|\le A\ell/\sqrt\beta\) in the ordinary coordinate tree, with A a sufficiently large fixed constant. In the original torus law,
\[
                     \Pr(\mathscr A_B^c)\le C\ell^4 e^{-c\ell}.     \tag{3}
\]
Indeed append a chord to the path to its tail. Move its last step across the later coordinate runs as in R161b (3). At most \(C\ell\) distinct faces are used. The squared chord angle is at most \(C\ell\) times their total action. For this face set D, SEED41e (3) gives
\[
       E\exp\left(\tfrac\beta2\sum_{p\in D}(1-\operatorname{Re}U_p)\right)
                                 \le 2^{3|D|/2}.
\]
This uses the general simultaneous estimate there. Alternatively split D into its at most three parallel families and apply the parallel estimate separately at a third of the threshold. Markov's inequality and a union bound over chords give (3). This is an unconditional estimate for one B.

For the inserted open integral we claim
\[
    \int 1_{\mathscr A_B}\exp(-\beta S_B+c\ell^4|X|^2)\,dH_B
                            \le G_B e^{C\ell^3}                    \tag{4}
\]
for fixed small c. Both inserted functions are invariant under changes of the site gauges, since the chord angles and the norm at the common root are invariant. On the event, \(u=\max_e|y_e|\le A\ell/\sqrt\beta\) and \(\|\mathcal R\|\le C\ell^4/\beta\) by (2). With \(\xi=\sqrt\beta Q_B^{1/2}y\) the quadratic inequality with slack \(1/\ell\) gives
\[
           \beta S_B\ge(1-1/\ell)|\xi|^2/2-C\ell^9/\beta .
\]
The last term is \(O(\ell^3)\) because \(\ell^6\le C\beta\).

As in SEED54 §1, \(\ell^2 X\) has linear part \(K\xi\) with \(\|K\|\le C,\ \operatorname{rank}K\le3\). Indeed the map on faces has norm at most \(\ell^2\|e\|_2\) and \(C_B Q_B^{-1/2}\) is an isometry. Each path in the chosen tree gauge deviates from one by at most \(C\ell u\). Apply the rotation to the linear array, and bound the rotated nonlinear error by its unchanged array norm. Hence
\[
       |\ell^2 X-K\xi|\le C\left(\ell^4/\sqrt\beta+
                                     \ell^2|\xi|/\sqrt\beta\right).
\]
It follows that
\[
       c\ell^4|X|^2\le 2c|K\xi|^2+C\ell^8/\beta+
                                               (C\ell^4/\beta)|\xi|^2 .
\]
The scalar precision loss is \(O(1/\ell)\), and at most three additional eigenvalues lose a fixed amount, below \(1/4\) each for c small. Bound the Haar density by its value at zero and extend the resulting Gaussian to the whole space. The log cost relative to \(G_B\) is \(O(1+q_B/\ell+\ell^9/\beta)=O(\ell^3)\). This proves (4), including for reflected copies of the entire event and test.

### 3. The denominator on a cube

Use the R161b modified tree whose paths to boundary sites remain in the boundary. Write D for chords contained in a boundary facet and I for the rest, with \(d_D=O(\ell^3)\) scalar coordinates on D. Let \(Z_B^D\) restrict each D chord logarithm to length \(\le\beta^{-1/2}\). We need
\[
                         Z_B^D\ge G_B e^{-C\ell^3}.                \tag{5}
\]
The smaller-scale R161b (7) is not used to assert this at the larger scale.

Sample D uniformly in these Euclidean balls and I independently with centered Gaussian precision \(\beta(Q_B)_{II}\). Every scalar interior variance is at most \(C\ell^2/\beta\). Indeed the linearization of the maximum chord bound R161b (4) gives \(y_e^2\le C\ell^2 q(y_I,0)\) for each scalar, hence the diagonal inverse bound by duality. Truncate the Gaussian symmetrically to the event all chord lengths are at most a small fixed constant. The retained probability is at least \(1-C\ell^4 e^{-c\beta/\ell^2}\ge1/2\). Under this product reference,
\[
    E\|y\|^2\le C\ell^6/\beta,\quad
    E\sum_e |y_e|^4\le C\ell^8/\beta^2,\quad
    E q(y_I,0)\le C\ell^4/\beta .
\]
The boundary quadratic costs \(E q(0,y_D)\le C\ell^3/\beta\) by bounded incidence. The mixed term has zero mean by symmetry. From (2),
\[
     E[\beta S_B-\beta q(y_I,0)]\le C\ell^3
                 +C\ell^6/\sqrt\beta+C\ell^8/\beta\le C'\ell^3 .
\]
Use Cauchy–Schwarz for the mixed error between linear and nonlinear arrays. The Haar log density loss relative to the origin is at most \(C\|y\|^2\) in this chart. Apply Jensen to the remaining density ratio. The Gaussian normalization and boundary volume relative to \(G_B\) give a factor at least
\[
       \tfrac12 e^{-C d_D}
                \sqrt{\det Q_B/\det (Q_B)_{II}}\ge\tfrac12 e^{-C d_D}.
\]
Here the boundary volume supplies the missing \(\beta^{-d_D/2}\), and the determinant inequality is R161b (6) on this tree. This proves (5).

### 4. Rectangles of unrestricted aspect

The next comparison applies even to a single site or a slab one site thick. For any open rectangular product B of integer intervals let \(n_B\) count sites and \(q_B\) count chords. With \(j(\beta)=\int e^{-\beta(1-\operatorname{Re}u)}du\asymp\beta^{-3/2}\),
\[
       j(\beta)^{q_B} e^{-C n_B}
           \le Z_B^{\rm small}\le Z_B\le j(\beta)^{q_B}.           \tag{6}
\]
For the lower restriction set all tree links to one by gauge and require all chords within angle \(\beta^{-1/2}\) of one. Their independent Haar volumes have the correct powers and every face costs \(O(1)\) in the exponent.

For the upper bound choose the last coordinate as layer direction. Keep all faces of the first layer and, between adjacent layers, all squares extruding the tangential edges of the base rectangle. Drop other faces. Starting at the last layer each new tangential link then occurs in just one remaining square. Its integration gives j, regardless of normal links and previous tangents. Recurse through the layers and then on the first layer in one fewer dimension. If the base has edge count E and the last direction L sites, the chord count is exactly \(q_{\rm base}+(L-1)E\). The one-dimensional tree ends the induction. No constants per chord are lost in the upper bound.

### 5. Reflection slots and genuine gaps

Let \(N_i\) denote the four periods and \(W=\prod_i N_i\). Take n the largest power of two at most \(4s/(\ell+1)\). Use counts \(n_i=n,2n,2n,2n\) in axis order. The common stride is \(S=\lfloor4s/n\rfloor\), so
\[
             \ell\le S-1\le2\ell,\qquad
             0\le N_i-n_i S<n_i .
\]
Take the first occupied cube to be \([1,S-1]^4\) and translate the test there. Use the entire cube for the ordinary tree event, including its boundary links. For \(F=1_{\mathscr A_B}\exp(c\ell^4|X|^2)\), the site reflection inequality gives \((EF)^2\le E[F\,\theta F]\). Double in each axis at the site planes \(S,2S,\ldots,n_i S/2\) in turn. At the last doubling the occupied span before reflection is at most \(N_i/2\). Every link read lies strictly between the relevant seams, even at equality. The occupied intervals after doubling are exactly
\[
                 [kS+1,(k+1)S-1],\qquad 0\le k<n_i .
\]
Thus \((EF)^{\prod_i n_i}\) is bounded above by the expectation of the product of the reflected insertions in these occupied cubes. No bound on the probability of a simultaneous good event was used.

Partition each site circle into these intervals and the intervening gaps, using the last gap through site zero across the periodic seam. The gaps contain \(N_i-n_i(S-1)<2n_i\) sites altogether in that axis. In the product partition the total volume of boxes with at least one gap interval is \(O(W/\ell)\). These boxes can be extremely thin. They have no insertion.

There are \(D_*=O(W/\ell)\) crossing links and \(J_*=O(W/\ell^4)\) transverse patches, one per interface and transverse product of intervals. Compare the inserted numerator and unmodified denominator on the **same** partition. In the numerator keep one crossing square per edge of a spanning tree of each transverse patch, dropping other external costs as in R161b §3. This gives \(j(\beta)^{D_*-J_*}\) after leaf integration. This argument includes singleton patches whose tree is empty. The internal integrals are bounded by (4) in occupied boxes and (6) in all gap boxes.

In the denominator use (5) in the occupied boxes and the lower restriction of (6) in gap boxes. Translate crossing links by both endpoint gauges and restrict them to angle at most \(\beta^{-1/2}\). Tangential boundary links are small in both types of box. Hence each external square has bounded exponent cost, including squares crossing two interfaces. The crossing-link contribution is at least \(e^{-C D_*}j(\beta)^{D_*}\). All box factors \(G_B\) or \(j^{q_B}\) cancel in the ratio. We obtain
\[
    \Big(\prod_i n_i\Big)\log EF
       \le C(W/\ell+J_*\log\beta)\le C' W/\ell .                  \tag{7}
\]
The first term includes all occupied surface costs and gap volumes. The second inequality uses \(\ell\ge c_0 M\), which pays \(\log\beta=O(\ell^3)\). Since \(\prod_i n_i\ge c W/\ell^4\), this gives \(\log EF\le C\ell^3\).

Consequently \(\Pr(\mathscr A_B,\ |X|^2>C'/\ell+t)\le e^{-c\ell^4 t}\) for \(t\ge0\) and \(C'\) sufficiently large. Integrate this tail. Off the one original event (3), use \(\|X\|_{2k}\le C_k\) by \(\sum |e|\le C\) and SEED4 (6). Hölder makes the exceptional contribution exponentially small. This proves (1).

## Not done / not checked

**GAP:** The estimates concern deterministic weighted faces in the original torus law. No conditional exponential bound on a pinned box follows. The precision loss \(\ell^9/\beta\) in §2 reaches the surface scale at this upper radius. No uniform physical mixing or gap follows from the moment.

## Resume here

Apply (1) before exterior projection in the local score recursion. Account for the larger frame variation, especially near a distant score, and check that the signed source truncation still fits.
