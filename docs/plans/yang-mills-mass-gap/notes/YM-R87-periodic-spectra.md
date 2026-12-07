# YM-R87. A complete finite-gauge comparison across a spatial doubling

## Result

At five registered positive couplings of the isotropic four-dimensional periodic $\mathbb Z_2$ Wilson action, the full excited-to-vacuum eigenvalue ratio decreases when the spatial slice changes from $B=(1,2,2)$ to $C=(2,2,2)$. The calculation includes neutral excitations and every electric-flux sector. The periodic mixed difference $D_m=H_m(C)-2H_m(B)$ is strictly negative for all sufficiently large integer periods. At $e^{2\beta}=2$ the explicit bound already holds for every $m\ge10$. Spatial degeneracy of one length is confined to the smaller slice. The estimates are finite-group statements at fixed lattice sizes and bare couplings.

## Labels

- **Reproduced.** Exact integer inequalities bound both full spectral ratios. A second implementation computes the smaller full spectrum by direct gauge-orbit transfer and checks the one-slice trace of each box against the original Fourier calculation.
- **Conjectured** under the program's proof labels. The mathematical connection from the exact inequalities to the Wilson transfer and the all-period inference is derived below. Independent cross-family review is requested.

## Evidence

### 1. Definition of the operator

Each spatial slice has $V$ sites, $E=3V$ oriented positive links and $P=3V$ plaquettes. The gauge group and plaquette signs have values $\pm1$. Give positive plaquettes weight $s=e^{2\beta}$ and negative plaquettes weight 1. With normalized Haar, the physical transfer is equivalent, up to one positive scalar, to the symmetric positive operator $K^{1/2}M K^{1/2}$. The computationally convenient $A=KM$ has the same eigenvalues. In the electric basis the labels are all edge sets $z$ of even degree at every vertex. Selecting chords of a spanning tree produces each such set once. The flux $e\in\{0,1\}^3$ is the intersection parity with the three dual coordinate cuts. The Gauss constraint leaves $2^{E-V+1}$ states; each flux sector contains $2^{2V-2}$.

Put $u=s-1$, $v=s+1$. For integer arithmetic the operator is scaled by $2^{E+P}$ relative to normalized Haar and the plaquette weights above:

$$
K_z=u^{|z|}v^{E-|z|},\qquad M=\prod_{p}(vI+uS_{\partial p}),\qquad
(S_{\partial p}f)(z)=f(z\mathbin{\triangle}\partial p).
$$

Temporal link convolution gives $K$, and spatial plaquette multiplication in configuration space gives each magnetic shift. Temporal link integration enforces the Gauss constraint. A collapsed direction retains its link and every plaquette, including self-loops and repeated edges. The basis uses mod-two boundaries, preserving those multiplicities. Plaquette boundaries generate the neutral cycles, so $M$ is entrywise positive within each flux sector. In configuration space the full physical transfer connects every gauge orbit with strictly positive weight. Its unique Perron vacuum is center invariant and therefore lies in the neutral sector.

### 2. How each eigenvalue bound is certified

For a sector with a positive trial vector $v_*$, all arithmetic in the reported bounds $\min_i (Av_*)_i/(v_*)_i$ and $\max_i (Av_*)_i/(v_*)_i$ is integer arithmetic with rational comparisons. A floating-point iteration merely chooses a trial vector. Rounding it to strictly positive integers does not introduce a numerical uncertainty in the certificate. The same comparison applies to a principal submatrix, omitting the deleted coordinate from the trial and the ratios.

On $B$ the sector size is 64. Bound the tops of the seven nonneutral sectors separately. Multiply the highest upper bound by $1+10^{-12}$ to form $x$. The inertia of $xK^{-1}-M$ in the neutral sector is computed by signs of exact successive leading principal determinants using fraction-free elimination. The code returns undecided if a leading pivot vanishes. There is exactly one negative eigenvalue in each of the five runs. Congruence by $K^{1/2}$ shows that only the vacuum in the neutral sector can exceed $x$. The same $x$ divided by the lower vacuum bound encloses the full excited ratio from above.

On $C$ the sector size is 16,384. Cube permutations reduce the seven nonneutral sectors to three cases, represented by binary labels 1, 3 and 7. For the neutral second eigenvalue use principal-submatrix interlacing twice. First delete the zero electric current. Next Fourier transform the neutral cycle space and delete its flat magnetic configuration. In dual coordinates the magnetic diagonal has entries $2^P s^{P-h}$, where $h$ counts negative plaquettes. Kinetic convolution becomes $\prod_e(sI+S_e)$, where an edge flip toggles its pairings with a basis of contractible cycles. The two symmetric transfers $K^{1/2}MK^{1/2}$ and $M^{1/2}KM^{1/2}$ have identical spectra, as the squared singular values of the same product. The two deletions can therefore be made in their convenient diagonal coordinates. The spectral radius of each principal compression bounds the full second neutral eigenvalue from above. The smaller of these two bounds, combined with the three nonneutral upper bounds, covers every excited state. No momentum-sector exclusion or assumed identity of the lightest excitation was used.

| $s$ | $r_B=\lambda_1/\lambda_0$ (approx.) | $r_C$ (approx.) | $D_m<0$ for every $m\ge$ |
| ---: | ---: | ---: | ---: |
| 2 | 0.814284861495 | 0.223144751956 | 10 |
| 3 | 0.972227649358 | 0.926670126314 | 260 |
| 4 | 0.991866438357 | 0.982576517121 | 1,326 |
| 5 | 0.996745256929 | 0.993318104214 | 3,623 |
| 8 | 0.999510422066 | 0.999017150049 | 25,276 |

The exact machine-readable outward enclosures have denominator $10^{12}$. The input names in each row of the stored output distinguish the full upper bound from a single-sector lower bound. The periods in the last column are sufficient, with no assertion of optimality.

### 3. From a ratio bound to every subsequent period

Write $u_m=\sum_{j>0}(\lambda_j/\lambda_0)^m$ and $H_m=2\log(1+u_m)-\log(1+u_{2m})$. For finite rank $d$, $u_{2m}\le u_m$ and
$$
\tfrac12 r^m\ \le\ \log(1+r^m)\ \le\ H_m\ \le\ 2(d-1)r^m .
$$
Here $\log(1+x)\ge x/2$ on $[0,1]$. Since $d_C=2^{17}$, any $m$ with $(\underline r_B/\overline r_C)^m>2(2^{17}-1)$ gives $D_m<0$. The final comparison and its persistence at larger $m$ use exact integers on the rounded enclosures. The earlier YM-R85 positive finite-period example has different spectator extents. These calculations together constrain general periodic gluing arguments and do not settle a prescribed physical aspect with growing spatial size.

### 4. Independent checks and reproduction

The second evaluator represents ordinary link configurations with spanning-tree links fixed to $+1$. On $B$ it sums the temporal Wilson weights over every vertex gauge transformation modulo the constant transformation, inserts the actual magnetic weights and diagonalizes all 512 states. It reproduces the smaller ratio within $2\times10^{-12}$ in each case. No flux projections or electric current bases enter that calculation.

An independent integer check of both full traces at period one reduces the temporal links to an Ising spin on each spatial vertex. The spatial factor is a direct gauge-orbit sum of the magnetic Wilson weight. Multiplying this by the nearest-neighbor spin sum and the exact Haar and transfer factors gives the same integer trace as $M_{00}\sum_z K_z$, at each coupling on both boxes. This tests the full spatial cube and the collapsed links on $B$. Only the rank-one spectral enclosures, and not the dense floating-point eigenvalues, enter the asserted inequalities.

Run from the evidence directory using an external build directory:

~~~sh
cargo build --locked --offline --release --target-dir "$BUILD"
for s in 2 3 4 5 8; do "$BUILD/release/spectra" "$s" > "$BUILD/s$s.txt"; diff "s$s.txt" "$BUILD/s$s.txt"; done
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 orbits.py
~~~

The registered design, Rust program, exact outputs and independent checker are in the YM-R87 evidence directory. The independent output is in the file named orbits.txt.

## Not done / not checked

The calculation uses $\mathbb Z_2$ and a single spatial doubling. One of the starting spatial lengths equals one. A statement uniform over isotropic spatial boxes, a comparison of two fully noncollapsed spatial cubes, the program's SU(2) tuning and a continuum seed are all open. The period bounds can be much larger than the desired physical aspect. No statistical estimate enters the finite result.

## Resume here

A bound at the physical aspect requires estimates on the multiplicities and the full lower excitations, in addition to the ratios above. At the large registered couplings, the crude rank estimate in section 3 provides a concrete place to test a sharper heat-trace bound.
