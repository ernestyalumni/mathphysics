# YM-R144 | Uniform neutral Wilson energy from conditional conjugacy orbits

## Result

For the untwisted four-dimensional periodic Wilson action in any fixed \(d\)-dimensional unitary representation of a compact group, the argument below gives \(\mathbb E_\beta e^{\beta S/2}\le e^{C_d V}\) on every rectangular torus, including singleton sides. Each individual plaquette has expected price at most \(2 C_d/\beta\). The constant depends only on the matrix size and does not involve the periods or their aspect ratio. The key estimate is a polynomial ratio bound for the integral over the four based holonomies. It uses only Euclidean packing on conditional conjugacy orbits.

## Labels

**conjectured** for this paper proof. The neutral \(SU(2)\) mean bound and the strategy of retaining the global holonomies already occur in YM-R83d. The point here is a direct argument for general compact matrix images. No novelty claim, formal verification or new measurement.

## Evidence

### 1. Normalization and the local comparison

Use the compact image \(G\subset U(d)\) and probability Haar measure throughout. The pushforward from a compact group by a continuous representation is invariant and is the probability Haar measure of that image. For \(g,h\in G\) write
\[
 \rho(g,h)=\|g-h\|_F/\sqrt{2d},\qquad
 c(g)=1-\operatorname{Re}\operatorname{Tr}(g)/d=\rho(g,1)^2 .
\]
The metric is bi-invariant, inversion is isometric and the price is invariant under conjugation. The space lies in Euclidean dimension \(D=2d^2\) with the indicated rescaling.

Consider any compact orbit \(O\) under a continuous isometric action of a compact group in Euclidean dimension at most \(p\) with the pushed-forward Haar probability \(\nu\). Closed balls centered on \(O\) have mass \(b(r)>0\) depending only on radius \(r>0\). Indeed each such ball has the same measure by transitivity and finitely many suffice to cover the orbit. For \(R\ge r\),
\[
 b(R)\le (1+2R/r)^p b(r).
\]
Take a maximal family in the larger orbit ball at pairwise distances greater than \(r\). The open ambient balls of radius \(r/2\) are disjoint inside an ambient ball of radius \(R+r/2\), so their number is bounded by the displayed factor. Maximality gives the cover. This also works for a one-point orbit or a finite image.

Put
\[
 C(p)=\sum_{j=0}^\infty (2j+3)^p e^{-j^2},\qquad
 I(t)=\int_O e^{-t\|y-y_0\|^2}\,d\nu(y),\qquad y_0\in O.
\]
For \(t>0\) and \(u\ge1\), shell decomposition in units \(r=t^{-1/2}\) gives
\[
 I(t)\le C(p)b(r),\qquad I(ut)\ge e^{-1}b(r/\sqrt u),\qquad
 I(t)\le e C(p)(1+2\sqrt u)^p I(ut).                            \tag{1}
\]
On the \(j\)-th shell \(jr\le\|y-y_0\|<(j+1)r\), use \(e^{-j^2}\) and the mass of the \((j+1)r\) ball. The Gaussian makes the series finite. There is no regularity assumption about orbit dimension, stabilizer or curvature.

### 2. The four-variable integral

Define
\[
 F(H)=\sum_{i<j}c(H_iH_jH_i^{-1}H_j^{-1}),\qquad
 K(t)=\int_{G^4} e^{-tF(H)}\,dH.
\]
We claim
\[
 K(t)\le \left[e C(3D)(1+2\sqrt u)^{3D}\right]^3 K(ut)
 \quad(t>0,\ u\ge1).                                           \tag{2}
\]
To see this, allow arbitrary positive weights \(w_{ij}=w_{ji}\) on the six prices inside \(F\). Fix all variables except \(H_i\). All three terms involving \(i\) together are
\[
 \sum_{j\ne i} w_{ij}\rho(H_i H_j H_i^{-1},H_j)^2 .
\]
This holds for either ordering of the generators by invariance under inversion. It is squared distance to the original tuple on the simultaneous conjugacy orbit of \((\sqrt{w_{ij}}H_j)_{j\ne i}\) with the same norm convention. Varying \(H_i\) gives precisely its invariant probability. In particular the target is on this orbit even if the other three holonomies do not commute. Apply (1) conditionally. It permits multiplying just the three incident weights by \(u\), at the common cost in brackets in (2). Integrate over all other holonomies.

Start with all weights one and apply this comparison at \(i=1,2,3\) in turn. Edges within the first three indices finish at \(u^2\) and the other edges at \(u\). All prices are nonnegative, so the final integral is at most \(K(ut)\). This proves (2) without evaluating the neighborhood of the commuting variety. Prescribed center twists can place a target off its orbit and are excluded here.

### 3. Triangular coordinates on the full lattice

Let the four side lengths \(N_i\) be positive integers, \(V=\prod N_i\), and \(S\) the sum of the \(6V\) prices, one for each positive ordered plane \(i<j\) at each site. Put \(Z(t)=\int e^{-tS}\). Define
\[
 A=\max_{i<j}N_i N_j,\qquad B=\max_{i<j} V/(N_i N_j),\qquad Q=3V-3.
\]
Use integer coordinates \(0\le x_i<N_i\). A forward \(i\)-link wraps when \(x_i=N_i-1\).

Fix to the identity every nonwrapping \(i\)-link for which \(x_j=0\) for all \(j<i\). These form a rooted spanning tree. Every nonzero vertex has the unique parent obtained by subtracting one in its first nonzero coordinate. The sum of coordinates decreases to zero. Condition on the tree links and transport the fields from the root along this tree. Left and right invariance preserve independent Haar on every other link, and the action is unchanged. Retain one wrapping link in each direction at zero transverse coordinates. These are the four straight based holonomies \(H_i\). The remaining \(4V-(V-1)-4=Q\) links can be replaced by \(Q\) independent Haar plaquettes, conditionally on the handles, as follows.

1. Take the remaining nonwrapping links in increasing direction \(i\), then increasing \(\sum_{j<i}x_j\). For such a link choose a \(j<i\) with \(x_j>0\). Take the \(ij\) plaquette based at \(x-e_j\). Its other \(i\)-link is earlier or fixed. Its two \(j\)-links are nonwrapping and already known.
2. Take each direction's remaining wrapping links in increasing transverse coordinate sum. Choose \(j\ne i\) with \(x_j>0\) and again use the plaquette based at \(x-e_j\). Its other \(i\)-link is an earlier wrap or the retained handle. Both \(j\)-links are nonwrapping. They may coincide if \(N_i=1\). The unknown \(i\)-link occurs exactly once because \(x_j>0\) requires \(N_j\ge2\).

In both lists use the canonical increasing order of the two axes. Break ties deterministically, for example lexicographically. No selected plaquette can recur, since on its first use all its links have become known. Each successive map has the form \(U\mapsto gU^{\pm1}h\) with known factors. It is invertible and preserves Haar, proving the product-law assertion. For \(V=1\) the lists are empty.

### 4. Compare the pressures

One based rectangle with sides \(N_i,N_j\) has boundary product the commutator of \(H_i,H_j\), up to orientation. In the lifted rectangle, fill the faces one row at a time from one end. Attaching a new face replaces a contiguous boundary arc by its complement and multiplies the boundary word by a transported plaquette or its inverse. The first face starts the induction. Thus the distance of the boundary from identity is at most the sum of the \(N_iN_j\) plaquette distances. Periodic identification can repeat links but each base face in that plane is used once. By Cauchy–Schwarz each plane contributes
\[
 c([H_i,H_j])\le N_iN_j\sum_{p\text{ in the based }ij\text{ plane}} c(U_p).
\]
Different planes use different face labels, including at singleton lengths. Summing over the six planes gives \(F(H)\le A S\). With \(J(t)=\int_G e^{-tc(g)}\,dg\), splitting the weight equally between this estimate and the selected independent plaquettes yields
\[
 Z(\beta/2)\le J(\beta/4)^Q K(\beta/(4A)).                        \tag{3}
\]

For the reverse comparison use the original independent links after tree fixing. At fixed \(H\) put \(H_i\) on every wrapping link in direction \(i\), identity elsewhere. Only faces wrapping in both directions can cost anything. The ideal action is \(\sum_{i<j}[V/(N_i N_j)]c([H_i,H_j])\le B F(H)\). Confine each of the \(Q\) free links to the closed ball of radius \(\delta=1/(4\sqrt\beta)\) about its ideal value, of mass \(b_G(\delta)\) for the left-translation orbit \(G\). A plaquette moves by at most \(4\delta\), counting occurrences also when repeated. Its new price is at most twice its ideal price plus \(32\delta^2\). Hence
\[
 Z(\beta)\ge b_G(\delta)^Q e^{-12V} K(2\beta B).                  \tag{4}
\]
The tree, handles and perturbation centers are compatible, also for a singleton side.

Since \((\beta/4)^{-1/2}=8\delta\), (1) and the ball comparison give \(J(\beta/4)\le C(D)17^D b_G(\delta)\). For the two \(K\)'s use (2) at \(u=8AB\le8V^2\), so \(1+2\sqrt u\le7V\). In particular
\[
 \frac{Z(\beta/2)}{Z(\beta)}
 \le e^{12V}\big(C(D)17^D\big)^Q
       \big[e C(3D)(7V)^{3D}\big]^3
 \le e^{C_d V},                                                 \tag{5}
\]
where one permissible constant is
\[
 C_d=12+3\log(C(D)17^D)+3\log(e C(3D))+9D\log7.
\]
Here \(Q\le3V\) and \(\log(7V)/V\le\log7\) for \(V\ge1\). No logarithm of the coupling remains. This proves the claimed exponential moment for every \(\beta>0\).

### 5. Consequences and scope

Jensen gives \(\mathbb E_\beta S\le2 C_d V/\beta\). For a given orientation, the expectations of its \(V\) translates agree by permutation of the Haar links. Nonnegativity bounds each by \(2 C_d/\beta\). On a cube, permutation of axes gives the sharper \(C_d/(3\beta)\) for each face. Orientation reversal preserves the real normalized trace. In particular on a cube of side \(2m\), a proposed obstruction depending on \(m^4\) times a one-face expectation has a vanishing error when \(\beta/m^4\to\infty\). This is a very cold regime. An upper estimate of order \(m^4/\beta\) supplies no small parameter at logarithmic growth of \(\beta\).

The total exponential moment does not by itself give a uniform bound for the exponential moment of a single face. It also gives no decay with separation. For example Jensen and translation invariance were applied to the *linear* energy only.

### Prior evidence and reproducibility

The project already uses a triangular chart in `notes/YM-R83d-axial-fast-volume-bounds.md`, lines 14–22, and retains the four-holonomy integral in `notes/YM-R83d-uniform-plaquette-curvature.md`, lines 18–39. That second argument uses the \(SU(2)\) asymptotics of the reduced integral and gives additional conclusions outside the scope of this note. The replacement above is (1)–(2), combined with a shared small-ball mass in (3)–(4). To inspect the two earlier arguments from the plan folder, use

```sh
sed -n '14,22p' notes/YM-R83d-axial-fast-volume-bounds.md
sed -n '18,39p' notes/YM-R83d-uniform-plaquette-curvature.md
```

The proof here is algebraic and measure theoretic. It does not use an estimator, simulation, formal checker, asymptotic expansion or measured constant.

### Independent readings

Opus 5.5 (6c42f0326338fdb715f4947a4a0faeb455fe2418e486c3d6fa008f35eeb5ca09) and Kimi (cc2f1b7737f70f1e4e18e4f81ace14f56a4b7fee51bf11c8f9c3e14f71babe4b) reviewed the main estimate together with YM-R143. Both accepted the conditional orbit comparison, handle counting and pressure argument as paper mathematics. The continuity and compactness hypotheses and the face sum after squaring are explicit above. No transfer at a fixed temporal gauge field is used.

## Not done / not checked

No extension to nonneutral flux, proof of exponential clustering, physical starting inequality, or continuum result. An estimate uniform over the rank of the representation has not been attempted. The dependence on \(d\) is large.

## Resume here

Check whether a sharper conditional comparison is available on blocks with prescribed boundary data. The target tuple need not lie on the orbit after conditioning, so (1) does not suffice in that setting.
