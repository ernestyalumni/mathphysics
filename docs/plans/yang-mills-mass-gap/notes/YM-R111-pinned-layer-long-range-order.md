# YM-R111. Long-range order of the layer model in a pinning field with periodic boundary conditions: hypothesis (1.35) of Durhuus and Fröhlich fails for every rate at weak coupling

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 10, 2026. Packet: [tasks/YM-R111.md](../tasks/YM-R111.md). Status: a paper proof by standard tools (reflection positivity, the chessboard estimate, a Peierls argument). The first version (`87d6db8`) was reviewed on December 10 by a Codex session ([YM-R111r](YM-R111r-codex-review.md): accept with corrections, no fatal finding; it also writes out the form of the chessboard estimate that Lemma 2 takes from the literature) and by a Grok 4.7 session ([YM-R111r2](YM-R111r2-grok-review.md): correct, no fatal and no substantive finding); the corrections are applied here and listed at the end. It settles, at weak coupling and for periodic boundary conditions, the point that the review of [YM-R109](YM-R109-layer-reduction.md) left open (item 1 of "Corrections after the review" there). It concerns the three-dimensional lead of YM-R109, which is closed; nothing here bears on four dimensions or on the seed.

## Result

Notation of YM-R109, Section E2.2: for $G=SU(2)$ write $g=c+v^{(1)}i+v^{(2)}j+v^{(3)}k$ with $S=(c,v)\in S^3\subset\mathbb R^4$, so that $c=\frac12\operatorname{tr}g$. For a diagonal pair of external fields $(b,t)=(b,b)$ the layer model of Durhuus and Fröhlich (DF) at coupling $\beta$ has the weight $\prod_{\langle xy\rangle}\exp\big(\kappa\langle S_x,\operatorname{Ad}(b_{xy})S_y\rangle\big)$ with $\kappa=2\beta$, where $\operatorname{Ad}(b)$ is conjugation by $b$.

**Theorem 1.** Let $b$ be the field of Section 1: it has values in the quaternion group, period four in both directions, and is trivial except on four horizontal bonds of each period cell. Let $\langle\cdot\rangle_{N,\kappa}$ be the layer model in the pair $(b,b)$ on the torus $(\mathbb Z/8N)^2$. Then for every $\kappa\ge6.3\times10^5$, every $N\ge1$ and all sites $x,y$,
$$\big\langle c_xc_y\big\rangle_{N,\kappa}\ \ge\ \tfrac18 .$$

**Corollary 2.** For $G=SU(2)$, the fundamental representation and $\beta\ge3.15\times10^5$, there is no function $V$ with $V(j)\to\infty$ as $|j|\to\infty$ for which hypothesis (1.35) of DF holds uniformly in the external fields, when the layer model is taken with periodic boundary conditions on the tori $(\mathbb Z/8N)^2$ or as any limit of them: in the pair $(b,b)$, $\max_{m,n,k,l}\big|\langle[U(g_x)^{-1}]_{mn}U(g_y)_{kl}\rangle\big|\ge\frac18$ at every separation.

What this does and does not say:

- It refutes the uniform hypothesis for every rate, not only the domination by the field-free model with constant one, which YM-R109 had refuted on a finite graph. The threshold is far from optimal (Section 6): the pinning is visible in simulations at $\kappa=2$.
- It is a statement about one fixed periodic pair of fields. The averaged criteria of YM-R109, Section E4, in which the fields are distributed by the two-dimensional Yang–Mills measure, are not touched and remain open. (They are sufficient conditions for confinement; no converse is established.)
- It contradicts a sufficient hypothesis of a conditional theorem; it gives no conclusion about Wilson loops.
- Free boundary conditions and uniqueness of the infinite-volume state are not treated.

## Labels

| Statement | Label |
|---|---|
| Theorem 1 and Corollary 2 | **conjectured** by the rule of the program for paper proofs; the proof is complete on paper and uses three results from the literature as stated in Sections 2 and 5 |
| Reflection positivity of a Gibbs measure whose Hamiltonian has the form $A+\Theta A$ with $A$ a function of one closed half, as is the case for a nearest-neighbor interaction that is covariant under a reflection through sites (invariance of a Hamiltonian alone is not enough: an interaction joining the two open halves can destroy positivity); the chessboard estimate | **source-claims**: Friedli and Velenik [FV], Lemma 10.8, Example 10.9, Theorem 10.11 and the first paragraph of Section 10.4.1 (read for this note; the theorem is stated there for reflections through edges, and the text says that statement and proof adapt to reflections through sites). The adaptation is written out for the geometry used here in the review YM-R111r, Section "Lemma 2" |
| Connectedness of visible boundaries in a box | **source-claims**: Timár [T], Lemma 2 and the sentence after it (read in the arXiv version) |
| The properties (F1) to (F3) of the field, the lengths of the paths used in Lemma 3, the positivity of the transverse quadratic form, the arithmetic of the threshold | **reproduced** by `ledger/evidence/YM-R111/pinned_field.rs` (exact arithmetic in the quaternion group; output `pinned_field.txt`) |
| The numerical value $0.28$ for the least block energy with one spin at $c=\frac12$ (Section 6) | numerical estimate by coordinate descent, not rigorous, used for nothing; reproduced by the review ($0.2820535582$) |
| The two-point function at $\kappa=2,4,8,16$ on tori of side 8 and 16 (Section 6) | **reproduced** by the program of the review YM-R111r (`ledger/evidence/YM-R111r/`); finite-volume estimates with statistical errors, not part of the proof and **inconclusive** as to order in infinite volume |

## 1. The model and the field

Let $L=8N$, $N\ge1$, and $\Lambda=(\mathbb Z/L)^2$. A spin is $S_x=(c_x,v_x)\in S^3$, and $\sigma$ is the normalized surface measure of $S^3$ (Haar measure of $SU(2)$). For a unit quaternion $b$, $\operatorname{Ad}(b)S$ is the vector of $bgb^{-1}$: it fixes $c$ and rotates $v$. For $b$ in the quaternion group $Q_8=\{\pm1,\pm i,\pm j,\pm k\}$ the rotation is diagonal, $R(\pm1)=\mathbb 1$, $R(\pm i)=\operatorname{diag}(1,-1,-1)$, $R(\pm j)=\operatorname{diag}(-1,1,-1)$, $R(\pm k)=\operatorname{diag}(-1,-1,1)$, so $\operatorname{Ad}(b)$ is a symmetric involution and $\operatorname{Ad}(b^{-1})=\operatorname{Ad}(b)$.

A field assigns $b_{xy}\in Q_8$ to every oriented nearest-neighbor bond, with $b_{yx}=b_{xy}^{-1}$. The energy and the measure are
$$E(S)=\sum_{\langle xy\rangle}e_{xy}(S),\qquad e_{xy}=1-\langle S_x,\operatorname{Ad}(b_{xy})S_y\rangle=\tfrac12\big|S_x-\operatorname{Ad}(b_{xy})S_y\big|^2\in[0,2],\qquad d\mu_{N,\kappa}=Z^{-1}e^{-\kappa E}\prod_xd\sigma(S_x).$$
By $\operatorname{Re}\chi(g_x^{-1}b_{xy}g_yb_{xy}^{-1})=2\langle S_x,\operatorname{Ad}(b_{xy})S_y\rangle$ this is the layer model of DF (their (1.19)) in the pair $(b,b)$ at $\beta=\kappa/2$.

**The field.** All bonds carry $1$ except, for all integers $m,n$ (modulo $L$),
$$b_{(4m,4n),(4m+1,4n)}=i,\qquad b_{(4m+3,4n),(4m+4,4n)}=i^{-1},\qquad b_{(4m+1,4n+2),(4m+2,4n+2)}=j,\qquad b_{(4m+2,4n+2),(4m+3,4n+2)}=j^{-1}.$$
It is the extension, by the reflections in the lines $x_1\in2\mathbb Z$ and $x_2\in2\mathbb Z$, of the field on $\{0,1,2\}^2$ that is trivial except for $b_{(0,0),(1,0)}=i$ and $b_{(1,2),(2,2)}=j$. Its properties, checked by the program of the last section:

- **(F1)** It has period four in both directions.
- **(F2)** It is invariant under the reflection of either coordinate in any even point: $b_{\theta x,\theta y}=b_{xy}$ for $\theta:x_k\mapsto2a-x_k$, $a\in2\mathbb Z$.
- **(F3)** The four plaquettes around each site $(4m,4n)$ have holonomy $\pm i$, the four plaquettes around each site $(4m+2,4n+2)$ have holonomy $\pm j$, and the other eight plaquettes of a period cell are flat. All vertical bonds and all horizontal bonds in the rows $x_2\equiv1,3$ (mod 4) are trivial.

Since $i$ and $j$ do not commute, the only configurations of zero energy are $S\equiv e_0$ and $S\equiv-e_0$, where $e_0=(1,0)$: the field pins the spin to the center. (The trivial bonds connect the lattice, so a configuration of zero energy is a constant $g$, and the two kinds of nontrivial bonds require $g$ to commute with $i$ and with $j$.) Lemma 3 is the quantitative form. The map $S\mapsto-S$ preserves $E$ and the measure and exchanges the two ground states. Because the rotations $R(b)$ are diagonal, the global change of sign of any single component of $S$ is also a symmetry; the changes of sign of components of $v$ fix both ground states.

## 2. Reflection positivity and the chessboard estimate

**Lemma 1.** For $k\in\{1,2\}$ and $a\in2\mathbb Z$ let $\Theta$ be the reflection of the torus through the lines $x_k=a$ and $x_k=a+L/2$. Then $\mu_{N,\kappa}$ is reflection positive with respect to $\Theta$: for real bounded measurable $f,g$ depending only on the spins in the closed half $\{a\le x_k\le a+L/2\}$, $\langle f\,\Theta g\rangle=\langle g\,\Theta f\rangle$ and $\langle f\,\Theta f\rangle\ge0$, where $(\Theta f)(S)=f(S\circ\Theta)$.

*Proof.* By (F2), $e_{\Theta x,\Theta y}(S\circ\Theta)=e_{xy}(S)$ for every bond. Let $P$ be the set of sites on the two lines; $\Theta$ fixes them. Put $A=-\kappa\big(\frac12\sum_{\langle xy\rangle\subset P}e_{xy}+\sum'e_{xy}\big)$, the second sum over the bonds of the closed half that are not contained in $P$. Then $-\kappa E=A+\Theta A$, and $A$ depends only on the spins of the closed half. Given the spins on $P$, the spins of the two open halves are independent under the product measure, so
$$\int f\,\Theta f\,e^{A+\Theta A}\prod_xd\sigma(S_x)=\int\Big|\int f\,e^{A}\prod_{x\notin P,\ x\text{ in the half}}d\sigma(S_x)\Big|^2\prod_{x\in P}d\sigma(S_x)\ \ge0,$$
and the symmetry is the invariance of the measure under $\Theta$. This is [FV], Lemma 10.8 with Example 10.9; the argument of that example uses the invariance of the pair interaction under $\Theta$ and nothing else. $\square$

No condition on the signs of the couplings enters: for reflections through sites no bond crosses the reflection lines. For reflections through bond midpoints the bonds that cross must be ferromagnetic in every component, which forces their field into the center (Section 7).

**Blocks.** For $t\in\mathbb T=(\mathbb Z/2N)^2$ let $B_t=4t+\{0,\dots,4\}^2$, a block of 25 sites; neighboring blocks share the five sites of a side, and the blocks at $t$ and $t+(1,1)$ share a corner. For a function $f$ of 25 spins indexed by $\{0,\dots,4\}^2$ let $f^{[t]}$ be $f$ read on $B_t$ after unfolding: the site $z$ of $\{0,\dots,4\}^2$ corresponds to the site of $B_t$ with coordinates $4t_k+z_k$ if $t_k$ is even and $4t_k+4-z_k$ if $t_k$ is odd.

**Lemma 2 (chessboard estimate).** For every family $(f_t)_{t\in\mathbb T}$ of real bounded measurable functions of 25 spins,
$$\Big|\Big\langle\prod_{t\in\mathbb T}f_t^{[t]}\Big\rangle\Big|\ \le\ \prod_{t\in\mathbb T}\Big\langle\prod_{s\in\mathbb T}f_t^{[s]}\Big\rangle^{1/|\mathbb T|}.$$

*Source.* [FV], Theorem 10.11 with $B=4$, in the form for reflections through sites (first paragraph of their Section 10.4.1: "both the statement and the proof can be adapted straightforwardly to the case of reflections through vertices"). Its hypotheses: the measure is invariant under translations by $B$ along the axes, which is (F1); it is reflection positive with respect to all reflections between neighboring blocks, which is Lemma 1 for $a\in4\mathbb Z$; and $2B$ divides $L$. The adaptation consists in letting the blocks share their faces and taking the functions of a half-torus to depend on the spins of the closed half, as in Lemma 1; the two properties of the one-dimensional functional on which the proof rests ([FV], Lemma 10.12) follow from periodicity and from the Cauchy–Schwarz inequality for $\langle f\,\Theta g\rangle$ exactly as there. The review YM-R111r writes the adaptation out for this geometry (the unfolding map and its independence of the path, the two properties, the maximization argument with a regularization for vanishing denominators, and the induction on the dimension by closed strips) and finds that shared boundary spins cause no difficulty and that only the evenness of $L/4$ is needed. $\square$

The estimate is used below only for functions that are invariant under permutations of the 25 sites, for which $f^{[t]}$ is $f$ of the spins of $B_t$ in any order.

## 3. The energy of a block

Let $E_t(S)=\sum w_{xy}e_{xy}(S)$ over the 40 bonds of $B_t$, with weight $\frac12$ for the 16 bonds on the boundary of the block and $1$ for the others. A bond on a line $x_k\in4\mathbb Z$ lies on the boundary of exactly two blocks and every other bond lies in one, so $\sum_tE_t=E$. By (F1) all blocks carry the same field.

**Lemma 3.** Let $0<\eta\le\frac12$. If $E_0(S)<\eta/718$, then either $c_z>1-\eta$ for all 25 sites $z$ of $B_0$, or $c_z<-(1-\eta)$ for all of them.

*Proof.* Let $\varepsilon=E_0(S)$. Every weight is at least $\frac12$, so $e_{xy}\le2\varepsilon$, that is $|S_x-\operatorname{Ad}(b_{xy})S_y|\le2\sqrt\varepsilon$, for every bond of the block; on a trivial bond $|S_x-S_y|\le2\sqrt\varepsilon$.

(i) Let $p=(0,0)$, $q=(1,0)$, so $b_{pq}=i$. The path $p,(0,1),(1,1),q$ consists of three trivial bonds, so $|S_p-S_q|\le6\sqrt\varepsilon$ and $|S_p-\operatorname{Ad}(i)S_p|\le|S_p-\operatorname{Ad}(i)S_q|+|S_q-S_p|\le8\sqrt\varepsilon$. Since $S-\operatorname{Ad}(i)S=(0;0,2v^{(2)},2v^{(3)})$, this is $(v_p^{(2)})^2+(v_p^{(3)})^2\le16\varepsilon$.

(ii) Let $p'=(1,2)$, $q'=(2,2)$, so $b_{p'q'}=j$. The path $p',(1,1),(2,1),q'$ consists of three trivial bonds, and in the same way $(v_{p'}^{(1)})^2+(v_{p'}^{(3)})^2\le16\varepsilon$.

(iii) The path $p,(0,1),(1,1),p'$ consists of three trivial bonds, so $|v_p^{(1)}|\le|v_{p'}^{(1)}|+6\sqrt\varepsilon\le10\sqrt\varepsilon$, and with (i), $|v_p|^2\le116\,\varepsilon$.

(iv) Every site $z$ of the block is joined to $p$ by at most eight trivial bonds (move along the column to the row $x_2=1$, along that row, and along the column of $z$). So $|S_z-S_p|\le16\sqrt\varepsilon$, $|v_z|\le(\sqrt{116}+16)\sqrt\varepsilon$, $|v_z|^2\le718\,\varepsilon<\eta$, and $|c_z|=\sqrt{1-|v_z|^2}\ge1-|v_z|^2>1-\eta$.

(v) For a trivial bond $|c_x-c_y|\le2\sqrt\varepsilon<1\le2(1-\eta)$, so $c_x$ and $c_y$ have the same sign; the trivial bonds connect the block. $\square$

Fix $\eta=\frac12$ from now on, and put $\delta=\frac1{1436}$. Call the block $B_t$ **plus** if $c_z>\frac12$ for all its sites, **minus** if $c_z<-\frac12$ for all its sites, and **bad** otherwise. By Lemma 3 and (F1), a bad block has $E_t\ge\delta$. Two blocks that share a site cannot be one plus and one minus.

## 4. Bad blocks are rare

**Lemma 4.** For $\kappa\ge1$, $Z\ge\big(a^{16}\kappa^{-24}e^{-64}\big)^{|\mathbb T|}$ with $a=8/(3\pi^3)$.

*Proof.* Let $\epsilon=\kappa^{-1/2}\le1$ and $C=\{S:|S-e_0|\le\epsilon\}$. In terms of the angle $\psi$ between $S$ and $e_0$ the measure $\sigma$ has the density $\frac2\pi\sin^2\psi$ on $[0,\pi]$, and $|S-e_0|=2\sin(\psi/2)\le\psi$; with $\sin\psi\ge2\psi/\pi$ on $[0,\frac\pi2]$, $\sigma(C)\ge\frac2\pi\int_0^\epsilon(2\psi/\pi)^2d\psi=a\epsilon^3$. If all spins are in $C$, then $|S_x-\operatorname{Ad}(b_{xy})S_y|\le|S_x-e_0|+|e_0-S_y|\le2\epsilon$ for every bond, because $\operatorname{Ad}(b)$ is an isometry fixing $e_0$; so $e_{xy}\le2\epsilon^2$ and $\kappa E\le2\kappa\epsilon^2\cdot2L^2=4L^2$. Hence $Z\ge(a\epsilon^3)^{L^2}e^{-4L^2}$, and $L^2=16|\mathbb T|$. $\square$

**Lemma 5.** Let $w=a^{-16}e^{64}\kappa^{24}e^{-\kappa\delta}$ and $\kappa\ge1$. For every set $\gamma\subset\mathbb T$, $\ \mu_{N,\kappa}\big(B_t\text{ is bad for all }t\in\gamma\big)\le w^{|\gamma|}$.

*Proof.* Let $f$ be the indicator of the bad configurations of 25 spins; it is invariant under permutations of the sites, and $f^{[t]}$ is the indicator that $B_t$ is bad. By Lemma 2 with $f_t=f$ for $t\in\gamma$ and $f_t=1$ otherwise, the probability is at most $\langle\prod_sf^{[s]}\rangle^{|\gamma|/|\mathbb T|}$. When all blocks are bad, $E=\sum_sE_s\ge\delta|\mathbb T|$, so $\langle\prod_sf^{[s]}\rangle\le Z^{-1}e^{-\kappa\delta|\mathbb T|}\le w^{|\mathbb T|}$ by Lemma 4. $\square$

## 5. Contours

Let $Q=\{0,\dots,2N-1\}^2$ be the set $\mathbb T$ of blocks with the nearest-neighbor edges of the square grid (the torus cut open). Two blocks adjacent in $Q$ share a side. Two points of $Q$ are $*$-adjacent if they differ by at most one in each coordinate, and $|\cdot|_\infty$ is the maximum norm on $Q$.

**Lemma 6.** Let $u,v\in Q$. On the event that $B_u$ and $B_v$ are one plus and one minus, there is a $*$-connected set $\gamma\subset Q$ of bad blocks that contains a point within distance $|\gamma|$ of $u$ or of $v$ in the maximum norm. Consequently, if $64w\le\frac12$, the probability of that event is at most $132\,w$.

*Proof.* Let $s$ be the sign of $B_u$ and $C\subset Q$ the connected component of $u$, for the edges of $Q$, in the set of blocks of sign $s$. Then $v\notin C$. Let $\gamma$ be the set of points of $Q$ that are adjacent to $C$, not in $C$, and joined to $v$ by a path in $Q$ that does not meet $C$.

- A point of $\gamma$ is a bad block: it is not of sign $s$, since it would then belong to $C$, and not of sign $-s$, since it shares a side with a block of sign $s$. In particular $v\notin\gamma$.
- $\gamma$ is $*$-connected. This is [T], Lemma 2 with the sentence after it: in a graph whose cycle space is generated by cycles that are complete in a larger graph, the set of points adjacent to a connected set $C$ and visible from a point outside $C$ is connected in the larger graph. The cycle space of the grid $Q$ is generated by its unit squares, whose corners are pairwise $*$-adjacent.
- $\gamma$ separates $u$ from $v$ in $Q$: on a path from $v$ to $u$, the point before the first point in $C$ belongs to $\gamma$.
- Let $n=|\gamma|$. Then $\gamma$ lies in a window $W$ of $n\times n$ points. If $n\ge2N$, every point of $Q$ is within distance $n$ of every other. If $n<2N$, the window meets $Q$ in a rectangle that does not span $Q$ in either direction, so $Q\setminus W$ is connected (a point outside $W$ lies in a row or in a column that does not meet $W$, and such rows and columns exist and all cross). As $\gamma\subset W$ separates $u$ from $v$, one of them lies in $W$, within distance $n-1$ of every point of $\gamma$.

The number of $*$-connected sets of $n$ points containing a given point is at most $64^{n-1}$ (a walk around a spanning tree has $2(n-1)$ steps with at most eight choices each). The number of points within distance $n$ of $u$ or of $v$ is at most $2(2n+1)^2$. By Lemma 5 the probability is at most
$$\sum_{n\ge1}2(2n+1)^2\,64^{\,n-1}w^n=\frac1{32}\sum_{n\ge1}(2n+1)^2(64w)^n\le\frac{64w}{32}\sum_{n\ge1}(2n+1)^22^{-(n-1)}=132\,w,$$
using $\sum_{n\ge1}(2n+1)^22^{-n}=33$. $\square$

## 6. Proof of Theorem 1, and the size of the threshold

Let $x,y$ be sites, in blocks $B_u$ and $B_v$. On the event $G$ that both blocks are plus or both are minus, $c_xc_y>\frac14$; otherwise $c_xc_y\ge-1$. The complement of $G$ is contained in the union of the events that $B_u$ is bad, that $B_v$ is bad, and that the two blocks have opposite signs, so by Lemmas 5 and 6 its probability is at most $134\,w$ when $64w\le\frac12$. Hence
$$\langle c_xc_y\rangle\ \ge\ \tfrac14\,\mu(G)-\big(1-\mu(G)\big)\ \ge\ \tfrac14-\tfrac54\cdot134\,w\ \ge\ \tfrac18\qquad\text{if }w\le\tfrac1{2144}.$$
With $\delta=\frac1{1436}$, $\log w=16\log(1/a)+64+24\log\kappa-\kappa/1436$, where $16\log(1/a)=39.25$. This is decreasing for $\kappa>24\cdot1436$, and at $\kappa=6.3\times10^5$ it equals $-14.98<\log\frac1{2144}=-7.67$. $\square$

**On the threshold.** The number $6.3\times10^5$ is the product of three crude steps and says nothing about where order sets in. The bound $\delta\ge\frac1{1436}$ of Lemma 3 is far from the truth: a search by coordinate descent finds $0.28$ for the least energy of a block in which one spin has $c=\frac12$ (the program below; not rigorous). The lower bound for $Z$ by a product of small caps costs the factor $a^{-16}e^{64}\kappa^{24}$ per block, where a Gaussian evaluation would give a power of $\kappa$ with a much smaller constant. And blocks of 25 sites are larger than the mechanism needs. With $\delta=0.28$ in place of $\frac1{1436}$ the same proof would give a threshold of the order of $10^3$.

**At accessible couplings.** The review YM-R111r simulated the model in this field and without field on tori of side 8 and 16 (heat bath, over-relaxation and a cluster update of the sign of $c$; 20 chains for each entry). The correlation $\langle c_xc_y\rangle$ at the largest separation is, on the torus of side 16, $0.3140(5)$, $0.6873(1)$, $0.8455(1)$, $0.9232(1)$ at $\kappa=2,4,8,16$ in the pinning field, against $0.0416(3)$, $0.1487(2)$, $0.1992(1)$, $0.2245(1)$ without field; at $\kappa=2$ the value without field halves from side 8 to side 16 while the pinned value does not decrease. This shows the mechanism at couplings five orders of magnitude below the threshold of the theorem; two sizes do not establish order, and the simulation is not part of the proof. The earlier measurement of YM-R109v, on a $16\times16$ lattice in a different diagonal field (independent Haar-distributed links, one sample) at $\kappa=2,4,6$, that is $\beta=1,2,3$ in the normalization of DF, showed the same qualitative picture.

## 7. Consequence for the hypothesis of Durhuus and Fröhlich, and remarks

*Proof of Corollary 2.* For $SU(2)$ in the fundamental representation $\frac12\operatorname{tr}U(g)^{-1}=\frac12\operatorname{tr}U(g)=c$, so
$$\langle c_xc_y\rangle=\tfrac14\sum_{m,k}\big\langle U(g_x)^{-1}_{mm}\,U(g_y)_{kk}\big\rangle^\sigma(b,b).$$
The left side is real, and the right side is an average of four of the sixteen entries that (1.35) bounds in absolute value. If (1.35) held with a function $V$ for the pair $(b,b)$, the right side would be at most $e^{-V(y-x)}$ in absolute value. By Theorem 1 it is at least $\frac18$ on every torus $(\mathbb Z/8N)^2$ and for all $x,y$, hence also in every limit of these measures as $N\to\infty$ (limit points exist by compactness, and $c_xc_y$ is a bounded continuous local function). So $V\le\log8$ everywhere. The hypothesis is uniform in the pair of fields, so one fixed periodic pair suffices; the periodic weights are positive, as the boundary conditions of DF's theorem require. $\square$

**Remarks.**

1. *What was known.* DF say that the expectation behind (1.35) is "in general false" for non-abelian groups (p. 114) and show the mechanism in a Gaussian limit; their proof of Theorem 2.2 uses a diagonal field with non-commuting holonomies on a ladder, which pins the spin to the center as the coupling tends to infinity. YM-R109 exhibited the failure of the comparison with the field-free model on two plaquettes, and its review pointed out that failure for every rate in the interacting model was not proved. Theorem 1 proves it at large coupling. The mechanism is the one named there: a pinning field removes the continuous symmetry and leaves two ground states, exchanged by $S\mapsto-S$, and a discrete symmetry breaks in two dimensions at low temperature.
2. *Why reflections through sites.* A Grok 4.7 session was asked on December 9 for a proof of long-range order in a pinned field ([YM-R111g](YM-R111g-grok-pinned-layer.md), its report, committed unchanged). It took a field of period two with holonomies $i$ and $j$ on the two colors of a checkerboard, proved a sharp gap $2-\sqrt2$ for the transverse quadratic form and the alignment of neighbors at large coupling, and stopped at the contour estimate: with reflections through bond midpoints, the bonds that cross a reflection line must have $R(b)=\mathbb 1$, and it found by exhaustive search that fields symmetric under such reflections between blocks of $2\times2$ sites have commuting holonomies. Its conclusion was that curvature and chessboard estimates in two directions do not go together for this class. Reflections through sites remove the condition on the crossing bonds, and a period of four leaves room for two non-commuting holonomies in a field that is symmetric under them. Two hosted models that were asked the same question did not complete a proof either (their answers are not part of the record).
3. *Period two does not suffice here.* Let a field of period two, with values in any group, be invariant under the reflections of both coordinates in the even points. Then $b_{(1,y),(2,y)}=b_{(0,y),(1,y)}^{-1}$ and $b_{(x,1),(x,2)}=b_{(x,0),(x,1)}^{-1}$, the transports over one period are trivial, and the holonomies of the four plaquettes of a period cell, transported to one site, are one element $U$ and its inverse. The holonomy group is cyclic, every $g$ that commutes with $U$ extends to a configuration of zero energy, and $c$ is not pinned.
4. *The infinite-volume state.* Any limit of the periodic states has $\langle c_xc_y\rangle\ge\frac18$ for all $x,y$ and $\langle c_x\rangle=0$ by the symmetry $S\mapsto-S$, so it does not cluster; it is presumably the equal mixture of two pure states with $\langle c_x\rangle=\pm m$. This was not proved.

## Evidence

`ledger/evidence/YM-R111/pinned_field.rs` (one file, `rustc -O`, no dependencies), output `pinned_field.txt`, last line `ALL CHECKS PASSED`:

1. the field has period four and is invariant under all reflections of (F2), on tori of side 4, 8, 16 and 24 (exact comparison of quaternion units);
2. the table of plaquette holonomies of (F3); the block $\{0,\dots,4\}^2$ has 40 bonds, six of them nontrivial (two of the four of a period cell appear on both the bottom and the top row); its trivial bonds connect the 25 sites, no site is farther than eight trivial bonds from $(0,0)$, and the three paths of Lemma 3 have length three;
3. the quadratic form of $E_0$ at $S\equiv e_0$ in the transverse directions is positive definite: smallest eigenvalues $0.0606$, $0.0816$, $0.1857$ for the three imaginary units;
4. the arithmetic of Section 6: $a=0.086004$, $\log w=-14.98$ at $\kappa=6.3\times10^5$, and the constants $116$ and $718$ of Lemma 3;
5. the numerical estimate $0.282$ for the least block energy with one spin at $c=\frac12$ (coordinate descent from 40 starting points for each of the 25 sites; the least value is at a corner of the block).

## References

- [DF] B. Durhuus and J. Fröhlich, *A connection between ν-dimensional Yang–Mills theory and (ν−1)-dimensional, non-linear σ-models*, Comm. Math. Phys. 75 (1980) 103–151; cited through the digest in YM-R109, Section E1.
- [FV] S. Friedli and Y. Velenik, *Statistical Mechanics of Lattice Systems: a Concrete Mathematical Introduction*, Cambridge University Press 2017, Chapter 10 (revised version of August 22, 2017, read from the authors' page): Definition 10.5, Lemmas 10.6 to 10.8, Example 10.9, Section 10.4.1, Theorem 10.11.
- [T] Á. Timár, *Boundary-connectivity via graph theory*, Proc. Amer. Math. Soc. 141 (2013) 475–480, arXiv:0711.1713 (read in version 2 on arXiv; the numbering of Lemma 2 is that of the arXiv text).

## Not done, not checked

- Two reviews (YM-R111r, Codex; YM-R111r2, Grok). No human expert has read the note, and nothing in it is kernel-checked.
- The chessboard estimate for reflections through sites is taken from [FV] on the strength of the sentence quoted in Section 2, with the adaptation written out in the review and not in this note. The original article of Fröhlich, Israel, Lieb and Simon was not opened.
- [T] was read in the arXiv version through an automatic rendering in which some cross-references are not resolved; the statement used is the one about boxes that follows its Lemma 2.
- The threshold is not optimized. The numerical minimum $0.28$ of the block energy has no certificate of global optimality (the review reproduces the value and gives a reduction of the minimum over bad blocks to this constrained problem).
- Free and other boundary conditions; the structure of the infinite-volume states; groups other than $SU(2)$; representations other than the fundamental one.
- The averaged criteria of YM-R109, Section E4.

## Corrections after the review

Review: [YM-R111r](YM-R111r-codex-review.md), a Codex session, by rederivation, with its own programs (branch `ym/YM-R111r-codex-review`). Verdict: accept with corrections; no fatal finding; Theorem 1 and Corollary 2 stand with their quantifiers and constants. It recomputed the field and its holonomies independently, rederived Lemma 1, wrote out the chessboard estimate for reflections through sites, redid Lemmas 3 to 6 (with an enumeration of all visible boundaries in the grids of $2\times2$ and $4\times4$ blocks: 12 and 29,318 cases, all $*$-connected, separating and anchored as Lemma 6 says), reproduced the output of the program byte for byte, found no violation of Lemma 3 among 60,000 trial configurations (22,876 of them below the energy threshold of the lemma), and made the simulation quoted in Section 6. The changes it asked for, all applied above:

1. The first version called the averaged hypotheses of YM-R109 "equivalent to confinement". They are sufficient conditions; no converse is established, and the identification of a rate needs a further condition stated in YM-R109.
2. Reflection positivity does not follow from the invariance of a Hamiltonian under a reflection alone; it follows from the decomposition $A+\Theta A$, which holds here because the interaction is between nearest neighbors and no bond joins the two open halves. The label and Lemma 1 now say so. (An example from the review: two Ising spins at mirror sites with the invariant coupling $Js_xs_{\theta x}$, $J>0$, give $\langle s_x\,\Theta s_x\rangle=-\tanh J$.)
3. The couplings of YM-R109v are $\kappa=2,4,6$, that is $\beta=1,2,3$ in the normalization of DF, and its field is a different one.
4. Smaller points: the title names the boundary conditions; the corollary speaks of the absolute values of the matrix elements; Lemmas 1 and 2 are for real functions; the model has more symmetries than $S\mapsto-S$, which is the one that exchanges the two ground states.

Second review: [YM-R111r2](YM-R111r2-grok-review.md), a Grok 4.7 session (branch `ym/YM-R111r2-grok-review`), with a program of its own built from the definition of the field. Verdict: the argument is correct; no fatal and no substantive finding. It rederived Lemma 1, wrote out the chessboard estimate for reflections through sites independently of the first review and tested the inequality by exact computation on small systems with blocks that share their boundaries (largest ratio of the two sides $0.72$), searched for violations of Lemma 3 (none; least energy found for a bad block $0.282$, and $1.085$ for a block with both signs), and redid Lemma 6 and the arithmetic. Its three minor remarks:

1. The condition $w\le\frac1{2144}$ of Section 6 is stricter than the displayed inequalities need ($\frac1{1340}$ suffices), and $\kappa\ge6.2\times10^5$ already meets it. The theorem is left as stated; its threshold is not sharp in any case.
2. The pinning is the statement that the fixed spaces of $\operatorname{Ad}(i)$ and $\operatorname{Ad}(j)$ meet in the line of $e_0$; the sentence about non-commuting holonomies in Section 1 is its consequence, not what Lemma 3 uses. (Section 1 now gives the argument.)
3. The boundary conditions in the title (applied after the first review).

It also revises the scope of the earlier report YM-R111g of its family: the obstruction found there belongs to reflections through bonds, where the bonds that cross a reflection line must be ferromagnetic in every component; reflections through sites have no such bonds and are compatible with curvature for this field.

## Questions put to the reviewer

1. Is Lemma 1 correct as stated for this field, and does [FV], Theorem 10.11 apply in the form used in Lemma 2 (blocks of side four sharing their boundaries, period four, torus side a multiple of eight)? If the adaptation to reflections through sites needs more than the sentence of [FV], say what. *Yes for real functions. The adaptation goes through for every $N\ge1$, including $N=1$ where two blocks share two opposite faces; the review writes it out.*
2. Lemma 3: the paths, the constants $116$ and $718$, and the step from $|v_z|^2<\eta$ to the alternative. *Confirmed; the exact constant is $(\sqrt{116}+16)^2=716.65$.*
3. Lemma 6: the use of [T], the window argument, the counting, and the sum. *Confirmed, with the remark that the argument is deterministic on a labeling drawn from the torus measure and that a separator in the box suffices for the inclusion of events.*
4. The reduction of (1.35) to $\langle c_xc_y\rangle$ in Corollary 2, and the identification of the weight with DF (1.19) for the pair $(b,b)$. *Confirmed, with $\kappa=2\beta$; the contradiction is to a sufficient hypothesis of a conditional theorem under periodic boundary conditions.*
