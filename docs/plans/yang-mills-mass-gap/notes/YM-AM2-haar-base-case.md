# YM-AM2. The base case $\beta=0$ for the projected average (Lemma T): structure, the leak, and what remains

Claude Opus 5.5, tracker name `claude-fable52-am2` (the same session as the packets W1 to AM1; its model changed from Fable 5.2 to Opus 5.5 on December 19). Assigned by the acting PI. Paper only; no computation. It follows YM-AM1 (branch `ym/YM-AM1-fable-averaging-maps`, tip on the tracker), whose Lemma T it addresses. Sources: Hexagon 2610.00341v7 (`main.tex:line`, printed numbers), read at the cited lines.

## Result

**Lemma T is not proved. No obstruction was found, and the Jacobian is not one.** What was obtained, for Haar measure $\lambda$ on the fine links and the projected average $c=\widehat V$:

1. **Structure (Theorem 1).** In the block tree gauge the fine field factorizes over coarse lines: every active link belongs to exactly one coarse line (one direction $\mu$, one transverse coarse position), and $\widehat V_{(y,\mu)}$ depends only on the $\mu$-links of its line. Under $\lambda$ the coarse links are i.i.d. Haar on every set that contains no whole periodic line; in direction 3 they are i.i.d. Haar outright. The only deviation of $\mu^c$ from the product law is in the holonomy of each periodic coarse line, and its density relative to Haar is at least $1-(1-\delta)^L$ with $\delta=\frac{512}{3375}$.
2. **The leak (Theorem 2).** For a fine cube that is a union of blocks, the fine exterior carries information about the touched coarse links only through the *entry* link of each coarse line that crosses the cube, and through the *product* of the remaining touched links of that line. The second channel has maximal correlation at most $2(1-\delta)^{m/2}$, $m$ the number of blocks of the cube along the line. Unlike the straight path, where the exterior carries no information at all at $\beta=0$, the per-cube constant $\rho$ of (X) is close to one for $\widehat V$.
3. **Averaged (X) at $\beta=0$ (Corollary 3).** For cubes of $m$ blocks per side, $N=2m$ fine sites,
   $$\bar\rho^{\,2}\le(1+\epsilon)\,\frac8{N+8}+\Bigl(1+\frac1\epsilon\Bigr)\,4(1-\delta)^{m}\qquad(\epsilon>0),$$
   given the product law of item 1 (an error of order $(1-\delta)^L$ on a torus of coarse side $L$). The constant is $8/N$ up to an exponentially small term; the Jacobian enters only through $\delta$.
4. **Half of the split inequality.** (A) holds with $C_A=1$, from the block Poincaré inequality of Haar measure (the source's Theorem 100 (iii)); no fiber Poincaré inequality is used.
5. **The other half, and the answer to question (b).** In the proof of the source's Theorem 114, (F) is used once, to bound $\lVert f-\mathbb E[f\mid c]\rVert^2$ by $C_F\Phi(f)$ (`main.tex:9007–9008`). Replacing that bound by the block Poincaré inequality of the fine law gives (B) from ($\bar{\mathrm X}$) and (D) alone (Proposition 4). At $\beta=0$ that is legitimate; in a tower it is circular, because the block Poincaré inequality of the fine law is the conclusion. Moreover (A) and (B) separately do not give a tower: Theorem 101 needs the joint split inequality with $C_B$ close to $(n'/(bn))^4$ and $C_A$ bounded, and the joint form needs the fiber term, that is (F). **So the base case is no evidence that (F) can be bypassed; it shows where (F) enters.**
6. **What remains for Lemma T:** (D) at $\beta=0$, an almost-orthogonality of the exterior information of different cubes; and, for the joint form, (F) at $\beta=0$, a cube-resampling Poincaré inequality in the fibers of $\widehat V$, uniform in the coarse field. By Theorem 1 both concern one-dimensional chains along the coarse lines.

**On the Codex review of YM-L1.** Its counterexample concerns the descent of (S), (X) and ($\bar{\mathrm X}$) from the composite map to a lower level. This note works at one level and uses no descent. AM1's Lemma A uses only that conditioning on less leaves more variance, and Lemma B uses no nesting at all, so neither depends on the faulty row.

## Labels

- **source-claims**: the statements of the source cited, read at the cited lines.
- **conjectured**: Theorems 1 and 2, Corollary 3 and Proposition 4 (mine, on paper, no second reader). Theorem 1 is elementary; Theorem 2 has a delicate point in the tree gauge at the cube boundary (E2).
- **open**: (D) and (F) at $\beta=0$ for $\widehat V$; hence Lemma T itself.
- **corrections to YM-AM1** (to be applied on its branch under packet R-COR): its E3 says that each inside link is shared by eight pairs and that the block variables need not be independent. An inside $\mu$-link is shared by exactly two pairs, the two pairs of its coarse line at its block; and by Theorem 1 the block variables are i.i.d. Haar on every set without a whole periodic line.

## Evidence

### E1. Structure at $\beta=0$

Notation of the source: blocks $B(y)=2y+\{0,1\}^4$; a link $(x,\mu)$ with offset $o=x\bmod2$ is a tree link if $o_\mu=0$ and $o_\nu=0$ for all $\nu>\mu$ (`main.tex:25091–25097`); each block has 15 tree links and 49 active links, 17 inside it and 32 crossing to the next blocks (`:25107–25108`). For the pair $k=(y,\mu)$ in the tree gauge, $P_{x_a}=u_a\ell_a$ and $P_{x'_a}=\ell_aw_a$ for the transverse offsets $a\ne0$, the two paths of offset zero equal the path link $g=\ell_0$, and $A_k=\frac1{16}\sum_{a\ne0}\bigl(\Pi_{\mathfrak g}(g^{-1}u_a\ell_a)+\Pi_{\mathfrak g}(g^{-1}\ell_aw_a)\bigr)$ (`:32948–32956`). Here $\ell_a$ are the eight crossing $\mu$-links of the pair, $u_a$ the inside $\mu$-links of $B(y)$ and $w_a$ those of $B(y+e_\mu)$.

**Theorem 1.** Let $\lambda$ be Haar measure on the links of $\Lambda_{2L}$ and use the block tree gauge, in which the active links are i.i.d. Haar.

- (i) An inside $\mu$-link of $B(y)$ at offset $a$ is a tree link if and only if $a_\nu=0$ for all $\nu>\mu$. Hence the active inside $\mu$-links of a block number $7,6,4,0$ for $\mu=0,1,2,3$.
- (ii) $\widehat V_{(y,\mu)}$ is a function of the $\mu$-links of its coarse line only: the eight crossing links of the pair and the inside $\mu$-links of $B(y)$ and $B(y+e_\mu)$. Each crossing link belongs to one pair; each active inside $\mu$-link of $B(y)$ to the two pairs $(y-e_\mu,\mu)$ and $(y,\mu)$. So $\lambda$ is a product over coarse lines, and so are $\mu^c$ and the conditional laws given $c$.
- (iii) *Line-wise gauge symmetry.* For a coarse line in direction $\mu$ and a block $B$ on it, conjugating the inside $\mu$-links of $B$ by $h$, right-multiplying the crossing $\mu$-links that enter $B$ by $h^{-1}$ and left-multiplying those that leave it by $h$ preserves $\lambda$ and maps the two coarse links at $B$ to $c_{\rm in}h^{-1}$ and $hc_{\rm out}$.
- (iv) Hence the coarse links of a line are i.i.d. Haar on every proper subset of the periodic line, and different lines are independent. In direction 3 there are no active inside links and the coarse links are i.i.d. Haar.
- (v) For each pair, given every link of its line except the path link $g$, the coarse link has density in $[\delta,512]$ with respect to Haar, $\delta=512/3375$. Hence the holonomy of a periodic coarse line of $L$ coarse links has density at least $1-(1-\delta)^L$ with respect to Haar.

*Proof.* (i) is the definition. (ii) In the tree gauge the paths of the pair consist of $\mu$-links of its two blocks and the crossings between them (`:26507`). (iii) The three maps preserve Haar measure on independent links. In the pair entering $B$, $g^{-1}u\ell\mapsto h(g^{-1}u\ell)h^{-1}$ and $g^{-1}\ell w\mapsto h(g^{-1}\ell w)h^{-1}$, so $A\mapsto hAh^{-1}$ because $\Pi_{\mathfrak g}$ is equivariant, and $c=g\,e^{A}\mapsto ch^{-1}$. In the pair leaving $B$ both arguments are unchanged and $c\mapsto hc$. (iv) The line-wise gauge group acts freely and transitively on the values of an open chain, and the law is invariant. (v) Given the other links, $c=g\,e^{A(g)}$ is a diffeomorphic image of the Haar variable $g$ with Jacobian in $[\frac1{512},\frac{3375}{512}]$ (Theorem 441 (ii), `:33071–33076`). The factors of the holonomy are conditionally independent given all links other than the path links, each with density at least $\delta$; so with probability at least $1-(1-\delta)^L$ one factor is Haar and independent of the others. $\square$

### E2. The leak at the boundary of a cube

Let the fine cube $V'$ be a union of whole blocks, and $\mathcal F$ the $\sigma$-algebra of the original links outside it. On a coarse line in direction $\mu$ that meets the cube, let $B_1,\dots,B_m$ be its blocks inside. The touched coarse links of the line are the *entry* $c_0$ (from $B_0$, outside, to $B_1$), the interior $c_1,\dots,c_{m-1}$, and the *exit* $c_m$ (from $B_m$ to $B_{m+1}$, outside).

**Theorem 2.** Given $\mathcal F$, in tree-gauge coordinates:

- (i) the gauge-fixed active links of the inside blocks, the crossing links that leave inside blocks, and the seven non-root crossing links that enter an inside block from outside are i.i.d. Haar; the path link of an entry pair and the links of outside blocks are $\mathcal F$-measurable;
- (ii) on each line, the conditional law of $(c_1,\dots,c_m)$ given $\mathcal F$ and $c_0$ is uniform on the fibers of the product $P=c_1\cdots c_m$; and $P$ has conditional density at least $1-(1-\delta)^m$ with respect to Haar;
- (iii) consequently, with $K=\sigma\bigl(c_{E\setminus T},\,(c_0^{\ell},P^{\ell})_{\ell}\bigr)$, every coarse $G$ satisfies $\Pi_{\mathcal F}(G\circ c)=\Pi_{\mathcal F}\Pi_K(G\circ c)$; and for $G$ centered given $\sigma(c_{E\setminus T},(c_0^\ell)_\ell)$, $\lVert\Pi_{\mathcal F}(G\circ c)\rVert\le2(1-\delta)^{m/2}\lVert G\rVert$.

*Proof.* (i) For gauge-invariant functions one may gauge-fix each inside block with its own tree, a function of links inside the cube. The tree values $g(x)$ at the fifteen non-root sites of a block are i.i.d. Haar (a triangular change of variables), and for fixed tree values the gauge-fixed active links are again i.i.d. Haar. An entering crossing link becomes $U_{\rm ext}\,g(x)^{-1}$: $\mathcal F$-measurable at the root, Haar at the seven other endpoints. (ii) The line-wise symmetries of Theorem 1 (iii) at $B_2,\dots,B_m$ act only on variables that are i.i.d. Haar given $\mathcal F$ by (i), so they preserve the conditional law; their orbits on $(c_1,\dots,c_m)$ are the fibers of $P$. The symmetry at $B_1$ is broken, because it moves the $\mathcal F$-measurable path link of the entry pair. The density bound is Theorem 1 (v) for the $m$ path links of $c_1,\dots,c_m$, which are interior and enter nothing else. (iii) Given $K$ and $\mathcal F$, the rest of $c_T$ is uniform on product fibers, independently of $\mathcal F$. For the bound, write the conditional law of $P$ as $(1-r)\,\mathrm{Haar}+rQ_{\mathcal F}$ with $r\le(1-\delta)^m$; for $\varphi$ centered, $\lVert\mathbb E[\varphi\mid\mathcal F]\rVert\le r\bigl(\lVert\textstyle\int\varphi\,dQ_{\mathcal F}\rVert+\lvert\int\varphi\,dQ\rvert\bigr)\le2\sqrt r\,\lVert\varphi\rVert$, since $Q\le\nu/r$ for the marginal $\nu$. Given $\mathcal F$ and the entries, the products of different lines are independent. $\square$

*Two remarks.* The tree values of an inside block are shared by the entry pairs of all directions that enter it, so given $\mathcal F$ the entry links of different directions at one block are dependent; the argument does not need their independence. And for the straight-path map the same analysis gives no leak at all: its entry link is built from two links based outside the cube, so it is $\mathcal F$-measurable and not touched, and every touched link contains an interior Haar factor.

### E3. Averaged (X) at $\beta=0$

**Corollary 3.** For the family of fine cubes that are unions of blocks, with $m$ blocks per side and side $N=2m$, under the product law of Theorem 1 (iv) for the coarse links,
$$\sum_{x'}\bigl\lVert\Pi_{\mathcal F_{x'}}\bigl((F-P_{T(x')}F)\circ c\bigr)\bigr\rVert^2\le\Bigl((1+\epsilon)\frac8{N+8}+\Bigl(1+\frac1\epsilon\Bigr)4(1-\delta)^m\Bigr)\sum_{x'}\lVert F-P_{T(x')}F\rVert^2$$
for every coarse $F$ and every $\epsilon>0$.

*Proof.* Decompose $F=\sum_AF_A$ (Hoeffding, over coarse links) and $G=F-P_{T}F=\sum_{A\cap T\ne\emptyset}F_A$. By Theorem 2 (iii), $\Pi_{\mathcal F}F_A=\Pi_{\mathcal F}\Pi_KF_A$, and $\Pi_KF_A=0$ when $A\cap T$ meets some line in a nonempty proper subset of its non-entry links, because given $K$ such a subset is i.i.d. Haar and independent of the rest. What remains is $G_1$, the components with $\emptyset\ne A\cap T\subset$ entries, and $G_2$, those that contain all non-entry touched links of some line. $G_2$ is centered given the exterior and the entries, so $\lVert\Pi_{\mathcal F}G_2\rVert\le2(1-\delta)^{m/2}\lVert G\rVert$ by Theorem 2 (iii), and $\lVert\Pi_{\mathcal F}G_1\rVert\le\lVert G_1\rVert$. Hence $\lVert\Pi_{\mathcal F}G\rVert^2\le(1+\epsilon)\lVert G_1\rVert^2+(1+\frac1\epsilon)4(1-\delta)^m\lVert G\rVert^2$. Summed over the cubes, $\sum_{x'}\lVert G_{1,x'}\rVert^2=\sum_A\lVert F_A\rVert^2N_1(A)$ with $N_1(A)$ the number of cubes for which $\emptyset\ne A\cap T\subset$ entries, and $\sum_{x'}\lVert G_{x'}\rVert^2=\sum_A\lVert F_A\rVert^2N_2(A)$. The counting lemma of YM-AX1 (Lemma 2 there; accepted by Codex, comment 1945) with four classes, the entries of the four directions, gives $N_1(A)\le\frac4{4+m}N_2(A)$: shifting the cube by $s$ blocks against $\mu$ makes an entry link of direction $\mu$ an interior link for $1\le s\le m-1$ and the exit for $s=m$, touched and not an entry. $\square$

On a torus of coarse side $L$ the coarse law is a product up to the holonomies, whose densities are within $(1-\delta)^L$ of Haar (Theorem 1 (v)); the corollary then holds up to an additive error of that order, which I have not written out. The family of all cube positions dominates the family of unions of blocks: each cube of side $n'$ contains one of side $n'-2$ that is a union of blocks, and each such cube arises from sixteen positions, so $\mathcal E'_{n'}\ge(\frac{n'-2}{n'})^4\mathcal E^{\rm blocks}_{n'-2}$.

### E4. The split inequality

(A) $\lambda(\operatorname{Var}(f\mid c))\le\operatorname{Var}_\lambda(f)\le\mathcal E'_{n'}(f)$: Haar measure satisfies $\mathrm{BP}(n',1)$, since in the Hoeffding decomposition of $f$ over links each nonzero component is counted by at least $n'^4$ cubes; this is the source's Theorem 100 (iii) with $\varpi'=1$.

**Proposition 4 (Theorem 114 with the block Poincaré inequality in place of (F)).** Let (X̄) hold with $\bar\rho<1$, (D) with $R$, and $\mathrm{BP}_{\mu'}(n',\varpi')$. Put $\eta'=\bar\rho R^{1/2}/(n'^2\sqrt{\varpi'})$. Then
$$\mathcal E^c_n(F_f)\le\Bigl(\frac{n'}{bn}\Bigr)^4\Bigl(\sqrt{\eta'^2+1-\bar\rho^{\,2}}-\eta'\Bigr)^{-2}\mathcal E'_{n'}(f).$$

*Proof.* The proof of Theorem 114 reaches $n'^4\mathcal E'_{n'}(f)\ge(1-\bar\rho^{\,2})\Sigma_0+n'^4\Phi(f)-2\langle W,k\rangle$ with $\lVert W\rVert^2\le R\bar\rho^{\,2}\Sigma_0$ (`main.tex:9004–9007`; ($\bar{\mathrm X}$) for (X) as reviewed in YM-AX1). It uses (F) only for $\lVert k\rVert^2=\mu'(\operatorname{Var}(f\mid c))\le C_F\Phi(f)$ (`:9007–9008`). Use instead $\lVert k\rVert^2\le\mathcal E'_{n'}(f)/\varpi'$, drop $\Phi\ge0$, and solve $t^2+2\eta't-(1-\bar\rho^{\,2})\ge0$ for $t=(n'^4\mathcal E'_{n'}(f)/\Sigma_0)^{1/2}$. Finally $n'^{-4}\Sigma_0\ge(bn/n')^4\mathcal E^c_n(F_f)$ as in the source. $\square$

**Why this does not answer question (b) in the affirmative.** (A) and (B) give the split inequality only with the constants $(C_A/\theta,\,C_B/(1-\theta))$ for some $\theta\in(0,1)$ (or $2C_A$, $2C_B$). In Theorem 101, $\varpi_K\ge\min\bigl(\varpi_0/\Gamma_1,\ \min_j1/(C_{A,j}\Gamma_{j+1})\bigr)$ with $\Gamma_j=\prod_{i\ge j}C_{B,i}$. A factor $(1-\theta_j)^{-1}$ in every $C_{B,j}$ keeps $\Gamma$ bounded only if $\sum_j\theta_j<\infty$, and then $C_{A,j}\ge1/\theta_j$ is unbounded. A tower needs the joint form with $C_B$ close to $(n'/(bn))^4$, and Theorem 114 obtains the fiber term of the joint form from $\Phi$ through (F). In addition, the block Poincaré inequality of the fine law, used in place of (F) here, is the conclusion of a tower.

### E5. What remains for Lemma T

- **(D) at $\beta=0$.** By Theorem 2 the exterior information of a cube on the coarse field passes through the entry pairs and the line products. Given $c$ the fiber law factorizes over coarse lines (Theorem 1 (ii)), and along a line it is a chain in the inside links whose pair weights are bounded by the Jacobian bounds. So decay of correlations along each line with a rate set by $\delta$, and hence $R\le C(\delta)\,n'^4$, are to be expected. Not written.
- **(F) at $\beta=0$.** A Poincaré inequality for the resampling of cubes inside the fibers of $\widehat V$, uniform in the coarse field (YM-AM1, Lemma B). By Theorem 1 it concerns one-dimensional constrained chains. Not attempted.
- **Constants, as far as they go.** $C_A=1$. $\bar\rho^{\,2}\le8/(N+8)$ up to the exponentially small terms. If $R=O(n'^4)$, then $C_B=(n'/(bn))^4\bigl(1+O(n'^{-1/2})\bigr)$ for (B), and the corrections are summable along doubling cubes.

## Not done / not checked

- No reader of another family. Theorem 2 rests on a gauge-fixing argument at the cube boundary that I have checked only in the form written in E2.
- No computation. The PI asked for one only if the Jacobian blocked the proof; it does not.
- (D) and (F) at $\beta=0$; the holonomy correction on small tori; the joint split inequality.
- Corollary 3 is stated for cubes that are unions of blocks; the reduction from all positions costs $(\frac{n'-2}{n'})^4$.
- The counting lemma of YM-AX1 is used as stated and reviewed there, not re-derived.

## Questions for the PI

1. Corollary 3 already measures what the projected average costs at $\beta=0$: $8/N$ in place of zero for the straight path. Is the rest of Lemma T, that is (D) and (F) at $\beta=0$, worth a packet before the route is reassessed?
2. The two corrections to YM-AM1 listed under Labels will be applied under R-COR.

## Resume here

Prove (D) at $\beta=0$ from the decay of the fiber chains along coarse lines; then (F) at $\beta=0$; then the joint split inequality by Theorem 114 as printed.
