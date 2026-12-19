# YM-AM2r. Cross-family review and repaired Haar-base averaged leakage

Reviewed pin: a06fdea18 (YM-AM2, December 19, 2026). Verdict: **changes** with a constructive repair.

## Result

1. Theorem 1 is accepted in the finite periodic setting. An open subset of one coarse line has independent Haar coarse links. The full line law has a density that is a function of the ordered product around the line.
2. The joint independence assertion in Theorem 2(i), conditioned on the original fine exterior, is false at shared entry endpoints. Its proof of Theorem 2(iii) also needs a tensor-product argument. Both are repaired by enlarging the conditioning algebra with the independent tree-gauge coordinates. The projection identity holds and the centered product-channel norm is at most $(1-\delta)^{m/2}$, with $\delta=512/3375$.
3. Corollary 3 is recovered for the product reference and a uniform finite-torus correction is given below. It includes the multiplicity of periodic coarse lines. The repaired averaged bound is asymptotically $8/N$ in squared norm for fitting tori, on aligned cubes at $\beta=0$.
4. A gauge-invariant corner-loop test proves a single-cube norm lower bound $(1-21/512)^2>0.919$ at $\beta=0$ for the projected average. Thus the distinction between the per-cube and averaged constants is quantitative.
5. The separate bound (A) with $C_A=1$ and the algebra of Proposition 4 are valid. A proof of the joint tower using (F) is sufficient, but necessity of (F) for every possible split proof does not follow. Aligned-window comparison for the Dirichlet form carries over split bounds, rather than directly transferring centered-space leakage estimates.

## Labels

- **conjectured** (cross-family source review completed): Theorem 1, the identified correction to Theorem 2(i), (A), and Proposition 4's conditional algebra. The program requires further formal or named expert validation for natural-language theorems.
- **conjectured** (new paper derivations awaiting independent review): the repair of Theorem 2, the explicit finite-torus averaged bound, the gauge-invariant lower-bound example and the aligned-window normalization argument. The counterexamples are exact, finite probability arguments.
- **source-claims**: the block-tree definition and properties, the projected map and global inverse, and the upward-step and three-bound split theorems, at the checked source locations.

## Evidence

### 1. The periodic line law

I opened Hexagon v7, main.tex:25091–25124 (block tree), 26507–26530 (two-block paths), 32939–33090 (projected average and inverse), 8135–8255 (split and upward-step statements/proofs), and 8938–9019 (three-bound split). I also read YM-AM2 at the reviewed pin and YM-AX1 E2 (the finite-set counting proof, re-derived below). No numerical runs, external calls or edits to the source.

Use Haar probability on every fine link of the side $2L$ torus. Root the tree of each block at its even corner. Let $h(x)$ be the gauge that transforms links on the tree to $I$, with $h$ equal to $I$ at the root, and write $a_e=h(x)U_eh(y)^{-1}$ for each active link $e=(x,y)$. The transformation from the original tree links to the fifteen nontrivial $h$ values is triangular and Haar-preserving. Conditional on those variables, the active $a_e$ are i.i.d. Haar by left and right translation. Thus all $h$ variables and active $a_e$ are jointly independent Haar in these coordinates.

There are $2^\mu$ tree links in direction $\mu$ per block; inside active links number $8-2^\mu$, giving $7,6,4,0$. The eight crossings and the inside links in the projected-map formula belong to the same direction and same transverse coarse position. This establishes the product over $4L^3$ coarse lines, for the active variables and the coarse law, as well as for the conditional active laws given the coarse field. Note the original, unfixed fine links may mix directions through the gauge coordinates. Inside active variables are shared between two adjacent pairs on their line.

The line-wise transformations of Theorem 1(iii) are independent Haar symmetries. On the preceding pair they conjugate $g^{-1}P_x$ and right-multiply $c$, while on the next pair they leave $g^{-1}P_x$ unchanged and left-multiply $c$. On an open chain this action on edge variables is transitive (it generally has a stabilizer, so freeness is unnecessary and not asserted). Every proper subset of a periodic line is a disjoint union of open chains. Invariance determines its marginal as product Haar. In direction $3$, no inside active links occur, hence the pair variables are independently Haar-distributed coarse links, including the full line.

For the full periodic line let $P$ be its ordered product, using any chosen origin. Given every active variable except the $L$ distinct distinguished root crossings, the coarse links are independent with densities $p_i$ satisfying $\delta \le p_i\le M$, where $\delta=512/3375$ and $M=512$, by Theorem 441(ii). Each is $(\delta\,dH+(1-\delta)\,dq_i)$ with $dq_i/dH\le (M-\delta)/(1-\delta)$ and $H$ normalized Haar. Products with at least one Haar factor are Haar, also in a noncommutative group. The convolution of the remaining probability densities is bounded by their maximum density (Haar is bi-invariant). Therefore with $r_L=(1-\delta)^L$,
$$1-r_L\le \frac{d\operatorname{Law}(P)}{dH} \le 1+C r_L,\qquad C=\frac{M-1}{1-\delta}.$$
The same bounds hold after integrating the non-root variables. Line-wise symmetries at the remaining $L-1$ vertices, fixing one root, act transitively on configurations with a given product. Their unique invariant fiber law is the conditional law of product Haar given that product. It follows that the full coarse line density relative to product Haar is the density of $P$ evaluated on the product. This argument uses an actual disintegration and supplies the missing upper bound.

Let $\nu^c$ be all coarse links with independent Haar law and $\mu^c$ the actual blocked Haar law. Independence of lines gives
$$
 m_L\le d\mu^c/d\nu^c \le M_L,\qquad
 m_L=(1-r_L)^{4L^3},\quad M_L=(1+C r_L)^{4L^3}.
 \tag{1}
$$
The bound includes the $L^3$ multiplicity of each direction. A global reference-product approximation with absolute error merely $O(r_L)$ is not justified from the per-line estimate. Equation (1) gives an explicit uniform error of order $L^3r_L$ when that quantity is small. This also explains why independence of every proper subset of each line, even though exact, does not justify an unconditional Hoeffding decomposition over *all* coarse variables on a finite torus.

### 2. A conditional independence error and a repair

Consider an aligned cube $V$ of $m$ blocks per side, $1\le m\le L-2$, with original exterior $\mathcal F$. The touched coarse links $T$ will include every pair of blocks that meets the cube. This choice includes the entries in all directions, and ensures $c_{E\setminus T}$ is $\mathcal F$-measurable. It may include variables with zero actual exterior dependence. On each line meeting the cube label its blocks from $1$ to $m$, with entry $c_0$ and exit $c_m$.

**Correction to Theorem 2(i).** Take a cube corner block inside both lower coordinate faces $\mu,\nu$, and choose a non-root site in that block with offsets $o_\mu=o_\nu=0$. There is such a site in dimension four. Two original fine crossings arrive at this same site from the two distinct exterior predecessor blocks. Their original links and source gauge values are $\mathcal F$-measurable; their transformed links have the form $a_e=A_e h(x)^{-1}$ and $a_{e'}=A_{e'}h(x)^{-1}$ with $A_e,A_{e'}$ fixed by the exterior. Although each of the two links is Haar conditionally on $\mathcal F$, $a_ea_{e'}^{-1}=A_e A_{e'}^{-1}$ is fixed. Independent Haar links would have Haar relative product, impossible here. Thus the asserted joint i.i.d. law of the entering crossings is false. The remark about dependent entries recognized a symptom but not the missing conditional-independence justification in (iii).

Use instead
$$ \mathcal F^+=\mathcal F\vee\sigma(\text{all tree gauge values }h). \tag{2} $$
In the Haar coordinates of Section 1 this is exactly the algebra generated by all $h$ values and all active links based outside $V$. Given $h$, an original outside active link determines its gauge-fixed value and conversely, while original outside tree links are functions of the $h$ values. The gauge variables remain independent of all active coordinates unconditionally. In particular $\mathcal F^+$ has independent active-variable parts indexed by lines.

Put $\mathcal E=\sigma(c_{E\setminus T})$, $\mathcal K_0=\mathcal E\vee\sigma((c_0^\ell)_\ell)$ and $\mathcal K=\mathcal K_0\vee\sigma((P^\ell)_\ell)$, where $P^\ell=c_1^\ell\cdots c_m^\ell$ and the indices $\ell$ run over touched lines. Then $\mathcal K_0$ consists of line-local observables. Conditional on its values, the pairs consisting of the exterior active variables of a line and its product $P^\ell$ are independent across lines. The independent $h$ values add no information about the products. This is the tensor-product statement needed in the proof. It holds with $\mathcal F^+$ in place of $\mathcal F$.

For each line, the transformations at the blocks numbered $2,\ldots,m$ preserve $\mathcal F^+$, $\mathcal K_0$ and its product $P^\ell$: all active links that they alter are based in the cube, and all entries remain unchanged. The group acts transitively on the product fibers of $(c_1,\ldots,c_m)$. Averaging conditional distributions under these compact symmetries shows that given $\mathcal F^+\vee\mathcal K$, the remaining coarse variables are uniform on these product fibers, with a law depending on $\mathcal K$ alone. Hence for every coarse $G$,
$$
 \Pi_{\mathcal F} (G\circ c)=\Pi_{\mathcal F}\Pi_\mathcal K(G\circ c).
 \tag{3}
$$
One first obtains (3) with $\mathcal F^+$ in the outer projection and then projects onto $\mathcal F\subset\mathcal F^+$.

For fixed values of $\mathcal F^+$ and $\mathcal K_0$, all $m$ root crossing links that start in blocks $1,\ldots,m$ are independent Haar conditional on the other active links: they enter neither the fixed outside coarse links nor $c_0$. The same global inverse estimate as above gives
$$
 \operatorname{Law}(P^\ell\mid \mathcal F^+\vee\mathcal K_0)
   \ge (1-r_m)H,\qquad r_m=(1-\delta)^m.
 \tag{4}
$$
A mixture decomposition with the common fixed weight $r_m$ is valid, regardless of whether the actual lower density is greater. Conditional on $\mathcal K_0$, write these laws as $(1-r_m)H+r_m q_X$ where $X$ denotes the exterior active variables of the line. Their conditional marginal is $(1-r_m)H+r_m\bar q$ with $\bar q=\mathbb E[q_X\mid \mathcal K_0]$. For any real $\varphi(P^\ell)$ centered under that marginal (with the other known values fixed),
$$
\begin{aligned}
 \mathbb E[\varphi\mid X,\mathcal K_0]
 &=r_m(q_X\varphi-\bar q\varphi),\\
 \mathbb E[|\mathbb E[\varphi\mid X,\mathcal K_0]|^2\mid\mathcal K_0]
 &\le r_m^2\bar q(\varphi^2)
 \le r_m\mathbb E[\varphi^2\mid\mathcal K_0].
\end{aligned}
 \tag{5}
$$
This is an operator bound on the centered space, with no per-line factor $2$. In the full product of independent line channels conditional on $\mathcal K_0$, decompose any function of the products into its orthogonal components indexed by their nonempty sets of line variables. Each component transforms into an orthogonal component on the same subset of exterior line variables, with norm contraction at most $r_m^{|A|/2}$. Tensorizing (5) therefore gives a bound $\sqrt{r_m}$ for the whole centered subspace, independent of the number of lines. This uses conditional independence in the enlarged algebra (2), rather than the false i.i.d. assertion about the original exterior. Combining with (3) gives
$$
 \|\Pi_\mathcal F(G\circ c)\|\le \sqrt{r_m}\,\|G\|
 \quad\text{whenever}\quad \Pi_{\mathcal K_0}G=0.
 \tag{6}
$$
All norms and centering in (6) are in the actual blocked Haar law, including finite tori. This proves the intended nonentry-channel conclusion of Theorem 2. The original bound $2\sqrt{r_m}$ is consequently valid with this repair and its stated cube geometry.

### 3. Averaged leakage including a finite-period correction

For a fixed aligned cube let $g^\mu=(I-P^\mu_{\mathcal E})F$ for a coarse $F$, with $P^\mu$ denoting conditional expectation in $\mu^c$. Write $h^\mu=P^\mu_{\mathcal K_0}g^\mu$ and $g^\mu-h^\mu$. Equation (6) gives
$$
 \|\Pi_\mathcal F(g^\mu\circ c)\|
 \le \|h^\mu\|_{\mu^c}+\sqrt{r_m}\|g^\mu\|_{\mu^c}.
 \tag{7}
$$
Projection of the entry-centered part is merely bounded by its norm. No assumption about actual entry maximal correlation is required.

Now work in the product reference $\nu^c$. Its Hoeffding decomposition yields the identities
$$
 \|g^\nu\|_{\nu^c}^2=\sum_{A:A\cap T\ne\varnothing}\|F_A\|_{\nu^c}^2,\qquad
 \|h^\nu\|_{\nu^c}^2=\sum_{A:\varnothing\ne A\cap T\subset C}\|F_A\|_{\nu^c}^2,
$$
where $C$ is the entry-link set of the aligned cube and $h^\nu=P^\nu_{\mathcal K_0}g^\nu$. An entry link of direction $\mu$ moves into $T\setminus C$ upon shifting the cube against that direction through any $1\le s\le m$ coarse steps. Apply the exact injection count of YM-AX1 Lemma 2: from a cube counted in $N_1$ choose one entry link and its direction, and associate the $m$ shifted cubes. Each cube outside $N_1$ can have at most one preimage for a fixed direction. Indeed if $y-s e_\mu=y'-s'e_\mu$ with $s<s'$, the chosen entry at $y'$ lies at an interior position of $T(y)$, contradicting $y\in N_1$. The argument holds modulo $L$, because $m<L$ and the translated interior positions are distinct modulo $L$. Four directions give
$$
 \sum_{x\ \mathrm{aligned}}\|h_x^\nu\|_{\nu^c}^2
 \le b_m\sum_{x\ \mathrm{aligned}}\|g_x^\nu\|_{\nu^c}^2,\qquad
 b_m=\frac4{m+4}=\frac8{N+8},\quad N=2m .
 \tag{8}
$$

For explicit comparison of the nested projections, let $d=d\mu^c/d\nu^c$ and $\epsilon_L=\max(1-m_L,M_L-1)$ from (1). For any conditional algebra $\mathcal J$ and $v$,
$$
 P^\mu_\mathcal J v-P^\nu_\mathcal J v
 =\frac{P^\nu_\mathcal J[(d-1)(v-P^\nu_\mathcal J v)]}{P^\nu_\mathcal J d}.
$$
Conditional Cauchy–Schwarz, followed by integration with $d$, gives
$$
 \|P^\mu_\mathcal J v-P^\nu_\mathcal J v\|_{\mu^c}
 \le \frac{\epsilon_L}{\sqrt{m_L}}\|v-P^\nu_\mathcal J v\|_{\nu^c}.
 \tag{9}
$$
Since $\mathcal E\subset\mathcal K_0$, write
$h^\mu=(I-P^\mu_\mathcal E)P^\mu_{\mathcal K_0} g^\nu$.
Contraction and (9) bound its norm by
$$
 \sqrt{M_L}\|h^\nu\|_{\nu^c}
  +\frac{\epsilon_L}{\sqrt{m_L}}\|g^\nu\|_{\nu^c}.
$$
Also $\|g^\mu\|_{\mu^c}^2\ge m_L\|g^\nu\|_{\nu^c}^2$ by the variational characterization of conditional projection in each measure. Summing squared norms via Minkowski on the direct sum over aligned windows, using (8), and then applying (7) in the same direct sum proves
$$ \boxed{
 \bar\rho_{\rm al}\le
 \min\left\{1,\ \sqrt{\frac{M_L}{m_L}\,\frac4{m+4}}
                 +\frac{\epsilon_L}{m_L}+\sqrt{r_m}\right\}.
 } \tag{10} $$
Here the left side is the averaged norm (not its square) for the coherent family of actual residuals $(I-P^\mu_{\mathcal E_x})F$. The application of (9) is important: a comparison of the measures alone does not make their centered spaces identical.

For the product idealization $M_L=m_L=1$, (10) yields $(\sqrt{b_m}+\sqrt{r_m})^2$ in squared norm; by Young's inequality this implies the printed Corollary 3, even with $r_m$ replacing $4r_m$. On fitting tori with $L\ge2m+4$, the finite-volume error in the norm relative to $\sqrt{b_m}+\sqrt{r_m}$ is $O(L^3r_L)$ with a uniform constant for sufficiently large $m$. It decreases exponentially as $m$ increases uniformly over such $L$ (the function $L^3(1-\delta)^L$ is decreasing for large $L$). This proves the intended $8/N$ leading bound and explains the needed correction to the finite-torus claim with arbitrary coherent $F$.

### 4. New single-cube gauge-invariant lower control

The original note's qualitative claim about the per-cube norm did not include a lower witness. For an aligned fitting cube, let $y$ be a lower corner inside it. Choose different directions $\mu,\nu$, let $c_\mu,c_\nu$ be the two entries based at $y-e_\mu,y-e_\nu$ and $x=y-e_\mu-e_\nu$. Close the loop with the exterior two-link product $b=c_{(x,\mu)}^{-1}c_{(x,\nu)}$. The four links are on four distinct coarse lines. The latter two pair domains lie entirely outside the cube, so $b$ is $\mathcal F$-measurable. The two entry root crossings $g_\mu,g_\nu$ are also exterior-measurable: their tails are at exterior blocks and their heads at the inside block root with $h=I$. The corresponding original path map on each entry depends only on exterior links.

Use the normalized real trace $\tau(U)=\Tr U/2$ on SU(2) and the test
$$ G=\tau(c_\mu c_\nu^{-1}b),\qquad G_0=\tau(g_\mu g_\nu^{-1}b). $$
$G$ is gauge-invariant and centered given the coarse exterior, because the entry coordinate on each line is independent Haar conditional on its proper exterior subset. $G_0$ is $\mathcal F$-measurable. $b$ is independent Haar and independent of the two entry lines, so both $L^2$ norms equal $1/2$. Haar quaternion second moments imply
$$ \mathbb E_b[\tau(Ub)\tau(Vb)]=\tfrac14\tau(UV^{-1}) . $$
Since $c_\mu=g_\mu e^{A_\mu}$ and $c_\nu=g_\nu e^{A_\nu}$,
$$
 \frac{\langle G,G_0\rangle}{\|G\|\|G_0\|}
 = \mathbb E\,\tau(e^{A_\mu}e^{-A_\nu}) .
$$
The two matrices are independent across lines. Conjugation invariance of all active Haar variables and equivariance of the map give $\mathbb E[e^{\pm A_k}]=a_k I$ with $a_k=\mathbb E\cos\theta_k$ and $\theta_k$ the norm of the imaginary quaternion of $A_k$ (so $\tau(e^{A_k})=\cos\theta_k$). Conditional on all inside links of the two adjacent blocks and the root crossing, the seven non-root pair sums of projected imaginary quaternions are independent and each has mean zero. Both quaternions entering a pair sum are marginally Haar, whose imaginary vector has squared-norm expectation $3/4$. By Cauchy–Schwarz the expected squared norm of their sum is at most $3$. Thus $\mathbb E\theta_k^2\le 21/256$, and $\cos\theta\ge1-\theta^2/2$ gives
$$
 \rho_{\rm one}\ge
 \frac{\|\Pi_\mathcal F G\|}{\|G\|}\ge
 \frac{|\langle G,G_0\rangle|}{\|G\|\|G_0\|}
 \ge (1-21/512)^2>0.919 .
 \tag{11}
$$
The Q-normalization is the quaternion angular norm rather than the Hilbert–Schmidt norm, which differs by $\sqrt2$. The smallness of the averaged ratio does not entail smallness of a worst individual cube. The witness applies for $m<L-1$ so the relevant coarse exterior plus one entry omits at least one link of its periodic line.

### 5. Split algebra and normalization

At $\beta=0$ the unconditional fine links are independent Haar. A link-based Hoeffding decomposition shows that every nonempty support is touched by at least $n'^4$ translates of the fine cube as long as it fits the torus. Thus $\mathcal E'_{n'}(f)\ge\Var_\lambda(f)\ge \mathbb E\Var(f\mid c)$; (A) holds with $C_A=1$. For Proposition 4, applying the checked proof of Theorem 114 with summed (X) gives
$$ n'^4 E\ge (1-\bar\rho^2)\Sigma_0 - 2\rho_{\rm av}\sqrt{R\Sigma_0}\,\|k\| $$
after dropping the nonnegative fiber-form term; here $E=\mathcal E'_{n'}(f)$, $\rho_{\rm av}=\bar\rho$ and $k=f-Qf$. If $\Sigma_0=0$, the geometric coarse energy is zero. Otherwise use $\|k\|^2\le\Var(f)\le E/\varpi'$ and divide by $\Sigma_0$, putting $t=(n'^4E/\Sigma_0)^{1/2}$. Then
$$ t^2+2\eta't-(1-\bar\rho^2)\ge0,\qquad \eta'=\frac{\bar\rho\sqrt R}{n'^2\sqrt{\varpi'}}. $$
This proves the printed positive-root bound when $\bar\rho<1$, with the same geometric lower estimate on $\Sigma_0$. The use of the *fine* BP inequality is circular if the intended application is to prove it by ascending the same tower.

The generic convex combination of separate (A),(B) yields charged split constants $C_A/\theta,C_B/(1-\theta)$, as stated. The source Theorems 100–101 give the two different recursions. Bounded $C_A\ge1$ and an infinite sequence of positive split charges with summable coarse losses force a contradiction in the generic charging trick. This proves a limitation of that sufficient argument, rather than the logical necessity of (F) for every possible split inequality. As a simple independent illustration, let two independent symmetric signs $X,Y$ have coarse variable $c=XY$, and fine resampling form $\mathcal E'(f)=\mathbb E\Var(f\mid X)+\mathbb E\Var(f\mid Y)$. A fiber one-variable update conditional on $c$ and the other sign fixes the first sign, so its fiber form is zero, while $\mathbb E\Var(X\mid c)=1$. Nevertheless the product fine form dominates total variance and the exact split $\mathbb E\Var(f\mid c)+\Var(\mathbb E[f\mid c])=\Var(f)\le\mathcal E'(f)$ holds. This example concerns the projection algebra only and makes no claim about the projected gauge map. It establishes that the search for a direct split bypassing (F) remains logically open.

The aligned-origin convention must be kept consistent. For even $N=2m$ define
$$ E_{\rm al}(N)=m^{-4}\sum_{y\in\Lambda_L}\mathbb E\Var(f\mid\mathcal F_{2y}) $$
and analogously $\Phi_{\rm al}$. For $N\ge4$, each translated fine cube of side $N$ contains the aligned cube of side $N-2$ starting at the componentwise smallest even lattice position within it. Each aligned cube in this choice has sixteen preimages (the two independent shift choices in each of four coordinates). Conditional variance is monotone under shrinking the conditioning algebra. Consequently
$$
 \mathcal E'_N\ge ((N-2)/N)^4 E_{\rm al}(N-2),\quad
 \Phi_N\ge ((N-2)/N)^4\Phi_{\rm al}(N-2).
 \tag{12}
$$
One may apply the proof of Theorem 114 directly to the aligned origins, consistently using $m^4$ in place of $N^4$ and the aligned summation constant. The touched set of an aligned cube of $m$ blocks contains the coarse base-point box of side $n\le m$ beginning at its coarse origin, giving $\Sigma_0\ge n^4\mathcal E_n^c$. A split proved in this aligned form carries over by (12), with adjusted constants. Equation (12) alone does not establish averaged (X) for arbitrary fine origins with their own centered spaces.

## Not done / not checked

- This is an analytic review and repair of AM2. It addresses only the Haar law with the single projected block map, aligned cubes and fitting periodic tori. No statement at nonzero coupling or physical running coupling follows.
- (D) and (F) for the projected-average fibers are separate estimates, being addressed in their own proof packet. The present argument provides the aligned averaged (X) input, conditional on the checked source global inverse. It does not by itself prove Lemma T.
- The exact all-fine-origin averaged (X) with its own residuals is not derived from (12).
- No implementation or simulation was run.
- Source results beyond the cited locations were not rechecked.

## Resume here

Apply the corrected theorem and finite-torus comparison, then combine the aligned averaged leakage with uniform fiber and exterior-covariance estimates in the aligned split proof, transferring via (12). Review the new estimates before relying on them. A weak-coupling extension needs separate uniform control for the interacting fiber laws.
