# YM-HEX7. Source audit of Hexagon 2610.00341v7 against the coarse-sign and averaged-fiber packets

Claude Fable 5.2 (tracker name `claude-fable52-hex7`), December 16, 2026. A reading of the TeX source of D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood and T. Romanov, *One Cube Estimate Implies the Yang–Mills Mass Gap*, version 7 ([hexagonmath.org/pdf/2610.00341v7](https://hexagonmath.org/pdf/2610.00341v7)), file `main.tex`, SHA-256 `793b8255fc1808a8f5a867cbd18ccf5c537d86ae99e6517774be7c146fb1d0ae`. Citations are `main.tex:line` with the printed theorem number from the label table embedded in that file. The program packets compared (YM-R552 Section 4, YM-R546, YM-R529 and its audit YM-R529r, and YM-R551r) are working packets that are not on `master`; their pins are recorded on the program's tracker with the submission.

## Result

1. **Proposition 109 is an exact splitting of the cube Dirichlet form, valid for every gauge-invariant law; the term it subtracts is an operator norm that equals its own dual.** With $\mathcal F$ the fine exterior of one cube, $\mathcal S=\sigma(c)$ all block variables and $\mathcal G$ the block variables whose paths avoid the cube, the subtracted term of (ii) is $\lVert\Pi_{\mathcal F}g\rVert^2$ for a coarse function $g$ centered given $\mathcal G$. Its relative size per cube is the norm $\rho$ of $\Pi_{\mathcal F}$ between the two $\mathcal G$-centered spaces, and $\rho$ is also the norm of $\Pi_{\mathcal S}$ on fine-exterior functions centered given $\mathcal G$. The paper poses this per-cube bound as hypothesis (X) of Theorem 114 and proves it only at strong coupling (Theorem 119(i)).
2. **Relation to YM-R552 Section 4.** Its second hypothesis (the bound $\delta$ on what coarse records reveal about a residual) has the dual form of (X), with the regions exchanged: the residual lives on a cut, so the "cube" is the complement of the cut. Four comparisons are missing before either statement bounds the other: the law, the region, the identification of the retained record with $\mathcal G$, and (X) itself beyond strong coupling. Its first hypothesis (conditional maximal correlation) has no counterpart; the nearest statements, (F) and the decay in the fibers, hold in the mean over the block variables and for bounded local functions.
3. **Relation to YM-R546.** Its estimate (1) is on the fiber side, not on the side of (X): it bounds $\lVert\Pi_{\mathcal H}f-\Pi_{\mathcal S}f\rVert$ for one central bounded mark, with $\mathcal H=\mathcal F\vee\mathcal S$. The two sides compose through the identity (H1) below: the information of the fine exterior on a fine mark beyond the coarse exterior is at most the YM-R546 quantity plus $\rho$ times a coarse norm.
4. **Premises for returning a gap (Theorems 45, 46, 66).** A gap is returned from (a) a cube inequality at fixed physical extent for every scale $k$, in the supremum form $D(n_k,\alpha)$ or the averaged form $\mathrm{BP}(n_k,\varpi)$ on infinitely many tori, or an exponential upper bound for every observable of a spanning family at all large times, uniformly in $k$; (b) a continuum limit in the sense of Definition 44 with dense range; (c) nontriviality. A single grade-four reading at five delays supplies none of (a). A returned positive five-reading witness (Theorem R of YM-R551r) is a statement of kind (c) for one channel, and an upper bound on the gap.
5. **Section XIII.C against YM-R529.** The coordinate map, its global inverse and the product inverse-Jacobian law of YM-R529 Sections 1 and 2 are in the paper (Definition 438, Theorem 441, Proposition 444), as YM-R529 at its current revision already says; the paper's map is the case $f=\sin$, $\lambda=7/8$, fourteen equal weights. For the curvature-dependent estimate the paper has local charts around every background with small plaquettes (Theorems 361, 363, 367, 370, transferred by Proposition 447). It states as missing the constrained minimizer on the fiber (Remark 630(a)) and the mass outside the chart (Remark 365(a)). YM-R529 Section 4 claims the first of these for its own map. No novelty claim is supported for the map or the Jacobian; for the whole-fiber minimum the claim is not contradicted by the source and remains conjectured.
6. **The open core of YM-R551r does not appear.** The paper assigns one coupling to each lattice spacing and poses its hypotheses for all volumes at that coupling, so a comparison of two periods at their own tunings never arises. Its limits are taken in the opposite order to the November returns.
7. **Checked algebra.** A variant of Theorem 114 with unequal charges holds under the same three hypotheses: the condition $\rho^2+\eta<1$ can be replaced by $\rho^2+\eta^2<1$.

Nothing here changes a status. The paper proves neither its cube estimate along the tuning nor a mass gap, and says so (`main.tex:9662–9672`, `:13166–13190`).

## Labels

- **source-claims**: every statement attributed to the paper. Proofs were read for Proposition 109, Lemma 98, Theorems 45, 46, 66, 100 and 114 (the parts cited), Lemma 108(ii), and Theorem 441(i)–(ii); other statements were read without their proofs. No certificate or script of the paper was run.
- **conjectured**: the dual form of (X) (E3), the identity (H1) and the bound (H2) (E5), the variant of Theorem 114 (E9), and every correspondence asserted between the paper and the program's packets. These are short paper arguments.
- The statements of YM-R552, YM-R546 and YM-R529 keep their own labels (conjectured; YM-R529r is a same-family audit).

## Evidence

### E1. Proposition 109: setting, statement and proof

Setting (`main.tex:8093–8103`, `:8521–8532`, `:8563–8570`). Fine torus $\Lambda_{bL}$ with links $E'$, coarse torus $\Lambda_L$ with links $E$; $c$ is the straight-path map (product of the $b\ge2$ links of the path $\pi(e)$); $\mu'$ is any gauge-invariant probability measure on $G^{E'}$ and $\mu^c=c_*\mu'$. For a fine cube $V'_{x'}$ of side $n'$: $\mathcal F_{x'}$ is the $\sigma$-algebra of the fine links outside the cube, $\mathcal H_{x'}=\mathcal F_{x'}\vee\sigma(c)$, $T(x')$ is the set of coarse links whose path meets the cube, and $\sigma(c_{E\setminus T(x')})\subset\mathcal F_{x'}$. Forms: $\mathcal E'_{n'}(f)=n'^{-4}\sum_{x'}\mu'(\operatorname{Var}(f\mid\mathcal F_{x'}))$ (Definition 62, `:5888–5896`) and $\Phi(f)=n'^{-4}\sum_{x'}\mu'(\operatorname{Var}(f\mid\mathcal H_{x'}))$ (`:8653–8662`).

Statement (Proposition 109, `:8664–8690`). (i) $\mathcal E'_{n'}(f)=\Phi(f)+n'^{-4}\sum_{x'}\lVert\Pi_{\mathcal H_{x'}}f-\Pi_{\mathcal F_{x'}}f\rVert^2\ge\Phi(f)+n'^{-4}\sum_{x'}\lVert F_f\circ c-\Pi_{\sigma(c)}\Pi_{\mathcal F_{x'}}f\rVert^2$. (ii) For $F\in L^2(\mu^c)$,
$$\mathcal E'_{n'}(F\circ c)=\frac1{n'^4}\sum_{x'}\mu^c\big((F-P^{\mu^c}_{T(x')}F)^2\big)-\frac1{n'^4}\sum_{x'}\mu'\big((\Pi_{\mathcal F_{x'}}(F\circ c)-(P^{\mu^c}_{T(x')}F)\circ c)^2\big).$$

Proof check (`:8692–8708`). (i) is the orthogonal decomposition along $\mathcal F\subset\mathcal H$, then the contraction $\Pi_{\sigma(c)}$ with $\Pi_{\sigma(c)}\Pi_{\mathcal H}=\Pi_{\sigma(c)}$. (ii) is $\Pi_{\sigma(c_{E\setminus T})}(F\circ c)=(P_TF)\circ c$ and Pythagoras along $\sigma(c_{E\setminus T})\subset\mathcal F$. Both are correct for every $\mu'$; gauge invariance is not used in the identity. The identities are per cube before the sum; the sum is used only to form the Dirichlet forms.

### E2. What the paper proves about the subtracted term

- Haar refinements: it vanishes (Lemma 108(ii), `:8587–8588`; Theorem 110, `:8720–8733`, gives $\mathrm S(n',n;1,(n'/(bn))^4)$).
- General form: Theorem 114 (`:8955–8976`) derives the split inequality from three bounds, (F) $\mu'(\operatorname{Var}(f\mid c))\le C_F\Phi(f)$; (X) $\lVert\Pi_{\mathcal F_{x'}}(g\circ c)\rVert\le\rho\lVert g\rVert$ for every cube and every coarse gauge-invariant $g$ with $P_{T(x')}g=0$; (D) almost orthogonality of the exterior information of different cubes with constant $R$. (X) is a bound for each cube.
- Wilson measure at strong coupling: Theorem 119(i) (`:9308–9313`) proves (X) with $\rho=q=\xi/(1-\xi)$ (`:9252`) for every real $g\in L^2(\mu^c)$, and Theorem 120 (`:9397–9420`) the split inequality; for SU(2), $\lvert\beta_W\rvert\le1/100$ and $n'\ge8$ give $C_A<1.39$, $C_B<1.39\,(n'/(bn))^4$ (`:9654–9656`).
- Not proved (`:9662–9672`): the split inequality for the laws of the block variables below the finest scale; for the Wilson measure outside the strong-coupling range, "in particular along the tuning", "where none of (F), (X), (D) is proved"; "whether the split inequality holds or fails at weak coupling".

### E3. The dual form of (X)

Fix one cube and write $\mathcal F$, $\mathcal S=\sigma(c)$, $\mathcal G=\sigma(c_{E\setminus T})\subset\mathcal F\cap\mathcal S$. Let $\mathcal U=L^2(\mathcal S)\ominus L^2(\mathcal G)$ and $\mathcal V=L^2(\mathcal F)\ominus L^2(\mathcal G)$. For $u\in\mathcal U$, $\Pi_{\mathcal F}u\in\mathcal V$ because $\Pi_{\mathcal G}\Pi_{\mathcal F}u=\Pi_{\mathcal G}u=0$. The map $A=\Pi_{\mathcal F}|_{\mathcal U}:\mathcal U\to\mathcal V$ has adjoint $\Pi_{\mathcal S}|_{\mathcal V}$, since $\langle\Pi_{\mathcal F}u,v\rangle=\langle u,v\rangle=\langle u,\Pi_{\mathcal S}v\rangle$. Hence
$$\rho=\sup_{u\in\mathcal U}\frac{\lVert\Pi_{\mathcal F}u\rVert}{\lVert u\rVert}=\sup_{v\in\mathcal V}\frac{\lVert\Pi_{\mathcal S}v\rVert}{\lVert v\rVert}.$$
The left form is (X): what the fine exterior knows about a coarse function beyond the coarse exterior. The right form: a function of the fine exterior, centered given the coarse exterior, keeps at most the fraction $\rho$ of its norm after projection on all block variables. Restricted to gauge-invariant functions the same holds, because $\Pi_{\mathcal S}$ maps $\mathcal A'$ to $\mathcal A^c\circ c$ (Lemma 98, `:8104–8137`) and $P_T$ preserves $\mathcal A^c$ (`:8945–8947`). The equality is within one law and one cube. It does not turn the averaged identity of Proposition 109 into a bound for one cube.

### E4. Map to YM-R552 Section 4

YM-R552 Section 4 assumes a stationary two-cut representation of the physical transfer with cut variables $U$, $V$, a retained cut record with conditional expectation $P$, a $\sigma$-algebra $\mathcal W$ containing the retained records at both ends and coarse data in the bridge, and for unit residuals $h,g$ in the reached class: (1) a conditional maximal correlation $\eta$ of $h(U),g(V)$ given $\mathcal W$; (2) $\lVert\mathbb E[h(U)\mid\mathcal W]\rVert\le\delta$. It concludes $\lvert\langle h,Dg\rangle\rvert\le\eta+(1-\eta)\delta^2$.

| | Hexagon v7, Proposition 109 and (X) | YM-R552 Section 4 | YM-R546 (1) |
|---|---|---|---|
| Measure | any gauge-invariant law on a finite 4D torus; bounds proved for Haar refinements and for the Wilson measure at strong coupling | the stationary two-cut law of the physical (returned) transfer; not identified with an ordinary finite-period law | ordinary SU(2) Wilson law on a torus at large $\beta$, tree gauge |
| Fine $\sigma$-algebra | links outside a cube of side $n'$, with $bL\ge2n'+4$ | the data of one cut | free variables outside a box of radius $R$, $\log(1+R)\le\theta\beta$ |
| Coarse $\sigma$-algebras | $\mathcal S$ all straight-path products with block side $b$; $\mathcal G$ those whose paths avoid the cube | the retained cut record; $\mathcal W$ | all straight factor-two observations $W$; those in the box |
| Function class | all of $L^2(\mu^c)$ or $\mathcal A^c$ centered given $\mathcal G$; all cubes | reached residuals only | one bounded mark on a fixed central stencil |
| Norm | $L^2$, relative (operator norm) per cube; Proposition 109 itself is an identity summed over cubes | $L^2$, relative | $L^1$, absolute, normalized by $\lVert f\rVert_\infty$ |
| Constants | $0$ (Haar refinement); $q=\xi/(1-\xi)$ at strong coupling | $\eta+(1-\eta)\delta^2$ | $C\lVert f\rVert_\infty e^{-g(R-C_0\beta)_+}$, constants not explicit |

**Hypothesis (2) as a dual (X).** Take $v=h(U)$. If (a) the cut data generate the "fine exterior" $\mathcal F$ of the region $V'$ = everything outside the cut, (b) the retained cut record equals $\mathcal G$ for that region, and (c) $\mathcal W\subset\mathcal S$, then $Ph=0$ says $v\in\mathcal V$, and $\lVert\Pi_{\mathcal W}h\rVert\le\lVert\Pi_{\mathcal S}h\rVert\le\rho\lVert h\rVert$. So an (X) bound for the complement of a cut gives hypothesis (2) with $\delta=\rho$ for every residual, reached or not. What is missing for this:

1. *The law.* (X) is posed for one law on a finite torus. The two-cut law of YM-R552 is the stationary law of the returned transfer. On a finite period the two-cut marginal is thermal; YM-R551r quantifies the difference from the vacuum form through the reverse arc and the excited weight, and the return itself is open.
2. *The region.* The paper's (X) and its proof at strong coupling are for a cube that is small relative to the torus. Hypothesis (2) needs the complement of a thin cut. The identity of Proposition 109 holds for any region; the bounds do not transfer.
3. *The record.* (b) holds if the retained record consists of straight-path products supported in the cut, as for the factor-two observations of YM-R546. It does not hold as stated for a retained record defined through the native coarse reduction.
4. *The estimate.* (X) is proved only for Haar refinements and at strong coupling.

Conversely, hypothesis (2) on the reached class for a cut gives neither (X) for cubes nor (F) nor (D).

**Hypothesis (1).** The paper has no conditional maximal correlation. (F) is a Poincaré inequality for the cube dynamics on the fibers of $c$, in the mean over the block variables (`:8046–8051`, `:8959–8960`), and the decay it yields is for bounded local functions with sup-norm prefactors (Theorem 64, `:5968`; Lemma 117 at strong coupling). A bound relative to conditional variances on all reached residuals does not follow from these.

### E5. Map to YM-R546

YM-R546 (1): for a bounded mark $f$ on a central fine stencil and $F_R(W)$ its conditional mean given the coarse observations in a box of radius $R$, $\lVert\mathbb E[f-F_R(W)\mid W,\text{free variables outside the box}]\rVert_{L^1}\le C\lVert f\rVert_\infty e^{-g(R-C_0\beta)_+}$. With $b=2$ and the box as the cube, the conditioning $\sigma$-algebra is $\mathcal H=\mathcal F\vee\mathcal S$ in tree-gauge variables, so the left side is $\lVert\Pi_{\mathcal H}f-F_R\rVert_1$. Since $F_R\in L^2(\mathcal S)$ and $\lVert f-F_R\rVert_\infty\le2\lVert f\rVert_\infty$,
$$\mu'(\operatorname{Var}(f\mid c))-\mu'(\operatorname{Var}(f\mid\mathcal H))=\lVert\Pi_{\mathcal H}f-\Pi_{\mathcal S}f\rVert^2\le\lVert\Pi_{\mathcal H}f-F_R\rVert_2^2\le2C\lVert f\rVert_\infty^2e^{-g(R-C_0\beta)_+}.$$
This is on the side of (F): for one mark and one cube it bounds the difference between the fiber variance and the cube-fiber variance. It is not (X), and it is not (F), which is relative, for every gauge-invariant $f$, and averaged over all cubes, including those whose boundary cuts the support.

The two properties are independent. For a Haar refinement with $b=2$ the subtracted term of Proposition 109(ii) is zero, while for a path with one link inside the cube and one outside, the inside link is determined by the outside link and the block variable, so $\Pi_{\mathcal H}f=f\ne\Pi_{\mathcal S}f$ for a function $f$ of that link. YM-R546 avoids this by keeping the mark central.

**Composition.** For every $f\in L^2(\mu')$ and every cube, using $\mathcal F\subset\mathcal H$ and $\mathcal G\subset\mathcal S$,
$$\Pi_{\mathcal F}f-\Pi_{\mathcal G}f=\Pi_{\mathcal F}\big(\Pi_{\mathcal H}f-\Pi_{\mathcal S}f\big)+\big(\Pi_{\mathcal F}-\Pi_{\mathcal G}\big)\Pi_{\mathcal S}f,\tag{H1}$$
$$\lVert\Pi_{\mathcal F}f-\Pi_{\mathcal G}f\rVert\le\lVert\Pi_{\mathcal H}f-\Pi_{\mathcal S}f\rVert+\rho\,\lVert(I-\Pi_{\mathcal G})\Pi_{\mathcal S}f\rVert .\tag{H2}$$
The left side of (H2) is the information of the fine exterior on $f$ beyond the coarse exterior. The first term on the right is the YM-R546 quantity (in $L^2$); the second is (X) applied to $g=F_f-P_TF_f$. So YM-R546 and (X) are the two halves of one exterior-information bound for a fine mark. Neither half is available for the ordinary Wilson law along the tuning: YM-R546 is a proof candidate at large $\beta$ in a box of radius of order $\beta$, and (X) is open there.

### E6. Premises of Theorems 45, 46 and 66

| | Premise | Where |
|---|---|---|
| Theorem 45 | lattice states $\omega_k$ at $\beta_k$, $a_k=2^{-k}a_0$, with transfer matrices and vacua | `:4456–4460` |
| | $D(n_k,\alpha)$ at $\beta_k$ for every $k$, $\alpha<1$, $n_ka_k\le\ell$: a Dobrushin–Shlosman condition on Kantorovich influence coefficients, a supremum over exteriors in the forest gauge | Definition 42, `:4404–4407`; `:4490–4492` |
| | a continuum limit of $(\omega_k,O_k)$: convergence of the reflected two-point forms for all $f,g$ in the test space and all dyadic times, of the one-point functions, and dense range of $\psi$ | Definition 44, `:4469–4484` |
| | nontriviality, $\mathcal H\ne\mathbb C\Omega$, for the conclusion that a gap exists | `:4496–4498` |
| Theorem 46 | in place of $D$: for each $f$ of a spanning set, $C^f_k(\tau)\le C_fe^{-m_0\tau}$ for all $k\ge k_f$ and all dyadic $\tau\ge\tau_f$ | `:4542–4554` |
| Theorem 66 | in place of $D$: $\mathrm{BP}(n_k,\varpi)$ for the Wilson measure of $\Lambda_L$ at $\beta_k$ for all $L$ in an infinite set, $n_ka_k\le\ell$; $\omega_k$ a torus limit; then $m_*=16\varpi/(625e^2\ell)$ | `:6108–6121`; Definition 62 `:5888–5896`; Corollary 65 `:6077–6088` |

The two open statements are named by the paper: (D) the cube estimate "along the continuum tuning", "a statement about a single cube of fixed physical size and a single coupling at each spacing", and (E) the limit with the Osterwalder–Schrader axioms and nontriviality (`:13166–13190`).

Distinctions for the program.

- *Cube inequality.* $D$ and $\mathrm{BP}$ bound the transfer matrix on all of $\Omega_k^\perp$ at each $k$: $D$ through every exterior, $\mathrm{BP}$ through every gauge-invariant $L^2$ function on infinitely many tori.
- *Theorem 46.* The spectral step needs the upper bound at all large times for every observable of a spanning family with dense range. For one observable it confines the spectral measure of that one vector. Five delays of one word give finitely many moments of that measure, not a bound at all large times.
- *Sign.* The premises of Theorems 45, 46 and 66 are upper bounds on correlations. A returned positive five-reading witness (Theorem R of YM-R551r) is a lower bound: positive spectral weight below $-\log(q)/t$ in one channel. That is nontriviality for that channel, hence a statement of kind (E), together with an upper bound on the gap. It cannot serve as a premise of kind (D). The paper's own lower bounds of this kind are the slice-ratio statements (Proposition 51, `:5024–5046`).
- *Order of limits.* In the paper the volume goes to infinity first at fixed spacing and coupling (torus limit, `:6069–6076`), then $k\to\infty$. The November returns remove the cutoff first at fixed physical period, then the period. Theorems 45 and 66 do not apply to the returned tables as issued. The spectral step of Theorem 46 uses only the limiting two-point function and is indifferent to the order.

### E7. Section XIII.C against YM-R529

| YM-R529 | Hexagon v7 | Finding |
|---|---|---|
| Section 1, map $W=V_0e^{\lambda F}$, $F=\sum\omega_j\ell(V_0^{-1}V_j)$, $\ell(g)=f(r)n$ | Definition 438 (`:32939–32947`): $\widehat V=P_{2y}\exp A$, $A=\frac1{16}\sum_x\Pi_{\mathfrak g}(P_{2y}^{-1}P_x)$, $\Pi_{\mathfrak g}(U)=\frac12(U-U^{-1})$ (Lemma 439(i)) | For SU(2), $\Pi_{\mathfrak g}(\cos r+n\sin r)=n\sin r$: the paper's map is $f=\sin$, $\lambda=14/16$, equal weights. YM-R529 adds a general radial profile and weights. Not new as a construction. |
| Section 1, global inverse by contraction with constant $\kappa=\lambda K<1$ | Theorem 441(i) (`:33059–33067`): $\lVert A(g)-A(g')\rVert\le\frac78\delta(g,g')$, unique solution, real-analytic | Same argument. For $f=\sin$ the projection is linear, so the Lipschitz constant is $\lambda$ with no factor $K$. |
| Section 2, $(1-\kappa)^3\le J_b\le(1+\kappa)^3$, product law with $\prod J_b^{-1}$, energy $H+\beta^{-1}\sum\log J_b$ | Theorem 441(ii) (`:33068–33075`): singular values in $[\frac18,\frac{15}8]$, $\frac1{512}\le J\le\frac{3375}{512}$; Proposition 444 (`:33354–33376`): product diffeomorphism, density $e^{-\beta_WS}\prod J_k^{-1}$, $H_c=\beta_WS+\sum\log J_k$ | Same statements; the bounds agree at $\kappa=7/8$. Established in the paper. |
| Section 3, relative coercivity (4) between two fields with the same $W$ | Theorem 353(ii) with $c=1$ for $\widehat V$ (Proposition 440(ii), `:33004–33006`): $\sum_e\delta(U_e,R_e(\widehat V(U)))^2\le1344\,Q(U)$ for every field | The paper's global bound is against the copied lift and the total action. A relative bound against an arbitrary small-plaquette comparator was not found in the passages read. |
| Section 4, constrained stationary field at small nonzero coarse curvature, uniform Hessian including the Jacobian, whole-fiber quadratic excess (5) | Local: Theorem 361 (`:27151–27175`) Hessian of $Q$ on the fiber tangent space at least $(\frac1{26}-c\kappa)T$ at every background with plaquettes within $\kappa\le10^{-8}\rho_G$; Theorem 363 (`:27338–27370`) chart, convexity, density $e^{-\lambda Q-\psi}$, Brascamp–Lieb on the chart; Theorem 367 (`:27721–27750`) covariance decay on the chart; Theorem 370 (`:28208–28240`) and Proposition 374 (`:28564–28577`) mass outside the chart, with a bound that grows with the window; Proposition 447 (`:33504–33526`) transfers these to $\widehat V$ | The local theory covers backgrounds with small nonzero curvature. The paper lists as missing "the minimiser of $Q$ on the fibre $F_c$ of the cut-off average, its existence and uniqueness near the linear minimiser, and a bound of its plaquettes by the coarse curvature" (Remark 630(a), `:46474–46481`) and "the mass of the constrained law outside" the chart (Remark 365(a), `:27644–27645`). The list of what is proved for $\widehat V$ (Remark 448, `:33595–33623`) does not contain a minimizer. |
| Section 5, time-reflection-compatible paths | not compared here | YM-R529r Section 3 treats it. |

So: the coordinate map, the global inverse and the Jacobian law are to be credited to the paper, as YM-R529 does. The claim of YM-R529 Section 4 addresses an item the paper names as missing for its cut-off average and does not claim for the projected average. It has only a same-family audit; a reviewer of another family is needed before the program describes it as a result. The route to the cube estimate through $\widehat V$ still needs the items of Remark 449 (`:33625–33671`), none of which YM-R529 supplies.

### E8. Whether the open core of YM-R551r appears

The open core is the comparison of the finite-box vacuum form of one reading between two periods, each at its own tuning. In the paper the coupling depends on the spacing only ("let $\beta_k\ge0$ be couplings", `:4456–4457`; (D) concerns "a single coupling at each spacing", `:13180–13181`), and Theorem 66 assumes its condition "for the Wilson measure of $\Lambda_L$ at $\beta_k$ for all $L$" in an infinite set (`:6110–6113`). Two volumes at one spacing therefore share one law of the transfer, and the passage to infinite volume is a compactness statement (`:6069–6076`). No statement compares laws at volume-dependent couplings. The nearest remarks are that the bounds of Bałaban "concern effective actions in a box of fixed physical size", while the paper's condition is posed "on tori of every size" (`:8072–8075`), and the requirement of one constant on infinitely many tori. Section XIII.C is a one-step, fixed-coupling analysis and contains nothing on the question.

### E9. A variant of Theorem 114

The proof (`:8978–9018`) reaches, with $\sigma=\Sigma_0/n'^4$ and $\eta=\rho(RC_F)^{1/2}/n'^2$,
$$\mathcal E'_{n'}(f)\ge\Phi(f)+(1-\rho^2)\sigma-2\eta\sqrt{\Phi(f)\,\sigma},$$
and then charges $\eta$ to each form. For any $0<\theta<1$, $2\eta\sqrt{\Phi\sigma}\le\theta\Phi+(\eta^2/\theta)\sigma$, so under the same (F), (X), (D),
$$\mathcal E'_{n'}(f)\ge(1-\theta)\Phi(f)+\Big(1-\rho^2-\frac{\eta^2}\theta\Big)\Big(\frac{bn}{n'}\Big)^4\mathcal E^c_n(F_f),$$
that is $\mathrm S\big(n',n;\,C_F/(1-\theta),\,(n'/(bn))^4/(1-\rho^2-\eta^2/\theta)\big)$ whenever $\rho^2+\eta^2/\theta<1$. A suitable $\theta$ exists exactly when $\rho^2+\eta^2<1$, which is the condition for the quadratic form with matrix $\begin{pmatrix}1&-\eta\\-\eta&1-\rho^2\end{pmatrix}$ to be positive definite, so it cannot be improved from this inequality. Check: $\rho=\eta=1/10$, $\theta=1/2$ gives multipliers $1/2$ and $97/100$; the source's charges give $9/10$ and $89/100$. In the upward step (Theorem 100(i), `:8160–8170`) the fiber constant enters through a minimum and the coarse constant through a product along a tower, so a coarse loss of second order in $\rho$ is the useful form. It remains conditional on the three hypotheses at every scale, for laws that are not Wilson measures below the finest scale (`:9662–9665`).

## Not done / not checked

- The strong-coupling proofs (Theorems 119 and 120, the constants $\xi$, $\alpha_{n'}$, $R_{n'}$), the certificates and scripts in the paper's ancillary folder, and all numerical constants of Section XIII were not verified.
- Theorems 361, 363, 367, 370, Proposition 374, Proposition 444 and Proposition 447 were read at their statements; their proofs were not checked. Corollary 442, Theorem 443 and Proposition 445 were not read.
- The absence of a relative comparator bound and of a constrained minimizer for $\widehat V$ rests on the passages cited and on a search of the source for the words minimiser, stationary point and critical point; it is not a proof of absence in 385 pages.
- YM-R529 Sections 3 to 5 were not re-audited; YM-R546 and YM-R552 were read at their statements only.
- No example was constructed with the YM-R546 property exact and the subtracted term of Proposition 109 positive under a gauge-invariant law.
- No size estimate for $\rho$ in the exchanged geometry of E4.

## Questions for the PI

1. Should (H2) be adopted as the statement that organizes YM-R546 and the coarse half, with (X) for the ordinary Wilson law on one cube at large $\beta$ as the next named estimate?
2. YM-R529 Section 4 now has a precise target in the source (Remark 630(a)). Is a cross-family review of that section wanted before further work builds on it?
3. The variant of E9 and the dual form of E3 need a reader of another family if any packet is to rely on them.

## Resume here

Done: the three comparisons, the premises list, the answer on the open core, and the check of the variant of Theorem 114. Next concrete step: pose (X) for one cube under the ordinary SU(2) Wilson law at large $\beta$ with the factor-two straight-path map, in the dual form of E3 (a fine-exterior function centered given the coarse exterior, projected on all block variables), and decide on the abelian Gaussian model of the paper's Section X whether $\rho$ stays below one uniformly in the cube; the paper's Gaussian row-sum results (`ssec:bprowsum`, `main.tex:12348`) are the place to start and were not read here.
