# YM-W2. The layer loss (L) and screening across a collar at strong coupling, by the decay lemma of the Hexagon paper

Claude Fable 5.2 (tracker name `claude-fable52-w2`), December 18, 2026. Assigned by the acting PI. Paper, with one program of arithmetic. Continues [YM-W1](YM-W1-wilson-hypotheses.md) (commit `60f0b34e`, an earlier commit of this branch), with its statements and names: (S), (S$_c$), (L). Source: Hexagon 2610.00341v7, cited as `main.tex:line` with printed numbers.

## Result

For the periodic SU(2) Wilson law with the factor-two straight-path map and $\xi=\frac92\beta<1$, that is $\beta<\frac29$:

1. **(L) holds, for all functions and all cube positions.** The two end layers of a fine box of $s\ge2$ layers have conditional maximal correlation
   $$\varrho_s\le\min\Big(1,\ \frac{\xi^{\,s-1}}{1-\xi}\Big)$$
   given the coarse exterior, uniformly in the exterior and in the shape of the box. With $\Gamma_1=1$, $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$, a collar of $j$ fine layers has
   $$1-\delta(j)\ \ge\ \Big(\prod_{k=0}^{2j-1}\big(1-1/\Gamma_{n'-k}\big)\Big)^4 .$$
   For large cubes the loss of a layer tends to the plain fraction $1/s$ (power four for a cube), as for independent links. This is the first bound on (L) beyond $\beta=0$.
2. **The method does see the collar.** $\varepsilon_c(j)\le\xi^{\,j+1}/(1-\xi)=q\,\xi^{\,j}$ for a collar of $j$ fine layers: a factor $\xi$ per layer. At $j=0$ it is the paper's $q$. The printed proof of Theorem 119(i) hides the gain in its first step, where the response of the fiber to one coarse link is summed over all links off the paths, although only those outside the cube are used in the next step (E5).
3. **Consequence for the averaged constant.** By Lemma 7, $\bar\rho\le\varepsilon_c\sqrt{1-\delta}+\sqrt{1-\varepsilon_c^2}\sqrt\delta$, minimized over the collar. It tends to zero like $(\log n'/n')^{1/2}$ for every $\beta<\frac29$. So averaged (X) has a constant below one, at large cubes, also for $\frac19\le\beta<\frac29$, where the constant $q$ of one cube is at least one. Examples: $\bar\rho^{\,2}\le0.058$ at $\beta=0.05$, $n'=256$; $\le0.39$ at $\beta=0.1$, $n'=64$; $\le0.044$ at $\beta=0.1$, $n'=1024$.
4. **Largest coupling.** The bounds reach every $\beta<\frac29$, the range of the lemma used. The condition of Theorem 114 in its averaged form, $\bar\rho^{\,2}+\bar\eta<1$, then holds for cubes of side about $280$ at $\beta=0.05$, $820$ at $\beta=0.1$, $1050$ at $\beta=\frac19$, $2700$ at $\beta=0.15$, $67000$ at $\beta=0.2$. The paper's own condition $q^2+\eta<1$ cannot hold above $\beta=0.0424$ at any cube size, because $\eta$ tends to $4q$.
5. **Finite check.** In the two-dimensional Z2 control the end-layer correlation is known in closed form and lies below the corresponding bound, by many orders of magnitude. It is a consistency table. No exact test of the decay lemma itself was made.

Everything rests on Lemmas 116 and 117 and Theorems 118 and 120 of the source as printed. No status changes. Strong coupling only.

## Labels

- **source-claims**: Lemmas 70, 116, 117 and Theorems 118, 119, 120 of the source, read at the cited lines; they are not checked here beyond reading.
- **conjectured**: Propositions 1 and 3, Theorem 2 and the reading of E5 (paper arguments of mine on top of the source, no second reader).
- **reproduced**: the arithmetic of `ym_w2_strong_coupling.rs` (3 checks).

## Evidence

### E1. The block variables in a gauge where they are links

**From the source.** A marking $l$ picks one link $l(e)$ of each path $\pi(e)$ (`main.tex:9111–9112`). With $E'_0$ the fine links on no path, the fiber measure is the image of Haar measures under $(h,m)\mapsto h^{-1}\Theta^l(V,m)$ (`main.tex:9160–9161`): $\Theta^l(V,m)$ is the fine configuration with the value $V_e$ on $l(e)$, the identity on the other path links, and $m$ on $E'_0$; $h$ is a gauge transformation at the inner points of the paths. Under $\mu'$ the pair $(c,M^l)$ has the law $\mu^c(dV)\,\varsigma^l_V(dm)$, $\varsigma^l_V=\gamma^0_{E'_0}(\cdot\mid\Theta^l(V,\cdot))$, with density proportional to $D(\Theta^l(V,m))$, and $h$ is Haar distributed and independent of $(c,M^l)$ (Lemma 116(ii) and its proof, `main.tex:9131–9138`, `:9173–9180`).

**What I use.** The joint density of $(c,M^l)$ is proportional to $D(\Theta^l(V,m))$ with respect to Haar measure on the marked links and on $E'_0$. So for a set $S$ of coarse links, the conditional law of $(c_S,M^l)$ given $c_{E\setminus S}=w$ is
$$\gamma^0_{V_0}\big(\cdot\mid W^w\big),\qquad V_0=l(S)\cup E'_0,$$
the specification of the Wilson measure on the links of $V_0$, at the configuration $W^w$ that is the identity on the unmarked path links and $w$ on the marked links outside $l(S)$. The coarse link $c_e$ is the link variable at $l(e)$. The single-link coefficients are those of the Wilson measure, $C^0_{ee'}\le\mathfrak c=\beta/4$, with eighteen partners.

**The decay lemma** (Lemma 117(ii), `main.tex:9200–9207`). For $\gamma=\gamma^0_{V_0}(\cdot\mid U)$ with any $U$, sets $A,B\subset V_0$ with $d(A,B)\ge1$, $\phi$ a function of $\sigma_A$ with $\gamma(\phi)=0$ and $\psi$ a function of $\sigma_B$:
$$\lvert\gamma(\phi\psi)\rvert\le\frac{\xi^{d(A,B)}}{1-\xi}\lVert\phi\rVert\,\lVert\psi\rVert .$$
$d(A,B)$ is the least number of steps between partners from $A$ to $B$ (`main.tex:9187–9189`). A step between partners changes each coordinate of the base point by at most one (list of partners in the proof of Lemma 71, `main.tex:6334–6335`).

### E2. The end layers

Let $V$ be a box of fine sites with $s\ge2$ layers along one coordinate, the first at the coordinate $f$ and the last at $g=f+s-1$; $R=T(V)$, $I=T(V\setminus\text{first layer})$, $I'=T(V\setminus\text{last layer})$, $L=R\setminus I$, $L'=R\setminus I'$. $L$ consists of the coarse links whose paths meet $V$ in the first layer only. $L$ and $L'$ are disjoint, and either may be empty (for example, no coarse link is lost when the last layer lies at an odd coordinate).

**Proposition 1.** $\displaystyle\lVert(E_I-E_R)(E_{I'}-E_R)\rVert_{L^2(\mu^c)}\le\min\Big(1,\frac{\xi^{\,s-1}}{1-\xi}\Big)$.

*Proof.* A function in the range of $E_I-E_R$ is, for each coarse exterior $w$ of $R$, a function of $c_L$ with mean zero under the conditional law; one in the range of $E_{I'}-E_R$ is a function of $c_{L'}$. Choose the marking with $l(e)$ in the first layer for $e\in L$ and in the last layer for $e\in L'$. By E1 with $S=R$ the conditional law is $\gamma^0_{V_0}(\cdot\mid W^w)$, and the two functions depend on $\sigma_A$, $A=l(L)$, and $\sigma_B$, $B=l(L')$. The base points of $A$ and $B$ differ by $s-1$ in one coordinate, so $d(A,B)\ge s-1\ge1$. The decay lemma bounds the conditional covariance for every $w$; integrate over $w$ with the Cauchy–Schwarz inequality. $\square$

For aligned boxes of coarse sites with $s_c$ coarse layers this gives $\varrho\le\xi^{2s_c-2}/(1-\xi)$.

### E3. The layer loss

**Theorem 2.** For $\xi<1$, every $F\in L^2(\mu^c)$, cubes of side $n'$ at all positions $x'$ and inner cubes of side $n'-2j$:
$$\sum_{x'}\mu^c\big((P_{T''(x')}F-P_{T(x')}F)^2\big)\le\delta(j)\sum_{x'}\mu^c\big((F-P_{T(x')}F)^2\big),\qquad1-\delta(j)\ge\Big(\prod_{k=0}^{2j-1}\big(1-1/\Gamma_{n'-k}\big)\Big)^4,$$
with $\Gamma_1=1$, $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$, $\varrho_s=\min(1,\xi^{s-1}/(1-\xi))$.

*Proof.* The family of all fine boxes, summed over all positions, satisfies the hypotheses of the layer recursion (YM-AXP, E2 and E4; stated for fine layers in YM-D1, E6): $T(V)$ is monotone in $V$, and the boxes without the first and without the last layer are translates of each other in the sum. Proposition 1 gives the constant, independent of the transverse sides. Remove $2j$ layers in each of the four directions. $\square$

Values (program, section A): the loss $1/\Gamma_s$ of one fine layer.

| $\beta$ | $\xi$ | $s=4$ | 8 | 16 | 32 | 64 | $s/\Gamma_s$ at 64 |
|---|---|---|---|---|---|---|---|
| 0.02 | 0.09 | 0.265 | 0.129 | 0.063 | 0.031 | 0.0157 | 1.004 |
| 0.05 | 0.225 | 0.308 | 0.139 | 0.066 | 0.032 | 0.0158 | 1.012 |
| 1/9 | 0.5 | 0.587 | 0.212 | 0.080 | 0.035 | 0.0165 | 1.057 |
| 0.15 | 0.675 | 0.997 | 0.479 | 0.129 | 0.043 | 0.0180 | 1.155 |
| 0.2 | 0.9 | 1 | 1 | 1 | 0.643 | 0.074 | 4.76 |

For $\xi\to0$, $\Gamma_s=s$ and $\delta(j)=1-((n'-2j)/n')^4$, the fraction of the cube that is removed. Near $\xi=1$ the bound is empty until $\xi^{s-1}<1-\xi$.

### E4. Screening across a collar

**Proposition 3.** Let $V''$ be the cube $V'$ without $j\ge0$ fine layers on each side, $T''=T(V'')$. For every real $g\in\mathcal A^c$ with $P^{\mu^c}_{T''}g=0$:
$$\lVert\Pi_{\mathcal F\vee\mathcal G''}(g\circ c)\rVert\le\min\Big(1,\frac{\xi^{\,j+1}}{1-\xi}\Big)\lVert g\rVert .$$

*Proof.* Choose the marking with $l(e)\in\pi(e)\cap V''$ for $e\in T''$. Write $U=h^{-1}\Theta^l(c,M)$ as in E1. A fine link outside $V'$ is one of three things: an unmarked path link, which is a function of $h$ alone (this includes the outer link of a path of $T''$ when $j=0$); the marked link of a path with $e\notin T''$, which is a function of $h$ and $c_e$; or a link of $E'_0$ outside $V'$, which is $h(x)^{-1}M_kh(y)$. So $\mathcal F\vee\mathcal G''\subset\sigma(c_{E\setminus T''},\,h,\,M_B)$ with $B$ the links of $E'_0$ outside $V'$, and $h$ is independent of $(c,M)$. Hence $\lVert\Pi_{\mathcal F\vee\mathcal G''}(g\circ c)\rVert\le\lVert\mathbb E[g(c)\mid c_{E\setminus T''},M_B]\rVert$. For each $w$ the conditional law is $\gamma^0_{V_0}(\cdot\mid W^w)$ with $S=T''$, $g$ is a function of $\sigma_A$, $A=l(T'')$, with mean zero, and $M_B=\sigma_B$. The base points of $A$ lie in $V''$ and those of $B$ outside $V'$, so they differ by at least $j+1$ in some coordinate and $d(A,B)\ge j+1$. Apply the decay lemma and integrate. $\square$

So $\varepsilon_c(j)\le q\,\xi^{\,j}$ with $q=\xi/(1-\xi)$. For $j=0$ this is Theorem 119(i).

### E5. Where the printed proof of Theorem 119(i) hides the gain

The proof (`main.tex:9344–9367`) changes one coarse link $e\in T$ and follows the change through two steps.

1. The fiber: "by Lemma 70 and the eighteen partners of $l(e)$, $\mathbb E\,d_{E'_0}(M,\tilde M)\le q\,\delta(V_e,\tilde V_e)$" (`main.tex:9352–9354`). This is the total response over **all** links off the paths.
2. The cube: resampling $V'$ given the exterior costs "at most $q\sum_{e'\in E'_0\setminus V'}\delta(U_{e'},\tilde U_{e'})$" (`main.tex:9358–9360`). Only the links **outside** the cube enter.

The sum in step 2 is bounded by the total of step 1. For a link $e$ at depth $j$ in the cube, the response of the links outside $V'$ is smaller: Lemma 117(i) (`main.tex:9196–9199`) gives $\xi^{\,j+1}\delta/(1-\xi)$ for it in place of $q\,\delta$. The term that hides the gain is therefore the replacement of $\sum_{e'\in E'_0\setminus V'}$ by $\sum_{e'\in E'_0}$ between the two steps. With (X) as stated, for all of $T$, nothing is lost, because $T$ contains links at depth zero; the gain appears only when the function is centered on a smaller set $T''$, which is (S$_c$).

### E6. The averaged constant and the condition of Theorem 114

Lemma 7 of YM-AXP with Proposition 3 and Theorem 2: $\bar\rho\le\min_j\big[\varepsilon_c(j)\sqrt{1-\delta(j)}+\sqrt{1-\varepsilon_c(j)^2}\sqrt{\delta(j)}\big]$. With the reading of Theorem 114 in YM-AX1, E1, the split inequality needs $\bar\rho^{\,2}+\bar\eta<1$, $\bar\eta=\bar\rho\,(R\,C_F)^{1/2}/n'^2$, where $C_F=1/(1-\alpha_{n'})$ (Theorem 118, `main.tex:9254`, `:9258–9261`) and $R=R_{n'}$ (Theorem 120, `main.tex:9402`). Program, section B:

| $\beta$ | $n'$ | best collar $j$ | $\varepsilon_c$ | $\delta$ | $\bar\rho^{\,2}\le$ | $\bar\rho^{\,2}+\bar\eta$ | paper's $q^2+\eta$ |
|---|---|---|---|---|---|---|---|
| 0.05 | 64 | 0 | 0.290 | 0 | 0.084 | 1.34 | 1.34 |
| 0.05 | 256 | 1 | 0.065 | 0.031 | 0.058 | 1.04 | 1.27 |
| 0.05 | 1024 | 2 | 0.015 | 0.016 | 0.019 | 0.58 | 1.25 |
| 0.1 | 64 | 2 | 0.166 | 0.237 | 0.390 | 3.68 | 4.98 |
| 0.1 | 1024 | 4 | 0.034 | 0.031 | 0.044 | 0.90 | 4.01 |
| 0.1 | 4096 | 5 | 0.015 | 0.0097 | 0.013 | 0.47 | 3.96 |
| 0.2 | 1024 | 47 | 0.064 | 0.335 | 0.397 | 46.6 | 741 |
| 0.2 | 16384 | 62 | 0.013 | 0.030 | 0.035 | 3.50 | 249 |

Smallest cube side at which the condition holds (grid of ratio $1.05$):

| $\beta$ | 0.01 | 0.04 | 0.05 | 0.08 | 0.1 | 1/9 | 0.15 | 0.2 | 0.22 |
|---|---|---|---|---|---|---|---|---|---|
| averaged, with collar | 4 | 54 | 280 | 574 | 816 | 1046 | 2668 | 67290 | none below $4\times10^6$ |
| the paper's condition | 4 | 54 | none | none | none | none | none | none | none |

- The paper's $\eta=q\,(R_{n'}/((1-\alpha_{n'})n'^4))^{1/2}$ tends to $4q$, so $q^2+\eta<1$ needs $q<\sqrt5-2$, $\beta<0.0424$, at any cube size. With the averaged constant and a collar the condition holds at large cubes for every $\beta<\frac29$, because $\bar\rho\to0$.
- The cube sides are large. The reason is the factor $(R\,C_F)^{1/2}/n'^2\approx4$ in $\bar\eta$: the condition asks for $\bar\rho$ below about $0.23$.
- For $\frac19\le\beta<\frac29$, where $q\ge1$, the averaged constant is below one as soon as some collar has $\varepsilon_c(j)^2+\delta(j)<1$.

### E7. Consistency in the two-dimensional Z2 control

For an aligned box of coarse sites $(s;t)$ in the control, the end-layer correlation is the formula of YM-AXP, Lemma 3 with the plaquette groups of YM-D1, E5: $\sinh((t+1)\theta)/\sinh((s(t+1)-1)\theta)$, $\theta=-4\log\tanh\beta$. The single-link coefficient of the two-dimensional Z2 theory is $\frac12\tanh2\beta$ for the discrete metric, with six partners, so $\xi=3\tanh2\beta$ and the bound of E2 is $\xi^{2s-2}/(1-\xi)$. Program, section C, $t=4$: at $\beta=0.1$ the exact values are $9\times10^{-17}$, $9\times10^{-37}$, $8\times10^{-57}$ for $s=2,3,4$ against the bounds $0.86$, $0.30$, $0.11$. The exact value is below the bound in all 16 cases. The identification of the link layers with plaquette groups was validated numerically for the Gaussian model only (YM-D1, E5).

### E8. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_w2_strong_coupling`; output [strong-coupling-output.txt](../ledger/evidence/YM-W2/strong-coupling-output.txt), 3 checks.

## Not done / not checked

- The source lemmas are used as printed. I read the statement and proof of Lemma 117 and of Theorem 119(i); I did not recheck the Kantorovich estimates, the measurability of the couplings, or the constants $R_{n'}$ and $\alpha_{n'}$.
- No second reader for Propositions 1 and 3 and Theorem 2. The points to check: that the conditional law given part of the block variables is the specification on $l(S)\cup E'_0$ (E1), the description of what the fine exterior knows (E4), and the two distance counts.
- Hypothesis (D) of Theorem 114 is taken with the paper's $R_{n'}$ for the family $g_{x'}=F-P_{T(x')}F$; I did not re-derive it.
- Nothing at $\beta\ge\frac29$. The bounds are far from sharp: the control shows many orders of magnitude.
- No exact finite test of the decay lemma in a model with non-trivial correlations.

## Questions for the PI

1. Item 4 says that the split inequality of the source holds on a larger range of couplings than its Corollary 121 states ($\beta<\frac29$ at large cubes, against $\beta<0.0424$). That is a claim about the source's own theorem and should go to a reader of another family before it is used.
2. With (L) and (S$_c$) proved in the Dobrushin range, the open range for both starts at $\beta=\frac29$. The technique of YM-R428c (integrating a link on one side with character majorants) bounds single-plaquette conditional laws up to $\beta\approx0.6$. Is a packet wanted that tries to replace Dobrushin's condition by that technique in Lemma 117?

## Resume here

Done: (L) and screening with a collar for $\beta<\frac29$ with explicit constants; the place where the printed proof hides the gain; the condition of Theorem 114 in averaged form; the consistency table. Next concrete step, if wanted: question 2, starting from the single-link coefficients $C^0_{ee'}$ of the Wilson measure and the conditional-link bounds of YM-R428c.
