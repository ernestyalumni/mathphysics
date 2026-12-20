# YM-AM4. An arbitrary-depth projected Haar tower with uniform split constants

## Result

For the projected average of Hexagon v7, Definition 438, start a factor-two tower with product Haar on its finest lattice. Conditional on the one-step Haar split of YM-AM3 at e64926074, all induced laws in the tower satisfy a uniform multiscale split estimate.

Take even coarse spatial side $L_0$ sufficiently large, $L_j=2^jL_0$, cube sides $n_j=2^j(n_0+1)-1$, and depth $K$. Here $n_0$ is any sufficiently large fixed integer. There are constants $\varpi_*>0$, $A_*<\infty$ and $\Gamma_*<\infty$ independent of $K$ and of all such $L_0$ such that

- the coarsest law has $\mathrm{BP}(n_0,\varpi_*)$;
- each step $j=1,\ldots,K$ has $\mathrm S(n_j,n_{j-1};A_j,B_j)$ with $A_j\le A_*$ and $\prod_{i=j}^K B_i\le\Gamma_*$.

The essential input beyond the one-step split is the exponentially small density error of the entire periodic projected Haar law relative to product Haar. A global density tilt changes the conditional coarse mean. The proof below charges that change to the fiber variance and includes the resulting volume factor. Exponential decay of the tilt in $L_j$ absorbs the volume factor without bounding $L_0/n_0$ from above.

The statement supplies both tower premises of Hexagon Theorem 101 in the exact Haar regime. The original finest Haar measure already satisfies the block Poincare inequality. The additional content is the uniform split along the full sequence of induced laws. This tower is a strong-coupling base case for projected blocking.

## Labels

- **conjectured**: the paper proof of the uniform split tower, including the density-tilt transfer lemma and the independently derived line density bounds. The result depends on the new one-step Haar argument YM-AM3, also under source review.
- **source-claims**: the block gauge and projected global inverse of Hexagon v7, and its split and tower algebra, at the source locations checked below.
- No numerical evidence or Lean certification was used.

## Evidence

### 1. One-step hypotheses and geometry

For level $j$ write $\lambda_j$ for the product Haar measure on all original links of the periodic side-$L_j$ torus, and $c_j$ for the projected factor-two map from $j$ to $j-1$. Let $\mu_K=\lambda_K$ and define $\mu_{j-1}=(c_j)_*\mu_j$. The projected map is gauge-covariant, so all these are gauge-invariant laws on their respective lattices.

The one-step proof YM-AM3, Sections 5–8, gives constants independent of the torus for large fitting fine cubes of side $N$. In particular at $\beta=0$ on $\lambda_j$ the split into its actual coarse marginal $\nu_{j-1}=(c_j)_*\lambda_j$ holds whenever $n\le\lfloor(N-1)/2\rfloor$ with the estimates
$$
 A^{\lambda}(N,n)\le A_0,\qquad
 1\le B^{\lambda}(N,n)
 \le \left(\frac{N}{2n}\right)^4(1+C_0\log N/N)
 \tag{1}
$$
for fixed finite $A_0,C_0$ and sufficiently large $N$. We choose $B^\lambda\ge1$, which is consistent with the explicit constants there. The original source Theorem 101 (Hexagon v7, main.tex:8191–8240) allows increasing cube sides and requires each torus to fit its cube.

Use $n_j=2n_{j-1}+1$. Then $m=\lfloor(n_j-1)/2\rfloor=n_{j-1}$ exactly. Choose $n_0$ sufficiently large for (1) at every step. The AM3 fit $L_{j-1}\ge2n_{j-1}+16$ holds for all $j$ if $L_0\ge2(n_0+1)+16$. The auxiliary chart cubes in AM3 then fit as well. Every $L_j$ is even. The ratio in (1) is $1+1/(2n_{j-1})$ before raising to power four. Hence
$$
 \mathcal B_0:=\prod_{j\ge1}
 \left(1+\frac1{2n_{j-1}}\right)^4
 \left(1+C_0\frac{\log n_j}{n_j}\right)<\infty .
 \tag{2}
$$
This convergence follows from $n_j=2^j(n_0+1)-1$ and summability of $(1+j)2^{-j}$.

### 2. Periodic Haar density at one projected step

This argument is self-contained and uses the source's projected-map and tree identities. See Hexagon v7, main.tex:25091–25124, 32939–33090 and 33354–33372. On a torus of fine side $2L$, gauge-fix the tree in each block with gauge identity at the root. The tree gauge variables and the active links have independent Haar reference measures. The projected link in direction $\mu$ uses only the two blocks' inside $\mu$-links and the eight crossings of that pair. Consequently the active variables and the coarse variables separate into $4L^3$ independent periodic lines.

On one line leave the $L$ distinguished root crossing links unfixed and condition on the remaining active variables. Their independent Haar values transform to independent coarse link values by the global inverse diffeomorphism. Theorem 441(ii) bounds their densities between $\delta=512/3375$ and $M=512$ relative to Haar probability $H$. Write each conditional distribution as
$$
 \delta H+(1-\delta)q_i,\qquad
 \frac{dq_i}{dH}\le \frac{M-\delta}{1-\delta}.
$$
In the ordered product around the line, all mixtures containing a Haar factor are Haar. The remaining convolution of probability densities retains an upper bound by the supremum of one of those densities. Thus with
$$
 q=-\log(1-\delta)>0,\quad r_L=e^{-qL},\quad
 C=\frac{M-1}{1-\delta},
$$
the ordered product density is between $1-r_L$ and $1+Cr_L$. The bounds survive integration of the conditioned variables. Transformations at vertices of the line leave its law invariant, acting on coarse links by left and right multiplication on successive edges. The subgroup fixing one vertex acts transitively on the fiber of the ordered product around the line. Its unique invariant conditional distribution equals that under product Haar given the product. It follows that the density of the entire line is the ordered-product density evaluated at its product.

Therefore the full pushforward $(c_j)_*\lambda_j$ has density relative to $\lambda_{j-1}$ bounded by
$$
 a(L)\le \frac{d(c_j)_*\lambda_j}{d\lambda_{j-1}}\le b(L),\qquad
 a(L)=(1-r_L)^{4L^3},\quad b(L)=(1+Cr_L)^{4L^3},\quad L=L_{j-1}.
 \tag{3}
$$
For large $L$ with $r_L\le1/2$, the logarithmic density ratio satisfies
$$
 0\le d(L):=\log\frac{b(L)}{a(L)}
 \le D L^3e^{-qL},\qquad D=4(C+2).
 \tag{4}
$$
Indeed, $\log(1+Cr_L)\le Cr_L$ and $-\log(1-r_L)\le2r_L$. The factor $4L^3$ is part of the global estimate.

### 3. Induced density errors from all finer steps

If a fine law has density $w_j$ relative to $\lambda_j$, its pushforward has density $\mathbb E_{\lambda_j}[w_j\mid c_j]$ relative to $(c_j)_*\lambda_j$. Combining this identity with (3) proves recursively
$$
 m_j\le \frac{d\mu_j}{d\lambda_j}\le M_j,\qquad
 m_j=\prod_{i=j}^{K-1}a(L_i),\quad
 M_j=\prod_{i=j}^{K-1}b(L_i).
 \tag{5}
$$
Empty products at $j=K$ equal one. Define
$$
 \sigma_j=\sum_{i=j}^{K-1}d(L_i)=\log(M_j/m_j),\qquad
 \varepsilon_j=\max(1-m_j,M_j-1).
$$
Then $m_j\ge e^{-\sigma_j}$ and $M_j\le e^{\sigma_j}$. For $L_0$ uniformly large we have $\sigma_0\le\log2$, so
$$
 \varepsilon_j\le 2\sigma_j,\qquad
 \sigma_j\le 2D L_j^3 e^{-qL_j}.
 \tag{6}
$$
The latter estimate follows from (4) and the successive dyadic bound ratio $8e^{-qL_i}\le1/2$ for all $i$ once $L_0$ is sufficiently large.

The sum across levels retains their depth multiplicity, but remains finite:
$$
 \sum_{j=0}^K \sigma_j
 =\sum_{i=0}^{K-1}(i+1)d(L_i)
 \le D\sum_{i\ge0}(i+1)(2^iL_0)^3 e^{-q2^iL_0}.
 \tag{7}
$$
The right side is uniformly finite over all sufficiently large $L_0$ and tends to zero as the lower bound on $L_0$ grows. For example once $qL_0\ge\log16$, dyadic summands without $(i+1)$ decrease by at least a factor $1/2$, giving a uniform bound by $4D L_0^3 e^{-qL_0}$. We will use this bound together with the monotonicity of $L^k e^{-qL}$ for $L\ge k/q$.

### 4. Density transfer of a genuine split inequality

We need a lemma that changes both the fine measure and its conditional coarse mean. Let $\lambda$ be a finite-volume fine reference with the map $c$, coarse marginal $\nu=c_*\lambda$, and split constants $A,B>0$. Write $\mu=w\lambda$ with $0<m\le w\le M$ and $|w-1|\le\varepsilon$. Its coarse marginal $\mu^c$ has density $\bar w=\mathbb E_\lambda[w\mid c]$ relative to $\nu$, with the same bounds. Define
$$
 F_\lambda=\mathbb E_\lambda[f\mid c],\qquad
 F_\mu=\mathbb E_\mu[f\mid c],\quad
 a_\lambda=\mathbb E_\lambda\Var_\lambda(f\mid c),\quad
 a_\mu=\mathbb E_\mu\Var_\mu(f\mid c),
$$
viewing each coarse conditional mean as a coarse function. Let $E_\lambda',E_\mu'$ be the fine resampling forms and $e_\nu,e_{\mu^c}$ the coarse forms with coarse cube size $n$ on the side-$L$ torus. The split assumption is $a_\lambda/A+e_\nu(F_\lambda)/B\le E_\lambda'(f)$.

Conditional variances integrated over their conditioning law are the squared distances from a fixed conditional subspace. Comparison of densities and minimization over that subspace gives
$$
 a_\mu\le M a_\lambda,\qquad E_\mu'\ge m E_\lambda',\qquad
 e_{\mu^c}(G)\le M e_\nu(G)
 \tag{8}
$$
for every coarse $G$. The fine and coarse conditioning algebras in each comparison are held fixed.

The conditional means obey
$$
 F_\mu-F_\lambda
 =\frac{\mathbb E_\lambda[(w-1)(f-F_\lambda\circ c)\mid c]}{\bar w},
$$
so conditional Cauchy–Schwarz and integration give
$$
 \|F_\mu-F_\lambda\|_{\mu^c}
 \le \frac{\varepsilon}{\sqrt m}\sqrt{a_\lambda}.
 \tag{9}
$$
Each coarse cube residual is an orthogonal projection difference from the identity, of norm at most one. Taking the direct sum over $L^4$ coarse cube origins with normalization $n^{-4}$ yields
$$
 \sqrt{e_{\mu^c}(F_\mu)}
 \le \sqrt{M}\sqrt{e_\nu(F_\lambda)}
 + \left(\frac{L}{n}\right)^2\frac{\varepsilon}{\sqrt m}\sqrt{a_\lambda}.
 \tag{10}
$$
This explicit volume factor pays for centering in the actual pushed-forward law.

For $\varepsilon>0$ apply Young with charge $s=\varepsilon$ to (10), and divide by $(1+\varepsilon)MB$. We obtain
$$
 \frac{e_{\mu^c}(F_\mu)}{(1+\varepsilon)MB}
 \le \frac{e_\nu(F_\lambda)}{B}
 + \frac{(L/n)^4\,\varepsilon}{mMB}\,a_\lambda .
 \tag{11}
$$
Suppose the last coefficient is at most $1/(2A)$. The same conclusion is automatic for $\varepsilon=0$ via equality of the measures. Using (8) and the reference split then proves the actual split
$$
 \frac{a_\mu}{A'}+\frac{e_{\mu^c}(F_\mu)}{B'}\le E_\mu'(f),\qquad
 A'=\frac{2AM}{m},\quad B'=\frac{(1+\varepsilon)MB}{m}.
 \tag{12}
$$
For clarity, divide the first term by $A'$ and apply $a_\mu\le M a_\lambda$ to get at most $m a_\lambda/(2A)$. Scale (11) by $m$, add that first term, and invoke $m E_\lambda'\le E_\mu'$. This proves (12). The fixed factor two on the fiber constant leaves room to absorb the mean-change error while the coarse constant receives a multiplicative factor tending to one.

### 5. Uniform charge condition and product over the full tower

For step $j$ apply the lemma with $\lambda=\lambda_j$, $\mu=\mu_j$, $m=m_j$, $M=M_j$, $\varepsilon=\varepsilon_j$, coarse side $L=L_{j-1}$ and coarse cube $n=n_{j-1}$. Set $A=A_j^\lambda,B=B_j^\lambda$ from (1). The required coefficient in (11) satisfies
$$
 \frac{(L/n)^4\varepsilon_j}{m_j M_j B_j^\lambda}
 \le \frac{8D}{n_0^4}L_j^7 e^{-qL_j} .
 \tag{13}
$$
Indeed $L_{j-1}/n_{j-1}\le L_0/n_0$, $m_j\ge1/2$, $M_j\ge1$, $B_j^\lambda\ge1$, and (6) gives $\varepsilon_j\le4D L_j^3e^{-qL_j}$. Since $L_0\le L_j$, this gives the right side of (13). Once $L_0\ge7/q$, it is at most $8D n_0^{-4} L_0^7 e^{-qL_0}$, uniformly in $j$ and $K$. Choose the lower bound on $L_0$ sufficiently large that this is at most $1/(2A_0)$. The inequality then holds even for tori with unbounded $L_0/n_0$. This is why the global density-tilt approach suffices here.

Equation (12) yields the constants
$$
 A_j=2A_j^\lambda e^{\sigma_j},\qquad
 B_j=B_j^\lambda(1+\varepsilon_j)e^{\sigma_j}.
$$
They satisfy $A_j\le2A_0 e^{\sigma_0}\le4A_0$. All $B_j\ge1$. Combining (2) and (7) gives for every suffix
$$
 \prod_{i=j}^K B_i
 \le \mathcal B_0\exp\left(3\sum_{i=1}^{K}\sigma_i\right)
 \le \Gamma_*
$$
in view of $\log(1+\varepsilon_i)\le 2\sigma_i$. Here $\Gamma_*$ depends only on $n_0$, the lower bound on $L_0$, and the one-step constants, and is uniform over all larger $L_0$.

At the coarsest level the Haar resampling form dominates variance (the standard Hoeffding proof counts at least $n_0^4$ occurrences of any nonempty support). Comparing the density of $\mu_0$ to $\lambda_0$ as in (8) gives
$$
 E_{\mu_0,n_0}(F)\ge m_0 E_{\lambda_0,n_0}(F)
 \ge m_0\Var_{\lambda_0}(F)
 \ge \frac{m_0}{M_0}\Var_{\mu_0}(F)
 \ge \tfrac12\Var_{\mu_0}(F).
$$
Thus $\varpi_*=\tfrac12$, $A_*=4A_0$ and the displayed $\Gamma_*$ supply the two premises of the source upward tower step. The resulting BP on the finest lattice uses $\min(\varpi_*,1/A_*)/\Gamma_*$, in accord with Theorem 101. The splitting estimates are the additional mathematical content.

### 6. Scope and next analytic target

The density transfer is exact in the Haar setting. Its volume factor $(L/n)^4$ is essential for the stated elementary estimate. A small but volume-independent global density ratio error for an interacting family can fail to absorb it, especially in the thermodynamic limit. For fixed positive Wilson coupling at the finest scale, the fine density comparison against product Haar costs an exponential in the fine lattice volume. Equation (3) applies to a newly blocked Haar law, and equation (5) propagates its errors from finer scales. This proof supplies no corresponding localized error for fixed positive coupling. An interacting tower requires such control or an improved transfer argument based on an interaction norm rather than a global tilt.

The Haar line-product mechanism is a property of the single projected map acting on Haar. The proof uses coarse laws that are exponentially close to product Haar on the full finite-volume lattice despite their possible holonomy terms. For the physical running-coupling regime that closeness is unavailable. Hence the present result supplies a complete conditional Haar tower baseline, with no statement about a four-dimensional interacting continuum theory or a physical mass gap.

## Not done / not checked

- The one-step AM3 split is a new paper proof and requires independent validation. The tower result is conditional on it.
- No positive fixed Wilson coupling multiscale result is claimed. The interaction-norm control of successive induced laws remains open, as do nontrivial continuum tuning and the physical limit.
- No numerical computation, hardware claim, external model call or formal verification was used.

## Resume here

Independently review this proof, especially the finite-torus product density comparison and the conditional-mean correction (9)–(13). A subsequent packet should seek a localized comparison of projected induced actions in a strong-coupling neighborhood that survives repeated blocking. The current global density comparison gives a useful exact Haar baseline for that work.
