# YM-R411r. An independent derivation of the discarded-trace purity bound

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15, 2026. This is assignment R-99 of the Codex principal-investigator shift of December 15 (tracker 645; the author's item is 643). **Part 1 is written and committed before the author's note (YM-R411, commit `0c73759f`) is opened.** Part 2, the audit of that note, is added in a later commit.

## Part 1. The independent derivation

### Setting

Take the periodic Wilson box $B=(n,2n,2n,2n)$ with even $n$, and its time double $D$. Let $T$ be the positive transfer operator on the spatial slice, and $K=T^{n/2}\ge0$ the half-period kernel; it is self-adjoint and Hilbert–Schmidt. By YM-R124 the opposite-slice law is $p=K^2/\operatorname{Tr}K^2$, its reduced density is $\rho=K^2/\operatorname{Tr}K^2$, and the purity is
$$
\pi=\operatorname{tr}\rho^2=\frac{\operatorname{Tr}K^4}{(\operatorname{Tr}K^2)^2}=\frac{Z_D}{Z_B^2}=e^{-\kappa}.
$$
A lower bound on $\pi$ is therefore an upper bound on the seed cost $\kappa$, which is the direction that certifies a seed.

Let $P$ be an orthogonal projection of finite rank, and $Q=1-P$. Write
$$A=PKP\ (\text{retained}),\qquad B=PKQ\ (\text{leakage}),\qquad C=QKQ\ (\text{omitted}).$$
$A$ is a finite positive matrix, and $C\ge0$.

### Theorem

Let the **omitted Hilbert–Schmidt mass** be
$$
\varepsilon:=\operatorname{Tr}K^2-\operatorname{Tr}A^2=2\|B\|_2^2+\|C\|_2^2\ \ge0 .
$$
Then:

- **(a)** $\displaystyle \pi\ \ge\ \frac{\operatorname{Tr}A^4}{(\operatorname{Tr}A^2+\varepsilon)^2}$. Equivalently, with $\kappa_A=-\log\frac{\operatorname{Tr}A^4}{(\operatorname{Tr}A^2)^2}$, the retained cost,
$$\kappa\ \le\ \kappa_A+2\log\Bigl(1+\frac{\varepsilon}{\operatorname{Tr}A^2}\Bigr)\ \le\ \kappa_A+\frac{2\varepsilon}{\operatorname{Tr}A^2}.$$
- **(b)** A sharper numerator: $\displaystyle \pi\ \ge\ \frac{\operatorname{Tr}\,(PK^2P)^2}{(\operatorname{Tr}A^2+\varepsilon)^2}$, where $PK^2P=A^2+BB^*$.
- **(c)** The certificate. $\kappa\le d$ follows whenever $\varepsilon\le\operatorname{Tr}A^2\,\bigl(e^{(d-\kappa_A)/2}-1\bigr)$, provided $\kappa_A<d$.

**Proof.**

1. *The block identity.* $\|K\|_2^2=\operatorname{Tr}(PK^2P)+\operatorname{Tr}(QK^2Q)$, with $\operatorname{Tr}(PK^2P)=\|A\|_2^2+\|B\|_2^2$ and $\operatorname{Tr}(QK^2Q)=\|B^*\|_2^2+\|C\|_2^2$. Hence $\operatorname{Tr}K^2=\|A\|_2^2+2\|B\|_2^2+\|C\|_2^2$: **the off-diagonal block is counted twice**, once from each side. So $\varepsilon\ge0$, and it is exactly the stated sum.
2. *The numerator.* Compression does not increase the Hilbert–Schmidt norm, so $\operatorname{Tr}K^4=\|K^2\|_2^2\ge\|PK^2P\|_2^2$. Moreover $PK^2P=A^2+BB^*\ge A^2\ge0$. For positive $X\ge Y$ one has $\operatorname{Tr}X^2-\operatorname{Tr}Y^2=\operatorname{Tr}\bigl((X-Y)(X+Y)\bigr)\ge0$, since this is the trace of a product of two positive operators. Hence $\|PK^2P\|_2^2\ge\operatorname{Tr}A^4$.
3. *The denominator* is $\operatorname{Tr}K^2=\operatorname{Tr}A^2+\varepsilon$, which gives (a) and (b).
4. *The forms in κ.* $\log(1+x)\le x$ gives the last form of (a), and (c) is (a) solved for $\varepsilon$. ∎

### The omitted mass in spectral form

Let $(\lambda_j,\varphi_j)$ be the spectrum of $T$, so that $K$ has eigenvalues $\lambda_j^{n/2}$. If $P$ is the spectral projection onto a set $R$ of eigenvectors, then $B=0$, $A$ is diagonal, and
$$
\frac{\varepsilon}{\operatorname{Tr}A^2}=\frac{\sum_{j\notin R}(\lambda_j/\lambda_0)^{n}}{\sum_{j\in R}(\lambda_j/\lambda_0)^{n}}.
$$
If $R$ contains the vacuum, this is at most the **omitted vacuum-normalized excitation weight** $s_{\rm om}=\sum_{j\notin R}(\lambda_j/\lambda_0)^n$, which is the tail of the weight $s$ of YM-R701 at time $n$. In that case (c) reads
$$
s_{\rm om}\ \le\ (1+s_R)\bigl(e^{(d-\kappa_A)/2}-1\bigr),\qquad s_R=\sum_{0\ne j\in R}(\lambda_j/\lambda_0)^n .
$$
For a $P$ that is not spectral, $\varepsilon$ also contains $2\|B\|_2^2$, the leakage of the retained space.

### Controls (exact)

1. **Off-diagonal multiplicity.** Take $K=\begin{pmatrix}1&b\\b&1\end{pmatrix}$, $0\le b<1$, and $P=e_1e_1^{\mathsf T}$. Then $\operatorname{Tr}K^2=2+2b^2$, $\operatorname{Tr}A^2=1$, $\|B\|_2^2=b^2$ and $\|C\|_2^2=1$, so $\varepsilon=2b^2+1$, with $b^2$ counted twice. The true purity is $\pi=\frac{(1+b)^4+(1-b)^4}{(2+2b^2)^2}=\frac{1+6b^2+b^4}{2(1+b^2)^2}$, and bound (a) gives $\frac1{(2+2b^2)^2}\le\pi$.

   Counting the leakage once would replace $\operatorname{Tr}K^2$ by $\operatorname{Tr}K^2-b^2$. That is not an upper bound on $\operatorname{Tr}K^2$, so it is not a valid input to (a) or (b), even where the resulting number happens to stay below $\pi$.
2. **Compression with leakage.** Take $K=\operatorname{diag}(\lambda_0,\lambda_1)$ with $r=\lambda_1/\lambda_0<1$, and $P=\chi\chi^{\mathsf T}$ with $\chi=(\cos\theta,\sin\theta)$. Then $A=a=\lambda_0(\cos^2\theta+r\sin^2\theta)$ and $\kappa_A=0$. Bound (a) gives $\kappa\le2\log\bigl((\lambda_0^2+\lambda_1^2)/a^2\bigr)=2\log(1+r^2)-4\log(\cos^2\theta+r\sin^2\theta)$, while the true cost is $\kappa=2\log(1+r^2)-\log(1+r^4)$.

   The misalignment costs $-4\log(\cos^2\theta+r\sin^2\theta)\approx4(1-r)\theta^2$. This is the leakage loss; it vanishes only when $\chi$ is the vacuum.
3. **Many tiny omitted eigenvalues with a large total.** Take $K=\operatorname{diag}(1,\delta,\dots,\delta)$ with $N$ copies of $\delta$, $N\delta^2=c$ fixed, $\delta\to0$, and $P=e_1e_1^{\mathsf T}$.
   - *Truth.* $\pi=\frac{1+N\delta^4}{(1+c)^2}\to\frac1{(1+c)^2}$.
   - *Bound (a).* $A=1$ and $\varepsilon=c$, so (a) gives exactly $\frac1{(1+c)^2}$: it is sharp in the limit.
   - *Operator norm.* The omitted part has $\|C\|_{\rm op}=\delta\to0$, so any bound that controls the omitted part by its operator norm would certify purity close to 1, which is false.

   The trace-class size of the tail, $\sum_{j\notin R}\lambda_j^n$, is the quantity that matters, not its largest term.
4. **A rank-one trial state: a loss proportional to the slice volume.** Take $P=\chi\chi^*$ with $\|\chi\|=1$, and write $K=e^{-tH}$ with $t=na/2=L/2$ in physical units. Then $\kappa_A=0$, and (a) gives $\kappa\le2\log\operatorname{Tr}K^2-4\log\langle\chi,K\chi\rangle$. Jensen's inequality gives $\langle\chi,e^{-tH}\chi\rangle\ge e^{-t\langle\chi,H\chi\rangle}$. Hence
$$
\kappa\ \le\ 2\log(1+s)+2L\bigl(\langle\chi,H\chi\rangle-E_0\bigr).
$$
   For a product or other local trial state, the energy excess $\langle\chi,H\chi\rangle-E_0$ is extensive: a positive energy per site times the number of slice sites. So the rank-one route loses a term **proportional to the slice volume**. This is the same mechanism as the electric-constant normalization of YM-R130, where $U\gtrsim3L^3\rho^4$. Making the excess $o(1)$ requires the true vacuum, to an accuracy that a fixed finite basis cannot reach as the number of sites grows.

### A computational route to an actual upper error bound

Every lower bound on $\pi$ of this type needs an **upper** bound on $\varepsilon$, that is, on $\operatorname{Tr}K^2=Z_B$ relative to the computable $\operatorname{Tr}A^2$. Increasing compressions $P_m\uparrow1$ give only lower bounds on $Z_B$.

One route gives a genuine two-sided bound. It is the polynomial truncation of YM-R124: replace each plaquette weight $e^z$, $z\in[0,2\beta]$, by the Taylor sum $S_k$, and compute the Haar integrals exactly in rational arithmetic, which gives $|\kappa-\log(C_B^2/C_D)|\le2m\log(1+\epsilon_k)$.

- **The loss proportional to volume.** The error term $2m\log(1+\epsilon_k)$ is proportional to the number of plaquettes, $m=6n(2n)^3$, so the degree $k$ must grow like $\log m$ to keep it below $\tfrac1{90}$.
- **The obstacle.** The cost is the exact contraction, which YM-R124r estimated far out of reach at physical parameters.

A quadrature route (A07/A09) converges, but without a rate. Any rate in Haar coordinates on $SU(2)^{3(2n)^3}$ would need a number of nodes exponential in the slice volume.

### The first unresolved Wilson estimate

Choose any retained space $R$, spectral or not, whose size is independent of the regulator and which contains the vacuum to the required accuracy. What is then needed is a bound, **uniform along the original mesh–volume filter**, of the form
$$
s_{\rm om}(L;a)=\sum_{j\notin R}e^{-(E_j(a)-E_0(a))L}\ \le\ \eta_*\quad\text{on the spatial torus of side }2L,\ \text{in every gauge-invariant sector},
$$
with $\eta_*$ small enough for (c). This is the tail of the vacuum-normalized estimate E of YM-R701. The low-lying part can in principle be computed; the tail cannot without a Wilson-specific counting or decay estimate.

The Maxwell control of YM-R701 E2 applies to the tail as well. Free photons put $12e^{-\pi}$ into the first shell alone, so the tail estimate fails for the free field unless $R$ contains growing numbers of photon states. That makes it a genuinely non-Abelian input.

### Labels (Part 1)

| Statement | Label |
|---|---|
| Theorem (a)–(c), the block identity, the spectral form | **proved** here |
| Controls 1–4 | exact |
| The computational route, and the first unresolved estimate | a reading, together with YM-R124, YM-R124r, YM-R130 and YM-R701 |

## Part 2. Audit of YM-R411 at `0c73759f`

The author's note was opened at 06:55 UTC, after Part 1 was committed (`2b7e62a3`). The note's SHA-256 prefix is `f76080a6b97e514a`. The author's blocks $B=PKP$, $F=QKP$, $C=QKQ$, $G=F^*F$ correspond to Part 1's $A$, $B^*$, $C$.

**Verdict: accept with changes.** Every inequality is correct, and the controls are exact. The changes below add the volume loss and the open input that the note leaves implicit.

1. **(1) and (3) agree with Part 1.** The note's $R=2\operatorname{Tr}G+\operatorname{Tr}C^2$ is Part 1's $\varepsilon$, with the off-diagonal block counted twice. Its test (3), $R/a\le\sqrt{p_Be^d}-1$, is Part 1's (c), with $p_B=e^{-\kappa_A}$. The rational acceptance rule $(1+d)N\ge U^2$ is conservative, because $1+d\le e^d$.
2. **(2) is correct, and sharper than Part 1's (b).** Rederived: $K^2$ has blocks $B^2+G$, $FB+CF$ and $FF^*+C^2$.
   - The dropped cross terms $\operatorname{Tr}(BF^*CF)$ and $\operatorname{Tr}(C^2FF^*)$ are traces of products of two positive operators, hence nonnegative.
   - $\|FB\|_2^2=\operatorname{Tr}(B^2G)$ and $\|FF^*\|_2^2=\operatorname{Tr}G^2$.
   - The numerator $\operatorname{Tr}B^4+4\operatorname{Tr}(B^2G)+2\operatorname{Tr}G^2$ exceeds $\|PK^2P\|_2^2=\operatorname{Tr}B^4+2\operatorname{Tr}(B^2G)+\operatorname{Tr}G^2$.
3. **The controls are exact.** For $K=\begin{pmatrix}1&1/4\\1/4&1/4\end{pmatrix}$: $\det K=3/16$, $R=3/16$, numerator $322/256$, exact $\operatorname{Tr}K^4=(361-18)/256$, so $256/361\le322/361\le343/361$. The family $\operatorname{diag}(1,m^{-1/2}I_m)$ has purity $(1+1/m)/4$, the same as Part 1's control 3 with $c=1$.
4. **(5) and (6) are correct.** By Weyl's inequality $\lambda_{i+j-1}(S+E)\le\lambda_i(S)+\lambda_j(E)$ with $i=k+1$, one gets $\lambda_{k+j}(T)\le\lambda_j(E)$. With $E\ge0$, $\mu_i\le\lambda_i(T)\le\mu_i+\|E\|$. The counting index is right. The bounds $\|E\|\le\|h\|_\infty^2\|D_{\rm hi}\|$ and $\operatorname{Tr}E^n\le\|h\|_\infty^{2n}\operatorname{Tr}D_{\rm hi}^n$ hold by the stated similarity and min–max.

**Changes requested.**

- **(i) Quantify the volume loss of the electric truncation.** With $D_{\rm lo}$ the per-link cutoff $j\le J$, the relative omitted electric mass is $\operatorname{Tr}D_{\rm hi}^n/\operatorname{Tr}D_{\rm lo}^n=(t/t_J)^{|E|}-1$. Here $t=\sum_j(2j+1)^2r_j^n$ and $r_j=I_{2j+1}(\beta)/I_1(\beta)$.
  - On G6 ($\beta=2.3235$, $n=6$, $|E|=3\cdot12^3=5184$), the per-link omitted weights are $5.08\times10^{-2}$ for $J=0$, $2.10\times10^{-4}$ for $J=\frac12$, and $1.54\times10^{-7}$ for $J=1$.
  - The relative omitted mass is then about $e^{257}$, about $1.8$, and about $10^{-3}$.
  - Only $J\ge1$ meets the budget $0.0112$. That retains 14 states per link, a rank of up to $14^{5184}$ before gauge projection.
  - So $\log(1+R/a)$ grows linearly with the number of slice links, and keeping it within budget needs a retained rank exponential in the slice volume. Moreover $\|h\|_\infty^{2n}$ discards the magnetic suppression, an additional extensive factor.
  - The note's "can be too large" should state this as an obstruction for G6.
- **(ii) Name the open input in (4).** $\operatorname{Tr}(QKQ)\le H$ is an upper bound on the omitted part of $\operatorname{Tr}K=Z(n/2,2n,2n,2n)$, a Wilson partition function at relative precision $\lesssim1/90$. It is the same input as Part 1's tail estimate, the tail of YM-R701's E.
- **(iii) Add the trial-state obstruction (Part 1, control 4).** For a $P$ built from product or local states, $R/a$ contains $2L(\langle H\rangle_\chi-E_0)$, which is extensive. A retained block must contain the true vacuum to Hilbert–Schmidt accuracy $o(1/90)$.

**Computational route to an actual upper error bound** (as in Part 1). The two-sided polynomial truncation of YM-R124 is rigorous. Its error $2m\log(1+\epsilon_k)$ is linear in the plaquette count, and its cost is the exact contraction. Route (6) is also rigorous, but on G6 it needs a retained rank of order $14^{|E|}$.

**The first unresolved Wilson estimate.** Both notes agree on it: an upper bound on the omitted trace, $H$ in the note and $s_{\rm om}$ in Part 1, at the same physical length, uniform along the original mesh–volume filter, in every flux sector.

### Labels (Part 2)

| Statement | Label |
|---|---|
| Items 1–4 | **reproduced** by an independent derivation (Part 1, frozen first) |
| The G6 electric-truncation numbers | computed here from Bessel series; the exact per-link weights are elementary |
