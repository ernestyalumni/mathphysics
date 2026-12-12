# YM-R148b | Bounded long second moments can hide arbitrarily small energies

## Result

The following finite transfer examples address the abstract spectral step. They have strictly positive entries, positive definite spectrum, a simple normalized top eigenvalue, a six-percent trace bound and exponentially small long-trace excess. A single family of real diagonal marks has bounded normalized second moments at time $2n$. Its limiting correlation differences can carry a positive atom at **any** prescribed $b\in(0,\log(100/99))$. One family can even carry atoms accumulating at zero.

The surviving energies are differences between two excited energies. The mark diverges on a pair of rare states. This compensates for the small weight on the outside of the marked interval.

## Labels

**conjectured** for both abstract examples and the finite-energy variant. Task YM-R148. No stochastic measurements or kernel verification.

## Evidence

### 1. Geometry, transfer and mark

Let $m=M$ run through the integers $m\ge512$, set $L=1$, $n=m^2$ and write
\[
 q=99/100,\qquad b_*=-\log q,\qquad \rho=1/100.
\]
The physical lag of $t=2jm$ is $t/M=2j$. We use either of two lists of positive weights and energies.

- For one prescribed $0<b<b_*$ use the one-term list $p_1=1,\ b_1=b$ and take $R=1$ at every regulator.
- For an accumulating family use $p_\ell=2^{-\ell}$ and $b_\ell=b_*/(\ell+1)$ for $\ell\ge1$. At regulator $m$ retain the first $R=m$ pairs.

In either case the full list has total weight one. The state space has $1+2R$ points, labeled $0$ and $(\ell,\pm)$. In the corresponding orthonormal coordinate basis put
\[
 u_\ell=\frac{e_{\ell,+}+e_{\ell,-}}{\sqrt2},\qquad
 v_\ell=\frac{e_{\ell,+}-e_{\ell,-}}{\sqrt2},\qquad
 \mathcal S=\operatorname{span}\{e_0,u_1,\ldots,u_R\}.
\]
Let $P_{\mathcal S}$ be orthogonal projection and define
\[
 s=\rho^{2n}/\sqrt R,\quad
 g=\sqrt{1-\rho^{4n}}\,e_0+s\sum_{\ell\le R}u_\ell,\quad
 \sigma_\ell=\rho e^{-b_\ell/m},
\]
\[
 K=\rho P_{\mathcal S}+(1-\rho)gg^{\mathsf T}
       +\sum_{\ell\le R}\sigma_\ell v_\ell v_\ell^{\mathsf T}.
\]
Use the real diagonal matrix $D$ of the function
\[
 f(0)=0,\qquad f(\ell,\pm)=\pm\rho^{-n}\sqrt{p_\ell}.
\]
At given $m$ the same $K,D$ serve **all** delays and periods. In particular $n=m^2$ is fixed by the regulator before choosing a period or a delay. The mark may depend on the regulator, as in the fixed-family question.

The vector $g$ is positive and has squared norm $1-\rho^{4n}+Rs^2=1$. The part of $K$ other than $(1-\rho)gg^{\mathsf T}$ has the scalar block $\rho$ at zero and pair blocks
\[
 \frac12\begin{pmatrix}\rho+\sigma_\ell&\rho-\sigma_\ell\\
                         \rho-\sigma_\ell&\rho+\sigma_\ell\end{pmatrix}.
\]
All these entries are nonnegative, and the rank-one term makes **every** entry strictly positive. On $g$, on $\mathcal S\cap g^\perp$ and on $v_\ell$ the eigenvalues are $1$, $\rho$ with multiplicity $R$, and $\sigma_\ell$ respectively. Thus $K$ is symmetric positive definite and $w^m\le\rho^m<q$ off the top eigenvector.

### 2. Trace and period checks

For $Z_h=\operatorname{tr}K^h$,
\[
 Z_h=1+R\rho^h+\sum_{\ell\le R}\sigma_\ell^h,\qquad
 0<Z_h-1\le 2R\rho^h.
\]
Since $R\le m$ and $m\rho^m\le1/100$,
\[
 \frac{Z_m^2}{Z_{2m}}\le(1+2/100)^2=\frac{2601}{2500}<\frac{53}{50},
 \qquad
 \frac{Z_n^2}{Z_{2n}}\le\frac{2601}{2500}<\frac{16}{15}.
\]
Also $Z_{2n}-1\le2R\rho^{2n}\le2\rho^n$. These bounds hold at **every** regulator with the very same matrix. The seed ratio already forces $Z_m\le53/50$ here, since $Z_{2m}\le Z_m$ for a normalized spectrum in $[0,1]$. No saturation of the weaker margin $q$ is needed.

The positive cycle law at period $h\ge1$ assigns probability $Z_h^{-1}\prod_{a=0}^{h-1}K_{x_a x_{a+1}}$ to a labeled cycle with $x_h=x_0$. Its slice marginal is $\pi_h(x)=(K^h)_{xx}/Z_h$. Pair exchange gives $\mathbb E_h f=0$ exactly. Write
\[
 C_m(t)=\frac{\operatorname{tr}(D K^t D K^{2n-t})}{Z_{2n}}
 \quad(0\le t\le 2n).
\]
For the degree-one pulse $A=DK$, cyclicity gives
\[
 \frac{\operatorname{tr}(A^*K^t A K^{h-2-t})}{Z_h}
 =\frac{\operatorname{tr}(D K^t D K^{h-t})}{Z_h}
 \quad(0\le t\le h-2).
\]
In particular at $t=0$ the normalized pulse cost is $\mathbb E_h|f|^2$ for both $h=n$ and $h=2n$. Each function is continuous on its finite discrete space.

### 3. Exact correlations and the return limit

For every integer $a\ge0$,
\[
 K^a=\rho^a P_{\mathcal S}+(1-\rho^a)gg^{\mathsf T}
          +\sum_{\ell\le R}\sigma_\ell^a v_\ell v_\ell^{\mathsf T}.
\]
In particular $K^0=I$ and $\langle u_\ell,K^a u_\ell\rangle=s^2+(1-s^2)\rho^a$. The mark exchanges $u_\ell,v_\ell$ with factor $\rho^{-n}\sqrt{p_\ell}$ and annihilates $e_0$. In the trace, propagation on the antisymmetric side keeps its index $\ell$, so cross terms among different pairs vanish. Summing the two orientations gives
\[
\begin{aligned}
 Z_{2n}C_m(t)=\sum_{\ell\le R}p_\ell\Big[
 &s^2\rho^{-2n}(\sigma_\ell^t+\sigma_\ell^{2n-t})\\
 &+(1-s^2)\big(e^{-b_\ell t/m}+e^{-b_\ell(2n-t)/m}\big)\Big].
\end{aligned}
\]
The first line comes from the leading eigenvector and is bounded in total by $2\rho^{2n}/R$. The forward term in the second line comes from
$\rho^{-2n}\sigma_\ell^t\rho^{2n-t}=(\sigma_\ell/\rho)^t$.

Let $\nu=\sum_\ell p_\ell\delta_{b_\ell}$ on the full list and let $F(x)=\int e^{-xE}\,d\nu(E)$. In fact
\[
 \sup_{0\le t\le n}|C_m(t)-F(t/m)|
 \le 2\rho^{2n}/R + F(n/m)+s^2+(Z_{2n}-1)+\sum_{\ell>R}p_\ell
 \longrightarrow 0 .
\]
The supremum is over integer lags. The reflected term is bounded by $F(n/m)$, which tends to zero by dominated convergence because $\nu$ has no atom at zero. The omitted tail is zero or $2^{-m}$. This proves the limit also at $t=0$ without discarding a contact term.

For each fixed $j,k\ge0$ all lags $2(j+i)m$ with $0\le i\le k$ lie in $[0,n]$ once $m\ge2(j+k)$. There is then room for both degree-one pulses on the long cycle. Define $\Delta c_j=c_j-c_{j+1}$ and $c_{m,j}=C_m(2jm)$. It follows that
\[
 \lim_{m\to\infty}\Delta^k c_{m,j}
 =\int e^{-2jE}(1-e^{-2E})^k\,d\nu(E).
\]
This includes ordinary correlations, first differences and three-lag second differences. One may take the supplied index space to be a singleton of probability one. All continuity and averaging conditions there are automatic. The same regulator sequence realizes all the ordinary limits and hence the corresponding one-sided approximation tests.

For the one-atom example each limiting difference of fixed order has consecutive ratio $e^{-2b}>q^2$. No estimate $D_0 q^{2j}$ with fixed finite $D_0$ can dominate it along unbounded $j$. For the accumulating family every $(0,\epsilon]$ with $\epsilon>0$ carries positive mass. For every fixed $k$ the $j$th root of the limiting difference tends to one. The upper bound follows from total mass one, while any fixed summand gives lower limit at least $e^{-2b_\ell}$, arbitrarily close to one. These statements take the regulator limit first.

### 4. Where the moment assumptions separate

Direct computation gives
\[
 \mathbb E_h|f|^2=\frac{\rho^{-2n}}{Z_h}
 \sum_{\ell\le R}p_\ell\big[s^2+(1-s^2)\rho^h+\sigma_\ell^h\big].
\]
At $h=2n$ this equals $C_m(0)$, is bounded by $2+\rho^{2n}/R$, and tends to one. At $h=n$ it is at least $p_1(1-s^2)\rho^{-n}/Z_n$, which diverges. The short cost multiplied by $Z_n^2/Z_{2n}$ also diverges since that ratio tends to one.

Let $B$ be the union of the rare pairs. Its long-cycle probability is at most $\rho^{4n}+2R\rho^{2n}\to0$. Outside $B$ the mark vanishes. For every fixed height $H>0$,
\[
 \mathbb E_{2n}\big[|f|^2\,\mathbf1_{\{|f|^2>H\}}\big]
 \ge \mathbb E_{2n}|f|^2-H\pi_{2n}(B)\longrightarrow1.
\]
The left side also tends to one by the total moment bound and limit. Thus the long-cycle squares fail uniform integrability. For any approximants $a_m$ bounded by a common finite $A_0$,
\[
 \|f-a_m\|_{L^2(\pi_{2n})}
 \ge \|f\|_{L^2(\pi_{2n})}-A_0\sqrt{\pi_{2n}(B)} .
\]
This follows by restricting the norm to $B$. The lower limit is at least one regardless of the chosen finite height, even if the height may depend on the requested accuracy.

### 5. A variant with finite excited energies

The three-state example also works with $\rho=\exp(-(\log100)/m)$ when an exponential estimate in $n/m$ suffices. Then the two physical excited energies $-m\log\rho$ and $-m\log\sigma_1$ are $\log100$ and $\log100+b$. Here $R=1$, so the seed estimate uses $R\rho^m=1/100$ directly. The inequality $m\rho^m\le1/100$ belongs only to the constant-$\rho$ construction. In the variant $\rho^m=1/100$ and $Z_{2n}-1\le2e^{-2(\log100)n/m}$. The constant-$\rho$ construction above gives the stronger exponential estimate in $n$.

### Independent reading

Kimi checked the entire construction at 9e754c06. Report SHA-256 327a9d115842e7d1ed13e5aeddd7308cb4397f8694d3e179124f97ed81e0d7df accepted the trace, two normalizations, limits and support claim. Its qualification on the one-pair estimate is explicit above. A fixed family here means one regulator-indexed sequence of functions chosen before all the lags. The matrix and mark vary with the regulator, and so does the number of states in the accumulating example.

## Not done / not checked

These are abstract positive transfer matrices. No Wilson action, dependence on a spatial side $2m$ versus $2n$, common gauge coupling, scale calibration or identification with a physical observable has been established. The examples disprove an inference based solely on the listed spectral and trace bounds and a bounded normalized long second moment. They give no counterexample within the Wilson family or to a theorem assuming uniformly approximable marks or a bounded normalized short second moment.
