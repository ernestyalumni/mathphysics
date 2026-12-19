# YM-AM5l. An explicit, conservative interacting tower basin from the analytic Wilson first step

## Proposed result

Conditional on independent acceptance of the preceding AM2r–AM6 and AM5g–AM5k arguments, the projected factor-two tower of Hexagon v7 satisfies both upward split premises for every fixed ordinary Wilson input with
$$
 0\le\beta_W\le10^{-1700}
 \tag{1}
$$
on all sufficiently large fitting dyadic periodic tori, uniformly over tower depth. This deliberately conservative number is obtained by following the explicit estimates below. It is a lower bound on a positive basin radius, with no threshold claim.

The construction uses the analytic Wilson first step of AM5k, whose induced action norm is quadratic in the finest Wilson coupling. After that first step, the general interaction contraction of AM5b applies with explicitly tracked constants. The finite-period comparison and density transfer supply the actual finite tower, as in AM5c and AM4. This is a quantitative strong-coupling construction for the stated projected map. A continuum gap or transition from rising physical coupling remains unproved.

## Labels

- **conjectured**: the quantitative constant bookkeeping and tower composition, with the named earlier packets still requiring independent review.
- All constants are chosen by elementary conservative estimates. No numerical measurement, hosted calculation or formal verification was used.

## Evidence

### 1. Fixed exponents and elementary series bounds

Use the improved Haar endpoint count of AM5g and the AM5b block comparison with $\ell=96$ on its sufficient pinning class. Set
$$
 \gamma=\frac{\log(4/3)}{208},\quad
 \lambda=7\gamma/4,\quad\lambda_a=15\gamma/8,\quad
 \lambda'=3\gamma/2,\quad\lambda''=5\gamma/4,\quad\tau=1/6.
$$
Write $A=16e^{\lambda_a}$ so the chart perturbation norm obeys $p_a\le A p$ for fine norm $p=\|\Phi\|_\gamma$. For positive $a$ and nonnegative integer $k$ use
$$
 S_k(a)=\sum_{r\ge0}(1+r)^k e^{-ar}
       \le \frac{k!}{(1-e^{-a})^{k+1}}.
 \tag{2}
$$
The factorial bound follows by comparing $(1+r)^k$ with $(r+1)\cdots(r+k)$. All occurrences below have $k\le14$ and $a\ge\gamma/8$ (or $a=1/128$ in the Wilson calculation). Since $1/1000<\gamma<1/500$, $1-e^{-a}\ge1/16000$ on the needed range, so every series used below is bounded by $10^{80}$. This last bound is very loose; for example $14!<10^{11}$ and $16000^{15}<10^{65}$.

### 2. Explicit chart comparison constants

The near and far perturbation column constants in AM5b can be bounded by
$$
 K_n=16\ell^4(\ell+2)^4 e^{\lambda(\ell+2)},\qquad
 K_f=16 e^{\lambda\ell}(\ell+1)^4 S_4(\lambda_a-\lambda).
$$
For $K_f$ use $(\ell+d+1)\le(\ell+1)(d+1)$ in its prior supremum. Thus $K_n<10^{18}$ and $K_f<10^{90}$. Choose the fine input range $p\le p_0:=10^{-100}$. Then $A p\ell^4\le1/2$ and $(K_n+K_f)A p\le1/12$, as needed there. The weighted base column ratio is less than $2/3$ by AM5g, so the total is at most $3/4$.

For a single changed prescribed parameter (including a whole frozen cell or a prescribed coarse value inside a partially free cell), all blocks near its base use the diameter bound $4\ell^4$ over at most $(\ell+2)^4$ block origins. All distant blocks use the same residual factor estimate as $K_f$. The normalized weighted source constant is thus at most
$$
 K_{\rm ext}=4(\ell+2)^4 e^{\lambda(\ell+2)}+1<10^9 .
$$
The weighted mismatch of a target set is bounded as in AM5b (7) by $K_1e^{-\lambda d}$, with $K_1=4K_{\rm ext}<10^{10}$. Define $K=10^{10}$. Hereditary conditional maximal correlation is at most $\min(1,K e^{-\lambda d})$ under arbitrary prescribed coarse and full-cell conditioning.

The direct original-link comparison of AM6, with exponent $\gamma/2$, has weighted column ratio at most $16p S_4(\gamma/2)<1/2$ at $p\le p_0$. Therefore the coarsest-law block Poincare condition and local uniqueness are also available throughout this fine input range. The generalized one-step split uses the same chart comparison and exponential interaction norm and needs no further shrinkage of this range beyond its uniform cube-size thresholds.

### 3. Explicit covariance and cumulant sums

Let chart functions $F_U,G_V,H_W$ be bounded by $f,g,h$ respectively. Maximal correlation bounds covariance by $Kfg e^{-\lambda d(U,V)}$. The conditional decomposition on $W$ of AM5b (9), using $|H_W-\mathbb EH_W|\le2h$ and the two maximal-correlation estimates for the conditional means, gives
$$
 |\kappa(F_U,G_V,H_W)|
 \le 4K^2 fgh\min\{e^{-\lambda d(U,V)+\lambda D(W)},e^{-\lambda d(W,U\cup V)}\}.
 \tag{3}
$$
This bound includes overlapping supports (distance zero), and arbitrary additional whole-cell pinning.

If $U,V$ lie in balls of radii $R,S$ and $d_0=d(U,V)$, the number of possible base vertices within distance $r$ of $U\cup V$ is at most $32(1+R+S+r)^4$. Choose a nearest vertex of each perturbation box to this set. For boxes at distance at most $d_0$ use the first exponential in (3) and the norm weight $e^{\lambda_aD(W)}$; for farther boxes use the other exponential and sum shells. This makes (10) of AM5b valid with the explicit constant
$$
 C_3=32(4K^2)A[1+S_4(\lambda)]<10^{105}
$$
multiplying $pfg(1+R+S+d_0)^4 e^{-\lambda d_0}$. For a covariance sum around just $U$ the vertex count is at most $16(1+R+r)^4$, giving
$$
 C_c=16K A S_4(\lambda)<10^{94}.
$$
For the double third-cumulant sum first apply the just-derived $C_3$ estimate against one perturbation factor. For the other, of diameter $D$, use $(1+R+D+r)^4\le(1+D)^4(1+R+r)^4$ and absorb $(1+D)^4$ into its chart exponential weight via (2). Another shell count gives
$$
 C_d=16A C_3 S_4(\lambda_a) S_8(\lambda)<10^{269}.
$$
The resulting single covariance and double third-cumulant estimates respectively are $C_c p f(1+R)^4$ and $C_d p^2 f(1+R)^8$, as required in AM5b (11). This bookkeeping uses chart base vertices in the interaction norm, so overlapping boxes and periodic multiplicities are already summed.

### 4. Explicit nonlinear relative-action remainder

For a changed single coarse link $i$, retain the notation of AM5b:
$$
 F_i(t)=\mathbb E_{c,t} A_i(t),\qquad
 A_i(t)=e^{-D_i^0-tD_i^1},\qquad\Delta_i H_t=-\log F_i(t).
$$
The base log insertion is bounded by $\log 3375$, and the perturbation log insertion by $A p\le1/2$. Thus all such insertions and their truncations have sup norm at most $U=6750$ and positive lower bound $1/U$. In the radius decomposition of AM5b (13), grouping any radius-zero terms with radius one costs at most one additional factor $e^{\lambda_a}$. Put $A_0=Ae^{\lambda_a}$.

At consecutive truncations the exponent increments have norms $B_R$ with $\sum_R e^{\lambda_aR}B_R\le A_0p$. The telescoping difference bounds for the exponential, its first derivative and its second derivative are respectively $U B_R,2U B_R,3U A p B_R$. For the latter two, subtract $-X e^{-D^0-tX}$ and $X^2e^{-D^0-tX}$ at consecutive perturbation sums $X$, using $|X|\le A p\le1/2$. Including the base-only insertion, the weighted radius sums can be taken with constants
$$
 L_0=2Ue^{\lambda_a}<10^5,\quad
 L_1=2U A_0<10^8,\quad
 L_2=3U A A_0<10^{10}
$$
multiplying $1,p,p^2$ respectively. The derivative formulas of AM5b (14) and the preceding covariance/cumulant sums now give
$$
 \begin{aligned}
 |F_i'(t)|&\le M_1p,& M_1&=L_1+C_cL_0 S_4(\lambda_a)<10^{180},\\
 |F_i''(t)|&\le M_2p^2,& M_2&=L_2+2C_cL_1S_4(\lambda_a)
                       +C_dL_0S_8(\lambda_a)<10^{355}.
 \end{aligned}
$$
Taking the logarithmic derivative and using $F_i\ge1/U$ bounds the second derivative of the relative pressure by $B_2p^2$, with
$$
 B_2=UM_2+U^2M_1^2<10^{369}.
$$
Thus the Taylor remainder $R=H_1-H_0-H'_0$ obeys $|\Delta_i R|\le B_2p^2$.

For mixed changes at $i,j$ use AM5b (18). Let $d=d(i,j)$ be their base separation. The covariance of the two insertions is bounded by $C_0e^{-\lambda'd}$ for $C_0=K L_0^2<10^{20}$. Its first $t$ derivative consists of the two insertion-derivative covariances and the summed third cumulant (3). For insertion radii $R,S$, their support separation is at least $d-R-S$, and the polynomial in the summed estimate is at most $(1+d+2R+2S)^4$. Bound this by $(1+d)^4(1+2R)^4(1+2S)^4$ and absorb the polynomial radius factors using $\lambda_a-\lambda$, and the remaining polynomial in $d$ using $\lambda-\lambda'$. The derivative is thus bounded by $C_D p e^{-\lambda'd}$ where
$$
 C_D=2K L_0 L_1
       +256 C_3 L_0^2 S_4(\lambda_a-\lambda)^2 S_4(\lambda-\lambda')
       <10^{358}.
$$
The logarithm of the covariance ratio in AM5b (18) has derivative bounded by
$$
 U^4[U^2 C_D+2U^5M_1 C_0]p e^{-\lambda'd}.
$$
Indeed its argument is $\mathbb E[A_iA_j]/(F_iF_j)\ge U^{-4}$, and its ratio derivative is controlled by $F_i,F_j\in[U^{-1},U]$ and the preceding derivative bounds. The direct mixed log-potential difference has sup norm at most $2A t p e^{-\lambda_a d}$, since only factors containing both bases contribute and each mixed potential difference is bounded by twice its oscillation. Its error in the logarithm and derivative at $t=0$ have the same bound. Hence
$$
 |\Delta_j\Delta_i R|\le B_1p e^{-\lambda'd},\qquad
 B_1=2\big[U^4(U^2C_D+2U^5M_1 C_0)+2A\big]<10^{383}.
$$
Independently the single-edge Taylor bound gives $|\Delta_j\Delta_i R|\le2B_2p^2$. Interpolating as AM5b (21) and bounding the interpolated coefficient by their sum yields
$$
 |\Delta_j\Delta_i R|\le B_m p^{7/6}e^{-\lambda''d},\qquad
 B_m=2B_2+B_1<10^{384}.
$$

For the box endpoint decomposition of AM5b (22), the diameter-one-or-smaller case has at most 64 internal links and 256 endpoint terms, so its oscillation is at most $32768B_2p^2$. At diameter $D\ge2$ the two opposite longest-axis slabs contain at most $8(1+D)^3$ changed links each and their base separation is at least $D-1$. The remaining endpoint choices number at most 64. Double telescoping and the mixed bound therefore give oscillation at most $8192 B_m e^{\lambda''}(1+D)^6p^{7/6}e^{-\lambda''D}$. Combining the estimates (using $p\le1$) and summing the at most $(D+1)^8$ boxes of diameter $D$ containing a fixed vertex gives
$$
 \begin{aligned}
 \|\mathcal R(\Phi)-\mathcal T\Phi\|_\gamma
 &\le C_*p^{7/6},\\
 C_*&=e^{\lambda''}(32768B_2+8192B_m)S_{14}(\lambda''-\gamma)
     <10^{500}.
 \end{aligned}
 \tag{3}
$$
The pressure-ratio limits, gauge averaging and interpretation of $\mathcal R$ are those of AM5b–AM5c. All constants displayed here are upper bounds throughout $p\le p_0$, and the decimal envelopes follow just from (2), $A<100$, and $\ell<100$. They are intentionally much larger than the explicit intermediate formulas.

### 5. A quantitative invariant interaction neighborhood

AM5a gives $\|\mathcal T\|\le16$ and
$$
 \|\mathcal T^k\|\le2^{4k} e^{\gamma(3/2-2^{k-1})}.
$$
For $k=17$ this is less than $1/4$, using $\gamma>1/1000$ and $\log2<7/10$. By (3), every input of norm at most $10^{-3000}$ has
$$
 \|\mathcal R(\Phi)\|\le17\|\Phi\|
$$
because $10^{500}p^{1/6}\le1$. Now start a group of 17 steps at norm $p\le r_*:=10^{-3300}$. All intermediate iterates are well within $10^{-3000}$, since $17^{17}<10^{34}$. Telescoping the 17 nonlinear steps against $\mathcal T^{17}$, and bounding each propagated remainder by (3), gives
$$
 \|\mathcal R^{17}(\Phi)-\mathcal T^{17}\Phi\|
 \le 10^{500}\,17^{1+16(7/6)}p^{7/6}<10^{540}p^{7/6}.
$$
For $p\le r_*$ the right side is less than $p/4$. Thus
$$
 \boxed{\|\mathcal R^{17}(\Phi)\|_\gamma\le p/2
       \quad(p\le10^{-3300}),}
 \tag{4}
$$
and successive groups stay in this ball. Every intermediate law lies below $p_0$ for both the generalized split and the original-link top-law bound. This is an explicit version of AM5b (25), with no unknown smallness constant remaining in the interaction radius.

### 6. The analytic Wilson first step and the finite tower

Use AM5k's analytic Wilson bounds. At its disk $|\beta|\le4\cdot10^{-6}$, $\bar a\le21|\beta|$, $\rho C_t<10^4$, $r_t<2$ and $1-x>3/10$. Equation (7) there gives
$$
 S_t\le \frac{10}{3}\big[144\cdot10^4+10368\cdot4\cdot3\big]21^2|\beta|^2
       <10^{12}|\beta|^2 .
$$
At $\gamma_*=1/128$ its action norm bound (9) involves the node sum with exponent $1/128$, since $b=1/32$. This is at most $64S_4(1/128)<10^{82}$. Hence the first infinite projected interaction $\Theta(\beta)$ on the Wilson direction satisfies
$$
 \|\Theta(\beta)\|_\gamma\le\|\Theta(\beta)\|_{\gamma_*}
                         \le10^{100}|\beta|^2 .
 \tag{5}
$$
Here $\gamma<\gamma_*$. In (1) of this note, the radius was chosen so that the right side of (5) is at most $r_*$, thus the first induced reference action enters the explicitly quantified general interaction basin (4).

Subsequent reference actions are constructed by the canonical small-interaction $\mathcal R$ map of AM5b. The first reference $\Theta$ constructed by AM5k need not use this canonical box decomposition; it is an absolutely summable gauge-invariant interaction representing the exact local relative action, which suffices for AM5c's finite-period comparison. The finest Wilson input has the one-step split and hereditary chart comparison of AM5h (and already lies within its Wilson-plus-residual neighborhood from AM5i). For its first projected law, the periodic comparison of AM5c applies because the original interaction is local and the reference (5) has uniform finite exponential norm. All subsequent periodic comparisons use the uniform small interaction neighborhood in Sections 1–5 above.

Take the dyadic periodic reference tower with even side $L_0$ sufficiently large, $L_j=2^jL_0$. Keep the cube schedule $n_0$ sufficiently large fixed, $n_j=2^j(n_0+1)-1$ as in AM4, so all fitting conditions hold. The periodic comparison errors of each step are bounded by $C L_j^4 e^{-\kappa L_j}$ (or the corresponding coarser side), with fixed positive $\kappa$ and finite $C$ throughout the reference family. The small interaction norm, local comparison constants, and the first Wilson interval guarantee the same uniformity of those bounds as in AM5c. Pushing density ratios forward preserves their upper and lower bounds. Its dyadic error sum and its depth-weighted sum are finite uniformly in the depth; both can be made arbitrarily small by taking the lower bound on $L_0$ large. The existing AM4 density-transfer charge condition, including the conditional coarse-mean change and factor $(L_j/n_j)^4$, is then met uniformly. The generalized AM6 split and coarsest-law Poincare bounds on the reference actions transfer to the actual finite induced laws. Thus both premises of the upward tower theorem have uniform constants for (1).

The interaction radius in (1) is explicit; the large fitting-size and cube-size thresholds remain the uniform finite thresholds in AM3/AM4/AM5c/AM6 (their proofs allow enlarging $L_0$ and $n_0$). An explicit optimal-size claim is outside this result. The conservative power-of-ten calculation demonstrates a positive fixed Wilson basin for an arbitrary tower depth under the preceding paper hypotheses. It is not a physical asymptotic-freedom trajectory, and no continuum conclusion follows without that separate input.

## Review targets

- Check the shell counting, conditional cumulant constants, localized insertion radius decomposition and mixed-log derivative bounds in Sections 2–4 against AM5b.
- Recompute the power-of-ten envelopes and 17-step telescoping in Section 5. The much smaller explicit radius than might be obtained from optimizing the displayed formulas is intentional.
- Check the analytic Wilson norm coefficient and the change of interaction representative between the first step and the later canonical steps.
- Review the exact finite-period and conditional-mean density-transfer dependencies before relying on the completed tower statement. The independent earlier packet reviews remain essential.
